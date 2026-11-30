#include "DualContouring.h"
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_map>

namespace postopdc {
namespace {
constexpr auto missing = (std::numeric_limits<std::size_t>::max)();

double finiteValue(double v) {
    if (!std::isfinite(v)) throw std::runtime_error("Non-finite field value");
    return v;
}

std::size_t gridSize(const std::array<int,3>& dimensions) {
    std::size_t size = 1;
    for (int n : dimensions) {
        if (n <= 0 || size > missing / static_cast<std::size_t>(n))
            throw std::invalid_argument("Invalid or overflowing grid dimensions");
        size *= static_cast<std::size_t>(n);
    }
    return size;
}

void validate(const SamplingGrid& grid, const FieldAccess& field,
              const ExtractionOptions& options) {
    if (!field.nodeValue || !field.getValueAt)
        throw std::invalid_argument("Node and physical field getters are required");
    for (int n : grid.nodes)
        if (n < 2) throw std::invalid_argument("At least two nodes per axis required");
    gridSize(grid.nodes);
    const Vec3 end = grid.origin + grid.spacing.cwiseProduct(Vec3(
        grid.nodes[0]-1, grid.nodes[1]-1, grid.nodes[2]-1));
    if (!grid.origin.allFinite() || !grid.spacing.allFinite() ||
        (grid.spacing.array() <= 0).any() || !end.allFinite() ||
        (end.array() <= grid.origin.array()).any())
        throw std::invalid_argument("Invalid physical grid geometry");
    if (!std::isfinite(options.iso) || options.iso < 0 || options.iso > 1 ||
        !std::isfinite(options.outsideValue) ||
        (options.outsideValue >= 0 && options.outsideValue <= 1) ||
        !std::isfinite(options.regularization) || options.regularization < 0 ||
        options.bisectionIterations <= 0 || !options.gradientStep.allFinite() ||
        (options.gradientStep.array() < 0).any())
        throw std::invalid_argument("Invalid extraction options");
}

// Same centered SVD objective and 27 box active sets as regular Boris-style DC.
Vec3 solveQef(const std::vector<Vec3>& points, const std::vector<Vec3>& normals,
              const Vec3& lo, const Vec3& hi, const ExtractionOptions& options) {
    Vec3 center = Vec3::Zero();
    for (const Vec3& p : points) center += p;
    center /= static_cast<double>(points.size());
    const auto count = static_cast<Eigen::Index>(points.size());
    Eigen::MatrixXd a(count+3, 3);
    Eigen::VectorXd b(count+3);
    for (Eigen::Index i=0; i<count; ++i) {
        a.row(i) = normals[i].transpose();
        b[i] = normals[i].dot(points[i]-center);
    }
    a.bottomRows(3) = std::sqrt(options.regularizationEnabled ?
        options.regularization : 0.0) * Eigen::Matrix3d::Identity();
    b.tail(3).setZero();
    Vec3 best = center;
    double bestError = (std::numeric_limits<double>::infinity)();
    for (int state=0; state<(options.constrainToCell ? 27 : 1); ++state) {
        int code = state;
        std::vector<int> freeAxes;
        Vec3 offset = Vec3::Zero();
        for (int d=0; d<3; ++d) {
            const int mode = code%3;
            code /= 3;
            if (mode==0) freeAxes.push_back(d);
            else offset[d] = (mode==1 ? lo[d] : hi[d])-center[d];
        }
        if (!freeAxes.empty()) {
            Eigen::MatrixXd reduced(a.rows(), freeAxes.size());
            for (std::size_t j=0; j<freeAxes.size(); ++j)
                reduced.col(j) = a.col(freeAxes[j]);
            const Eigen::VectorXd rhs = b-a*offset;
            const Eigen::VectorXd solution = reduced.jacobiSvd(
                Eigen::ComputeThinU | Eigen::ComputeThinV).solve(rhs);
            for (std::size_t j=0; j<freeAxes.size(); ++j)
                offset[freeAxes[j]] = solution[j];
        }
        const Vec3 candidate = center+offset;
        if (!candidate.allFinite()) continue;
        if (options.constrainToCell && ((candidate.array()<lo.array()-1e-12).any() ||
                                       (candidate.array()>hi.array()+1e-12).any())) continue;
        if (state==0 && (!options.constrainToCell ||
            ((candidate.array()>=lo.array()).all() && (candidate.array()<=hi.array()).all())))
            return candidate;
        const double error = (a*offset-b).squaredNorm();
        if (error<bestError) { bestError=error; best=candidate; }
    }
    if (!std::isfinite(bestError)) throw std::runtime_error("QEF failed");
    return options.constrainToCell ? best.cwiseMax(lo).cwiseMin(hi) : best;
}
} // namespace

double signedValue(const FieldAccess& field, const Vec3& p,
                   const ExtractionOptions& options) {
    const double vf = finiteValue(field.getValueAt(p.x(),p.y(),p.z()));
    return vf == options.outsideValue ? 2.0 : finiteValue(options.iso-vf);
}

Vec3 bisection(const FieldAccess& field, Vec3 a, Vec3 b, double fa, double fb,
               const ExtractionOptions& options) {
    if (fa==0) return a;
    if (fb==0) return b;
    if ((fa<0)==(fb<0)) throw std::invalid_argument("Edge must bracket zero");
    for (int i=0; i<options.bisectionIterations; ++i) {
        const Vec3 p = a+0.5*(b-a);
        const double fp = signedValue(field,p,options);
        if (fp==0) return p;
        if ((fp<0)==(fa<0)) { a=p; fa=fp; }
        else b=p;
    }
    return a+0.5*(b-a);
}

Vec3 fieldGradient(const SamplingGrid& grid, const FieldAccess& field,
                   const Vec3& p, const ExtractionOptions& options) {
    if (field.gradient) return field.gradient(p.x(),p.y(),p.z());
    Vec3 g;
    for (int d=0; d<3; ++d) {
        const double h = options.gradientStep[d]>0 ?
            options.gradientStep[d] : 0.001*grid.spacing[d];
        Vec3 left=p, right=p;
        left[d]-=h; right[d]+=h;
        if (h<=0 || left[d]==p[d] || right[d]==p[d])
            throw std::runtime_error("Gradient step is too small");
        g[d]=(signedValue(field,right,options)-signedValue(field,left,options))/(2*h);
    }
    return g;
}

Surface dualContour(const SamplingGrid& grid, const FieldAccess& field,
                    const ExtractionOptions& options) {
    validate(grid,field,options);
    const std::array<int,3> cells{
        grid.nodes[0]-1, grid.nodes[1]-1, grid.nodes[2]-1};
    // X-fastest, matching the caller's existing sampling grid.
    const auto index = [](int x,int y,int z,const std::array<int,3>& n) {
        return static_cast<std::size_t>(x)+static_cast<std::size_t>(n[0])*
            (static_cast<std::size_t>(y)+static_cast<std::size_t>(n[1])*z);
    };
    const auto position = [&](int x,int y,int z)->Vec3 {
        return grid.origin+grid.spacing.cwiseProduct(Vec3(x,y,z));
    };
    const auto value = [&](const std::array<int,3>& at) {
        return finiteValue(field.nodeValue(at[0],at[1],at[2]));
    };
    struct Hermite { Vec3 point, normal; };
    std::array<std::unordered_map<std::size_t,Hermite>,3> cache;
    std::vector<std::size_t> vertices(gridSize(cells),missing);
    std::vector<Vec3> points,normals;
    points.reserve(12); normals.reserve(12);
    Surface result;

    // One QEF vertex per active sampling-grid cell.
    for (int z=0; z<cells[2]; ++z)
    for (int y=0; y<cells[1]; ++y)
    for (int x=0; x<cells[0]; ++x) {
        points.clear(); normals.clear();
        for (int axis=0; axis<3; ++axis)
        for (int u=0; u<2; ++u)
        for (int v=0; v<2; ++v) {
            std::array<int,3> start{x,y,z};
            start[(axis+1)%3]+=u; start[(axis+2)%3]+=v;
            auto end=start; ++end[axis];
            const double fa=value(start), fb=value(end);
            if ((fa<0)==(fb<0)) continue;
            const auto key=index(start[0],start[1],start[2],grid.nodes);
            auto found=cache[axis].find(key);
            if (found==cache[axis].end()) {
                const Vec3 p=bisection(field,
                    position(start[0],start[1],start[2]),
                    position(end[0],end[1],end[2]),fa,fb,options);
                const Vec3 g=fieldGradient(grid,field,p,options);
                const double length=g.stableNorm();
                if (!g.allFinite() || !std::isfinite(length) || length<=1e-14)
                    throw std::runtime_error("Undefined Hermite normal");
                found=cache[axis].emplace(key,Hermite{p,g/length}).first;
            }
            points.push_back(found->second.point);
            normals.push_back(found->second.normal);
        }
        if (points.empty()) continue;
        const Vec3 lo=position(x,y,z);
        const Vec3 p=solveQef(points,normals,lo,lo+grid.spacing,options);
        vertices[index(x,y,z,cells)]=result.vertices.size();
        result.vertices.push_back({p.x(),p.y(),p.z()});
    }

    // Four cell vertices surround an interior crossing edge. Split into triangles.
    for (int axis=0; axis<3; ++axis) {
        const int u=(axis+1)%3, v=(axis+2)%3;
        for (int k=0; k<cells[axis]; ++k)
        for (int i=1; i<cells[u]; ++i)
        for (int j=1; j<cells[v]; ++j) {
            std::array<int,3> start{};
            start[axis]=k; start[u]=i; start[v]=j;
            auto end=start; ++end[axis];
            const double fa=value(start), fb=value(end);
            if ((fa<0)==(fb<0)) continue;
            std::array<std::size_t,4> q;
            constexpr int du[4]={-1,0,0,-1}, dv[4]={-1,-1,0,0};
            for (int c=0; c<4; ++c) {
                auto cell=start; cell[u]+=du[c]; cell[v]+=dv[c];
                q[c]=vertices[index(cell[0],cell[1],cell[2],cells)];
                if (q[c]==missing) throw std::runtime_error("Missing active cell");
            }
            if (fa>=0) std::reverse(q.begin(),q.end());
            result.triangles.push_back({q[0],q[1],q[2]});
            result.triangles.push_back({q[0],q[2],q[3]});
        }
    }
    return result;
}
} // namespace postopdc
