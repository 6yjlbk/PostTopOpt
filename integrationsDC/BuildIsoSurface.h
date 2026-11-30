#pragma once
#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <functional>
#include <vector>

namespace postopdc {
using Vec3 = Eigen::Vector3d;

struct SamplingGrid {
    std::array<int,3> nodes{}; // Nx, Ny, Nz, including existing outside layers.
    Vec3 origin = Vec3::Zero(); // Physical position of node (0,0,0).
    Vec3 spacing = Vec3::Ones();
};

struct FieldAccess {
    // Already transformed: (VF - iso) * -1; outside is +2.
    // For an X-fastest array: values[i + Nx * (j + Ny * k)].
    std::function<double(int,int,int)> nodeValue;
    // Original VF at an arbitrary PHYSICAL position, including outsideValue.
    std::function<double(double,double,double)> getValueAt;
    // Optional replacement: PHYSICAL gradient of the SIGNED field, not raw VF.
    std::function<Vec3(double,double,double)> gradient;
};

struct ExtractionOptions {
    double iso = 0.3; // User VF threshold; nodeValue must use this same threshold.
    double outsideValue = 2.0; // Sentinel returned by getValueAt.
    double regularization = 0.001;
    bool regularizationEnabled = true;
    bool constrainToCell = true;
    int bisectionIterations = 24;
    // Physical steps; zero selects 0.001 * grid.spacing on that axis.
    Vec3 gradientStep = Vec3::Zero();
    double* extractionSeconds = nullptr;
};

struct Surface {
    std::vector<std::array<double,3>> vertices;
    std::vector<std::array<std::size_t,3>> triangles;
};

// Uses the existing sampling grid. No resampling, padding or caps are added.
Surface buildIsoSurface(const SamplingGrid&, const FieldAccess&,
                        const ExtractionOptions& = {});
} // namespace postopdc
