#include "BuildIsoSurface.h"
#include "DualContouring.h"
#include <chrono>

namespace postopdc {
Surface buildIsoSurface(const SamplingGrid& grid, const FieldAccess& field,
                        const ExtractionOptions& options) {
    if (options.extractionSeconds) *options.extractionSeconds = 0;
    const auto start = std::chrono::steady_clock::now();
    auto surface = dualContour(grid, field, options);
    if (options.extractionSeconds)
        *options.extractionSeconds = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - start).count();
    return surface;
}
} // namespace postopdc
