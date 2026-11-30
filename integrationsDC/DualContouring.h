#pragma once
#include "BuildIsoSurface.h"

namespace postopdc {
// Physical VF -> signed field: outside +2, otherwise iso - VF.
double signedValue(const FieldAccess&, const Vec3&, const ExtractionOptions&);
// Endpoints and their signed values must bracket zero. Physical coordinates.
Vec3 bisection(const FieldAccess&, Vec3 a, Vec3 b, double fa, double fb,
               const ExtractionOptions&);
// Central differences of signedValue, or the caller's replacement gradient.
Vec3 fieldGradient(const SamplingGrid&, const FieldAccess&, const Vec3&,
                   const ExtractionOptions&);
Surface dualContour(const SamplingGrid&, const FieldAccess&,
                    const ExtractionOptions&);
} // namespace postopdc
