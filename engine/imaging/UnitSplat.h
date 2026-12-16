// SPDX-License-Identifier: BSD-3-Clause
// Unit splats into a running image in double: one emitter's Gaussian or PSF kernel footprint added or taken away
// (sign), each pixel's term rounded to float first, as a frame's splat sums them.
// (Was in scope/Movie.cpp; a file of image formation since 2026-12-10.)
#pragma once

#include "imaging/KernelSplat.h"
#include "imaging/PsfKernelCache.h"

#include <vector>

namespace sim {

// The running image's unit splats (sign +1 or -1) in double, each pixel's
// term rounded to float first (JS splatRows / renderGaussian into a
// Float64Array: img += fround(sign x sum)).
void GaussianUnitInto(std::vector<double>& img, unsigned width, unsigned height, double xPx, double yPx,
                      double sigmaPx, double totalPhotons);
void SplatUnitInto(std::vector<double>& img, unsigned width, unsigned height, const PsfKernelCache& cache,
                   const SplatPlan& plan, double sign, int yLo = 0, int yHi = -1);

} // namespace sim
