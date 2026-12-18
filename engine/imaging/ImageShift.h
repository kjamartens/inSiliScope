// SPDX-License-Identifier: BSD-3-Clause
// Shifting a band-limited image by a fraction of a cell through its spectrum (a phase ramp), and the camera frame of
// such a shifted image: the WideField pose shift and the drift shift of WideField / BrightField frames.
// (Was in Drift.h; a header of its own since 2026-12-08, so the drift trajectory needs no FFT. Code: ImageShift.cpp.)
#pragma once

#include "base/Fft2d.h"

#include <vector>

namespace sim {

// Multiplies a RealFft2d spectrum (ny rows of nx / 2 + 1) by exp(+2 pi i k
// frac / n) per axis: the inverse is then image(j + frac) (Nyquist bins: the
// cosine, so the image stays real). WideField's sub-cell pose shift and the
// drift shift of WideField/BrightField frames.
void ApplyShiftRamp(cfloat* S, unsigned nx, unsigned ny, double fracX, double fracY);

// The camera frame of a periodic, band-limited full-grid image given by its
// spectrum: shifted so that out(j) = image(j + frac) (cells), cells [x0, x0 +
// cw) x [y0, y0 + ch) kept, each max(0, .) and summed (scale x the sum) over
// up x up cells into cam (+=; cw / up x ch / up). spec is destroyed.
void ShiftedCamera(const RealFft2d& fft, std::vector<cfloat>& spec, double fracX, double fracY, unsigned x0,
                   unsigned y0, unsigned cw, unsigned ch, unsigned up, float scale, std::vector<float>& cam);

} // namespace sim
