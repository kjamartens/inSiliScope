// SPDX-License-Identifier: BSD-3-Clause
// The splat of a cached PSF kernel: one oversampled kernel plane placed at an emitter's sub-pixel position and binned
// to camera pixels through its block sums ("oversample once, downsample everywhere"), whole or a band of rows at a
// time, with the halo cut. (Was in PsfGeneratorBridge.h; a header of its own since 2026-12-08.)
#pragma once

#include "imaging/PsfTypes.h"

#include <vector>

namespace sim {

// Builds the block sums of one plane (see PsfKernelPlanes::SplatSums).
std::vector<float> BuildBlockSums(const float* kernel, int n, int os);
// The column-polyphase copy of one plane's block sums (bw x bw; see
// PsfKernelPlanes::SplatSums). Empty when bw is not a multiple of os.
std::vector<float> BuildPolyphaseSums(const float* blockSums, int bw, int os);

// Everything about one emitter's splat that does not depend on the camera
// pixel -- webSMLM's simSplatSetup(): the centre pixel (x0, y0) =
// round(emitter), the block-sum index (bx, by) of that pixel's first
// interpolation tap, and the tap weights shared by the whole splat (1 tap
// Nearest, 2 Linear, 4 Cubic). ONE function so the GPU packer hands the
// device exactly the indices and weights the CPU splat uses. Not for Fft.
struct SplatSetupResult
{
   int x0 = 0, y0 = 0, bx = 0, by = 0, nTaps = 1;
   double wx[4] = {1, 0, 0, 0};
   double wy[4] = {1, 0, 0, 0};
};
SplatSetupResult SplatSetup(const PsfKernelCache& cache, double xPx, double yPx, PsfInterpMode interpMode);

// A copy of cache whose splats leave out every camera pixel whose share of the
// emitter's photons is below threshold (PsfHaloSpans); threshold <= 0 or an
// invalid cache: the whole square (halo = nullptr), bit for bit the uncut
// splat. The spans are memoized per (kernel, threshold).
PsfKernelCache WithHaloCut(const PsfKernelCache& cache, double threshold);

// Splats totalPhotons worth of the cached (sum-1) kernel plane at zIndex,
// centred at camera position (xPx, yPx) (pixel X spans [X-0.5, X+0.5)),
// into img: per camera pixel within the kernel's half-width, one
// interpolated read of the block sums (see PsfKernelPlanes::SplatSums and
// SplatSetup). No-op if !cache.valid or totalPhotons <= 0. Photons that
// fall outside the image are lost, as on a real sensor.
void SplatPsfKernel(std::vector<float>& img, unsigned width, unsigned height,
                     const PsfKernelCache& cache, int zIndex,
                     double xPx, double yPx, double totalPhotons,
                     PsfInterpMode interpMode = PsfInterpMode::Nearest);

// SplatPsfKernel in two steps, so one emitter can be splatted a band of rows
// at a time (RenderPhotonImage's parallel mode): PlanSplat does everything
// that does not depend on the camera pixel (false: nothing to splat) -- for
// Fft the shifted plane's block sums, its line transforms on all cores when
// parallelFft --, SplatRows adds the rows [rowLo, rowHi) of the splat. Every
// pixel gets exactly the value SplatPsfKernel gives it.
struct SplatPlan
{
   SplatSetupResult st;
   const float* B = nullptr;        // block sums read (the plane's, or shiftedSums)
   const float* P = nullptr;        // the plane's polySums (nullptr: Fft, or none built)
   std::vector<float> shiftedSums;  // Fft only
   int zIndex = -1;                 // the plane (the halo cut's spans)
};
bool PlanSplat(const PsfKernelCache& cache, int zIndex, double xPx, double yPx, double totalPhotons,
               PsfInterpMode interpMode, SplatPlan& plan, bool parallelFft = false);
void SplatRows(std::vector<float>& img, unsigned width, unsigned height, int rowLo, int rowHi,
               const PsfKernelCache& cache, const SplatPlan& plan, double totalPhotons);

} // namespace sim
