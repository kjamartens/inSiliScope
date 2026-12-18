// SPDX-License-Identifier: BSD-3-Clause
// The photon shot noise of image formation: the expected photons per pixel at the sensor become whole photons.
//
// 2026-12-18 (the engine as libraries, phase 7). The photons that reach a pixel in a frame are Poisson around their
// expectation; that draw is image formation's, the detector then decides per photon whether it becomes an electron
// (detector/Camera.h). Before, one draw in the camera chain did both: Poisson(photons x QE + dark). The two are the
// same distribution: a Poisson count thinned with a chance q is Poisson of q times its mean.
//
// The draws are keyed (ShotNoiseSeed(seed), frame, sensor pixel), a stream of its own beside the detector's (seed,
// frame, pixel): a frame is the same whatever made the others, a window's rows are the sensor's (pixelBase), row bands
// on all cores give the same image.
#pragma once

#include <cstdint>
#include <vector>

namespace sim {
namespace imaging {

// The seed of image formation's stream for a camera seed ("SHOT").
inline uint32_t ShotNoiseSeed(uint32_t seed) { return seed ^ 0x53484F54u; }

// photons: the expected photons at the sensor per pixel in, the drawn whole photons out (CounterPoisson: exact to a
// mean of 60, a rounded normal beyond; a negative expectation counts as none).
// electrons, when given: the expected electrons per pixel in (the photons x each source's quantum efficiency), the
// frame's effective quantum efficiency per pixel out (their ratio, within 0..1; 0 where no light falls): what the
// detector draws with.
// seed: the camera's seed (the stream is ShotNoiseSeed(seed)). parallel: bands of rows on all cores (one frame).
void DrawShotNoise(std::vector<float>& photons, std::vector<float>* electrons, unsigned width, unsigned height,
                   uint32_t seed, uint32_t frame, bool parallel = false, uint32_t pixelBase = 0);

} // namespace imaging
} // namespace sim
