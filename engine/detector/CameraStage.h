// SPDX-License-Identifier: BSD-3-Clause
// The detector's stage interface: a camera takes a frame's expected photons at the sensor and gives the frame in ADU.
// (2026-12-11, the engine as libraries, phase 5c: the orchestrator reaches the noise chain through it; a GPU camera
// is a second implementation, phase 6.)
#pragma once

#include "detector/Camera.h"
#include "detector/NoiseMaps.h"

#include <cstdint>
#include <memory>
#include <vector>

namespace sim {
namespace detector {

class Camera
{
public:
   virtual ~Camera() = default;
   // One frame: the expected photons per pixel -> ADU. The draws are keyed by the camera's seed, the frame and the
   // sensor pixel, so a frame is the same whatever made the others. rowBands: the frame in row bands on all cores
   // (a single frame; the same image), else on the calling thread (frames already made in parallel).
   virtual void Frame(const std::vector<float>& expected, uint32_t frame, bool rowBands,
                      std::vector<uint16_t>& adu) const = 0;
   // The camera's per-pixel maps and seed, and its numbers (the fused GPU splat + noise pass reads them, until the
   // GPU is a backend of its own: phase 6).
   virtual const NoiseSetup& Maps() const = 0;
   virtual const CameraNoiseParams& Params() const = 0;
   // The seed its draws are keyed by (a movie's: Maps().noiseSeed; a live camera's: its own).
   virtual uint32_t Seed() const = 0;
};

// The CPU camera of a movie: its maps (SharedNoise: the whole sensor's kept, a window's rows made) and
// ApplyNoiseChain with p.Camera().
std::unique_ptr<Camera> MakeCamera(long seed, unsigned W, unsigned H, unsigned sensorH, unsigned rowY0, bool window,
                                   const CameraParams& p);

// A live host's camera: the same fixed pattern (the movie's maps of the whole sensor), its noise on a seed of its
// own, so a live frame's noise is not a recorded movie's; the host counts the frames (Frame's rame).
std::unique_ptr<Camera> MakeLiveCamera(long seed, unsigned W, unsigned H, const CameraParams& p);

} // namespace detector
} // namespace sim
