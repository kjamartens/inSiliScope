// SPDX-License-Identifier: BSD-3-Clause
// The detector's stage interface: a camera takes a frame's expected photons at the sensor and gives the frame in ADU.
// (2026-12-11, the engine as libraries, phase 5c: the orchestrator reaches the noise chain through it; the GPU's
// camera is a second implementation, gpu/SplatStages.h.)
#pragma once

#include "detector/Camera.h"
#include "detector/NoiseMaps.h"
#include "imaging/ExpectedBatch.h"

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
   // One frame from its expected photons at the sensor and, when given, its expected electrons, both used up: the shot
   // noise of image formation (imaging::DrawShotNoise: photons becomes the drawn photons, electrons the effective
   // quantum efficiency per pixel), then the detector with that map (without one: the camera's QE).
   virtual void FrameInPlace(std::vector<float>& photons, std::vector<float>* electrons, uint32_t frame, bool rowBands,
                             std::vector<uint16_t>& adu) const = 0;
   // The same from images the caller keeps (a copy of each is used up).
   void FrameOf(const std::vector<float>& photons, const std::vector<float>& electrons, uint32_t frame, bool rowBands,
                std::vector<uint16_t>& adu) const
   {
      std::vector<float> p(photons), e(electrons);
      FrameInPlace(p, &e, frame, rowBands, adu);
   }
   // A batch from image formation (imaging::Imager::EndBatch): frame frame0 + k from its image k into adu[k]. Host
   // images: Frame per image (a single frame in row bands, more on all cores); a device's images are brought to the
   // host first (a camera of the device takes them there instead).
   virtual void Batch(const imaging::ExpectedBatch& expected, uint32_t frame0,
                      std::vector<std::vector<uint16_t>>& adu) const;
   // The camera's per-pixel maps and its numbers (a device's camera sends them over).
   virtual const NoiseSetup& Maps() const = 0;
   virtual const CameraNoiseParams& Params() const = 0;
   // The seed its draws are keyed by (a movie's: Maps().noiseSeed; a live camera's: its own).
   virtual uint32_t Seed() const = 0;
};

// The CPU camera of a movie: its maps (SharedNoise: the whole sensor's kept, a window's rows made) and
// ApplyNoiseChain with p.Camera(). noiseSeed: the draws' seed (a live host's, Seed() of its MakeLiveCamera) in place
// of the maps' own.
std::unique_ptr<Camera> MakeCamera(long seed, unsigned W, unsigned H, unsigned sensorH, unsigned rowY0, bool window,
                                   const CameraParams& p, const uint32_t* noiseSeed = nullptr);

// A host's camera over maps the host keeps (they outlive it; nothing is copied unless Maps() is asked for): the same
// chain on the host's seed, for a host that counts its own frames and draws its own maps (the adapter).
std::unique_ptr<Camera> MakeCameraOver(const PixelOffsetMap& offset, const PixelGainMap& gain,
                                       const PixelReadNoiseMap& readNoise, unsigned W, unsigned H,
                                       const CameraNoiseParams& cam, uint32_t seed, uint32_t pixelBase = 0);

// A live host's camera: the same fixed pattern (the movie's maps of the whole sensor), its noise on a seed of its
// own, so a live frame's noise is not a recorded movie's; the host counts the frames (Frame's rame).
std::unique_ptr<Camera> MakeLiveCamera(long seed, unsigned W, unsigned H, const CameraParams& p);

} // namespace detector
} // namespace sim
