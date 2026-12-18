// SPDX-License-Identifier: BSD-3-Clause
// The CPU camera behind the detector's stage interface: a movie's maps and the noise chain.
#include "detector/CameraStage.h"

#include "base/Parallel.h"
#include "imaging/ShotNoise.h"

#include <mutex>
#include <string>

namespace sim {
namespace detector {

void Camera::Batch(const imaging::ExpectedBatch& expected, uint32_t frame0,
                   std::vector<std::vector<uint16_t>>& adu) const
{
   std::string err;
   if (!expected.host || expected.frames <= 0 || (expected.device && !expected.device->ToHost(err)))
      return;
   if (expected.electrons)
   {
      // (The batch's images are used up: photons become the drawn photons, electrons the QE map.)
      std::vector<std::vector<float>>& ph = *expected.host;
      std::vector<std::vector<float>>& el = *expected.electrons;
      if (expected.frames == 1)
         FrameInPlace(ph[0], &el[0], frame0, true, adu[0]);
      else
         ParallelFor(static_cast<unsigned>(expected.frames),
                     [&](unsigned k) { FrameInPlace(ph[k], &el[k], frame0 + k, false, adu[k]); });
      return;
   }
   const std::vector<std::vector<float>>& img = *expected.host;
   if (expected.frames == 1)
      // (One frame, a live frame or a snap: its noise in row bands on all cores; the draws are per pixel, the same.)
      Frame(img[0], frame0, true, adu[0]);
   else
      ParallelFor(static_cast<unsigned>(expected.frames), [&](unsigned k) { Frame(img[k], frame0 + k, false, adu[k]); });
}

namespace {

class CpuCamera final : public Camera
{
public:
   CpuCamera(std::shared_ptr<const NoiseSetup> maps, unsigned W, unsigned H, const CameraNoiseParams& cam, uint32_t seed)
      : maps_(std::move(maps)), W_(W), H_(H), cam_(cam), seed_(seed)
   {
   }
   void Frame(const std::vector<float>& expected, uint32_t frame, bool rowBands,
              std::vector<uint16_t>& adu) const override
   {
      ApplyNoiseChain(expected, adu, W_, H_, cam_, maps_->offsetMap, maps_->gainMap, maps_->rnMap, seed_,
                      frame, rowBands, maps_->pixelBase);
   }
   void FrameInPlace(std::vector<float>& photons, std::vector<float>* electrons, uint32_t frame, bool rowBands,
                     std::vector<uint16_t>& adu) const override
   {
      imaging::DrawShotNoise(photons, electrons, W_, H_, seed_, frame, rowBands, maps_->pixelBase);
      ApplyDetectorChain(photons, electrons, adu, W_, H_, cam_, maps_->offsetMap, maps_->gainMap, maps_->rnMap, seed_,
                         frame, rowBands, maps_->pixelBase);
   }
   const NoiseSetup& Maps() const override { return *maps_; }
   const CameraNoiseParams& Params() const override { return cam_; }
   uint32_t Seed() const override { return seed_; }

private:
   std::shared_ptr<const NoiseSetup> maps_;
   unsigned W_, H_;
   CameraNoiseParams cam_;
   uint32_t seed_;
};

class HostMapsCamera final : public Camera
{
public:
   HostMapsCamera(const PixelOffsetMap& offset, const PixelGainMap& gain, const PixelReadNoiseMap& readNoise, unsigned W,
                  unsigned H, const CameraNoiseParams& cam, uint32_t seed, uint32_t pixelBase)
      : off_(offset), gain_(gain), rn_(readNoise), W_(W), H_(H), cam_(cam), seed_(seed), pixelBase_(pixelBase)
   {
   }
   void Frame(const std::vector<float>& expected, uint32_t frame, bool rowBands,
              std::vector<uint16_t>& adu) const override
   {
      ApplyNoiseChain(expected, adu, W_, H_, cam_, off_, gain_, rn_, seed_, frame, rowBands, pixelBase_);
   }
   void FrameInPlace(std::vector<float>& photons, std::vector<float>* electrons, uint32_t frame, bool rowBands,
                     std::vector<uint16_t>& adu) const override
   {
      imaging::DrawShotNoise(photons, electrons, W_, H_, seed_, frame, rowBands, pixelBase_);
      ApplyDetectorChain(photons, electrons, adu, W_, H_, cam_, off_, gain_, rn_, seed_, frame, rowBands, pixelBase_);
   }
   const NoiseSetup& Maps() const override
   {
      std::call_once(once_, [this] { maps_.reset(new NoiseSetup(off_, gain_, rn_, seed_, pixelBase_)); });
      return *maps_;
   }
   const CameraNoiseParams& Params() const override { return cam_; }
   uint32_t Seed() const override { return seed_; }

private:
   const PixelOffsetMap& off_;
   const PixelGainMap& gain_;
   const PixelReadNoiseMap& rn_;
   unsigned W_, H_;
   CameraNoiseParams cam_;
   uint32_t seed_, pixelBase_;
   mutable std::once_flag once_;
   mutable std::unique_ptr<NoiseSetup> maps_;
};

} // namespace

std::unique_ptr<Camera> MakeCameraOver(const PixelOffsetMap& offset, const PixelGainMap& gain,
                                       const PixelReadNoiseMap& readNoise, unsigned W, unsigned H,
                                       const CameraNoiseParams& cam, uint32_t seed, uint32_t pixelBase)
{
   return std::unique_ptr<Camera>(new HostMapsCamera(offset, gain, readNoise, W, H, cam, seed, pixelBase));
}

std::unique_ptr<Camera> MakeCamera(long seed, unsigned W, unsigned H, unsigned sensorH, unsigned rowY0, bool window,
                                   const CameraParams& p, const uint32_t* noiseSeed)
{
   auto maps = SharedNoise(seed, W, H, sensorH, rowY0, window, p);
   const uint32_t s = noiseSeed ? *noiseSeed : maps->noiseSeed;
   return std::unique_ptr<Camera>(new CpuCamera(std::move(maps), W, H, p.Camera(), s));
}

std::unique_ptr<Camera> MakeLiveCamera(long seed, unsigned W, unsigned H, const CameraParams& p)
{
   return std::unique_ptr<Camera>(new CpuCamera(SharedNoise(seed, W, H, H, 0, false, p), W, H, p.Camera(),
                                                static_cast<uint32_t>(static_cast<uint64_t>(seed) ^ 0x4C4E4F49ULL)));
}

} // namespace detector
} // namespace sim
