// SPDX-License-Identifier: BSD-3-Clause
// The CPU camera behind the detector's stage interface: a movie's maps and the noise chain.
#include "detector/CameraStage.h"

namespace sim {
namespace detector {

namespace {

class CpuCamera final : public Camera
{
public:
   CpuCamera(std::shared_ptr<const NoiseSetup> maps, unsigned W, unsigned H, const CameraNoiseParams& cam)
      : maps_(std::move(maps)), W_(W), H_(H), cam_(cam)
   {
   }
   void Frame(const std::vector<float>& expected, uint32_t frame, bool rowBands,
              std::vector<uint16_t>& adu) const override
   {
      ApplyNoiseChain(expected, adu, W_, H_, cam_, maps_->offsetMap, maps_->gainMap, maps_->rnMap, maps_->noiseSeed,
                      frame, rowBands, maps_->pixelBase);
   }
   const NoiseSetup& Maps() const override { return *maps_; }
   const CameraNoiseParams& Params() const override { return cam_; }

private:
   std::shared_ptr<const NoiseSetup> maps_;
   unsigned W_, H_;
   CameraNoiseParams cam_;
};

} // namespace

std::unique_ptr<Camera> MakeCamera(long seed, unsigned W, unsigned H, unsigned sensorH, unsigned rowY0, bool window,
                                   const CameraParams& p)
{
   return std::unique_ptr<Camera>(new CpuCamera(SharedNoise(seed, W, H, sensorH, rowY0, window, p), W, H, p.Camera()));
}

} // namespace detector
} // namespace sim
