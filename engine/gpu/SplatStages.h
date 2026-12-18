// SPDX-License-Identifier: BSD-3-Clause
// The GPU blink splat behind the stage interfaces: an imager that splats a batch's blinks on the device, and a camera that takes the expected photons there.
// (2026-12-17, the engine as libraries, phase 6. Both over one SplatGpuHost: the imager leaves a batch's expected
// photons in the host's output buffer (SplatGpuHost::ExpectedFrames), the camera rewrites them to ADU in place and
// reads them back (NoiseFrames): no read-back between the two.)
#pragma once

#include "detector/CameraStage.h"
#include "gpu/SplatGpu.h"
#include "imaging/EmitterSplat.h"
#include "imaging/ExpectedBatch.h"
#include "imaging/Imager.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/SplatRecords.h"

#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace sim {
namespace gpu {

// A group as the device splats it: its kernel's number on the host (SplatGpuHost::SetKernels; < 0: not on the
// device), the photons of a blink that is on for the whole frame, and the kernel (its planes and halo cut make a
// blink's record).
struct SplatGroup
{
   int kernel = -1;
   double photonsPerFrame = 0;
   const PsfKernelCache* psf = nullptr;
   double qe = 1;   // the quantum efficiency of its light (its photons at the sensor = its records' over this)
};

// Image formation with the splatted blinks of some groups on the device: every other term goes to the imager it
// wraps (the CPU's), in the caller's order; those blinks are kept as records (and as events) until the batch ends
// and are splatted there onto the rest of each frame's light (the batch's host images as the device's extra
// images). A batch without such blinks stays a host batch (the round trip of its images costs more than the
// noise). A device that fails: the batch's blinks through the wrapped imager after all, and the rest of the movie
// there (On() false).
class BlinkSplatImager final : public imaging::Imager, private imaging::DeviceImages
{
public:
   // blinkInto: the wrapped imager's splat options (the illumination field, the halo cut ...; read at each blink).
   BlinkSplatImager(imaging::Imager& cpu, SplatGpuHost& host, std::vector<SplatGroup> groups, unsigned width,
                    unsigned height, double pixelNm, const RenderExtras* blinkInto, double minPhotons);
   bool On() const { return on_; }
   const std::string& Error() const { return error_; }

   void BeginBatch(long f0, long frames) override;
   imaging::ExpectedBatch EndBatch(long f0, long frames, std::vector<std::vector<float>>& images,
                                   std::vector<std::vector<float>>* sensor) override;
   void Background(const imaging::ImagerFrame& fr, std::vector<float>& img) override { cpu_.Background(fr, img); }
   void Blinks(const imaging::ImagerFrame& fr, size_t group, const std::vector<BlinkEvent>& events, bool binned,
               std::vector<float>& img) override;
   imaging::Drawn Continuous(const imaging::ImagerFrame& fr, size_t population, std::vector<float>& img,
                             std::vector<float>* img2) override
   {
      return cpu_.Continuous(fr, population, img, img2);
   }
   void Beads(const imaging::ImagerFrame& fr, std::vector<float>& img) override { cpu_.Beads(fr, img); }
   void Slide(const imaging::ImagerFrame& fr, std::vector<float>& img) override { cpu_.Slide(fr, img); }
   void TestTarget(const imaging::ImagerFrame& fr, std::vector<float>& img) override { cpu_.TestTarget(fr, img); }
   void PinholeSweep(const imaging::ImagerFrame& fr, std::vector<float>& img, std::vector<float>* img2) override
   {
      cpu_.PinholeSweep(fr, img, img2);
   }

private:
   bool ToHost(std::string& err) override;
   void Replay();

   // A frame's blinks of one group, as they came.
   struct Kept
   {
      imaging::ImagerFrame fr;
      size_t group = 0;
      std::vector<BlinkEvent> events;
   };
   imaging::Imager& cpu_;
   SplatGpuHost& host_;
   std::vector<SplatGroup> groups_;
   unsigned w_, h_;
   double pixelNm_;
   const RenderExtras* blinkInto_;
   double minPhotons_;
   bool on_ = true;
   std::string error_;
   long f0_ = 0;
   std::vector<std::vector<GpuSplatEmitter>> records_;   // per frame of the batch
   std::vector<std::vector<Kept>> kept_;
   std::vector<std::vector<float>>* images_ = nullptr;
   std::vector<std::vector<float>>* sensor_ = nullptr;
   bool onDevice_ = false;   // the batch's expected photons are in the host's output buffer
};

// A camera with the device's noise pass: a batch whose expected photons are on the device becomes ADU there (the
// wrapped camera's maps, numbers and seed: SplatGpuHost::SetStatic has the maps); any other batch, a single frame and
// a batch the device fails on (brought to the host first) go to the wrapped camera.
class SplatCamera final : public detector::Camera
{
public:
   SplatCamera(std::unique_ptr<detector::Camera> cpu, SplatGpuHost& host) : cpu_(std::move(cpu)), host_(host) {}
   void Frame(const std::vector<float>& expected, uint32_t frame, bool rowBands,
              std::vector<uint16_t>& adu) const override
   {
      cpu_->Frame(expected, frame, rowBands, adu);
   }
   void FrameInPlace(std::vector<float>& photons, std::vector<float>* electrons, uint32_t frame, bool rowBands,
                     std::vector<uint16_t>& adu) const override
   {
      cpu_->FrameInPlace(photons, electrons, frame, rowBands, adu);
   }
   void Batch(const imaging::ExpectedBatch& expected, uint32_t frame0,
              std::vector<std::vector<uint16_t>>& adu) const override;
   const NoiseSetup& Maps() const override { return cpu_->Maps(); }
   const CameraNoiseParams& Params() const override { return cpu_->Params(); }
   uint32_t Seed() const override { return cpu_->Seed(); }

private:
   std::unique_ptr<detector::Camera> cpu_;
   SplatGpuHost& host_;
};

} // namespace gpu
} // namespace sim
