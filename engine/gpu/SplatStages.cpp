// SPDX-License-Identifier: BSD-3-Clause
// The GPU blink splat's imager and camera (SplatStages.h) over a SplatGpuHost.
#include "gpu/SplatStages.h"

#include "base/Timing.h"

#include <algorithm>

namespace sim {
namespace gpu {

BlinkSplatImager::BlinkSplatImager(imaging::Imager& cpu, SplatGpuHost& host, std::vector<SplatGroup> groups,
                                   unsigned width, unsigned height, double pixelNm, const RenderExtras* blinkInto,
                                   double minPhotons)
   : cpu_(cpu), host_(host), groups_(std::move(groups)), w_(width), h_(height), pixelNm_(pixelNm),
     blinkInto_(blinkInto), minPhotons_(minPhotons)
{
}

void BlinkSplatImager::BeginBatch(long f0, long frames)
{
   cpu_.BeginBatch(f0, frames);
   f0_ = f0;
   onDevice_ = false;
   images_ = nullptr;
   sensor_ = nullptr;
   records_.resize(static_cast<size_t>(std::max(0L, frames)));
   kept_.resize(records_.size());
   for (auto& r : records_)
      r.clear();
   for (auto& k : kept_)
      k.clear();
}

// (The blinks of different frames may come from different threads: each frame has its own records and events.)
void BlinkSplatImager::Blinks(const imaging::ImagerFrame& fr, size_t group, const std::vector<BlinkEvent>& events,
                              bool binned, std::vector<float>& img)
{
   const long k = fr.f - f0_;
   if (!on_ || binned || group >= groups_.size() || groups_[group].kernel < 0 || k < 0 ||
       static_cast<size_t>(k) >= records_.size())
   {
      cpu_.Blinks(fr, group, events, binned, img);
      return;
   }
   const SplatGroup& g = groups_[group];
   CollectGpuEmitters(events, fr.f, w_, h_, pixelNm_, g.photonsPerFrame, fr.dxPx, fr.dyPx, *g.psf, fr.zUm, blinkInto_,
                      records_[static_cast<size_t>(k)], nullptr, nullptr, g.kernel, minPhotons_);
   Kept kept;
   kept.fr = fr;
   kept.group = group;
   kept.events = events;
   kept_[static_cast<size_t>(k)].push_back(std::move(kept));
}

// The batch's kept blinks through the wrapped imager, onto its host images.
void BlinkSplatImager::Replay()
{
   if (!images_)
      return;
   for (size_t k = 0; k < kept_.size() && k < images_->size(); ++k)
   {
      for (const Kept& b : kept_[k])
      {
         // (the photons at the sensor: + the group's blinks over its QE, as r x (the image after - the image before))
         std::vector<float>* const p = sensor_ && k < sensor_->size() ? &(*sensor_)[k] : nullptr;
         const std::vector<float>& e = (*images_)[k];
         const float r = static_cast<float>(1.0 / std::max(1e-6, b.group < groups_.size() ? groups_[b.group].qe : 1.0));
         if (p)
            for (size_t i = 0; i < p->size() && i < e.size(); ++i)
               (*p)[i] -= r * e[i];
         cpu_.Blinks(b.fr, b.group, b.events, false, (*images_)[k]);
         if (p)
            for (size_t i = 0; i < p->size() && i < e.size(); ++i)
               (*p)[i] += r * e[i];
      }
      kept_[k].clear();
      records_[k].clear();
   }
}

imaging::ExpectedBatch BlinkSplatImager::EndBatch(long f0, long frames, std::vector<std::vector<float>>& images,
                                                  std::vector<std::vector<float>>* sensor)
{
   imaging::ExpectedBatch b = cpu_.EndBatch(f0, frames, images, sensor);
   images_ = &images;
   sensor_ = sensor;
   onDevice_ = false;
   const size_t nf = std::min(records_.size(), static_cast<size_t>(std::max(0L, frames)));
   if (!on_ || b.device || nf == 0 ||
       std::none_of(records_.begin(), records_.begin() + static_cast<long>(nf),
                    [](const std::vector<GpuSplatEmitter>& e) { return !e.empty(); }))
      return b;   // (no blinks for the device: a host batch)
   if (nf != static_cast<size_t>(frames) || nf > host_.MaxBatchFrames())
   {
      Replay();   // (more frames than the device's buffer holds: this batch here)
      return b;
   }
   std::vector<const std::vector<float>*> extras(nf), atSensor(nf);
   for (size_t k = 0; k < nf; ++k)
   {
      extras[k] = &images[k];
      atSensor[k] = sensor ? &(*sensor)[k] : nullptr;
   }
   std::vector<double> kernelQe(SplatGpuHost::kMaxKernels, 1.0);
   for (const SplatGroup& g : groups_)
      if (g.kernel >= 0 && static_cast<size_t>(g.kernel) < kernelQe.size())
         kernelQe[static_cast<size_t>(g.kernel)] = g.qe;
   host_.SetKernelQe(kernelQe);
   std::string err;
   const auto t = TimingClock::now();
   const bool ok = host_.ExpectedFrames(records_, extras, err, sensor ? &atSensor : nullptr);
   TimingLog("gpu.splat-expected", TimingSince(t), ok ? nullptr : err.c_str());
   if (!ok)
   {
      on_ = false;
      error_ = err;
      Replay();
      return b;
   }
   onDevice_ = true;
   b.device = this;
   return b;
}

bool BlinkSplatImager::ToHost(std::string& err)
{
   (void)err;
   if (!onDevice_)
      return true;
   // (The device's expected photons cannot be read back as they are: its blinks here instead, and from now on.)
   onDevice_ = false;
   on_ = false;
   Replay();
   return true;
}

void SplatCamera::Batch(const imaging::ExpectedBatch& expected, uint32_t frame0,
                        std::vector<std::vector<uint16_t>>& adu) const
{
   imaging::ExpectedBatch b = expected;
   if (b.device)
   {
      const size_t nf = static_cast<size_t>(std::max(0L, b.frames));
      std::vector<uint32_t> ids(nf);
      std::vector<std::vector<uint16_t>*> outs(nf);
      for (size_t k = 0; k < nf; ++k)
      {
         ids[k] = frame0 + static_cast<uint32_t>(k);
         outs[k] = &adu[k];
      }
      std::string err;
      const auto t = TimingClock::now();
      const bool ok = adu.size() >= nf && host_.NoiseFrames(ids, cpu_->Params(), cpu_->Seed(), outs, err);
      TimingLog("gpu.splat-noise", TimingSince(t), ok ? nullptr : err.c_str());
      if (ok)
         return;
      if (!b.device->ToHost(err))
         return;
      b.device = nullptr;
   }
   cpu_->Batch(b, frame0, adu);
}

} // namespace gpu
} // namespace sim
