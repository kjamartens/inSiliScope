// SPDX-License-Identifier: BSD-3-Clause
// The lamp's light for the orchestrator's own files (private): a live host's lamp (LiveLamp), the lamp's photons
// per frame (BrightfieldPhotons), a BrightField movie's frames, and the ground truth's row of a frame without
// fluorescence.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#pragma once

#include "base/Timing.h"
#include "imaging/TransmittedImage.h"
#include "outputs/GroundTruth.h"
#include "scope/BrightfieldRender.h"
#include "scope/Cache.h"
#include "scope/ScopeMovie.h"
#include "scope/Setup.h"

#include <algorithm>
#include <cmath>
#include <deque>
#include <functional>
#include <memory>
#include <vector>
#include <string>

namespace sim {

// The lamp's photons per frame (BrightfieldFrames, the combined light): the
// image at the spec's focus (computed, or assembled by SetImageFromSources)
// times bf-photons-per-px-per-sec x exposure; a drifting sample: the
// fine-grid spectra on the drift's focus grid, a shifted, interpolated image
// per frame (JS brightfieldPhotons).
// A live host's lamp (2026-11-29; the adapter's live producer has done both since 2026-10-07, the viewer's LiveScope
// rendered the scene at every frame's own pose and focus):
// - under drift the BrightField scene stays at an anchor pose (a new one when the field is 1 um from it) and a frame
//   is its fine-grid image shifted by the rest (TransmittedDriftFrames; the focus on its 10 nm grid, interpolated) --
//   a field that creeps made the whole scene again every frame, ~3 s at 256 px in the viewer against ~20 ms still;
// - without drift the scene's images at the foci shown last are kept (kImages), and those a focus step is likely to
//   go to next can be made in the host's spare time (Ahead).
struct LiveLamp
{
   static constexpr size_t kImages = 8;
   // drift
   bool anchored = false;
   double ax = 0, ay = 0, baseFocus = 0;
   bool based = false;
   TransmittedDriftFrames frames;
   // still
   uint64_t version = 0;
   std::deque<std::pair<double, std::vector<float>>> images;   // (focus, transmitted), the newest first
   double lastFocus = std::numeric_limits<double>::quiet_NaN(), step = 0;
   bool still = false;
   double lastImageMs = 0;
   static LiveLamp& Get()
   {
      static LiveLamp l;
      return l;
   }
   const std::vector<float>* Find(double focus)
   {
      for (auto it = images.begin(); it != images.end(); ++it)
         if (std::fabs(it->first - focus) <= 1e-6)
         {
            std::rotate(images.begin(), it, it + 1);
            return &images.front().second;
         }
      return nullptr;
   }
   void Store(double focus, std::vector<float>&& img)
   {
      images.emplace_front(focus, std::move(img));
      while (images.size() > kImages)
         images.pop_back();
   }
   // The transmitted intensity (1 = the empty field) of the spec's frame. cache.mutex held.
   bool Trans(MovieCache& cache, const ScopeSpec& spec, const ScopeSetup& S, bool drifting, std::vector<float>& trans,
              std::string& err)
   {
      const double focus = S.q.zCullCentreUm;
      if (drifting)
      {
         still = false;
         const double px = ScopeSpecGet(spec, "x"), py = ScopeSpecGet(spec, "y");
         if (!anchored || std::fabs(px - ax) > 1.0 || std::fabs(py - ay) > 1.0)
         {
            anchored = true;
            ax = px;
            ay = py;
         }
         ScopeSpec at = spec;
         at["x"] = ax;
         at["y"] = ay;
         BrightfieldSpec bs;
         if (!ScopeBrightfieldSpec(at, bs, err))
            return false;
         // (room for the shift: the anchor's 1 um and a pixel)
         bs.marginUm = bs.Resolved().marginUm + 1.0 + ScopeSpecGet(spec, "pixel-nm") / 1000.0;
         if (!cache.brightfield.Update(cache.source, bs, cache.version, err))
            return false;
         if (!based || std::fabs(baseFocus - focus) > 19.0)
         {
            DriftBounds zb;
            zb.zLo = -20000.0;
            zb.zHi = 20000.0;
            frames.Begin(zb, std::vector<double>(1, focus));
            baseFocus = focus;
            based = true;
         }
         // The frame's focus is the base's less dz: the sample dz higher.
         DriftNm rest;
         rest.x = (ax - px) * 1000.0;
         rest.y = (ay - py) * 1000.0;
         rest.z = (baseFocus - focus) * 1000.0;
         if (!frames.Ensure(cache.brightfield, 0, rest.z, err))
            return false;
         frames.Image(cache.brightfield, 0, rest, trans);
         return true;
      }
      anchored = false;
      based = false;
      BrightfieldSpec bs;
      if (!ScopeBrightfieldSpec(spec, bs, err) || !cache.brightfield.Update(cache.source, bs, cache.version, err))
         return false;
      if (version != cache.brightfield.Version())
      {
         images.clear();
         version = cache.brightfield.Version();
      }
      still = true;
      if (!(std::fabs(focus - lastFocus) <= 1e-6))
      {
         if (lastFocus == lastFocus)
            step = focus - lastFocus;
         lastFocus = focus;
      }
      if (const std::vector<float>* have = Find(focus))
      {
         trans = *have;
         TimingLog("bf.focus-cached", 0.0);
         return true;
      }
      const auto t = TimingClock::now();
      if (!cache.brightfield.Image(focus, trans, err))
         return false;
      lastImageMs = 1000.0 * TimingSince(t);
      Store(focus, std::vector<float>(trans));
      return true;
   }
   // The foci a step is likely to go to next (on along the last step, back, two on), made while budgetMs lasts.
   // True when none is missing. cache.mutex held.
   bool Ahead(MovieCache& cache, double budgetMs)
   {
      if (!still || images.empty() || version != cache.brightfield.Version() || !(lastFocus == lastFocus))
         return true;
      const auto t0 = TimingClock::now();
      const double s = step != 0.0 ? step : 0.5;
      for (double k : { 1.0, -1.0, 2.0, -2.0, 3.0 })
      {
         const double f = lastFocus + k * s;
         bool have = false;
         for (const auto& e : images)
            have = have || std::fabs(e.first - f) <= 1e-6;
         if (have)
            continue;
         const double left = budgetMs - 1000.0 * TimingSince(t0);
         if (!(left > 0) || left < 0.6 * lastImageMs)
         {
            lastImageMs *= 0.7;
            return false;
         }
         const auto t = TimingClock::now();
         std::vector<float> img;
         std::string err;
         if (!cache.brightfield.Image(f, img, err))
            return true;
         lastImageMs = 1000.0 * TimingSince(t);
         TimingLog("bf.prefetch-image", TimingSince(t));
         // (behind the image shown: the newest stays the frame's)
         images.insert(images.begin() + 1, std::make_pair(f, std::move(img)));
         while (images.size() > kImages)
            images.pop_back();
      }
      return true;
   }
};

struct BrightfieldPhotons
{
   TransmittedDriftFrames driftFrames;
   std::vector<float> trans, photons;
   double flux = 0.0;
   bool drift = false;

   // A live host's frame (LiveLamp): the scene updated there, one frame.
   bool BeginLive(const ScopeSpec& spec, const ScopeSetup& S, MovieCache& cache, bool drifting, std::string& err)
   {
      auto tPhase = TimingClock::now();
      drift = false;
      if (!LiveLamp::Get().Trans(cache, spec, S, drifting, trans, err))
         return false;
      TimingLog("bf.image", TimingSince(tPhase));
      flux = std::max(0.0, ScopeSpecGet(spec, "bf-photons-per-px-per-sec")) * S.expSec;
      photons.resize(trans.size());
      for (size_t i = 0; i < trans.size(); ++i)
         photons[i] = static_cast<float>(trans[i] * flux);
      return true;
   }

   bool Begin(const ScopeSpec& spec, const ScopeSetup& S, BrightfieldScene& scene, std::string& err)
   {
      const double focusUm = S.q.zCullCentreUm;
      auto tPhase = TimingClock::now();
      drift = S.driftOn;
      if (drift)
      {
         driftFrames.Begin(S.driftRange, std::vector<double>(1, focusUm));
         if (!driftFrames.Refresh(scene, 0, err))
            return false;
      }
      else if (!scene.Image(focusUm, trans, err))
         return false;
      TimingLog("bf.image", TimingSince(tPhase));
      flux = std::max(0.0, ScopeSpecGet(spec, "bf-photons-per-px-per-sec")) * S.expSec;
      photons.resize(trans.size());
      for (size_t i = 0; i < trans.size(); ++i)
         photons[i] = static_cast<float>(trans[i] * flux);
      return true;
   }
   // Frame f's photons (valid until the next call).
   const std::vector<float>& At(BrightfieldScene& scene, const ScopeSetup& S, long f)
   {
      if (drift)
      {
         driftFrames.Image(scene, 0, S.drift[static_cast<size_t>(f)], trans);
         photons.resize(trans.size());
         for (size_t i = 0; i < trans.size(); ++i)
            photons[i] = static_cast<float>(trans[i] * flux);
      }
      return photons;
   }
};

void GroundTruthPlainFrame(const ScopeSetup& S, const ScopeSpec& spec, long f);
bool GroundTruthNoPixels();
bool BrightfieldFrames(const ScopeSpec& spec, const ScopeSetup& S, const BrightfieldSpec& bs,
                              BrightfieldScene& scene, std::chrono::steady_clock::time_point t0,
                              unsigned long spawns0,
                              const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                              ScopeMovieInfo& info, std::string& err);

} // namespace sim
