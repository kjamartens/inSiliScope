///////////////////////////////////////////////////////////////////////////////
// FILE:          LiveScope.cpp
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   Live imaging of one sample from ScopeMovie specs (LiveScope.h).
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "scope/LiveScope.h"
#include "base/Timing.h"

#include "outputs/GroundTruth.h"

#include "scope/Resolved.h"

#include <algorithm>
#include <chrono>
#include <cstring>
#include <random>

namespace sim {

void LiveScope::Reset()
{
   history_.Reset();
   drift_ = DriftWalker();
   haveWorld_ = false;
   tSec_ = 0;
   noiseCounter_ = 0;
   frameCounter_ = 0;
}

bool LiveScope::Frame(const ScopeSpec& spec, bool countLight, std::vector<uint16_t>& adu, LiveFrameInfo& info,
                      std::string& err)
{
   return Frames(spec, 1, countLight, adu, info, err);
}

struct LiveScope::Step
{
   ScopeSpec spec;   // the frames' spec at the drifted pose, from the sample's time
   ScopeResolved R;
   LightState light;
   DriftNm d;
   double posX = 0, posY = 0;
   bool epi = false, trans = false, lit = false;
};

int LiveScope::Begin(const ScopeSpec& specIn, long n, bool countLight, Step& st, std::string& err)
{
   ScopeSpec& spec = st.spec;
   spec = specIn;
   spec["frames"] = 1;
   if (!ScopeResolve(spec, st.R, err))
      return -1;
   const SimulationParams& p = st.R.p;
   // A new world (seed, cell or specimen parameters) is a fresh sample, as the adapter's SyncHistoryWorld.
   if (!haveWorld_ || !st.R.cf.SameWorld(world_))
   {
      Reset();
      world_ = st.R.cf;
      haveWorld_ = true;
      drift_ = DriftWalker(st.R.seed, p.drift, 0);
   }
   drift_.SetSettings(p.drift);
   ScopeLights(spec, st.epi, st.trans);
   const bool lightsSample = st.epi && ScopeSampleIntensityKwCm2(spec) > 0;
   // One movie of n frames only where the frames are alike: the pose fixed (no drift) and every frame lighting the
   // sample (the movie's dyes run on from the clock frame by frame). Otherwise frame by frame.
   if (n > 1 && (p.drift.On() || !(countLight && lightsSample)))
      return 0;
   spec["frames"] = static_cast<double>(n);
   st.d = drift_.Position();
   // The FOV over the moved sample, the focal plane dz lower in it (the adapter's live pose); the movie's own drift
   // is off (its frame 0 is undrifted anyway).
   const double x = ScopeSpecGet(spec, "x"), y = ScopeSpecGet(spec, "y"), z = ScopeSpecGet(spec, "z");
   st.posX = x - st.d.x / 1000.0;
   st.posY = y - st.d.y / 1000.0;
   spec["x"] = st.posX;
   spec["y"] = st.posY;
   // The drift's focus part on a 10 nm grid, as the adapter's live mode (fixed there on purpose: a focus that moves
   // every frame refocuses every mean-field scene and its bleach basis every frame; 10 nm is far below the PSF's
   // 100 nm planes). The stage's own z stays exact. (2026-11-29: the viewer's live frames under drift took the exact
   // z and, without AnchorMeanField below, a new pose every frame: ~115 ms a frame against ~21 without drift.)
   spec["z"] = z - (p.drift.On() ? std::floor(st.d.z / 10.0 + 0.5) * 0.01 : st.d.z / 1000.0);
   for (const char* k : { "drift-xy-nm-per-sqrt-sec", "drift-z-nm-per-sqrt-sec", "drift-xy-speed-nm-per-sec",
                          "drift-z-speed-nm-per-sec" })
      spec[k] = 0;
   // The frames' light (the adapter's MakeLightState at the drifted pose: the beam's place, the HILO pivot at the
   // focus); they start at the sample's time now.
   st.lit = countLight && lightsSample;
   {
      TimingScope tLight("live.light-state");
      if (!MakeLightState(spec, st.lit, st.light, err))
         return -1;
   }
   spec["start-sec"] = history_.T();
   spec["frame0"] = static_cast<double>(frameCounter_);   // the frame program: where in its cycle these frames are
   return 1;
}

bool LiveScope::Prefetch(const ScopeSpec& spec, double marginUm, double budgetMs)
{
   if (!haveWorld_ || !(budgetMs > 0))
      return false;
   Step st;
   std::string err;
   if (Begin(spec, 1, true, st, err) != 1)
      return false;
   return PrefetchScope(st.spec, marginUm, budgetMs, &history_, &st.light);
}

bool LiveScope::PrefetchTiles(const ScopeSpec& spec, double marginUm, double budgetMs)
{
   if (!haveWorld_ || !(budgetMs > 0))
      return true;
   Step st;
   std::string err;
   if (Begin(spec, 1, true, st, err) != 1)
      return true;
   return PrefetchScopeTiles(st.spec, marginUm, budgetMs);
}

void LiveScope::Finish(const Step& st, long n)
{
   noiseCounter_ += static_cast<uint32_t>(n);
   frameCounter_ += n;
   // The frames' light goes into the history (the next frame sees it), one frame at a time as live mode adds it; the
   // sample's time runs from its first light on (the adapter's rule: before it every dye is fresh and DNA-PAINT's
   // binding stationary), and the drift moves on.
   TimingScope tAdvance("live.history-advance");
   for (long f = 0; f < n; ++f)
   {
      if (st.lit || history_.Lit())
         history_.Advance(st.R.expSec, st.light);
      tSec_ += st.R.expSec;
      if (st.R.p.drift.On())
         drift_.Step(st.R.expSec);
   }
}

bool LiveScope::Advance(const ScopeSpec& spec, long n, bool countLight, std::string& err)
{
   n = std::max(1L, n);
   Step st;
   const int how = Begin(spec, n, countLight, st, err);
   if (how < 0)
      return false;
   if (how == 0)
   {
      for (long f = 0; f < n; ++f)
         if (!Advance(spec, 1, countLight, err))
            return false;
      return true;
   }
   Finish(st, n);
   return true;
}

bool LiveScope::Frames(const ScopeSpec& specIn, long n, bool countLight, std::vector<uint16_t>& adu,
                       LiveFrameInfo& info, std::string& err)
{
   const auto t0 = std::chrono::steady_clock::now();
   n = std::max(1L, n);
   info = LiveFrameInfo();
   Step st;
   const int how = Begin(specIn, n, countLight, st, err);
   if (how < 0)
      return false;
   if (how == 0)
   {
      adu.clear();
      std::vector<uint16_t> one;
      LiveFrameInfo fi;
      for (long f = 0; f < n; ++f)
      {
         if (!Frames(specIn, 1, countLight, one, fi, err))
            return false;
         adu.insert(adu.end(), one.begin(), one.end());
         if (f == 0)
         {
            info = fi;
            info.blinks = 0;
            info.dyes = 0;
         }
         info.blinks += fi.blinks;
         info.dyes += fi.dyes;
         info.drift = fi.drift;
         info.paths = fi.paths;
      }
      info.renderMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
      return true;
   }
   const ScopeResolved& R = st.R;
   const SimulationParams& p = R.p;
   const ScopeSpec& spec = st.spec;
   info.epi = st.epi;
   info.trans = st.trans;
   info.lit = st.lit;
   info.litSec = history_.DoseAt(st.posX, st.posY);

   ScopeMovieInfo mi;
   info.paths = "[]";
   const ScopeProgress paths = [&](const char* stage, double, const std::string& detail) {
      // {"frame":0,...,"backends":[...]}: keep the array
      const size_t at = detail.find("\"backends\":");
      if (!std::strcmp(stage, "frames") && at != std::string::npos && detail.size() > at + 12)
         info.paths = detail.substr(at + 11, detail.size() - at - 12);
   };
   // The camera's fixed pattern from the seed (the stack's NoiseSetup order), its live noise on a seed of its own
   // with a frame counter (the adapter's liveNoiseSeed).
   // (the camera holds its numbers too: the frame's dark counts, the QE, the EM gain ... are in the key)
   const CameraNoiseParams cn = p.Camera();
   const std::vector<double> key = { static_cast<double>(R.W), static_cast<double>(R.H), static_cast<double>(R.seed),
                                     p.offsetAdu, p.offsetStdAdu, p.gainPhotonsPerAdu, p.pixelGainStdFraction,
                                     p.readNoiseElectrons, p.pixelReadNoiseStdFraction, cn.quantumEfficiency,
                                     cn.darkCurrentElectrons, cn.emccd ? 1.0 : 0.0, cn.emGain, cn.cicElectrons,
                                     static_cast<double>(cn.bitDepth) };
   if (key != noiseKey_ || !camera_)
   {
      noiseKey_ = key;
      camera_ = detector::MakeLiveCamera(R.seed, R.W, R.H, p);
   }
   const uint32_t liveNoiseSeed = camera_->Seed();
   const size_t px = static_cast<size_t>(R.W) * R.H;
   adu.assign(px * static_cast<size_t>(n), 0);
   std::vector<uint16_t> one;
   long done = 0;
   // A host that drops the frames (GroundTruth::framesUnused, the viewer's Save): no noise, frames of zeros.
   const GroundTruth* const gt = ActiveGroundTruth();
   const bool noPixels = gt && gt->framesUnused;
   // The frames whose blinks the viewer's WebGPU splats come back as ADU, this noise applied there (2026-11-29).
   FluorescenceFrameOptions::HostNoise hostNoise;
   hostNoise.seed = liveNoiseSeed;
   hostNoise.frame0 = noiseCounter_;
   hostNoise.onAdu = [&](long f, const std::vector<uint16_t>& a) {
      if (f < 0 || f >= n || a.size() != px)
         return false;
      std::copy(a.begin(), a.end(), adu.begin() + static_cast<std::ptrdiff_t>(px * static_cast<size_t>(f)));
      ++done;
      return true;
   };
   const bool ok = RenderScopePhotons(spec, [&](long f, const std::vector<float>& photons, const std::vector<float>& electrons) {
      if (f < 0 || f >= n || photons.size() != px)
         return false;
      if (!noPixels)
      {
         camera_->FrameOf(photons, electrons, noiseCounter_ + static_cast<uint32_t>(f), true, one);
         std::copy(one.begin(), one.end(), adu.begin() + static_cast<std::ptrdiff_t>(px * static_cast<size_t>(f)));
      }
      ++done;
      return true;
   }, mi, err, nullptr, true, &paths, &history_, &st.light, p.drift.On(), noPixels ? nullptr : &hostNoise);
   if (!ok)
      return false;
   if (done != n)
   {
      err = "no frame rendered";
      return false;
   }
   info.tSec = tSec_;
   info.drift = st.d;
   info.frame = frameCounter_;
   if (!mi.patternStates.empty())
   {
      info.patternAngle = static_cast<int>(mi.patternStates[0]);
      info.patternPhase = static_cast<int>(mi.patternStates[1]);
      info.patternPeriod = std::max(1, ScopeBeamSet(spec).Period());
   }
   Finish(st, n);
   info.width = R.W;
   info.height = R.H;
   info.blinks = mi.blinks;
   info.dyes = mi.dyes;
   info.renderMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
   return true;
}

} // namespace sim
