// SPDX-License-Identifier: BSD-3-Clause
// The lamp's movies: the BrightField scene's settings from a spec, a live host's lamp, the lamp's photons per frame,
// a BrightField movie's frames through the camera, and BrightfieldMovie (the viewer's movie split over workers).
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/ScopeMovie.h"
#include "scope/ScopeInternal.h"
#include "scope/BrightfieldMovie.h"
#include "scope/ContextState.h"

#include "base/Parallel.h"
#include "detector/Camera.h"
#include "detector/NoiseMaps.h"
#include "motion/Drift.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace sim {

bool ScopeBrightfieldSpec(const ScopeSpec& spec, BrightfieldSpec& bs, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   bs = BrightfieldSpec();
   bs.originXUm = S.q.originXUm;
   bs.originYUm = S.q.originYUm;
   bs.width = S.W;
   bs.height = S.H;
   bs.pixelUm = S.p.pixelSizeNm / 1000.0;
   bs.quality = static_cast<int>(std::min(4.0, std::max(1.0, O("bf-quality"))));
   bs.sources = static_cast<int>(std::min(1024.0, std::max(0.0, O("bf-sources"))));
   bs.upscale = static_cast<int>(std::min(8.0, std::max(0.0, O("bf-upscale"))));
   bs.sub = static_cast<int>(std::min(16.0, std::max(0.0, O("bf-sub"))));
   bs.sliceUm = O("bf-slice-um") < 0 ? -1.0 : std::max(0.0, O("bf-slice-um"));
   bs.marginUm = std::max(0.0, O("bf-margin-um"));
   // A drifting sample: the frames are the grid's image shifted, so the
   // margin grows by the xy drift (plus a pixel).
   if (S.driftOn)
      bs.marginUm = bs.Resolved().marginUm + (std::ceil(S.driftRange.MaxXyNm() / S.p.pixelSizeNm) + 1.0) *
                                                 S.p.pixelSizeNm / 1000.0;
   bs.condenserNa = std::max(0.0, O("bf-condenser-na"));
   bs.wavelengthNm = std::max(1.0, O("bf-wavelength-nm"));
   bs.na = std::max(0.01, O("na"));
   bs.nMedium = O("bf-n-medium");
   bs.nCytoplasm = O("bf-n-cytoplasm");
   bs.nNucleus = O("bf-n-nucleus");
   bs.nMicrotubule = O("bf-n-microtubule");
   bs.absorptionPerUm = std::max(0.0, O("bf-absorption-per-um"));
   bs.zernike = ZeroZernikeCoefficients();
   if (O("bf-aberrations") != 0)
   {
      PsfGeneratorRequest req;
      std::string e;
      if (ScopePsfRequest(spec, bs.wavelengthNm, req, e))
      {
         bool ok = false;
         bs.zernike = ParseZernikeCoefficients(req.zernikeCoefficients, ok);
      }
      else if (!e.empty())
      {
         err = e;
         return false;
      }
   }
   return true;
}

// The ground truth's row of a frame no fluorescence movie draws (the lamp alone, no light; GroundTruth.h): its time,
// stage, focus and drift as FluorescenceMovie::Render writes a frame's, numbered on from the frames before (a
// recording's later fluorescence frames keep their index in the movie). No sink: nothing.
void GroundTruthPlainFrame(const ScopeSetup& S, const ScopeSpec& spec, long f)
{
   GroundTruth* const gt = ActiveGroundTruth();
   if (!gt)
      return;
   gt->width = S.W;
   gt->height = S.H;
   gt->pixelNm = S.p.pixelSizeNm;
   GroundTruth::Frame fr;
   fr.frame = gt->frameBase;
   fr.tSec = S.t0Sec + f * S.expSec;
   fr.expSec = S.expSec;
   fr.stageXUm = ScopeSpecGet(spec, "x");
   fr.stageYUm = ScopeSpecGet(spec, "y");
   const double z = ScopeSpecGet(spec, "z");
   double zf = z;
   if (S.driftOn)
   {
      const auto& d = S.drift[static_cast<size_t>(f)];
      zf = z - d.z / 1000.0;
      fr.driftXNm = d.x;
      fr.driftYNm = d.y;
      fr.driftZNm = d.z;
   }
   fr.focusUm = z;
   fr.focusWorldUm = S.q.zRefUm + zf;
   if (gt->window.frames)   // (a movie in strips: the first strip's)
      gt->frames.push_back(fr);
   gt->frameBase++;
}
// Whether the thread's ground truth drops the frames (GroundTruth::framesUnused).
bool GroundTruthNoPixels()
{
   const GroundTruth* gt = ActiveGroundTruth();
   return gt && gt->framesUnused;
}

// The frames of a BrightField movie from its scene: the lamp's photons, then
// the camera noise per frame.
bool BrightfieldFrames(const ScopeSpec& spec, const ScopeSetup& S, const BrightfieldSpec& bs,
                              BrightfieldScene& scene, std::chrono::steady_clock::time_point t0,
                              unsigned long spawns0,
                              const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                              ScopeMovieInfo& info, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const SimulationParams& p = S.p;
   const double focusUm = S.q.zCullCentreUm;
   BrightfieldPhotons lamp;
   if (!lamp.Begin(spec, S, scene, err))
      return false;
   const unsigned W = S.W, H = S.H;
   const long N = S.N;
   const double flux = lamp.flux;
   const BrightfieldQuality q = bs.Resolved();
   info.width = W;
   info.height = H;
   info.frames = N;
   info.querySec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   char desc[768];
   std::snprintf(desc, sizeof desc,
                 "insiliscope modality=BrightField seed=%ld world_seed=%u x=%g y=%g z=%g size=%u pixel_nm=%g "
                 "exposure_ms=%g frames=%ld focus_um=%g quality=%d sources=%d upscale=%d sub=%d slices=%d grid=%ux%u "
                 "na=%g condenser_na=%g lambda_nm=%g n_medium=%g n_cytoplasm=%g n_nucleus=%g n_microtubule=%g "
                 "absorption_per_um=%g photons_per_px=%.4g drift_xy=%g drift_z=%g",   // (no times: the same file every run)
                 S.seed, S.cf.seed, O("x"), O("y"), O("z"), W, p.pixelSizeNm, S.expSec * 1000, N, focusUm, bs.quality,
                 scene.Sources(), q.upscale, q.sub, scene.Slices(), scene.GridNx(), scene.GridNy(), bs.na,
                 bs.condenserNa, bs.wavelengthNm, bs.nMedium, bs.nCytoplasm, bs.nNucleus, bs.nMicrotubule,
                 bs.absorptionPerUm, flux, p.drift.xyNmPerSqrtSec, p.drift.zNmPerSqrtSec);
   info.description = desc;
   DriftInfo(S, info);
   const std::shared_ptr<const NoiseSetup> noiseKept = SharedNoise(S.seed, W, H, S.sensorH, S.rowY0, S.window, p);
   const NoiseSetup& noise = *noiseKept;
   std::vector<uint16_t> adu;
   TimingSum tNoise, tWrite;
   for (long f = 0; f < N; f++)
   {
      const std::vector<float>& photons = lamp.At(scene, S, f);
      tNoise.Start();
      // (The frames go one by one: each one's noise in row bands on all cores; the draws are per pixel, the same.)
      ApplyNoiseChain(photons, adu, W, H, p.Camera(), noise.offsetMap, noise.gainMap, noise.rnMap, noise.noiseSeed,
                      static_cast<uint32_t>(f), true, noise.pixelBase);
      tNoise.Stop();
      tWrite.Start();
      GroundTruthPlainFrame(S, spec, f);
      const bool more = onFrame(f, adu);
      tWrite.Stop();
      if (!more)
         break;
   }
   info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   tNoise.Log("bf.frame.noise");
   tWrite.Log("bf.frame.onFrame");
   if (TimingEnabled())
   {
      char b[96];
      std::snprintf(b, sizeof b, "ParallelFor spawns %lu", ParallelForSpawns().load() - spawns0);
      TimingLog("bf.total", info.totalSec, b);
   }
   return true;
}

bool RenderBrightfieldMovie(const ScopeSpec& spec,
                            const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                            ScopeMovieInfo& info, std::string& err)
{
   const auto t0 = std::chrono::steady_clock::now();
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   MovieCache& cache = scope::DefaultContext().State().movies;
   std::lock_guard<std::mutex> lock(cache.mutex);
   if (!ConfigureShared(cache, S.cf, err))
      return false;
   BrightfieldSpec bs;
   if (!ScopeBrightfieldSpec(spec, bs, err))
      return false;
   const unsigned long spawns0 = ParallelForSpawns().load();
   const auto tPhase = TimingClock::now();
   if (!cache.brightfield.Update(cache.source, bs, cache.version, err))
      return false;
   TimingLog("bf.scene-update", TimingSince(tPhase));
   return BrightfieldFrames(spec, S, bs, cache.brightfield, t0, spawns0, onFrame, info, err);
}

struct BrightfieldMovie::Impl
{
   ScopeSpec spec;
   ScopeSetup S;
   BrightfieldSpec bs;
   MovieCache* cache = nullptr;           // Begin: the shared scene, under lock
   std::unique_lock<std::mutex> lock;
   BrightfieldScene own;                  // BeginFromPhase: a scene of this object alone
   BrightfieldScene* scene = nullptr;
   std::chrono::steady_clock::time_point t0;
   unsigned long spawns0 = 0;
};

BrightfieldMovie::BrightfieldMovie() : impl_(new Impl) {}
BrightfieldMovie::~BrightfieldMovie() = default;

bool BrightfieldMovie::Begin(const ScopeSpec& spec, bool deferSources, std::string& err)
{
   Impl& m = *impl_;
   m.t0 = std::chrono::steady_clock::now();
   m.spec = spec;
   if (!MakeScopeSetup(spec, m.S, err) || !ScopeBrightfieldSpec(spec, m.bs, err))
      return false;
   m.cache = &scope::DefaultContext().State().movies;
   m.lock = std::unique_lock<std::mutex>(m.cache->mutex);
   if (!ConfigureShared(*m.cache, m.S.cf, err))
      return false;
   m.spawns0 = ParallelForSpawns().load();
   const auto tPhase = TimingClock::now();
   if (!m.cache->brightfield.Update(m.cache->source, m.bs, m.cache->version, deferSources, err))
      return false;
   TimingLog("bf.scene-update", TimingSince(tPhase));
   m.scene = &m.cache->brightfield;
   return true;
}

bool BrightfieldMovie::BeginFromPhase(const ScopeSpec& spec, int slices, double zTopUm, double objectZUm,
                                      const std::vector<float>& phase, const std::vector<float>& atten,
                                      std::string& err)
{
   Impl& m = *impl_;
   m.t0 = std::chrono::steady_clock::now();
   m.spec = spec;
   if (!MakeScopeSetup(spec, m.S, err) || !ScopeBrightfieldSpec(spec, m.bs, err))
      return false;
   if (!m.own.UpdateFromPhase(m.bs, slices, zTopUm, objectZUm, phase, atten, true, err))
      return false;
   m.scene = &m.own;
   return true;
}

unsigned BrightfieldMovie::Width() const { return impl_->S.W; }
unsigned BrightfieldMovie::Height() const { return impl_->S.H; }
long BrightfieldMovie::Frames() const { return impl_->S.N; }
int BrightfieldMovie::Sources() const { return impl_->scene ? impl_->scene->Sources() : 0; }
int BrightfieldMovie::Slices() const { return impl_->scene ? impl_->scene->Slices() : 0; }
unsigned BrightfieldMovie::GridNx() const { return impl_->scene ? impl_->scene->GridNx() : 0; }
unsigned BrightfieldMovie::GridNy() const { return impl_->scene ? impl_->scene->GridNy() : 0; }
double BrightfieldMovie::ZTopUm() const { return impl_->scene ? impl_->scene->ZTopUm() : 0.0; }
double BrightfieldMovie::ObjectZUm() const { return impl_->scene ? impl_->scene->ObjectZUm() : 0.0; }
const std::vector<float>& BrightfieldMovie::Phase() const
{
   static const std::vector<float> none;
   return impl_->scene ? impl_->scene->Phase() : none;
}
const std::vector<float>& BrightfieldMovie::Atten() const
{
   static const std::vector<float> none;
   return impl_->scene ? impl_->scene->Atten() : none;
}

bool BrightfieldMovie::SourceImage(int s, std::vector<float>& out, std::string& err)
{
   if (!impl_->scene)
   {
      err = "BrightField: not begun.";
      return false;
   }
   return impl_->scene->SourceImageAt(impl_->S.q.zCullCentreUm, s, out, err);
}

bool BrightfieldMovie::SetSourceImages(const float* slots)
{
   return impl_->scene && impl_->scene->SetImageFromSources(impl_->S.q.zCullCentreUm, slots);
}

bool BrightfieldMovie::ImageCached() const
{
   return impl_->scene && impl_->scene->HasImage(impl_->S.q.zCullCentreUm);
}

bool BrightfieldMovie::Render(const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                              ScopeMovieInfo& info, std::string& err)
{
   Impl& m = *impl_;
   if (!m.scene)
   {
      err = "BrightField: not begun.";
      return false;
   }
   return BrightfieldFrames(m.spec, m.S, m.bs, *m.scene, m.t0, m.spawns0, onFrame, info, err);
}

} // namespace sim
