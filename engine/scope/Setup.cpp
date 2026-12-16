// SPDX-License-Identifier: BSD-3-Clause
// The setup of a spec made (MakeScopeSetup: JS scopeSetup), the excitation it gives, and the drift's readouts.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/ScopeMovie.h"
#include "scope/ScopeInternal.h"
#include "scope/Setup.h"

#include "base/CacheDir.h"
#include "catalog/Catalog.h"
#include "catalog/SlideDyes.h"
#include "lightfield/SimPattern.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

namespace sim {

namespace {

// The light and the labels (lightfield, catalog, photons): the mounted structures, the camera's description, the light
// path, each label's physics, the excitation and the pattern's first frame.
bool SetupLight(const ScopeSpec& spec, ScopeSetup& S, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   S.mounted = ScopeMountedStructures(spec);
   if (!MakeScopeCamera(spec, S.camera, err) || !MakeScopeLightPath(spec, S.camera, S.lp, err) ||
       !MakeScopeLabels(spec, S.lp, S.labels, err))
      return false;
   S.layers.chamberHeightUm = S.lp.chamberHeightUm;
   S.excite.Make(ScopeExcitationSpec(spec));
   S.frame0 = static_cast<long>(O("frame0"));
   return true;
}

// The emitters that are not dyes of a label (photons): the fiducial beads' light, the fluorescent slide's, the test
// specimen's chrome.
bool SetupOtherEmitters(const ScopeSpec& spec, int specimen, ScopeSetup& S, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   {
      // The fiducial beads' light (JS scopeFiducials).
      const int t = static_cast<int>(O("fid-type"));
      if (!(t >= 0 && t < static_cast<int>(FiducialTypeIds().size())))
      {
         err = "fid-type " + std::to_string(t) + ": not one of 0.." + std::to_string(FiducialTypeIds().size() - 1);
         return false;
      }
      S.fidType = t;
      S.fidOn = ScopeFiducialParams(spec)[0].second > 0;
      FiducialLightOptions fo;
      fo.dyes = O("fid-dyes");
      fo.halfSec = std::max(0.0, O("fid-bleach-half-sec"));
      fo.refKWcm2 = std::max(1e-9, O("fid-bleach-ref-kwcm2"));
      fo.blockingOD = O("fid-blocking-od");
      if (S.fidOn && !FiducialPhotophysics(t, S.lp, fo, S.fidComps, err))
         return false;
   }
   if (specimen == ISC_SPECIMEN_SLIDE)
   {
      SlideOptions so;
      so.dye = static_cast<int>(O("slide-dye"));
      so.thicknessUm = std::max(0.0, O("slide-thickness-um"));
      so.concMicroM = std::max(0.0, O("slide-conc-micromolar"));
      so.halfSec = std::max(0.0, O("slide-bleach-half-sec"));
      S.layers.slideThicknessUm = so.thicknessUm;
      if (!SlidePhotophysics(so, S.lp, O("pixel-nm") / 1000.0, S.slideComps, err))
         return false;
      if (!(so.thicknessUm > 0) || !(so.concMicroM > 0))
         S.slideComps.clear();
   }
   if (specimen == ISC_SPECIMEN_TESTTARGET && !ScopeTargetOn(spec, ISC_STRUCT_TT_SITES) &&
       !TestTargetPhotophysics(S.lp, S.ttComps, err))
      return false;
   return true;
}

// The frame-equivalent parameters (detector, imaging, motion): the camera's noise chain per frame, the pixel, the
// flat background, the drift's description.
SimulationParams SetupFrameParams(const ScopeSpec& spec, const ScopeSetup& S, double expSec)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   bool epi = false, trans = false;
   ScopeLights(spec, epi, trans);
   const bool brightField = trans && !epi;   // both: the fluorescence chain at QE 1, the lamp's photons x its QE
   const ScopeCamera& c = S.camera;

   // Fluorescence: the photon image is already in detected photons (QE(lambda)
   // in each dye's detected fraction), so the noise chain runs at QE 1; the
   // flat background takes the QE at the emission filter's centre.
   // BrightField: the QE at its lamp wavelength.
   const double bgQe = BackgroundQe(S.lp);
   SimulationParams p;
   p.pixelSizeNm = O("pixel-nm");
   p.backgroundPhotons = O("background-per-sec") * expSec * bgQe;
   p.quantumEfficiency = brightField ? SampleAt(S.lp.qe, O("bf-wavelength-nm")) : 1.0;
   p.darkCurrentElectronsPerFrame = c.darkPerSec * expSec;
   p.gainPhotonsPerAdu = c.gainPhotonsPerAdu;
   p.offsetAdu = c.offsetAdu;
   p.offsetStdAdu = c.offsetStdAdu;
   p.readNoiseElectrons = c.readNoiseElectrons;
   // The per-pixel gain and read-noise spreads are an sCMOS's (an amplifier
   // per pixel); an EMCCD reads every pixel through one (JS scopeSetup).
   p.pixelGainStdFraction = c.emccd ? 0.0 : c.gainStdFraction;
   p.pixelReadNoiseStdFraction = c.emccd ? 0.0 : c.readNoiseStdFraction;
   p.emccd = c.emccd;
   p.emGain = c.emGain;
   p.cicElectrons = c.cicElectrons;
   p.bitDepth = static_cast<int>(c.bitDepth);
   p.frameDurationSec = expSec;
   p.drift.xyNmPerSqrtSec = std::max(0.0, O("drift-xy-nm-per-sqrt-sec"));
   p.drift.zNmPerSqrtSec = std::max(0.0, O("drift-z-nm-per-sqrt-sec"));
   p.drift.xySpeedNmPerSec = std::max(0.0, O("drift-xy-speed-nm-per-sec"));
   p.drift.zSpeedNmPerSec = O("drift-z-speed-nm-per-sec");
   p.drift.xyAngleDeg = O("drift-xy-angle-deg");
   p.drift.zDirection = static_cast<int>(std::lround(O("drift-z-direction")));
   p.drift.angleWanderDeg = std::max(0.0, O("drift-xy-angle-wander-deg"));
   p.drift.zAngleWanderDeg = std::max(0.0, O("drift-z-angle-wander-deg"));
   p.drift.speedWanderPct = std::max(0.0, O("drift-speed-wander-pct"));
   p.drift.wanderTimeSec = std::max(0.0, O("drift-wander-time-sec"));
   return p;
}

// The world (structure, photophysics): its seed, the block cache, the specimen's parameters and the labels' vectors.
SampleSettings SetupWorld(const ScopeSpec& spec, const ScopeSetup& S, long seed)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   SampleSettings cf;
   const double worldSeed = O("world-seed");
   cf.seed = worldSeed >= 0 ? static_cast<uint32_t>(static_cast<uint64_t>(worldSeed))
                            : static_cast<uint32_t>(static_cast<uint64_t>(seed) ^ 0x43454C4CULL);
   cf.cacheDir = O("disk-cache") >= 1 ? DefaultCacheDir() : std::string();
   SetScopePsfKernelDiskCacheDir(O("disk-cache") >= 2 ? DefaultCacheDir() : std::string());   // "" under Emscripten
   std::map<std::string, double> world = {
      { "chunkSize", O("chunk-um") }, { "density", O("occupancy") },
      { "cellDiamMin", O("cell-diam-min-um") }, { "cellDiamMax", O("cell-diam-max-um") },
      { "mtDensity", O("mt-density") }, { "npcDensity", O("npc-density") }, { "laminDensity", O("lamin-density") },
      { "enablePacking", O("packing") != 0 ? 1.0 : 0.0 },
   };
   // The specimen and its params (the origami-* options; p.<name> on top, below).
   for (const auto& kv : ScopeSpecimenParams(spec))
      world[kv.first] = kv.second;
   for (const auto& kv : ScopeFiducialParams(spec))
      world[kv.first] = kv.second;
   // p.* pass-through (known core names only), overriding the named ones.
   IscParams* probe = isc_params_new();
   for (const auto& kv : spec)
      if (kv.first.compare(0, 2, "p.") == 0 && isc_params_set(probe, kv.first.c_str() + 2, kv.second) == 0)
         world[kv.first.substr(2)] = kv.second;
   isc_params_free(probe);
   cf.params.assign(world.begin(), world.end());
   for (const LabelPhysics& l : S.labels)
      cf.labels.push_back(l.label);
   return cf;
}

// The sample's queries (sample): the camera's field with its margin (a window: its rows), the z window, the movie's
// span; and the whole sensor's (= q without a window): the beads, the regime switches' counts.
void SetupQueries(const ScopeSpec& spec, ScopeSetup& S, unsigned W, unsigned H, unsigned sensorH, unsigned rowY0, long N,
                  double expSec, double t0Sec)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   // The camera's SampleQueryFor (drift: grown below).
   const double um = S.p.pixelSizeNm / 1000.0, margin = 2.0;
   SampleQuery q;
   q.originXUm = O("x") - W * um / 2;
   // (a window: its first row's place on the sensor)
   q.originYUm = rowY0 > 0 ? O("y") - sensorH * um / 2 + rowY0 * um : O("y") - sensorH * um / 2;
   q.x0Um = q.originXUm - margin;
   q.x1Um = q.originXUm + W * um + margin;
   q.y0Um = q.originYUm - margin;
   q.y1Um = q.originYUm + H * um + margin;
   q.zRefUm = O("focus-um");
   q.zCullCentreUm = O("focus-um") + O("z");
   q.zHalfRangeUm = std::max(0.0, O("z-range-um")) / 2;
   q.frameSec = expSec;
   q.tSec = t0Sec;
   q.spanSec = N * expSec;
   q.frameIndex = 0;
   S.q = q;
   // The whole sensor's query (= q without a window): the beads, the regime switches' counts.
   S.qWhole = q;
   S.qWhole.originYUm = O("y") - sensorH * um / 2;
   S.qWhole.y0Um = S.qWhole.originYUm - margin;
   S.qWhole.y1Um = S.qWhole.originYUm + sensorH * um + margin;
}

// The render regimes' switches (imaging): mean field, binned blinks, dim blinks, the fresh basis.
void SetupRegimes(const ScopeSpec& spec, ScopeSetup& S)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   S.meanFieldDensityPerUm2 = std::max(0.0, O("mean-field-density-per-um2"));
   S.meanFieldSlabNm = std::max(0.0, O("mean-field-slab-nm"));
   S.meanFieldMaxEmitters = std::max(0.0, O("mean-field-max-emitters"));
   S.blinkBinnedDensityPerUm2 = std::max(0.0, O("blink-binned-density-per-um2"));
   S.blinkBinnedMaxEmitters = std::max(0.0, O("blink-binned-max-emitters"));
   S.blinkBinnedUpscale = std::max(1, std::min(8, static_cast<int>(std::lround(O("blink-binned-upscale")))));
   S.blinkMinPhotons = std::max(0.0, O("blink-min-photons"));
   S.freshBasis = O("fresh-basis") >= 1;
   S.blinkMeanFieldDensityPerUm2 = std::max(0.0, O("blink-mean-field-density-per-um2"));
   S.blinkMeanFieldMaxEmitters = std::max(0.0, O("blink-mean-field-max-emitters"));
}

// Sample drift (motion): the per-frame path, and the query rect grown so every
// frame's dyes are in it (the renderer adds the drift; the dyes a frame can
// show sit that far back) and the z window by the largest |dz| (the focus
// itself stays: the mean-field scenes and BrightField use it).
void SetupDrift(ScopeSetup& S, long seed, long N, double expSec)
{
   S.driftOn = S.p.drift.On();
   if (S.driftOn)
   {
      S.drift = DriftTrajectory(seed, N, expSec, S.p.drift);
      S.driftRange = DriftRange(S.drift);
      const DriftBounds& b = S.driftRange;
      S.q.x0Um -= b.xHi / 1000.0;
      S.q.x1Um -= b.xLo / 1000.0;
      S.q.y0Um -= b.yHi / 1000.0;
      S.q.y1Um -= b.yLo / 1000.0;
      if (S.q.zHalfRangeUm > 0.0)
         S.q.zHalfRangeUm += std::max(-b.zLo, b.zHi) / 1000.0;
      S.qWhole.x0Um = S.q.x0Um;
      S.qWhole.x1Um = S.q.x1Um;
      S.qWhole.y0Um -= b.yHi / 1000.0;
      S.qWhole.y1Um -= b.yLo / 1000.0;
      S.qWhole.zHalfRangeUm = S.q.zHalfRangeUm;
   }
}

} // namespace

// JS scopeSetup: frame-equivalent parameters, world settings, the FOV query,
// the camera, light path and labels -- a part per component, in this order (2026-12-16; the statements are the old
// function's).
bool MakeScopeSetup(const ScopeSpec& spec, ScopeSetup& S, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };

   const long seed = static_cast<long>(O("seed"));
   unsigned W, H, sensorW, sensorH, rowY0, rows;
   long N;
   ScopeMovieDims(spec, W, H, N);
   ScopeSensorDims(spec, sensorW, sensorH);
   ScopeWindowRows(spec, rowY0, rows);
   const double expSec = std::max(1e-6, O("exposure-ms") / 1000.0);
   const double t0Sec = std::max(0.0, O("start-sec"));
   const int specimen = ScopeSpecimen(spec);
   if (specimen < 0 || specimen >= static_cast<int>(SpecimenIds().size()))
   {
      err = "specimen " + std::to_string(specimen) + ": not one of 0.." + std::to_string(SpecimenIds().size() - 1) +
            " (data/specimens.json)";
      return false;
   }
   if (!SetupLight(spec, S, err) || !SetupOtherEmitters(spec, specimen, S, err))
      return false;
   S.p = SetupFrameParams(spec, S, expSec);
   S.cf = SetupWorld(spec, S, seed);
   SetupQueries(spec, S, W, H, sensorH, rowY0, N, expSec, t0Sec);
   S.W = W;
   S.H = H;
   S.sensorH = sensorH;
   S.rowY0 = rowY0;
   S.window = sensorH != H;
   S.N = N;
   S.seed = seed;
   S.expSec = expSec;
   S.t0Sec = t0Sec;
   SetupRegimes(spec, S);
   SetupDrift(S, seed, N, expSec);
   return true;
}

bool ScopeExcitation(const ScopeSpec& spec, Excitation& out, std::vector<ExcitationLine>& shares, std::string& err,
                     bool* lightKinetics)
{
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   out = S.excite;
   if (lightKinetics)
   {
      *lightKinetics = false;
      for (size_t s = 0; s < S.labels.size(); ++s)
         *lightKinetics = *lightKinetics || (S.Mounted(static_cast<int>(s)) && S.labels[s].mode != MODE_DNA_PAINT);
   }
   shares.clear();
   for (size_t s = 0; s < S.labels.size(); ++s)
      if (S.Mounted(static_cast<int>(s)) && S.labels[s].main.emits)
      {
         for (const StatePhysics::LineShare& l : S.labels[s].main.lineShares)
            shares.push_back({ l.nm, l.share });
         break;
      }
   return true;
}

// info.driftNm: x, y, z per frame (empty without drift).
void DriftInfo(const ScopeSetup& S, ScopeMovieInfo& info)
{
   info.driftNm.clear();
   for (const DriftNm& d : S.drift)
   {
      info.driftNm.push_back(d.x);
      info.driftNm.push_back(d.y);
      info.driftNm.push_back(d.z);
   }
}

// The drift margin: the xy range in whole pixels plus one (um).
double DriftMarginUm(const ScopeSetup& S)
{
   return S.driftOn ? (std::ceil(S.driftRange.MaxXyNm() / S.p.pixelSizeNm) + 1.0) * S.p.pixelSizeNm / 1000.0 : 0.0;
}

} // namespace sim
