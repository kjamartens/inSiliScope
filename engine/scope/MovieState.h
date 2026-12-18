// SPDX-License-Identifier: BSD-3-Clause
// The fluorescence movie's private state: its groups, populations, mean-field nodes, the test specimen's chrome and the Impl that owns them with the CPU imager; shared by scope/Movie.cpp and scope/MovieImager.cpp.
// (2026-12-15, the engine as libraries, phase 5d: out of scope/Movie.cpp, unchanged; the types left its anonymous
// namespace, as two source files see them now.)
#pragma once

#include "scope/Movie.h"
#include "detector/CameraPresets.h"
#include "imaging/BeadMovie.h"
#include "outputs/BlinkTruth.h"
#include "outputs/DyeArrivals.h"
#include "outputs/GroundTruth.h"
#include "imaging/SlideImage.h"
#include "photophysics/LightPast.h"
#include "scope/Resolved.h"
#include "scope/ScopeInternal.h"
#include "scope/BrightfieldMovie.h"
#include "scope/Setup.h"
#include "scope/Cache.h"
#include "scope/ContextState.h"

#include "base/CacheDir.h"

#include "imaging/BinnedBlinks.h"
#include "photophysics/BlinkExpectation.h"
#include "scope/BrightfieldRender.h"
#include "photons/LabelPhysics.h"
#include "lightfield/Excitation.h"
#include "lightfield/Illumination.h"
#include "lightfield/LightRecords.h"
#include "photons/ClockMapView.h"
#include "photons/PopulationClock.h"
#include "photons/Emission.h"
#include "photons/States.h"
#include "photons/Populations.h"
#include "photons/WeightEntries.h"
#include "lightfield/LightField.h"
#include "lightfield/LightPath.h"
#include "scope/MemoryBudget.h"
#include "base/MemoryReport.h"
#include "base/Parallel.h"
#include "catalog/Spectra.h"
#include "base/Timing.h"

#include "sample/Sample.h"
#include "sample/SampleForms.h"
#include "sample/DyeIndex.h"
#include "lightfield/ScanSpot.h"
#include "lightfield/BfpField.h"
#include "motion/Drift.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/PinholeKernel.h"
#include "imaging/BackgroundMap.h"
#include "imaging/KernelSplat.h"
#include "imaging/UnitSplat.h"
#include "imaging/ZernikeModes.h"
#include "detector/Camera.h"
#include "detector/CameraStage.h"
#include "detector/NoiseMaps.h"
#include "imaging/EmitterSplat.h"
#include "imaging/CpuImager.h"
#include "imaging/Imager.h"
#include "imaging/ImagerSetup.h"
#include "gpu/SplatStages.h"
#include "imaging/PlaneConvolution.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <deque>
#include <cstring>
#include <limits>
#include <condition_variable>
#include <list>
#include <memory>
#include <map>
#include <mutex>
#include <set>
#include <tuple>
#include <complex>
#include <random>
#include <stdexcept>
#if !defined(__EMSCRIPTEN__)
#include <thread>
#endif

#include "insiliscope/diagnostics.h"   // (QueryTimesOut, WorldMemoryOut: diagnostics, not the ABI)

namespace sim {

// ---- the fluorescence movie (JS fluorescence.js renderFluorescenceMovie) ----
struct scope::Movie::Impl
{
   ScopeSpec spec;
   ScopeSetup S;
   scope::ContextState& ctx;   // the state of the context this movie runs in
   MovieCache& cache;
   std::unique_lock<std::mutex> lock;
   std::vector<Group> groups;
   // The photon arrivals (PhotonArrivals.h): per group the state's detected spectrum (a photon's wavelength).
   std::vector<WavelengthSampler> colours;
   // The blinks (sample/SampleForms.h): per group in the query's order, their frame buckets, and the count of those
   // of structures with a main group (2026-11-20: their list was a second copy of byGroup's, ~90 bytes a blink).
   sample::EmitterBlocks blinks;
   std::vector<Population> pops;
   bool anyBlinks = false;
   double imagerPerFrame = 0, bg = 0, fovArea = 0, zStage = 0;
   double windowArea = 0;   // the rows rendered (a window's; = fovArea without one)
   // Image formation on the CPU (imaging/CpuImager.h): a frame's light terms, each added into the frame's image; the
   // movie calls them in the frame's summation order. It reads the movie's state through references (ImagerHost).
   imaging::CpuImager imager{ ImagerHost() };
   imaging::CpuImagerHost ImagerHost()
   {
      return imaging::CpuImagerHost{
         imaging::SceneView{ { S.p.pixelSizeNm, S.p.backgroundPhotons }, S.q, S.W, S.H, S.sensorH, S.rowY0, S.window, S.N,
                             S.expSec, S.t0Sec, S.frame0, S.freshBasis, S.driftOn, S.drift, S.labels, S.ttComps,
                             S.blinkMinPhotons, S.meanFieldDensityPerUm2, S.meanFieldMaxEmitters },
         cache.scenes, cache.source, groups, pops, light, states, ctx.pinhole, ctx.liveAsyncBasis, zStage, bg, fovArea,
         shaped, pinhole, exciteKey, gtNoImages, gpuMode, accel, carry, anchor };
   }
   GroupOptics& Opt(const Group& g) { return imager.Opt(g); }
   const GroupOptics& Opt(const Group& g) const { return imager.Opt(g); }
   PopulationImages& Img(const Population& p) { return imager.Img(p); }
   const PopulationImages& Img(const Population& p) const { return imager.Img(p); }
   // A shaped excitation (not Uniform): the factor of a dye state at (xUm,
   // yUm, zNm) in the FOV frame, the per-pixel background (empty: m.bg) and
   // its imager part's mean.
   bool shaped = false;
   // The movie's light (lightfield/LightField.h): the excitation in the FOV's frame, its pattern states per frame and
   // the CSLM scan's sweep maps.
   lightfield::LightField light;
   // The CSLM pinhole (cslm-pinhole-au > 0; spec/ALGORITHM.md "CSLM pinhole"): the scan's light kept in `light`
   // (LightField::Scan), its excitation the setting's uniform light (a dye emits at the setting's rate: the scan's
   // frame light reaches the camera through the frame's sweep map instead, LightField::Spot, and its light at other
   // heights through the pinhole kernels); each group's pass.
   bool pinhole = false;
   double imagerMean = 0;
   std::vector<double> exciteKey;
   // A ground truth's run that reads no image (Begin): no PSF kernel, mean-field scene or continuous light per frame.
   bool gtNoImages = false;
   // The photon arrivals' wavelengths of the light with no emitter: the background and free imager, the slide, the
   // beads (each a mix of its parts' detected spectra, weighted by their light).
   WavelengthSampler phBgColour, phSlideColour, phBeadColour;
   // The slide's fringes in pattern state `state` (SlideFringes; spec/ALGORITHM.md "Structured illumination", the
   // slide): per geometry and fringe term, per pixel c = sum over heights of the term's amplitude (the line's share,
   // its decay, over the beams' incoherent sum at that height) x the PSF's OTF at the term's q and the height's
   // defocus x e^{i (kz z + phase)}, weighted by the pixel's mean light at the height (the geometry's nodes, linear
   // between them, on a fine height grid of min(0.1 um, the kernel's step)), over the mean light's sum. The fringe
   // envelope is taken as the mean light's (the beams' envelopes coincide on the axis).
   std::shared_ptr<const SlideFringes> SlideFringesFor(const SlideMovie& SM, long state)
   {
      auto out = std::make_shared<SlideFringes>();
      const double um = S.p.pixelSizeNm / 1000.0;
      out->pxUm = um;
      out->x0Um = -light.AxisX();
      out->y0Um = -light.AxisY();
      const Excitation& ex = light.Of(state);
      const size_t n = static_cast<size_t>(S.W) * S.H;
      out->geos.resize(SM.geos.size());
      for (size_t g = 0; g < SM.geos.size(); ++g)
      {
         const SlideMovie::Geometry& G = SM.geos[g];
         const double zTop = g < SM.zTop.size() ? SM.zTop[g] : 0.0;
         if (!(zTop > 0) || G.nodes < 1)
            continue;
         const PsfKernelCache* K = g < SM.kernels.size() && SM.kernels[g].valid ? &SM.kernels[g] : nullptr;
         const double dz = std::min(0.1, K && K->zStepNm > 0 ? K->zStepNm / 1000.0 : 0.1);
         const int nf = std::max(1, static_cast<int>(std::ceil(zTop / dz)));
         struct Term
         {
            double qx, qy, kz, decay, amp, phase;
         };
         std::vector<Term> terms;
         std::vector<double> dc(static_cast<size_t>(nf), 0.0);
         for (const ExcitationLine& l : G.shares)
         {
            const Pattern* p = ex.PatternOf(l.nm);
            if (!p)
               continue;
            for (const PatternTerm& t : p->terms)
            {
               if (t.j == t.l)
                  for (int k = 0; k < nf; ++k)
                  {
                     const double z = (k + 0.5) * zTop / nf;
                     dc[static_cast<size_t>(k)] += l.share * t.amp * (t.decayUm > 0 ? std::exp(-z / t.decayUm) : 1.0);
                  }
               else
                  terms.push_back({ t.qx, t.qy, t.kz, t.decayUm, l.share * t.amp, t.phase });
            }
         }
         if (terms.empty())
            continue;
         std::vector<std::shared_ptr<const std::vector<std::complex<double>>>> otfs(terms.size());
         const double sigmaUm = GaussianSigmaPx(g < SM.lambdaNm.size() ? SM.lambdaNm[g] : 600.0,
                                                ScopeSpecGet(spec, "na"), S.p.pixelSizeNm) * um;
         for (size_t t = 0; t < terms.size(); ++t)
            if (K)
               otfs[t] = SlideOtf(ctx.slideOtf, *K, terms[t].qx, terms[t].qy, S.p.pixelSizeNm);
         std::vector<std::vector<std::complex<double>>> H(terms.size(),
                                                          std::vector<std::complex<double>>(static_cast<size_t>(G.nodes), 0.0));
         std::vector<double> D(static_cast<size_t>(G.nodes), 0.0);
         for (int k = 0; k < nf; ++k)
         {
            const double z = (k + 0.5) * zTop / nf;
            int i0 = 0, i1 = 0;
            double f1 = 0.0;
            if (G.nodes > 1)
            {
               const double u = z / zTop * G.nodes - 0.5;
               i0 = std::min(G.nodes - 1, std::max(0, static_cast<int>(std::floor(u))));
               i1 = std::min(G.nodes - 1, i0 + 1);
               f1 = std::min(1.0, std::max(0.0, u - i0));
            }
            D[static_cast<size_t>(i0)] += 1.0 - f1;
            D[static_cast<size_t>(i1)] += f1;
            if (!(dc[static_cast<size_t>(k)] > 0))
               continue;
            const int pz = K ? K->NearestZIndex(z - S.q.zRefUm) : 0;
            for (size_t t = 0; t < terms.size(); ++t)
            {
               const Term& term = terms[t];
               const std::complex<double> otf =
                  K ? (*otfs[t])[static_cast<size_t>(pz)]
                    : std::complex<double>(std::exp(-0.5 * (term.qx * term.qx + term.qy * term.qy) * sigmaUm * sigmaUm), 0.0);
               const double amp = term.amp * (term.decay > 0 ? std::exp(-z / term.decay) : 1.0) / dc[static_cast<size_t>(k)];
               const std::complex<double> h = amp * otf * std::polar(1.0, term.kz * z + term.phase);
               H[t][static_cast<size_t>(i0)] += (1.0 - f1) * h;
               H[t][static_cast<size_t>(i1)] += f1 * h;
            }
         }
         std::vector<SlideFringes::Term>& outTerms = out->geos[g];
         outTerms.resize(terms.size());
         for (size_t t = 0; t < terms.size(); ++t)
         {
            outTerms[t].qx = terms[t].qx;
            outTerms[t].qy = terms[t].qy;
            outTerms[t].c.assign(n, std::complex<float>(0.0f, 0.0f));
         }
         ParallelFor(S.H, [&](unsigned y) {
            for (size_t i = static_cast<size_t>(y) * S.W, e = i + S.W; i < e; ++i)
            {
               double den = 0.0;
               for (int j = 0; j < G.nodes; ++j)
                  den += G.a[static_cast<size_t>(j) * n + i] * D[static_cast<size_t>(j)];
               if (!(den > 0))
                  continue;
               for (size_t t = 0; t < terms.size(); ++t)
               {
                  std::complex<double> num = 0.0;
                  for (int j = 0; j < G.nodes; ++j)
                     num += static_cast<double>(G.a[static_cast<size_t>(j) * n + i]) * H[t][static_cast<size_t>(j)];
                  outTerms[t].c[i] = static_cast<std::complex<float>>(num / den);
               }
            }
         });
      }
      return out;
   }
   std::chrono::steady_clock::time_point t0;
   double setupSec = 0;
   bool gpuMode = false;
   PlaneAccelerator* accel = nullptr;
   // The clock map (Begin): a host's (its light history and this movie's light) or, under a shaped beam without one,
   // the movie's own (the past start-sec under the movie's light, then the movie); every blink and per-dye window on
   // its own dye's clock (isc_events_in_map, isc_continuous_in_map), the mean-field populations per weight entry
   // (MapEntries; mapped). None: start-sec everywhere.
   // (photons/States.h: the map, the start time and the exposure; GlobalClock(structure).)
   photons::States states;
   bool carry = false;                // CarryRunningImages
   bool anchor = false;               // AnchorMeanField
   // The mean-field nodes (population, node) whose scene images are pending (GPU mode).
   std::vector<std::pair<Population*, size_t>> sceneQueue;
   explicit Impl(scope::Context& c) : ctx(c.State()), cache(ctx.movies), lock(cache.mutex, std::defer_lock) {}

   // ---- Begin's steps (scope/Movie.cpp), in Begin's order ----
   // What a step hands on to the later ones.
   struct BeginWork
   {
      const ScopeSpec* spec = nullptr;
      bool gpuMode = false;
      PlaneAccelerator* accel = nullptr;
      LightHistory* history = nullptr;   // a host's light history and light now, or none
      const LightState* light = nullptr;
      double pixelNm = 0, um = 0;
      decltype(TimingClock::now()) tPhase, tGap;   // the timing phases' starts
      SampleSource* source = nullptr;              // the shared cache's world
      std::vector<char> mountedMask;               // per structure: mounted
      bool groupSpanServes = false;                // a group's kernel spans the beads' z range
      bool queryBlinks = false;                    // some group draws blinks in some frame: the events are queried
      bool phDyes = false;                         // the photon arrivals of the continuous dyes are wanted
      std::vector<BlinkEvent> all;                 // the queried blinks of the main groups, in the query's order
      std::vector<BlinkEvent> windows;             // the queried continuous windows (haveWindows), every state's
      std::vector<double> windowClock;             // (a map) each window's dye's clock and rate
      bool haveWindows = false;
   };
   // What the steps of Render share: the host's hooks, the frame buffers of a batch, the ground truth's and the photon
   // arrivals' per-slot copies, the GPU splat's state.
   struct RenderWork
   {
      const FluorescenceFrameOptions* opt = nullptr;
      const std::function<bool(long, const std::vector<uint16_t>&)>* onFrame = nullptr;
      ScopeMovieInfo* info = nullptr;
      const ScopeProgress* progress = nullptr;
      bool drift = false, noPixels = false, hostAdu = false, popsOnly = false;
      unsigned W = 0, H = 0;
      long N = 0;
      size_t n = 0;
      double pixelNm = 0;
      std::unique_ptr<detector::Camera> camera;
      CameraNoiseParams cam;
      TimingSum tBlinks, tPops, tNoise, tWrite;
      double tFid = 0;
      long batch = 1, cores = 1;
      size_t slots = 0;
      std::vector<std::vector<uint16_t>> adu;
      std::vector<std::vector<float>> photons;
      // The frames' photons at the sensor beside their electrons (photons above): Term, TermsEnd.
      bool sensorOn = false;
      std::vector<std::vector<float>> sensor;
      std::vector<double> termR;
      double qBg = 1, qBeads = 1, qSlide = 1, qTt = 1;
      // A host that takes each term on its own (FluorescenceFrameOptions::onSource): per frame slot the terms cut so
      // far, the image at the last cut and the name of the term being drawn.
      bool sourcesOn = false;
      std::vector<std::vector<std::pair<std::string, std::vector<float>>>> sources;
      std::vector<std::vector<float>> sourcePrev;
      std::vector<std::string> termName;
      std::vector<std::vector<BlinkEvent>> fe;
      std::vector<long> frameBlinks;
      std::vector<char> frameBinned, frameMf;
      long blinks = 0, binnedFrames = 0;
      GroundTruth* gt = nullptr;
      std::vector<std::vector<std::vector<BlinkEvent>>> gtEv;
      std::vector<std::vector<char>> gtBin;
      std::vector<int> gtLabel;
      std::vector<std::vector<float>> gtOther, gtScratch;
      // gtOther as photons at the sensor (each of its terms over its quantum efficiency; Term), and the 1 / QE of
      // the term being drawn into it.
      std::vector<std::vector<float>> gtSensor;
      std::vector<double> gtTermR;
      // A bead's footprint, kept while the focus and drift stay (its halo reaches across the camera).
      struct GtBeadFp { double zf = std::numeric_limits<double>::quiet_NaN(), dx = 0, dy = 0; SparseFootprint fp; };
      std::vector<std::vector<GtBeadFp>> gtBeadFp;
      long gtBase = 0;
      size_t gtEmFrom = 0;
      PhotonSink* ps = nullptr;
      uint32_t phSeed = 0;
      std::vector<std::vector<float>> phBg;
      std::vector<float> phTerm, phScaled;
      // Image formation as the frames' terms reach it: the movie's CPU imager, or the device's blink splat around it
      // (RenderBackends).
      imaging::Imager* imager = nullptr;
      std::unique_ptr<gpu::BlinkSplatImager> gpuImager;
   };
   // A frame's focus: the host's or the movie's stage height; under the spec's drift dz lower in the sample.
   double ZBaseAt(const RenderWork& rw, long f) const { return rw.opt->zStageUm ? rw.opt->zStageUm(f) : zStage; }
   double ZAt(const RenderWork& rw, long f) const
   {
      const double z = rw.opt->zStageUm ? rw.opt->zStageUm(f) : zStage;
      return rw.drift ? z - S.drift[static_cast<size_t>(f)].z / 1000.0 : z;
   }
   // A frame as image formation sees it: its focus and the sample's shift on the camera.
   imaging::ImagerFrame FrameOf(const RenderWork& rw, long f) const
   {
      imaging::ImagerFrame fr;
      fr.f = f;
      fr.zUm = ZAt(rw, f);
      fr.zBaseUm = ZBaseAt(rw, f);
      if (rw.opt->driftPx)
         rw.opt->driftPx(f, fr.dxPx, fr.dyPx);
      else if (rw.drift)
      {
         fr.dxPx = S.drift[static_cast<size_t>(f)].x / rw.pixelNm;
         fr.dyPx = S.drift[static_cast<size_t>(f)].y / rw.pixelNm;
      }
      fr.drift = rw.drift;
      fr.rigid = !rw.drift && !rw.opt->driftPx;
      return fr;
   }
   void ResolveImagerSetup();
   void RenderInfo(ScopeMovieInfo& info);
   void RenderPhotonColours();
   void RenderBackends(RenderWork& rw);
   void TermQes(RenderWork& rw);
   double BackgroundTermQe() const;
   void GtTerm(RenderWork& rw, size_t k, double q);
   void Term(RenderWork& rw, size_t k, double q, const char* name, const Group* g = nullptr);
   void SourceCut(RenderWork& rw, size_t k);
   void TermsEnd(RenderWork& rw, size_t k);
   void FrameBlinks(RenderWork& rw, long f0, unsigned k);
   void BatchLight(long f0, long nb);
   bool BatchNoise(RenderWork& rw, long f0, long nb);
   bool BatchHandOver(RenderWork& rw, long f0, long nb, bool batchAdu, const std::vector<std::vector<std::string>>& paths);
   void FrameGroundTruth(RenderWork& rw, long f, long k, double zf);
   void FrameContinuous(RenderWork& rw, long f, long k, const imaging::ImagerFrame& ifr, std::vector<float>& img,
                        std::vector<float>* img2, std::vector<std::string>& paths);
   // One term of a frame's light with no emitter as photons (the photon arrivals; nothing without their sink).
   // image: the term's expected electrons; qe: its light's quantum efficiency -- the list holds photons at the sensor
   // (2026-12-18), the image over qe at single precision.
   void PhotonPixels(RenderWork& rw, long f, const float* image, double flat, uint32_t salt, PhotonSource src,
                     const WavelengthSampler* colour, double qe = 1)
   {
      if (!rw.ps)
         return;
      if (image && qe > 0 && qe != 1)
      {
         const float r = static_cast<float>(1.0 / qe);
         rw.phScaled.resize(rw.n);
         for (size_t i = 0; i < rw.n; ++i)
            rw.phScaled[i] = image[i] * r;
         image = rw.phScaled.data();
      }
      outputs::PhotonPixelTerm(*rw.gt, *rw.ps, rw.W, rw.H, S.t0Sec, S.expSec, rw.phSeed, rw.gtBase, f, image, flat,
                               salt, src, colour);
   }
   bool BeginWorld(BeginWork& bw, std::string& err);
   void BeginGroups(BeginWork& bw);
   bool BeginLight(BeginWork& bw, std::string& err);
   bool BeginBlinkRegimes(BeginWork& bw, std::string& err);
   bool BeginKernelsAndEvents(BeginWork& bw, std::string& err);
   bool BeginBeads(BeginWork& bw, std::string& err);
   void BeginBlinkLists(BeginWork& bw);
   bool BeginPopulations(BeginWork& bw, std::string& err);
   bool BeginWindows(BeginWork& bw, std::string& err);
   bool BeginGroundTruthDyes(BeginWork& bw, std::string& err);
   bool BeginScenes(BeginWork& bw, std::string& err);
   void BeginBackground(BeginWork& bw);
   void BeginSlide(BeginWork& bw);
   bool BeginTestTarget(std::string& err);
   // The group of a structure's state (pre: its pre state), -1 without one.
   int GroupOf(int s, bool pre) const
   {
      for (size_t i = 0; i < groups.size(); ++i)
         if (groups[i].em.structure == s && groups[i].em.pre == pre)
            return static_cast<int>(i);
      return -1;
   }
   // The binned blink regime (spec/ALGORITHM.md "Blink render regimes"): main
   // group gi's frame f renders binned when its ON emitters (overlap-weighted:
   // what the splat would draw) per um^2 of the FOV, or in all, pass the
   // thresholds -- the splat costs per emitter, the binned FFT per FOV area.
   bool BinnedFrame(size_t gi, long f) const
   {
      if (!Opt(groups[gi]).binned.Valid())
         return false;
      double nOn = 0.0;
      for (uint32_t i : blinks.buckets[gi][static_cast<size_t>(f)])
      {
         const BlinkEvent& e = blinks.byGroup[gi][i];
         const double ov = std::min(static_cast<double>(f + 1), e.tEnd) - std::max(static_cast<double>(f), e.tStart);
         if (ov > 0.0)
            nOn += std::min(ov, 1.0);
      }
      // (a window: its own events per its area, the emitter cap scaled to its share of the sensor -- the one switch a
      // window decides for itself, docs/dev/LARGE_RECORDS.md; no window: windowArea = fovArea)
      return nOn / windowArea > S.blinkBinnedDensityPerUm2 || nOn > S.blinkBinnedMaxEmitters * (windowArea / fovArea);
   }
   // Main group gi's blinks of frame f are splatted one by one (neither
   // binned nor mean-field).
   bool SplatFrame(size_t gi, long f) const
   {
      const Group& g = groups[gi];
      return !(!g.regime.mfFrame.empty() && g.regime.mfFrame[static_cast<size_t>(f)]) && !BinnedFrame(gi, f);
   }
   // A structure's blink kinetics on start-sec's clock (no map): the label's, from 0.
   void LabelSegments(int structure, std::vector<BlinkKineticsSegment>& out) const
   {
      photons::LabelSegments(S.labels[static_cast<size_t>(structure)], out);
   }
   // A host's map over a population: the share of its dyes the light reaches, their survival and decay (Survey).
   void Survey(Population& p, double zMin, double zMax);
};

// A population whose expected dyes still in their state (Survey: initial ON, pre state, unbleached) are fewer is not
// queried for windows: about one frame in 10^4 at most would miss one such dye.
constexpr double kWindowAliveMin = 1e-4;
// MapEntries' height bands: adjacent dye planes share a band while their photons per dye (the weights) differ by at
// most kMapBandTol of the largest, in the movie's first, middle and last frames of the span the bands hold for, judged
// on a raster of about kMapRasterUm; at most kMapBands bands (the tolerance doubled until they fit).
// (kMapBandTol, kMapBands, kMapRasterUm, kSurveyStepUm: photons/WeightEntries.h)
// Survey: a raster of this pitch (um) over the query at this many heights.
constexpr int kSurveyHeights = 4;

} // namespace sim
