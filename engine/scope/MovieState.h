// SPDX-License-Identifier: BSD-3-Clause
// The fluorescence movie's private state: its groups, populations, mean-field nodes, the test specimen's chrome and the Impl that owns them with the CPU imager; shared by scope/ScopeMovie.cpp and scope/MovieImager.cpp.
// (2026-12-15, the engine as libraries, phase 5d: out of ScopeMovie.cpp, unchanged; the types left its anonymous
// namespace, as two source files see them now.)
#pragma once

#include "scope/ScopeMovie.h"
#include "detector/CameraPresets.h"
#include "imaging/BeadMovie.h"
#include "outputs/BlinkTruth.h"
#include "outputs/DyeArrivals.h"
#include "outputs/GroundTruth.h"
#include "imaging/SlideImage.h"
#include "photophysics/LightPast.h"
#include "scope/ScopeResolved.h"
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
#include "imaging/Imager.h"
#include "imaging/ImagerSetup.h"
#include "gpu/SplatGpu.h"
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

// A (structure, state) with its PSF and detected photons per frame.
struct Group
{
   // What it emits (photons/Emission.h): the structure and state, the detected light's PSF wavelength, the detected
   // photons per frame, the state's excitation rate and lifetime, its excitation per laser line.
   photons::EmitterGroup em;
   size_t index = 0;   // its place in the movie's groups: its optics are the imager's (GroupOptics)
   // The photon arrivals (PhotonArrivals.h): the state's detected spectrum (a photon's wavelength).
   WavelengthSampler colour;
   // The blink mean-field regime (main groups of a blinking label; photons/States.h).
   photons::BlinkRegime regime;
};

// A group's image formation (the movie's CPU imager holds one per group): its PSF kernel, the blinks' kernel, the
// Gaussian's width, the binned blink renderer.
struct GroupOptics
{
   PsfKernelCache kernel;  // !valid: the Gaussian of sigmaPx
   // kernel with the halo cut (psf-halo-cut): the blinks' splats. The
   // continuous populations keep kernel (spec/ALGORITHM.md "PSF halo cut").
   PsfKernelCache blinkKernel;
   double sigmaPx = 1;
   // The binned blink regime's grid and kernel spectra (main groups).
   BinnedBlinkRenderer binned;
};

// The mean-field image of a population: its scene, the scene's spec at the spec's focus and its images.
struct MeanFieldNode
{
   MeanFieldSlot* slot = nullptr;
   PlaneConvolutionSpec ws;
   // A structured pattern stepping with the frame: the node's pattern state (Impl::StateOf; one node per state the
   // movie's frames take, its scene under that state's plane factor), the scene's focus, and wb0 in its basis.
   long patternState = 0;
   double sceneZ = 0;
   PlaneConvolution::DecayAnchor anchor;
   bool anchored = false;
   std::vector<float> image;                       // W x H photons per (photon per dye), at the spec's z
   std::map<double, std::vector<float>> imageAt;   // ... at other z (a host's z sequence)
   // Drift: the mean-field images (with spectra) at the focus-grid foci, by world focus; a weighted scene's basis at
   // each anchored at driftAnchor (the weights of the frame that set it).
   std::map<double, PlaneImages> driftImages;
   std::vector<float> driftAnchor;
   bool driftAnchored = false;
   // The scene's basis serial after it was anchored at driftAnchor (0: not yet): a new focus takes that basis' images.
   unsigned long long driftBasisSerial = 0;
   bool deferred = false;   // a weighted scene's images left to the GPU host (BuildMeanField)
   // A stepping pattern's state drawn in fewer of the movie's frames than a bleach basis has images: each of its frames
   // made alone at its own weights (PlaneConvolution::RenderExact; BuildMeanFieldNode).
   bool perFrame = false;
   // A live frame of a stepping pattern's state: PlaneConvolution::RenderFrameProgressive (BuildMeanFieldNode).
   bool progressive = false;
   // AnchorMeanField: the scene's images go to the FOV shifted by these (grid cells).
   bool shifted = false;
   double shiftX = 0, shiftY = 0;
};

// A continuous population (WideField dyes, a PALM pre state, the dSTORM
// initial ON): mean-field or per dye per frame.
struct Population
{
   int structure = 0, state = 0;
   size_t group = 0;
   long nZ = 0, nSlab = 0;
   bool meanFieldAt0 = false, needWindows = false;
   // A host's map (Survey): the survival at frame 0 averaged over the places the light reaches, and the decay rate
   // averaged with the survival as its weight (the mean-field switch: meanSurvival exp(-surveyRate t)).
   photons::Survival survival;
   // Its kinetics and photons per dye (photons/States.h): the rates, under a map the weight entries and their
   // photons, a blink population's kinetics on its clock, the light its dyes read.
   photons::PopulationKinetics kin;
   std::vector<BlinkEvent> wins;
   size_t index = 0;   // its place in the movie's populations: its images are the imager's (PopulationImages)
   long meanFieldFrames = 0, perDyeFrames = 0;
};

// A population's image formation (the movie's CPU imager holds one per population): its mean-field scenes and the
// per-dye path's running image.
struct PopulationImages
{
   // Its mean-field image (meanFieldAt0): one node.
   std::vector<MeanFieldNode> mf;
   bool mfBuilt = false;
   std::vector<double> acc;         // the running image of the per-dye path
   long accFrame = -1;
   double accZ = 0;                 // the z the running image was made at
   double accDx = 0, accDy = 0;     // ... and the sample drift (px)
};

// The test specimen's chrome (specimen 4, its target unlabelled): per TetraSpeck component one mean-field image of the
// chrome's equivalent dyes (the core's ISC_DENSITY_TT_CHROME), the same every frame: the chrome neither blinks nor
// bleaches. Under a pattern that steps (SIM) one image per pattern state the movie's frames take, under the state's
// light (2026-11-30; it was the cycle mean, every frame alike). Its scenes are the movie cache's mean-field slots
// kTtSlot0 - (c x kPatternSlots + the state's slot).
struct TtMovie
{
   struct Comp
   {
      SlideComponent c;
      std::vector<std::vector<float>> imgs;   // per state (states[j]): detected photons per pixel per frame
   };
   std::vector<Comp> comps;
   std::vector<long> states;                  // -1: one image under the cycle mean (no stepping pattern)
   double sec = 0;
   long dyes = 0;
};
constexpr int kTtSlot0 = -1000;

// The pattern states' mean-field slots per population (MovieCache::meanField): a frame's slot by its pattern state,
// states beyond this many sharing (a phase drift: every frame its own state; a slot a state takes over rebuilds).
constexpr int kPatternSlots = 64;
// The slide's fringes kept per movie (SlideMovie::fringes; the least recently used beyond them made again on use).
constexpr size_t kSlideFringeStates = 32;

// ---- the fluorescence movie (JS fluorescence.js renderFluorescenceMovie) ----
struct FluorescenceMovie::Impl
{
   ScopeSpec spec;
   ScopeSetup S;
   scope::ContextState& ctx;   // the state of the context this movie runs in
   MovieCache& cache;
   std::unique_lock<std::mutex> lock;
   std::vector<Group> groups;
   // The blinks (sample/SampleForms.h): per group in the query's order, their frame buckets, and the count of those
   // of structures with a main group (2026-11-20: their list was a second copy of byGroup's, ~90 bytes a blink).
   sample::EmitterBlocks blinks;
   std::vector<Population> pops;
   bool anyBlinks = false;
   double imagerPerFrame = 0, bg = 0, fovArea = 0, zStage = 0;
   double windowArea = 0;   // the rows rendered (a window's; = fovArea without one)
   // Image formation on the CPU (imaging/Imager.h): a frame's light terms, each added into the frame's image; the
   // movie calls them in the frame's summation order. It owns what only image formation reads: the beads, the slide,
   // the test specimen's chrome, the background maps and the pinhole passes. (Phase 5c: the bodies are Render's
   // blocks; the groups' kernels and the populations' scenes and running images follow in 5d / 5e.)
   struct CpuImager final : imaging::Imager
   {
      Impl& m;
      explicit CpuImager(Impl& impl) : m(impl) {}
      std::unique_ptr<FiducialMovie> fid;   // the beads (none: nullptr)
      std::unique_ptr<SlideMovie> slide;    // the fluorescent slide (none: nullptr)
      std::unique_ptr<TtMovie> tt;          // the test specimen's chrome (none: nullptr)
      std::vector<PinholePass> pinPass;     // the CSLM pinhole: per group
      std::vector<GroupOptics> groups;      // per group (Group::index)
      std::vector<PopulationImages> pops;   // per population (Population::index)
      std::vector<float> bgMap;             // a shaped excitation's background per pixel (empty: m.bg)
      std::map<long, std::vector<float>> bgStates;   // ... per pattern state (BgMapFor)
      // A Render call's settings: the host's options, its illumination field over the blinks and the background
      // (shaped), a host that splats the blinks itself (popsOnly), the splats' extras.
      const FluorescenceFrameOptions* opt = nullptr;
      bool shaped = false, popsOnly = false;
      RenderExtras into, blinkInto;
      imaging::ImagerSetup setup;   // what scope resolved from the spec (Impl::ResolveImagerSetup)
      // Begin: every group's PSF kernel (through the pinhole under one), the splat's sums and halo cut for a group
      // that splats blinks, the pinhole passes; false with psfErr when a kernel cannot be made.
      bool GroupKernels(bool phDyes, std::string& psfErr);
      void Start(const FluorescenceFrameOptions& o);
      void Background(const imaging::ImagerFrame& fr, std::vector<float>& img) override;
      void Blinks(const imaging::ImagerFrame& fr, size_t group, const std::vector<BlinkEvent>& events, bool binned,
                  std::vector<float>& img) override;
      imaging::Drawn Continuous(const imaging::ImagerFrame& fr, size_t population, std::vector<float>& img,
                                std::vector<float>* img2) override;
      void Beads(const imaging::ImagerFrame& fr, std::vector<float>& img) override;
      void Slide(const imaging::ImagerFrame& fr, std::vector<float>& img) override;
      void TestTarget(const imaging::ImagerFrame& fr, std::vector<float>& img) override;
      void PinholeSweep(const imaging::ImagerFrame& fr, std::vector<float>& img, std::vector<float>* img2) override;
   };
   CpuImager imager{ *this };
   GroupOptics& Opt(const Group& g) { return imager.groups[g.index]; }
   const GroupOptics& Opt(const Group& g) const { return imager.groups[g.index]; }
   PopulationImages& Img(const Population& p) { return imager.pops[p.index]; }
   const PopulationImages& Img(const Population& p) const { return imager.pops[p.index]; }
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
   // A population's mean-field node of frame f.
   size_t NodeOf(const Population& p, long f) const
   {
      if (Img(p).mf.size() <= 1)
         return 0;
      const long st = light.StateOf(f);
      for (size_t j = 0; j < Img(p).mf.size(); ++j)
         if (Img(p).mf[j].patternState == st)
            return j;
      return 0;
   }
   // The background map of frame f: the excitation's (a varying pattern: the imager part, and the flat background x
   // the frame's pattern on the coverslip, memoized per state).
   std::vector<float> bgIm;
   const std::vector<float>& BgMapFor(long f)
   {
      if (!light.Varies() || imager.bgMap.empty())
         return imager.bgMap;
      const long st = light.StateOf(f);
      auto it = imager.bgStates.find(st);
      if (it != imager.bgStates.end())
         return it->second;
      if (imager.bgStates.size() > static_cast<size_t>(kPatternSlots) + 64)
         imager.bgStates.clear();
      const Excitation& ex = light.Of(st);
      const double um = S.p.pixelSizeNm / 1000.0;
      const ExcitationShares sh = { { ex.Spec().lambdaRefNm, 1.0 } };
      std::vector<float>& out = imager.bgStates[st];
      out.resize(imager.bgMap.size());
      // Rows on threads (each its own slot; the same values): a CSLM frame's light is a sum over its sweeps per pixel.
      ParallelFor(S.H, [&](unsigned y) {
         for (unsigned x = 0; x < S.W; ++x)
         {
            const size_t k = static_cast<size_t>(y) * S.W + x;
            out[k] = static_cast<float>(bgIm[k] + S.p.backgroundPhotons * ex.At(x * um - light.AxisX(), y * um - light.AxisY(), 0.0, sh));
         }
      });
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

   bool IsMeanField(const Population& p, long f) const
   {
      const double P = p.survival.surveyed ? p.survival.meanSurvival * std::exp(-p.survival.surveyRate * ((f + 0.5) * S.expSec))
                                  : std::exp(-p.kin.lambda * (S.t0Sec + (f + 0.5) * S.expSec));
      return p.nSlab * P / fovArea > S.meanFieldDensityPerUm2 || p.survival.nZLit * P > S.meanFieldMaxEmitters;
   }
   // ---- Begin's steps (ScopeMovie.cpp), in Begin's order ----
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
      std::vector<std::vector<BlinkEvent>> fe;
      std::vector<long> frameBlinks;
      std::vector<char> frameBinned, frameMf;
      long blinks = 0, binnedFrames = 0;
      GroundTruth* gt = nullptr;
      std::vector<std::vector<std::vector<BlinkEvent>>> gtEv;
      std::vector<std::vector<char>> gtBin;
      std::vector<int> gtLabel;
      std::vector<std::vector<float>> gtOther, gtScratch;
      // A bead's footprint, kept while the focus and drift stay (its halo reaches across the camera).
      struct GtBeadFp { double zf = std::numeric_limits<double>::quiet_NaN(), dx = 0, dy = 0; SparseFootprint fp; };
      std::vector<std::vector<GtBeadFp>> gtBeadFp;
      long gtBase = 0;
      size_t gtEmFrom = 0;
      PhotonSink* ps = nullptr;
      uint32_t phSeed = 0;
      std::vector<std::vector<float>> phBg;
      std::vector<float> phTerm;
      SplatGpuHost* gpuSplat = nullptr;
      std::vector<int> gpuKernelOf;
      std::vector<std::vector<GpuSplatEmitter>> gpuEms;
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
   void RenderGpuSplatSetup(RenderWork& rw);
   void CpuSplatGpuGroups(RenderWork& rw, long f0, long k);
   void FrameBlinks(RenderWork& rw, long f0, unsigned k);
   void BatchLight(long f0, long nb);
   bool BatchNoise(RenderWork& rw, long f0, long nb);
   bool BatchHandOver(RenderWork& rw, long f0, long nb, bool batchAdu, const std::vector<std::vector<std::string>>& paths);
   void FrameGroundTruth(RenderWork& rw, long f, long k, double zf);
   void FrameContinuous(RenderWork& rw, long f, long k, const imaging::ImagerFrame& ifr, std::vector<float>& img,
                        std::vector<float>* img2, std::vector<std::string>& paths);
   // One term of a frame's light with no emitter as photons (the photon arrivals; nothing without their sink).
   void PhotonPixels(RenderWork& rw, long f, const float* image, double flat, uint32_t salt, PhotonSource src,
                     const WavelengthSampler* colour)
   {
      if (rw.ps)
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
   bool BuildMeanField(Population& p, std::string& err);
   bool BuildMeanFieldNode(Population& p, size_t ni, std::string& err);
   bool BuildTestTarget(std::string& err);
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
   // A weighted blink population's photons per dye in frame f, per weight entry its dye cells read (p.used; the
   // others 0), in chunks on the pool (consecutive entries with the same clock share the value).
   void BlinkWeights(const Population& p, long f, std::vector<float>& wb) const
   {
      photons::BlinkEntryWeights(states, *p.kin.ent, p.structure, p.kin.mode, p.kin.rate, p.kin.used, f, wb);
   }
   // ... and its frame f at stage z into img (+=): the scene refocused if z
   // moved, rendered with the frame's weights.
   void BlinkWeightedFrame(Population& p, long f, double z, std::vector<float>& img, std::vector<float>* img2 = nullptr)
   {
      if (Img(p).mf.empty())
         return;
      MeanFieldNode& nd = Img(p).mf[NodeOf(p, f)];
      if (z != nd.sceneZ)
      {
         PlaneConvolutionSpec ws = nd.ws;
         ws.focusWorldUm = ws.slabCentreUm = S.q.zRefUm + z;
         const double um = S.p.pixelSizeNm / 1000.0;
         const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
         std::string err;
         nd.slot->scene.SetDeferImages(false);
         if (!nd.slot->scene.Update(cache.source, ill, ws, *nd.slot->psf, err))
            return;
         nd.sceneZ = z;
         nd.slot->scene.UsedWeights(p.kin.used);   // (the slab moved with the focus)
      }
      std::vector<float> wb, frame(static_cast<size_t>(S.W) * S.H, 0.0f);
      BlinkWeights(p, f, wb);
      if (nd.shifted)
         nd.slot->scene.RenderFrameShifted(wb, nd.shiftX, nd.shiftY, frame);
      else
         nd.slot->scene.RenderFrame(wb, frame);
      for (size_t i = 0; i < img.size(); ++i)
         img[i] += frame[i];
      if (img2)
         for (size_t i = 0; i < img2->size(); ++i)
            (*img2)[i] += frame[i];
   }
   // A weighted rate population with rates (its decay not the same everywhere): its frame f at stage z into img (+=),
   // each entry f exposures later at its own decay rate (wb0 exp(-rate f exposure)), from the scene's basis (refocused
   // if z moved).
   void RateWeightedFrame(Population& p, long f, double z, std::vector<float>& img, std::vector<float>* img2 = nullptr)
   {
      if (Img(p).mf.empty() || !p.kin.rates || p.kin.rates->size() != p.kin.wb0.size())
         return;
      MeanFieldNode& nd = Img(p).mf[NodeOf(p, f)];
      if (f == 0 && z == nd.sceneZ)
      {
         for (size_t i = 0; i < img.size(); ++i)
            img[i] += nd.image[i];
         if (img2)
            for (size_t i = 0; i < img2->size(); ++i)
               (*img2)[i] += nd.image[i];
         return;
      }
      const auto tR = TimingClock::now();
      if (z != nd.sceneZ)
      {
         PlaneConvolutionSpec ws = nd.ws;
         ws.focusWorldUm = ws.slabCentreUm = S.q.zRefUm + z;
         const double um = S.p.pixelSizeNm / 1000.0;
         const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
         std::string err;
         nd.slot->scene.SetDeferImages(false);
         if (!nd.slot->scene.Update(cache.source, ill, ws, *nd.slot->psf, err))
            return;
         nd.sceneZ = z;
      }
      const std::vector<float>& rate = *p.kin.rates;
      const double k = f * S.expSec;
      std::vector<float> frame(static_cast<size_t>(S.W) * S.H, 0.0f);
      // (The basis' coefficients at the decay, without a pass over the weights; else the weights.)
      if (!(nd.anchored && nd.slot->scene.RenderDecayed(nd.anchor, k, nd.shifted, nd.shiftX, nd.shiftY, frame)))
      {
         std::vector<float> wb(p.kin.wb0.size());
         for (size_t i = 0; i < wb.size(); ++i)
            wb[i] = p.kin.wb0[i] == 0.0f || k == 0.0 ? p.kin.wb0[i] : static_cast<float>(p.kin.wb0[i] * std::exp(-k * rate[i]));
         if (nd.shifted)
            nd.slot->scene.RenderFrameShifted(wb, nd.shiftX, nd.shiftY, frame);
         else if (nd.perFrame)
            nd.slot->scene.RenderExact(wb, frame);
         else
            nd.slot->scene.RenderFrame(wb, frame);
      }
      for (size_t i = 0; i < img.size(); ++i)
         img[i] += frame[i];
      if (img2)
         for (size_t i = 0; i < img2->size(); ++i)
            (*img2)[i] += frame[i];
      TimingLog("fl.mean-field-rate-frame", TimingSince(tR));
   }
   void TakeImage(Population& p, size_t j);
   // Weighted (clock) mean-field: frame 0's photons of the scene's grid (node j's).
   void WeightedImage(Population& p, size_t j, std::vector<float>& img);
   // The mean-field image at another stage z (refocused scene; cached).
   const std::vector<float>& ImageAt(Population& p, size_t j, double z);
   // An unweighted population's photons per dye in frame f (a blink population: on its clock at the FOV centre).
   double FramePhotons(const Population& p, long f) const;
   void AdvanceAcc(Population& p, long f, double z, double dxPx = 0.0, double dyPx = 0.0);
   // Drift: the mean-field image of frame f (stage z, drift d) into img (+=):
   // the scene's images at the two focus-grid foci around z - dz, their
   // spectra interpolated and shifted by d (photons per (photon per dye); a
   // weighted population: frame 0's photons, with rates each entry decayed to
   // frame f on the bleach basis -- every focus's images anchored alike).
   void DriftMeanField(Population& p, size_t j, long f, double z, const DriftNm& d, std::vector<float>& img);
   // Its parts' seconds over a movie (phases fl.drift.weights / .images / .coefficients / .shift).
   double driftSecWeights = 0, driftSecImages = 0, driftSecCoef = 0, driftSecShift = 0;
   DriftFocusGrid driftGrid;
};

// A population whose expected dyes still in their state (Survey: initial ON, pre state, unbleached) are fewer is not
// queried for windows: about one frame in 10^4 at most would miss one such dye.
constexpr double kWindowAliveMin = 1e-4;
// A rate population's bleach basis holds this long (s) before it is rebuilt (its Chebyshev terms,
// PlaneConvolution::SetWeightRates: few under a slow bleach; every term is an image to make at each refocus).
constexpr double kBasisSpanSec = 4.0;
// A live frame of a stepping pattern's state (MeanFieldNode::progressive): its basis and its map entries' window hold
// this long (2026-11-11). Each state's next basis is made a part per frame ahead of its window (RenderFrameProgressive,
// PrepareNext), so a longer window is fewer parts to make; at 4 s, under a map that changes with height, the 9 states
// were making their next bases all the time (SIM2D WideField 256 px, native one thread: 700 ms a frame against 270 ms
// before), at 20 s 112 ms (steady 40 ms), at 40 s fewer still but its bands, judged over 80 s, moved the frames by
// 0.3 % rms from the 4 s ones (20 s: within the bands' 1 %).
constexpr double kLiveStateSpanSec = 20.0;
// ... and holds its frames to this fraction of the weights (PlaneConvolution::SetBasisTolerance; 2026-11-29, the user's
// choice: 0.01 % instead of 0.0001 %, 5 Chebyshev images per state and window instead of 7 at tau ~1.4 -- the images
// a live SIM view keeps making, ~60 of every 100 frames).
constexpr double kLiveStateBasisTol = 1e-4;
// Under TIRF a mean-field dye plane is at most the light's decay depth / this thick (BuildMeanFieldNode).
constexpr double kTirfPlanesPerDecay = 6.0;
// A stepping pattern's state scene makes no bleach basis for a movie that draws it in fewer frames than this (each such
// frame one image at its own weights, PlaneConvolution::RenderExact): a basis is ~12 images (the Chebyshev terms of a
// 4 s span; 2026-11-03: a 20-frame SIM2D Record of a WideField label made 9 of them, 108 images of 149 plane FFTs
// each, 20 s in the viewer's worker, where its 20 frames need 20 images).
constexpr long kStateBasisImages = 12;
// The pivot's index in Impl::exciteKey (the plane factor's key zeroes it for a beam that is not tilted).
constexpr size_t kExciteKeyPivot = 7;
// MapEntries' height bands: adjacent dye planes share a band while their photons per dye (the weights) differ by at
// most kMapBandTol of the largest, in the movie's first, middle and last frames of the span the bands hold for, judged
// on a raster of about kMapRasterUm; at most kMapBands bands (the tolerance doubled until they fit).
// (kMapBandTol, kMapBands, kMapRasterUm, kSurveyStepUm: photons/WeightEntries.h)
// Survey: a raster of this pitch (um) over the query at this many heights.
constexpr int kSurveyHeights = 4;

} // namespace sim
