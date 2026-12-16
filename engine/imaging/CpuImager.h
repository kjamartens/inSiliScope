// SPDX-License-Identifier: BSD-3-Clause
// Image formation on the CPU: a movie's groups and populations as kernels, mean-field scenes and running images, and a frame's light terms.
#pragma once

#include "base/MemoryReport.h"
#include "base/Parallel.h"
#include "base/Timing.h"
#include "catalog/Spectra.h"
#include "imaging/BackgroundMap.h"
#include "imaging/BeadMovie.h"
#include "imaging/BinnedBlinks.h"
#include "imaging/EmitterSplat.h"
#include "imaging/Imager.h"
#include "imaging/ImagerSetup.h"
#include "imaging/KernelSplat.h"
#include "imaging/PinholeKernel.h"
#include "imaging/PlaneConvolution.h"
#include "imaging/PlaneImages.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/SceneStore.h"
#include "imaging/SlideImage.h"
#include "imaging/UnitSplat.h"
#include "lightfield/Excitation.h"
#include "lightfield/Illumination.h"
#include "lightfield/LightField.h"
#include "lightfield/ScanSpot.h"
#include "motion/Drift.h"
#include "photons/ClockMapView.h"
#include "photons/Emission.h"
#include "photons/LabelPhysics.h"
#include "photons/PopulationClock.h"
#include "photons/Populations.h"
#include "photons/SlideEmission.h"
#include "photons/States.h"
#include "photons/WeightEntries.h"
#include "photophysics/BlinkExpectation.h"
#include "photophysics/LightPast.h"
#include "sample/Sample.h"
#include "sample/SampleForms.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace sim {

using photons::Group;
using photons::Population;

// A group's image formation (the CPU imager holds one per group): its PSF kernel, the blinks' kernel, the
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

// A population's image formation (the CPU imager holds one per population): its mean-field scenes and the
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
namespace imaging {

// A render's options from its host: an illumination field over the blinks and the background (W x H, else none), a
// scale of the background per frame (empty: 1), a host that splats the blinks itself and takes photons.
struct ImagerOptions
{
   const std::vector<float>* illumField = nullptr;
   std::function<double(long f)> backgroundScale;
   bool populationsOnly = false, hostPhotons = false;
};

// The movie's setup as image formation reads it (references into the host's; the names are the host's): the pixel
// and the flat background, the sample query (the FOV in the world), the field and its window of the sensor, the
// frames, drift and labels, the test specimen's components, the regime thresholds.
struct SceneView
{
   struct P
   {
      const double& pixelSizeNm;
      const double& backgroundPhotons;
   };
   P p;
   const SampleQuery& q;
   const unsigned& W;
   const unsigned& H;
   const unsigned& sensorH;
   const unsigned& rowY0;
   const bool& window;
   const long& N;
   const double& expSec;
   const double& t0Sec;
   const long& frame0;
   const bool& freshBasis;
   const bool& driftOn;
   const std::vector<DriftNm>& drift;
   const std::vector<LabelPhysics>& labels;
   const std::vector<SlideComponent>& ttComps;
   const double& blinkMinPhotons;
   const double& meanFieldDensityPerUm2;
   const double& meanFieldMaxEmitters;
};

// What the imager reads and writes of its host (the movie), by reference: the setup, the world's scenes and sample,
// the groups and populations, the light and the clock map, the memos and switches of the host's context, and the
// movie's own numbers (stage height, flat background, areas, modes).
struct CpuImagerHost
{
   SceneView S;
   SceneStore& cache;
   SampleSource& source;
   std::vector<Group>& groups;
   std::vector<Population>& pops;
   lightfield::LightField& light;
   photons::States& states;
   PinholeMemo& pinholeMemo;
   std::atomic<bool>& liveAsyncBasis;
   double& zStage;
   double& bg;
   double& fovArea;
   bool& lightShaped;   // a shaped excitation (not Uniform)
   bool& pinhole;       // a CSLM pinhole
   std::vector<double>& exciteKey;
   bool& gtNoImages;
   bool& gpuMode;
   PlaneAccelerator*& accel;
   bool& carry;         // running images carried from movie to movie (a live host)
   bool& anchor;        // mean-field scenes kept at an anchor, their images shifted
};

// Image formation on the CPU (imaging/Imager.h): a frame's light terms, each added into the frame's image; the host
// calls them in the frame's summation order. It owns what only image formation reads: the beads, the slide, the test
// specimen's chrome, the groups' kernels, the populations' scenes and running images, the background maps, the
// pinhole passes.
struct CpuImager final : Imager, CpuImagerHost
{
   explicit CpuImager(const CpuImagerHost& h) : CpuImagerHost(h) {}
   std::unique_ptr<FiducialMovie> fid;   // the beads (none: nullptr)
   std::unique_ptr<SlideMovie> slide;    // the fluorescent slide (none: nullptr)
   std::unique_ptr<TtMovie> tt;          // the test specimen's chrome (none: nullptr)
   std::vector<PinholePass> pinPass;     // the CSLM pinhole: per group
   std::vector<GroupOptics> optics;      // per group (Group::index)
   std::vector<PopulationImages> images; // per population (Population::index)
   std::vector<float> bgMap;             // a shaped excitation's background per pixel (empty: bg)
   std::map<long, std::vector<float>> bgStates;   // ... per pattern state (BgMapFor)
   // A render's settings: the host's options, its illumination field over the blinks and the background (shaped), a
   // host that splats the blinks itself (popsOnly), the splats' extras.
   ImagerOptions opt;
   bool shaped = false, popsOnly = false;
   RenderExtras into, blinkInto;
   ImagerSetup setup;   // what the host resolved from its settings
   GroupOptics& Opt(const Group& g) { return optics[g.index]; }
   const GroupOptics& Opt(const Group& g) const { return optics[g.index]; }
   PopulationImages& Img(const Population& p) { return images[p.index]; }
   const PopulationImages& Img(const Population& p) const { return images[p.index]; }
   // Before the frames: every group's PSF kernel (through the pinhole under one), the splat's sums and halo cut for a
   // group that splats blinks, the pinhole passes; false with psfErr when a kernel cannot be made.
   bool GroupKernels(bool phDyes, std::string& psfErr);
   void Start(const ImagerOptions& o);
   void Background(const ImagerFrame& fr, std::vector<float>& img) override;
   void Blinks(const ImagerFrame& fr, size_t group, const std::vector<BlinkEvent>& events, bool binned,
               std::vector<float>& img) override;
   Drawn Continuous(const ImagerFrame& fr, size_t population, std::vector<float>& img, std::vector<float>* img2) override;
   void Beads(const ImagerFrame& fr, std::vector<float>& img) override;
   void Slide(const ImagerFrame& fr, std::vector<float>& img) override;
   void TestTarget(const ImagerFrame& fr, std::vector<float>& img) override;
   void PinholeSweep(const ImagerFrame& fr, std::vector<float>& img, std::vector<float>* img2) override;
   // The mean-field scenes of a population (one node per pattern state its frames take), of one node, and of the
   // test specimen's chrome.
   bool BuildMeanField(Population& p, std::string& err);
   bool BuildMeanFieldNode(Population& p, size_t ni, std::string& err);
   bool BuildTestTarget(std::string& err);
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
      if (!light.Varies() || bgMap.empty())
         return bgMap;
      const long st = light.StateOf(f);
      auto it = bgStates.find(st);
      if (it != bgStates.end())
         return it->second;
      if (bgStates.size() > static_cast<size_t>(kPatternSlots) + 64)
         bgStates.clear();
      const Excitation& ex = light.Of(st);
      const double um = S.p.pixelSizeNm / 1000.0;
      const ExcitationShares sh = { { ex.Spec().lambdaRefNm, 1.0 } };
      std::vector<float>& out = bgStates[st];
      out.resize(bgMap.size());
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
   bool IsMeanField(const Population& p, long f) const
   {
      const double P = p.survival.surveyed ? p.survival.meanSurvival * std::exp(-p.survival.surveyRate * ((f + 0.5) * S.expSec))
                                  : std::exp(-p.kin.lambda * (S.t0Sec + (f + 0.5) * S.expSec));
      return p.nSlab * P / fovArea > S.meanFieldDensityPerUm2 || p.survival.nZLit * P > S.meanFieldMaxEmitters;
   }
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
         if (!nd.slot->scene.Update(source, ill, ws, *nd.slot->psf, err))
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
         if (!nd.slot->scene.Update(source, ill, ws, *nd.slot->psf, err))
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

} // namespace imaging
} // namespace sim
