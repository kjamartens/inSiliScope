// SPDX-License-Identifier: BSD-3-Clause
// The fluorescence movie's image formation on the CPU: the mean-field scenes of its populations and of the test specimen, their images at a focus and under drift, the per-dye running images, and the imager's light terms of a frame (imaging/Imager.h).
// (2026-12-15, the engine as libraries, phase 5d: out of ScopeMovie.cpp, the functions unchanged. It stays in
// engine/scope while it uses the movie cache and its mean-field slots; down into imaging in 5e.)
#include "scope/MovieState.h"

namespace sim {

namespace {

// One unit-photon emitter (sign +1 or -1) into img at its plane (JS splatUnit).
void SplatUnit(std::vector<double>& img, unsigned W, unsigned H, const BlinkEvent& e, const GroupOptics& g, double zStage,
               double pixelNm, double sign, double dxPx = 0.0, double dyPx = 0.0)
{
   if (e.excite != 1.0)
   {
      sign *= e.excite;
      if (sign == 0.0)
         return;
   }
   const double xPx = e.xUm * 1000.0 / pixelNm + dxPx, yPx = e.yUm * 1000.0 / pixelNm + dyPx;
   if (!g.kernel.valid)
   {
      GaussianUnitInto(img, W, H, xPx, yPx, g.sigmaPx, sign);
      return;
   }
   SplatPlan plan;
   if (PlanSplat(g.kernel, g.kernel.NearestZIndex(e.zNm / 1000.0 - zStage), xPx, yPx, 1.0, g.kernel.interpMode, plan))
      SplatUnitInto(img, W, H, g.kernel, plan, sign);
}

} // namespace

// A population's weight entries under map m on its scene's grid gr (MapEntries; memoized in the slot per map, grid and
// population): on the structure's map lattice over the grid and one node beyond (slot.cellMap, per grid and lattice:
// each grid cell's stencil between them) and, when the map changes with height, the dye planes' heights in bands.
static std::shared_ptr<const MapEntries> MapEntriesFor(const ClockMapView& m, const Population& p,
                                                       const DensityGridSpec& gr, MeanFieldSlot& slot, double t0Sec,
                                                       double spanSec, double expSec, MovieCache* shared = nullptr,
                                                       bool store = true)
{
   const photons::EntryLattice lat = photons::LatticeOf(m, p.structure, gr);
   if (lat.geom != slot.tileGeom || !slot.cellMap)
   {
      slot.cellMap = photons::CellMapOf(lat, gr);
      slot.tileGeom = lat.geom;
      slot.ent.reset();
   }
   photons::EntryWindow win = photons::EntryKey(m, lat, gr, p.structure, p.state, p.kin, t0Sec, spanSec, expSec);
   std::vector<double>& key = win.key;
   if (slot.ent && key == slot.entKey)
   {
      TimingLog("fl.mean-field-entries-reused", 0.0);
      return slot.ent;
   }
   if (shared)
      for (auto& kv : shared->sharedEntries)
         if (kv.first == key)
         {
            TimingLog("fl.mean-field-entries-shared", 0.0);
            if (store)
            {
               slot.entKey = key;
               slot.ent = kv.second;
            }
            return kv.second;
         }
   const std::shared_ptr<MapEntries> E = photons::MakeMapEntries(m, lat, gr, p.structure, p.state, p.kin, win, spanSec, expSec);
   if (shared)
   {
      constexpr size_t kSharedEntries = 4;
      shared->sharedEntries.emplace_back(key, E);
      if (shared->sharedEntries.size() > kSharedEntries)
         shared->sharedEntries.erase(shared->sharedEntries.begin());
   }
   if (store)
   {
      slot.entKey.swap(key);
      slot.ent = E;
   }
   return E;
}

// The mean-field image of the population's structure (JS meanFieldImage):
// every fluorescent dye with weight 1 on the world-anchored grid, convolved
// with the group's PSF, binned: photons per (photon per dye). Uniform
// illumination over the FOV and its 2 um margin (as the per-dye path's
// query rect). In GPU mode the images are left to SetImages /
// ComputeCpuImages.
bool FluorescenceMovie::Impl::BuildMeanField(Population& p, std::string& err)
{
   // One node per pattern state the movie's frames take (one without a varying pattern): each its own scene under
   // that state's plane factor, so a state's plane spectra and bleach basis stay cached while the pattern steps.
   Img(p).mfBuilt = true;
   const std::vector<long> states = p.kin.meanLight ? std::vector<long>{ -1 } : light.States();
   Img(p).mf.assign(states.size(), MeanFieldNode());
   for (size_t j = 0; j < states.size(); ++j)
   {
      Img(p).mf[j].patternState = states[j];
      if (!BuildMeanFieldNode(p, j, err))
         return false;
   }
   // The population's slots no state of the pattern now takes (2026-10-31): a pattern's states after it was switched
   // off, or beyond a pattern with fewer states (a phase drift's may take any slot: kept). Freed after the build, so
   // the new scenes could share their kernel spectra and dye tiles first.
   if (!light.DriftsPhase())
   {
      const int base = (p.structure * 4 + p.state) * kPatternSlots;
      const long keep = light.Varies() && !p.kin.meanLight ? light.Period() : 1;
      for (int k = static_cast<int>(std::min<long>(keep, kPatternSlots)); k < kPatternSlots; ++k)
      {
         auto it = cache.meanField.find(base + k);
         if (it != cache.meanField.end())
            cache.meanField.erase(it);
      }
   }
   return true;
}

// The test specimen's chrome: per component a scene of the equivalent dyes (persistent, unit dose and collection: camera
// photons per photon per dye) through the PSF at the component's wavelength, under the excitation's shape (a stepping
// pattern: each state's light, one scene per state; else the cycle mean), times the component's photons per equivalent
// dye per frame.
bool FluorescenceMovie::Impl::BuildTestTarget(std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const double um = S.p.pixelSizeNm / 1000.0;
   const auto t0 = TimingClock::now();
   std::unique_ptr<TtMovie> T(new TtMovie());
   T->states = light.Varies() ? light.States() : std::vector<long>{ -1 };
   std::set<int> used;
   for (size_t ci = 0; ci < S.ttComps.size(); ++ci)
   {
   const SlideComponent& c = S.ttComps[ci];
   TtMovie::Comp C;
   C.c = c;
   for (const long stateIdx : T->states)
   {
      const int slotKey = kTtSlot0 - (static_cast<int>(ci) * kPatternSlots + (stateIdx < 0 ? 0 : static_cast<int>(stateIdx % kPatternSlots)));
      used.insert(slotKey);
      std::unique_ptr<MeanFieldSlot>& slotPtr = cache.meanField[slotKey];
      if (!slotPtr)
      {
         slotPtr.reset(new MeanFieldSlot());
         slotPtr->scene.SetBackground(cache.background);
      }
      MeanFieldSlot& slot = *slotPtr;
      PlaneConvolutionSpec ws;
      ws.originXUm = S.q.originXUm;
      ws.originYUm = S.q.originYUm;
      ws.width = S.W;
      ws.height = S.H;
      ws.pixelUm = um;
      ws.focusWorldUm = S.q.zCullCentreUm;
      ws.slabCentreUm = S.q.zCullCentreUm;
      ws.slabHalfUm = S.q.zHalfRangeUm;
      ws.grid.upscale = static_cast<int>(std::min(4.0, std::max(1.0, O("wf-upscale"))));
      ws.grid.zPlaneNm = std::min(500.0, std::max(5.0, O("wf-plane-nm")));
      ws.marginUm = 2.0;
      ws.kernelCapUm = std::max(0.1, O("wf-kernel-um"));
      ws.eta = 1.0;
      ws.exposureSec = S.expSec;
      ws.unitDose = 1.0;
      ws.bleachingMask = 0;
      ws.persistentMask = ISC_DENSITY_TT_CHROME;
      ws.worldVersion = static_cast<long>(cache.dyeVersion);
      PsfKernelCache K;
      std::string kErr;
      const bool haveK = ScopePsfKernel(spec, KernelWavelengthNm(c.lambdaNm), K, kErr) && K.valid;
      if (haveK)
         ws.grid.upscale = KernelPlanePsf::ValidUpscale(K.oversampling, ws.grid.upscale);
      const double gauss[4] = { um / ws.grid.upscale, c.lambdaNm, O("na"), O("immersion-index") };
      const bool samePsf = slot.psf && slot.psfCache.valid == haveK &&
                           (haveK ? (slot.psfCache.Serial() == K.Serial() && slot.upscale == ws.grid.upscale)
                                  : std::equal(gauss, gauss + 4, slot.gauss));
      if (!samePsf)
      {
         slot.psfCache = haveK ? K : PsfKernelCache();
         slot.upscale = ws.grid.upscale;
         std::copy(gauss, gauss + 4, slot.gauss);
         if (haveK)
            slot.psf.reset(new KernelPlanePsf(slot.psfCache, ws.grid.upscale));
         else
            slot.psf.reset(new GaussianPlanePsf(gauss[0], gauss[1], gauss[2], gauss[3]));
         ++slot.psfVersion;
      }
      ws.psfVersion = slot.psfVersion;
      if (!slot.has)
      {
         slot.scene = PlaneConvolution();
         slot.scene.SetGpuMode(false);
         slot.has = true;
      }
      slot.scene.SetAccelerator(nullptr);
      slot.scene.SetDeferImages(false);
      slot.scene.SetStreamSpectra(stateIdx >= 0);   // (a state's spectra let go after the build, as the labels' states)
      if (shaped)
      {
         auto pf = std::make_shared<ExcitePlaneFactor>();
         pf->ex = stateIdx < 0 ? light.Base() : light.Of(stateIdx);
         pf->cycleMean = stateIdx < 0;
         pf->shares = c.lineShares;
         pf->pitchUm = um / ws.grid.upscale;
         if (S.window)
            pf->offY += ((S.H - 1) / 2.0 - (S.sensorH - 1) / 2.0 + S.rowY0) * um;
         pf->key.assign(exciteKey.begin(), exciteKey.end() - 1);
         if (!light.Base().Tilted())
            pf->key[kExciteKeyPivot] = 0.0;
         pf->key.push_back(pf->offX);
         pf->key.push_back(pf->offY);
         pf->key.push_back(static_cast<double>(stateIdx));
         pf->key.push_back(pf->pitchUm);
         for (const ExcitationLine& l : c.lineShares)
         {
            pf->key.push_back(l.nm);
            pf->key.push_back(l.share);
         }
         slot.scene.SetPlaneFactor(pf);
      }
      else
         slot.scene.SetPlaneFactor(nullptr);
      const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
      if (!slot.scene.Update(cache.source, ill, ws, *slot.psf, err))
         return false;
      std::vector<float> img(static_cast<size_t>(S.W) * S.H, 0.0f);
      slot.scene.Images().Render({}, img);
      const float k = static_cast<float>(c.perPxUmSec * S.expSec);
      for (float& v : img)
         v *= k;
      T->dyes = std::max(T->dyes, slot.scene.Dyes());
      C.imgs.push_back(std::move(img));
   }
   T->comps.push_back(std::move(C));
   }
   // The slots no component or state of this movie takes (another light path's, a pattern since switched).
   for (auto it = cache.meanField.begin(); it != cache.meanField.end();)
   {
      if (it->first <= kTtSlot0 && it->first > kTtSlot0 - 8 * kPatternSlots && !used.count(it->first))
         it = cache.meanField.erase(it);
      else
         ++it;
   }
   imager.tt = std::move(T);
   TimingLog("fl.tt-setup", TimingSince(t0));
   return true;
}

bool FluorescenceMovie::Impl::BuildMeanFieldNode(Population& p, size_t ni, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const Group& g = groups[p.group];
   const double um = S.p.pixelSizeNm / 1000.0;
   MeanFieldNode& nd = Img(p).mf[ni];
   const long stateIdx = nd.patternState;
   std::unique_ptr<MeanFieldSlot>& slotPtr =
      cache.meanField[(p.structure * 4 + p.state) * kPatternSlots + (stateIdx < 0 ? 0 : static_cast<int>(stateIdx % kPatternSlots))];
   if (!slotPtr)
   {
      slotPtr.reset(new MeanFieldSlot());
      slotPtr->scene.SetBackground(cache.background);
   }
   MeanFieldSlot& slot = *slotPtr;
   PlaneConvolutionSpec ws;
   ws.originXUm = S.q.originXUm;
   ws.originYUm = S.q.originYUm;
   ws.width = S.W;
   ws.height = S.H;
   ws.pixelUm = um;
   ws.focusWorldUm = S.q.zCullCentreUm;
   ws.slabCentreUm = S.q.zCullCentreUm;
   ws.slabHalfUm = S.q.zHalfRangeUm;
   ws.grid.upscale = static_cast<int>(std::min(4.0, std::max(1.0, O("wf-upscale"))));
   ws.grid.zPlaneNm = std::min(500.0, std::max(5.0, O("wf-plane-nm")));
   // TIRF: the light falls by e over its decay depth d (~100-200 nm), so a plane may not be thicker than d / 6 (a dye's
   // plane stands for its height; 2026-11-11, TIRF at d = 154 nm against 10 nm planes: 25 nm 0.47 % rms, 50 nm 1.3 %,
   // 100 nm 3.7 % (20 % on bright pixels); epi and HILO at 100 nm 0.4 %).
   {
      double dMin = 0.0;
      for (int j = 0; j < light.Base().ComponentCount(); ++j)
      {
         const Excitation::Component& c = light.Base().ComponentAt(j);
         if (!c.tirf || c.clipped)
            continue;
         for (const ExcitationLine& l : g.em.shares)
         {
            const double d = light.Base().ComponentDecayUm(j, l.nm);
            if (d > 0.0 && (dMin == 0.0 || d < dMin))
               dMin = d;
         }
      }
      // The BFP light maps: their shortest evanescent decay (any evanescent part, also beside propagating light).
      if (light.Base().Mapped() && light.Base().Maps() && light.Base().Maps()->Evanescent())
         for (const ExcitationLine& l : g.em.shares)
         {
            const double d = light.Base().Maps()->DecayPerNm() * l.nm;
            if (d > 0.0 && (dMin == 0.0 || d < dMin))
               dMin = d;
         }
      if (dMin > 0.0)
         ws.grid.zPlaneNm = std::max(5.0, std::min(ws.grid.zPlaneNm, 1000.0 * dMin / kTirfPlanesPerDecay));
   }
   // Drift: the frames are the image shifted, so the lit square and the grid
   // grow by the xy drift (the dyes it brings within the kernel's reach).
   ws.marginUm = 2.0 + DriftMarginUm(S);
   ws.kernelCapUm = std::max(0.1, O("wf-kernel-um"));
   ws.eta = 1.0;
   ws.exposureSec = S.expSec;
   ws.unitDose = 1.0;
   // With a map the dyes go to the scene's weighted (bleaching) channel, one
   // weight per entry (MapEntries); else unit weights. A blink population on a
   // clock the same everywhere (GlobalClock) renders unweighted: the image x
   // its photons per dye in the frame (FramePhotons; it follows a drift).
   p.kin.weighted = states.Mapped() && !(p.state == ISC_STATE_BLINK && states.GlobalClock(p.structure));
   ws.bleachingMask = p.kin.weighted ? 1 << p.structure : 0;
   ws.persistentMask = p.kin.weighted ? 0 : 1 << p.structure;
   ws.worldVersion = static_cast<long>(cache.dyeVersion);
   if (Opt(g).kernel.valid)
      ws.grid.upscale = KernelPlanePsf::ValidUpscale(Opt(g).kernel.oversampling, ws.grid.upscale);
   // The PlanePsf (and with it the scene's kernel spectra) is kept across
   // movies while the kernel stack (its serial) and the grid pitch, or the
   // Gaussian's parameters, are unchanged.
   const double gauss[4] = { um / ws.grid.upscale, g.em.lambdaNm, O("na"), O("immersion-index") };
   const bool samePsf = slot.psf && slot.psfCache.valid == Opt(g).kernel.valid &&
                        (Opt(g).kernel.valid ? (slot.psfCache.Serial() == Opt(g).kernel.Serial() && slot.upscale == ws.grid.upscale)
                                        : std::equal(gauss, gauss + 4, slot.gauss));
   if (!samePsf)
   {
      slot.psfCache = Opt(g).kernel;
      slot.upscale = ws.grid.upscale;
      std::copy(gauss, gauss + 4, slot.gauss);
      if (Opt(g).kernel.valid)
         slot.psf.reset(new KernelPlanePsf(slot.psfCache, ws.grid.upscale));
      else
         slot.psf.reset(new GaussianPlanePsf(gauss[0], gauss[1], gauss[2], gauss[3]));
      ++slot.psfVersion;
   }
   ws.psfVersion = slot.psfVersion;
   // Drift (and the anchor) keep the spectra (focus work on the CPU: the accelerator returns images only).
   const bool shifts = S.driftOn || anchor;
   // The scene's FFT sizes depend on the mode (GPU: powers of two): a mode
   // change starts from a fresh scene. An accelerator the scene does not use (shifts) is the CPU's (2026-10-29: a
   // drifting live WideField frame rebuilt its bleach basis on power-of-two grids, ~1.5x the CPU's work; now the
   // frames are those of the GPU off).
   if (slot.has && slot.scene.AccelTooBig())
      slot.accelTooBig = true;
   // A structured pattern's scenes stay on the CPU: the GPU hosts keep their plane spectra per scene geometry, not
   // per plane factor (a state's fringes would be another state's; M4 makes the states resident). In GPU mode (the
   // viewer's WebGPU movie) too (2026-10-31): a state's images made at once and its spectra let go, as live does --
   // deferred, every state kept its spectra for the host, and the CPU's images of 13-15 states passed the 2 GB heap.
   const bool patterned = light.Base().Patterned();
   const bool cpuScene = shifts || slot.accelTooBig || patterned;   // (an accelerator the scene does not use)
   const bool sceneGpu = (gpuMode && !patterned) || (accel != nullptr && !cpuScene);
   if (!slot.has || slot.gpuMode != sceneGpu)
   {
      slot.scene = PlaneConvolution();
      slot.scene.SetGpuMode(sceneGpu);
      slot.gpuMode = sceneGpu;
      slot.has = true;
      slot.anchored = false;
   }
   // A stepping pattern (one scene per state, a live frame building one state's per movie): the states' scenes share
   // one set of dye tiles (world-anchored; the plane factor applies at the dye-plane spectra; thread-safe) and one
   // store of kernel spectra (the same PSF and grid), from any built slot of this population; and a state's scene
   // keeps its images, not its plane spectra (below). 13 full scenes at a 40 nm pixel passed the viewer's heap
   // (2026-10-31); a focus change re-makes a state's spectra.
   if (light.Varies())
   {
      const int base = (p.structure * 4 + p.state) * kPatternSlots;
      for (int k = 0; k < kPatternSlots; ++k)
      {
         const std::unique_ptr<MeanFieldSlot>& o = cache.meanField[base + k];
         if (o && o.get() != &slot && o->has && o->gpuMode == slot.gpuMode)
         {
            if (o->scene.Tiles() != slot.scene.Tiles())
               slot.scene.SetTiles(o->scene.Tiles());
            slot.scene.ShareKernels(o->scene);
            break;
         }
      }
   }
   // AnchorMeanField: the scene at its anchor while the FOV is within kMeanFieldAnchorUm of it (else a new anchor
   // here), the images shifted by anchor - origin (the FOV over a sample moved by d: the image moves by d).
   nd.shifted = false;
   if (anchor)
   {
      const double ox = S.q.originXUm, oy = S.q.originYUm;
      if (!(slot.anchored && std::fabs(ox - slot.anchorX) <= kMeanFieldAnchorUm &&
            std::fabs(oy - slot.anchorY) <= kMeanFieldAnchorUm))
      {
         slot.anchored = true;
         slot.anchorX = ox;
         slot.anchorY = oy;
      }
      ws.originXUm = slot.anchorX;
      ws.originYUm = slot.anchorY;
      const double pitchUm = um / ws.grid.upscale;
      nd.shiftX = (slot.anchorX - ox) / pitchUm;
      nd.shiftY = (slot.anchorY - oy) / pitchUm;
      nd.shifted = nd.shiftX != 0.0 || nd.shiftY != 0.0;
   }
   slot.scene.SetKeepSpectra(shifts);
   slot.scene.SetStreamSpectra(light.Varies() && !p.kin.meanLight);   // (a state's spectra let go after the build: made a batch at a time)
   slot.scene.SetAccelerator(cpuScene ? nullptr : accel);
   // Live (the MM adapter's, SetLiveAsyncBasis): the next bleach basis made ahead on a thread of its own.
   slot.scene.SetAsyncBasis(cache.live && ctx.liveAsyncBasis.load());
   // GPU mode: the images wait for the GPU host (SetMeanFieldImages), a weighted scene's those of its basis (below; not
   // a blink population's: its weights change every frame).
   nd.deferred = gpuMode && sceneGpu && !shifts && !(p.kin.weighted && p.state == ISC_STATE_BLINK);
   slot.scene.SetDeferImages(nd.deferred);
   // A shaped excitation: each dye plane's factor per cell.
   if (shaped)
   {
      auto pf = std::make_shared<ExcitePlaneFactor>();
      pf->ex = stateIdx < 0 ? light.Base() : light.Of(stateIdx);
      pf->cycleMean = stateIdx < 0;
      pf->shares = g.em.shares;
      pf->pitchUm = um / ws.grid.upscale;
      if (anchor)
      {
         // The beam stays with the FOV: its axis is the scene's + (anchor - origin), in 0.25 um steps (a step re-weights
         // the scene; exact, every frame would refocus it every frame).
         pf->offX = std::round((slot.anchorX - S.q.originXUm) / 0.25) * 0.25;
         pf->offY = std::round((slot.anchorY - S.q.originYUm) / 0.25) * 0.25;
      }
      // A window of the sensor (a movie in strips): the beam's axis is the sensor's, the scene's is the window's centre.
      if (S.window)
         pf->offY += ((S.H - 1) / 2.0 - (S.sensorH - 1) / 2.0 + S.rowY0) * um;
      // Not the focus (exciteKey's last entry: the factor reads world heights), nor the pivot (it follows the focus)
      // unless the beam is tilted: with them every focus step re-made the scene's weights and its bleach basis, 170 ms
      // per z step of a live WideField scrub (2026-10-14). A HILO sheet does move with the focus.
      pf->key.assign(exciteKey.begin(), exciteKey.end() - 1);
      if (!light.Base().Tilted())
         pf->key[kExciteKeyPivot] = 0.0;
      pf->key.push_back(pf->offX);
      pf->key.push_back(pf->offY);
      pf->key.push_back(static_cast<double>(stateIdx));
      pf->key.push_back(pf->pitchUm);
      for (const ExcitationLine& l : g.em.shares)
      {
         pf->key.push_back(l.nm);
         pf->key.push_back(l.share);
      }
      slot.scene.SetPlaneFactor(pf);
   }
   else
      slot.scene.SetPlaneFactor(nullptr);
   const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
   const auto tPhase = TimingClock::now();
   if (!slot.scene.Update(cache.source, ill, ws, *slot.psf, err))
      return false;
   TimingLog("fl.mean-field-scene", TimingSince(tPhase));
   // A varying pattern: between a state's movies the dyes were lit by the other states (a live producer's frames step
   // through them), so the state's bleach basis no longer holds them: a movie at another first frame makes a new one
   // (one image; the first frame left the plane factor's key on 2026-10-31, and with it this reset).
   // Live (one frame per movie, no drift, not fresh-basis): the state keeps its basis across the cycles and makes the
   // next one an image per frame (PlaneConvolution::RenderFrameProgressive, 2026-11-11: SIM2D WideField 256 px live
   // ~270 -> ~130 ms a frame natively, one thread; frames within the basis' tolerance of the exact ones).
   // 2026-11-13: also a plain live scene (no pattern; not the adapter's, whose async basis makes the next one on a
   // thread): its successor made a few planes per frame (PlaneConvolution::SetSuccessorOnly), not ~100-170 ms at once.
   const bool plainLive = !light.Varies() && cache.live && !ctx.liveAsyncBasis.load();
   nd.progressive = (light.Varies() || plainLive) && !p.kin.meanLight && S.N == 1 && !shifts && !S.freshBasis;
   slot.scene.SetSuccessorOnly(nd.progressive && !light.Varies());
   if (light.Varies() && !p.kin.meanLight && !nd.progressive && (!slot.frame0Set || slot.frame0 != S.frame0))
      slot.scene.ForgetBleachBasis();
   slot.frame0 = S.frame0;
   slot.frame0Set = true;
   nd.slot = &slot;
   nd.ws = ws;
   if (p.kin.weighted)
   {
      // A map: each weight entry's clock (MapEntries: per world tile and height band), frame 0's mean photons per dye
      // at it (wb0), a rate population's decay per entry (rates: frame f is wb0 exp(-rate f exposure),
      // RateWeightedFrame; the same everywhere: one decay).
      auto tW = TimingClock::now();
      const DensityGridSpec& gr = slot.scene.Grid();
      const double spanSec = nd.progressive && light.Varies() ? kLiveStateSpanSec : std::max(kBasisSpanSec, S.N * S.expSec);
      p.kin.ent = MapEntriesFor(*states.map, p, gr, slot, S.t0Sec, spanSec, S.expSec, &cache);
      const MapEntries& E = *p.kin.ent;
      const MapClock& mc = states.map->s[static_cast<size_t>(p.structure)];
      // Each entry's photons per dye in the frame at tSec (PopulationPhotons, an entry like the one before it: its
      // value).
      auto weightsAt = [&](const MapEntries& En, double tSec, std::vector<float>& wb) {
         photons::EntryWeights(states, En, p.structure, p.kin.lam, p.kin.rate, tSec, wb);
      };
      // A live state's window changed to the one its next basis was made for: that basis (no pause).
      if (nd.progressive && light.Varies() && p.state != ISC_STATE_BLINK)
         slot.scene.AdoptPrepared(E.edges, slot.cellMap, E.rates, spanSec, E.tqSec);
      // A live stepping pattern's state holds its basis to kLiveStateBasisTol (fewer images per window); any other
      // scene to the default.
      slot.scene.SetBasisTolerance(nd.progressive && light.Varies() ? kLiveStateBasisTol : PlaneConvolution::kBasisTolerance);
      slot.scene.SetWeightBands(E.edges);
      slot.scene.SetWeightMap(slot.cellMap);
      nd.sceneZ = zStage;
      if (p.state == ISC_STATE_BLINK)
      {
         slot.scene.UsedWeights(p.kin.used);
         BlinkWeights(p, 0, p.kin.wb0);
         slot.scene.SetWeightRates(nullptr, 0.0);
      }
      else
      {
         weightsAt(E, S.t0Sec, p.kin.wb0);
         p.kin.rates = E.rates;
         p.kin.decay = E.decay0;
         // The basis holds kBasisSpanSec, or the movie: its Chebyshev terms in the rates.
         slot.scene.SetWeightRates(p.kin.rates, spanSec);
         // A live state under a map that changes with height: from half its window on, the next window's entries and
         // their weights at its start, for the scene's next basis (made a part per frame, taken at the change).
         slot.scene.SetWindowed(nd.progressive && light.Varies() && E.zDep);
         if (nd.progressive && light.Varies() && E.zDep && S.t0Sec >= E.tqSec + 0.5 * spanSec)
         {
            const double tNext = E.tqSec + spanSec;
            auto En = MapEntriesFor(*states.map, p, gr, slot, tNext, spanSec, S.expSec, &cache, false);
            if (En->zDep && En->tqSec == tNext && !slot.scene.Prepared(En->edges, slot.cellMap, En->rates, tNext))
            {
               std::vector<float> wbNext;
               weightsAt(*En, tNext, wbNext);
               slot.scene.PrepareNext(En->edges, slot.cellMap, En->rates, spanSec, wbNext, tNext);
            }
         }
         // Several frames (or the GPU's images): the whole basis at once, anchored at frame 0 -- a frame it holds
         // renders from its images, one it does not anchors a new one --, unless the scene's holds frame 0 already (a
         // host's next movie at the same pose).
         nd.anchored = false;
         // A stepping pattern's state in few of the movie's frames: those frames alone (kStateBasisImages).
         nd.perFrame = false;
         if (light.Varies() && !p.kin.meanLight && !shifts && !nd.deferred && S.N > 1)
         {
            long uses = 0;
            for (long f = 0; f < S.N; ++f)
               uses += light.StateOf(f) == nd.patternState ? 1 : 0;
            nd.perFrame = uses < kStateBasisImages;
         }
         if ((S.N > 1 || nd.deferred) && !nd.perFrame && S.freshBasis)
         {
            // fresh-basis: this movie's own basis, anchored at its frame 0 (an earlier movie's, anchored elsewhere,
            // gives the same frames within a few ADU, not bit for bit).
            slot.scene.TakeAsyncBasis(false);
            slot.scene.SetBleachWeights(p.kin.wb0, false);
            nd.anchored = slot.scene.AnchorDecay(p.kin.wb0, nd.anchor);
         }
         else if ((S.N > 1 || nd.deferred) && !nd.perFrame)
         {
            slot.scene.TakeAsyncBasis(false);   // (one made: taken)
            nd.anchored = slot.scene.AnchorDecay(p.kin.wb0, nd.anchor);
            std::vector<double> a;
            // (One being made: waited for, not made again.)
            if (!nd.anchored && !slot.scene.BleachCoefficients(p.kin.wb0, a) && slot.scene.TakeAsyncBasis(true))
               nd.anchored = slot.scene.AnchorDecay(p.kin.wb0, nd.anchor);
            if (!nd.anchored && !slot.scene.BleachCoefficients(p.kin.wb0, a))
            {
               slot.scene.SetBleachWeights(p.kin.wb0, false);
               nd.anchored = slot.scene.AnchorDecay(p.kin.wb0, nd.anchor);
            }
         }
      }
      TimingLog("fl.mean-field-weights", TimingSince(tW));
      if (!nd.deferred)
      {
         tW = TimingClock::now();
         WeightedImage(p, ni, nd.image);
         TimingLog("fl.mean-field-render", TimingSince(tW));
      }
   }
   else if (!gpuMode || !sceneGpu || anchor)
      TakeImage(p, ni);
   if (light.Varies() && !nd.deferred)
      slot.scene.ReleaseSpectra();   // (a stepping pattern: the images stay, the spectra go; above)
   return true;
}

void FluorescenceMovie::Impl::WeightedImage(Population& p, size_t j, std::vector<float>& img)
{
   img.assign(static_cast<size_t>(S.W) * S.H, 0.0f);
   const MeanFieldNode& nd = Img(p).mf[j];
   if (nd.shifted)
      nd.slot->scene.RenderFrameShifted(p.kin.wb0, nd.shiftX, nd.shiftY, img);
   else if (nd.perFrame)
   {
      // (Only frame 0 reads this image, RateWeightedFrame: another state's node leaves it dark.)
      if (nd.patternState == light.StateOf(0))
         nd.slot->scene.RenderExact(p.kin.wb0, img);
   }
   else if (nd.progressive)
      nd.slot->scene.RenderFrameProgressive(p.kin.wb0, img);
   else
      nd.slot->scene.RenderFrame(p.kin.wb0, img);
}

double FluorescenceMovie::Impl::FramePhotons(const Population& p, long f) const
{
   return p.state == ISC_STATE_BLINK ? photons::BlinkFramePhotons(states, p.kin.mode, p.kin.rate, p.kin.blinkSegs, p.kin.blinkClock, p.kin.blinkRate, f)
                                     : photons::RateFramePhotons(states, p.kin.rate, p.kin.lambda, f);
}

const std::vector<float>& FluorescenceMovie::Impl::ImageAt(Population& p, size_t j, double z)
{
   MeanFieldNode& nd = Img(p).mf[j];
   if (z == zStage || !nd.slot)
      return nd.image;
   auto it = nd.imageAt.find(z);
   if (it != nd.imageAt.end())
      return it->second;
   PlaneConvolutionSpec ws = nd.ws;
   ws.focusWorldUm = ws.slabCentreUm = S.q.zRefUm + z;
   const double um = S.p.pixelSizeNm / 1000.0;
   const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
   std::vector<float>& img = nd.imageAt[z];
   img.assign(static_cast<size_t>(S.W) * S.H, 0.0f);
   std::string err;
   nd.slot->scene.SetDeferImages(false);
   if (nd.slot->scene.Update(cache.source, ill, ws, *nd.slot->psf, err))
   {
      if (p.kin.weighted)
         WeightedImage(p, j, img);
      else if (nd.shifted && nd.slot->scene.Images().HasSpectra())
         RenderShiftedImages(nd.slot->scene.Images(), nullptr, 0.0, {}, nd.shiftX, nd.shiftY, img);
      else
         nd.slot->scene.Images().Render({}, img);
   }
   return img;
}

void FluorescenceMovie::Impl::DriftMeanField(Population& p, size_t j, long f, double z, const DriftNm& d,
                                             std::vector<float>& img)
{
   MeanFieldNode& nd = Img(p).mf[j];
   if (!nd.slot)
      return;
   PlaneConvolution& scene = nd.slot->scene;
   // A weighted population's weights in frame f: frame 0's, with rates each entry f exposures on (without, the caller
   // scales the image by the common decay); the foci's images hold the basis anchored at driftAnchor: a frame it does
   // not hold anchors a new one (and new images).
   std::vector<float> wb;
   std::vector<double> coef;
   bool haveCoef = false;   // coef is wb's on the scene's basis as it stands (no image made since)
   auto tD = TimingClock::now();
   if (p.kin.weighted)
   {
      wb = p.kin.wb0;
      if (p.kin.rates && p.kin.rates->size() == wb.size() && f > 0)
      {
         const std::vector<float>& rate = *p.kin.rates;
         const double k = f * S.expSec;
         // (each entry its own: on all cores, ~1 M entries per population and frame)
         constexpr size_t kRun = 1 << 14;
         ParallelFor(static_cast<unsigned>((wb.size() + kRun - 1) / kRun), [&](unsigned c) {
            const size_t e = std::min(wb.size(), (static_cast<size_t>(c) + 1) * kRun);
            for (size_t i = static_cast<size_t>(c) * kRun; i < e; ++i)
               if (wb[i] != 0.0f)
                  wb[i] = static_cast<float>(p.kin.wb0[i] * std::exp(-k * rate[i]));
         });
      }
      haveCoef = nd.driftAnchored && scene.BleachCoefficients(wb, coef);
      if (!haveCoef)
      {
         nd.driftAnchor = wb;
         nd.driftAnchored = true;
         nd.driftImages.clear();
         nd.driftBasisSerial = 0;
      }
   }
   driftSecWeights += TimingSince(tD);
   tD = TimingClock::now();
   int k = 0;
   double w = 0.0;
   driftGrid.Weights(d.z, k, w);
   const double um = S.p.pixelSizeNm / 1000.0;
   auto imagesAt = [&](int kk) -> const PlaneImages* {
      // The sample dz higher: the focal plane dz lower in it.
      const double focus = S.q.zRefUm + z - driftGrid.DzNm(kk) / 1000.0;
      auto it = nd.driftImages.find(focus);
      if (it != nd.driftImages.end())
         return &it->second;
      PlaneConvolutionSpec ws = nd.ws;
      ws.focusWorldUm = ws.slabCentreUm = focus;
      const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
      std::string err;
      scene.SetDeferImages(false);
      if (!scene.Update(cache.source, ill, ws, *nd.slot->psf, err))
         return nullptr;
      haveCoef = false;
      if (p.kin.weighted)
      {
         // Every focus's basis alike, the anchor's: made once, its images taken again at each new focus.
         if (!(nd.driftBasisSerial && scene.RefocusBleachImages(nd.driftBasisSerial)))
         {
            scene.SetBleachWeights(nd.driftAnchor, !p.kin.rates);
            nd.driftBasisSerial = scene.BasisSerial();
         }
      }
      else if (!scene.Images().HasSpectra())
         scene.ComputeCpuImages();
      return &(nd.driftImages[focus] = scene.Images());
   };
   const PlaneImages* i0 = imagesAt(k);
   const PlaneImages* i1 = (w != 0.0 && k + 1 < driftGrid.n) ? imagesAt(k + 1) : nullptr;
   if (!i0)
      return;
   driftSecImages += TimingSince(tD);
   tD = TimingClock::now();
   if (p.kin.weighted && !haveCoef && !scene.BleachCoefficients(wb, coef))
      coef = scene.AnchorCoefficients();
   driftSecCoef += TimingSince(tD);
   tD = TimingClock::now();
   const double pitchNm = scene.Grid().pitchUm * 1000.0;
   RenderShiftedImages(*i0, i1, i1 ? w : 0.0, coef, d.x / pitchNm, d.y / pitchNm, img);
   driftSecShift += TimingSince(tD);
}

void FluorescenceMovie::Impl::TakeImage(Population& p, size_t j)
{
   MeanFieldNode& nd = Img(p).mf[j];
   nd.slot->scene.SetDeferImages(false);   // (its images are in: what follows is the CPU's)
   if (p.kin.weighted)
   {
      WeightedImage(p, j, nd.image);
      return;
   }
   nd.image.assign(static_cast<size_t>(S.W) * S.H, 0.0f);
   if (nd.shifted && !nd.slot->scene.Images().HasSpectra())
      nd.slot->scene.ComputeCpuImages();   // (images made without spectra: again, with them)
   if (nd.shifted && nd.slot->scene.Images().HasSpectra())
      RenderShiftedImages(nd.slot->scene.Images(), nullptr, 0.0, {}, nd.shiftX, nd.shiftY, nd.image);
   else
      nd.slot->scene.Images().Render({}, nd.image);
}

// A dye's identity in a running image (its position and aux draw; the query
// origin is part of the image's key).
uint64_t RunningDyeId(const BlinkEvent& e)
{
   uint64_t h = 1469598103934665603ull;
   for (double v : { e.xUm, e.yUm, e.zNm, e.aux })
   {
      uint64_t b;
      std::memcpy(&b, &v, sizeof b);
      h = (h ^ b) * 1099511628211ull;
      h ^= h >> 29;
   }
   return h;
}

// The unit splats of dyes (sign each) into img: with a kernel and many dyes on
// row bands on all cores, each band adding every dye in order, so every pixel
// sums the same terms in the same order as one thread (bit-identical).
void SplatUnits(std::vector<double>& img, unsigned W, unsigned H, const std::vector<const BlinkEvent*>& dyes,
                const std::vector<double>& signs, const GroupOptics& g, double zStage, double pixelNm, double dxPx,
                double dyPx)
{
   const size_t n = dyes.size();
   if (!g.kernel.valid || n < 16)
   {
      for (size_t i = 0; i < n; ++i)
         SplatUnit(img, W, H, *dyes[i], g, zStage, pixelNm, signs[i], dxPx, dyPx);
      return;
   }
   std::vector<SplatPlan> plans(n);
   std::vector<char> ok(n, 0);
   ParallelFor(static_cast<unsigned>(n), [&](unsigned i) {
      const BlinkEvent& e = *dyes[i];
      const double xPx = e.xUm * 1000.0 / pixelNm + dxPx, yPx = e.yUm * 1000.0 / pixelNm + dyPx;
      ok[i] = PlanSplat(g.kernel, g.kernel.NearestZIndex(e.zNm / 1000.0 - zStage), xPx, yPx, 1.0,
                        g.kernel.interpMode, plans[i]);
   });
   const unsigned bands = std::max(1u, std::min(H, 64u));
   ParallelFor(bands, [&](unsigned b) {
      const int y0 = static_cast<int>(static_cast<uint64_t>(H) * b / bands);
      const int y1 = static_cast<int>(static_cast<uint64_t>(H) * (b + 1) / bands);
      for (size_t i = 0; i < n; ++i)
         if (ok[i] && dyes[i]->excite * signs[i] != 0.0)
            SplatUnitInto(img, W, H, g.kernel, plans[i], dyes[i]->excite != 1.0 ? signs[i] * dyes[i]->excite : signs[i],
                          y0, y1);
   });
}

void FluorescenceMovie::Impl::AdvanceAcc(Population& p, long f, double z, double dxPx, double dyPx)
{
   const Group& g = groups[p.group];
   const double pixelNm = S.p.pixelSizeNm;
   if (Img(p).accFrame >= 0 && (Img(p).accZ != z || Img(p).accDx != dxPx || Img(p).accDy != dyPx))
      Img(p).accFrame = -1;   // another focal plane or a moved sample: start the running image afresh
   Img(p).accZ = z;
   Img(p).accDx = dxPx;
   Img(p).accDy = dyPx;
   std::vector<const BlinkEvent*> dyes;
   std::vector<double> signs;
   auto covers = [](const BlinkEvent& e, long fr) { return e.tStart <= fr && e.tEnd >= fr + 1; };
   if (Img(p).accFrame < 0)
   {
      // Live: the last movie's running image at this geometry, updated by the
      // dyes that entered or left it.
      std::vector<uint64_t> key;
      MovieCache::RunningImage* run = nullptr;
      if (carry && (!light.Varies() || p.kin.meanLight))
      {
         auto bits = [&](double v) {
            uint64_t b;
            std::memcpy(&b, &v, sizeof b);
            key.push_back(b);
         };
         for (double v : { static_cast<double>(S.W), static_cast<double>(S.H), pixelNm, S.q.originXUm,
                           S.q.originYUm, z, dxPx, dyPx, Opt(g).sigmaPx, static_cast<double>(Opt(g).kernel.valid),
                           static_cast<double>(Opt(g).kernel.interpMode) })
            bits(v);
         key.push_back(static_cast<uint64_t>(reinterpret_cast<uintptr_t>(Opt(g).kernel.data.get())));
         for (double v : exciteKey)
            bits(v);
         key.push_back(cache.version);
         key.push_back(cache.dyeVersion);
         run = &cache.running[p.structure * 4 + p.state];
      }
      std::vector<std::pair<uint64_t, const BlinkEvent*>> now;
      for (const BlinkEvent& e : p.wins)
         if (covers(e, f))
            now.push_back({ run ? RunningDyeId(e) : 0, &e });
      auto byId = [](const std::pair<uint64_t, const BlinkEvent*>& a, const std::pair<uint64_t, const BlinkEvent*>& b) {
         return a.first < b.first;
      };
      bool built = false;
      if (run && run->key == key && run->carried < 256 && run->acc.size() == static_cast<size_t>(S.W) * S.H)
      {
         std::vector<std::pair<uint64_t, const BlinkEvent*>> sorted = now;
         std::sort(sorted.begin(), sorted.end(), byId);
         size_t i = 0, j = 0;
         while (i < run->in.size() || j < sorted.size())
         {
            if (j == sorted.size() || (i < run->in.size() && run->in[i].first < sorted[j].first))
            {
               dyes.push_back(&run->in[i++].second);
               signs.push_back(-1);
            }
            else if (i == run->in.size() || sorted[j].first < run->in[i].first)
            {
               dyes.push_back(sorted[j++].second);
               signs.push_back(1);
            }
            else
            {
               ++i;
               ++j;
            }
         }
         if (dyes.size() < now.size())   // fewer changes than a fresh build
         {
            Img(p).acc.swap(run->acc);
            SplatUnits(Img(p).acc, S.W, S.H, dyes, signs, Opt(g), z, pixelNm, dxPx, dyPx);
            run->carried++;
            built = true;
         }
         dyes.clear();
         signs.clear();
      }
      if (!built)
      {
         // In the windows' order (the reference's summation order).
         Img(p).acc.assign(static_cast<size_t>(S.W) * S.H, 0.0);
         for (const auto& d : now)
         {
            dyes.push_back(d.second);
            signs.push_back(1);
         }
         SplatUnits(Img(p).acc, S.W, S.H, dyes, signs, Opt(g), z, pixelNm, dxPx, dyPx);
         if (run)
            run->carried = 0;
      }
      if (run)
      {
         std::sort(now.begin(), now.end(), byId);
         run->key = key;
         run->in.clear();
         run->in.reserve(now.size());
         for (const auto& d : now)
            run->in.push_back({ d.first, *d.second });
         run->acc = Img(p).acc;   // the image at frame f (later frames of this movie update p.acc only)
      }
   }
   else
   {
      for (const BlinkEvent& e : p.wins)
      {
         const bool was = covers(e, Img(p).accFrame), isNow = covers(e, f);
         if (was != isNow)
         {
            dyes.push_back(&e);
            signs.push_back(isNow ? 1 : -1);
         }
      }
      SplatUnits(Img(p).acc, S.W, S.H, dyes, signs, Opt(g), z, pixelNm, dxPx, dyPx);
   }
   Img(p).accFrame = f;
}

// ---- image formation on the CPU (imaging/Imager.h): a frame's light terms ----

bool FluorescenceMovie::Impl::CpuImager::GroupKernels(bool phDyes, std::string& psfErr)
{
   const ScopeSpec& spec = m.spec;
   const ScopeSetup& S = m.S;
   const double pixelNm = S.p.pixelSizeNm;
   bool psfOk = true;
   for (Group& g : m.groups)
      if (!m.gtNoImages || phDyes)
   {
      if (psfOk && !ScopePsfKernel(spec, g.em.lambdaNm, m.Opt(g).kernel, psfErr))
         psfOk = false;
      // The CSLM pinhole: the kernel through it (every consumer reads it: blinks, mean field, per dye, beads).
      if (psfOk && m.pinhole)
         m.Opt(g).kernel = PinholeKernel(m.ctx.pinhole, m.Opt(g).kernel, m.light.Scan(), ScopePinholeRadiusUm(spec, g.em.lambdaNm), g.em.shares, pixelNm,
                                  ScopeRescan(spec));
      // The splat's block sums only for a group that splats blinks (made here, before the frames' parallel loops;
      // a WideField label's mean field reads the planes alone; per-dye populations: below).
      const LabelPhysics& L = S.labels[static_cast<size_t>(g.em.structure)];
      if (psfOk && !g.em.pre && L.mode != MODE_WIDEFIELD && !g.regime.allMf)
      {
         m.Opt(g).kernel.PrepareSplat();
         m.Opt(g).blinkKernel = WithHaloCut(m.Opt(g).kernel, ScopeSpecGet(spec, "psf-halo-cut"));
      }
      else if (psfOk)
         m.Opt(g).blinkKernel = m.Opt(g).kernel;
   }
   if (m.pinhole)
   {
      m.imager.pinPass.assign(m.groups.size(), PinholePass());
      for (size_t i = 0; i < m.groups.size(); ++i)
         if (m.Opt(m.groups[i]).kernel.valid)
            m.imager.pinPass[i].Of(m.ctx.pinhole, m.Opt(m.groups[i]).kernel);
   }
   return psfOk;
}

void FluorescenceMovie::Impl::CpuImager::Start(const FluorescenceFrameOptions& o)
{
   opt = &o;
   into = RenderExtras();
   into.accumulate = true;
   // The continuous populations' per-dye splats run frame by frame: in bands
   // of rows on all cores (the same pixels as serial, RenderPhotonImage).
   into.parallel = true;
   blinkInto = into;   // the blinks also see the host's illumination field
   blinkInto.minPhotons = m.S.blinkMinPhotons;   // and skip the dim ones (the continuous dyes keep every one)
   shaped = o.illumField && o.illumField->size() == static_cast<size_t>(m.S.W) * m.S.H;
   if (shaped)
      blinkInto.illumField = o.illumField;
   popsOnly = o.populationsOnly && o.onPhotons;
}

// The frame's background (an assignment: the first term).
void FluorescenceMovie::Impl::CpuImager::Background(const imaging::ImagerFrame& fr, std::vector<float>& img)
{
   const long f = fr.f;
   const size_t n = static_cast<size_t>(m.S.W) * m.S.H;
   const double bgScale = opt->backgroundScale ? opt->backgroundScale(f) : 1.0;
   if (popsOnly)
      img.assign(n, 0.0f);   // the host splats the background and the SMLM frames' blinks
   else if (!bgMap.empty() && !shaped && bgScale == 1.0)
      img = m.BgMapFor(f);   // the excitation's background map (a varying pattern: the frame's)
   else if (!shaped && bgScale == 1.0)
      img.assign(n, static_cast<float>(m.bg));
   else
   {
      // The adapter's shaped background: x the illumination field, x the fade.
      img.resize(n);
      const std::vector<float>& bgm = m.BgMapFor(f);
      for (size_t i = 0; i < n; ++i)
      {
         double b = bgm.empty() ? m.bg : bgm[i];
         if (shaped)
            b *= (*opt->illumField)[i];
         img[i] = static_cast<float>(b * bgScale);
      }
   }
}

// A group's blinks of the frame: binned (one FFT convolution per PSF plane) or splatted.
void FluorescenceMovie::Impl::CpuImager::Blinks(const imaging::ImagerFrame& fr, size_t group,
                                                const std::vector<BlinkEvent>& events, bool binned,
                                                std::vector<float>& img)
{
   const ScopeSetup& S = m.S;
   const unsigned W = S.W, H = S.H;
   const double pixelNm = S.p.pixelSizeNm;
   const long f = fr.f;
   const double dx = fr.dxPx, dy = fr.dyPx, zf = fr.zUm;
   const Group& g = m.groups[group];
   if (binned)
   {
      std::vector<FrameEmitter> ems;
      CollectFrameEmitters(events, f, W, H, pixelNm, g.em.perFrame, dx, dy,
                           m.Opt(g).blinkKernel.valid ? &m.Opt(g).blinkKernel : nullptr, zf, blinkInto.illumField, ems);
      m.Opt(g).binned.Render(ems, img, nullptr);
      return;
   }
   RenderPhotonImage(img, W, H, events, f, pixelNm, m.Opt(g).sigmaPx, g.em.perFrame, 0.0, dx, dy,
                     m.Opt(g).blinkKernel.valid ? &m.Opt(g).blinkKernel : nullptr, zf, nullptr, nullptr, &blinkInto);
}

// A continuous population's light of the frame into img (+=) and, when given, img2 alike (the same float terms in
// the same order); what drew it.
imaging::Drawn FluorescenceMovie::Impl::CpuImager::Continuous(const imaging::ImagerFrame& fr, size_t population,
                                                              std::vector<float>& img, std::vector<float>* img2)
{
   const ScopeSetup& S = m.S;
   const unsigned W = S.W, H = S.H;
   const size_t n = static_cast<size_t>(W) * H;
   const double pixelNm = S.p.pixelSizeNm;
   const long f = fr.f;
   const double zf = fr.zUm;
   const bool drift = fr.drift;
   Population& p = m.pops[population];
   const Group& g = m.groups[p.group];
   // The unweighted image (a drifting sample: its images at the frame's drift), or nullptr.
   std::vector<float> driftImage;
   auto unweighted = [&]() -> const std::vector<float>* {
      if (m.Img(p).mf.empty())
         return nullptr;
      const size_t nj = m.NodeOf(p, f);
      if (!drift)
         return &m.ImageAt(p, nj, zf);
      driftImage.assign(n, 0.0f);
      m.DriftMeanField(p, nj, f, fr.zBaseUm, S.drift[static_cast<size_t>(f)], driftImage);
      return &driftImage;
   };
   if (p.state == ISC_STATE_BLINK)
   {
      if (!g.regime.mfFrame[static_cast<size_t>(f)])
         return imaging::Drawn::None;   // drawn from its events (splat or binned)
      if (p.kin.weighted)
         m.BlinkWeightedFrame(p, f, zf, img, img2);
      else if (const std::vector<float>* image = unweighted())
      {
         const float mp = static_cast<float>(m.FramePhotons(p, f));
         for (size_t i = 0; i < n; ++i)
            img[i] += static_cast<float>(static_cast<double>(mp) * (*image)[i]);
         if (img2)
            for (size_t i = 0; i < n; ++i)
               (*img2)[i] += static_cast<float>(static_cast<double>(mp) * (*image)[i]);
      }
      return imaging::Drawn::BlinkMeanField;
   }
   if (m.IsMeanField(p, f))
   {
      if (!m.Img(p).mfBuilt)
      {
         // A population that turns mean-field later: never (they only
         // decay), but keep the frame valid.
         return imaging::Drawn::None;
      }
      // (A weighted population with rates: each tile at its light, RateWeightedFrame; under drift in the
      // drift's weights.)
      if (p.kin.weighted && p.kin.rates && !drift)
         m.RateWeightedFrame(p, f, zf, img, img2);
      else if (const std::vector<float>* image = unweighted())
      {
         if (p.kin.weighted)
         {
            // Frame 0 at each entry's clock, every one f exposures later (its decay the same everywhere;
            // with rates already in the image's weights).
            const double sc = !p.kin.rates && p.kin.decay > 0 ? std::exp(-p.kin.decay * f * S.expSec) : 1.0;
            for (size_t i = 0; i < n; ++i)
               img[i] += static_cast<float>(sc * (*image)[i]);
            if (img2)
               for (size_t i = 0; i < n; ++i)
                  (*img2)[i] += static_cast<float>(sc * (*image)[i]);
         }
         else
         {
            const float mp = static_cast<float>(m.FramePhotons(p, f));
            for (size_t i = 0; i < n; ++i)
               img[i] += static_cast<float>(static_cast<double>(mp) * (*image)[i]);
            if (img2)
               for (size_t i = 0; i < n; ++i)
                  (*img2)[i] += static_cast<float>(static_cast<double>(mp) * (*image)[i]);
         }
      }
      return imaging::Drawn::MeanField;
   }
   const double ddx = fr.dxPx, ddy = fr.dyPx;
   if (m.light.Varies() && !p.kin.meanLight)
   {
      // The pattern of this frame at every dye: the running image made afresh.
      for (BlinkEvent& e : p.wins)
         e.excite = photons::FrameFactor(m.light, f, g.em.shares, e);
      m.Img(p).accFrame = -1;
   }
   m.AdvanceAcc(p, f, zf, ddx, ddy);
   const double perFrame = p.kin.rate * S.expSec;
   const std::vector<double>& acc = m.Img(p).acc;   // (read once: the loops below run per pixel)
   for (size_t i = 0; i < n; ++i)
      if (acc[i] != 0)
         img[i] += static_cast<float>(perFrame * acc[i]);
   if (img2)
      for (size_t i = 0; i < n; ++i)
         if (acc[i] != 0)
            (*img2)[i] += static_cast<float>(perFrame * acc[i]);
   // Windows that start or end inside this frame: their overlap.
   std::vector<BlinkEvent> partial;
   for (const BlinkEvent& e : p.wins)
      if (e.tStart < f + 1 && e.tEnd > f && !(e.tStart <= f && e.tEnd >= f + 1))
         partial.push_back(e);
   RenderPhotonImage(img, W, H, partial, f, pixelNm, m.Opt(g).sigmaPx, perFrame, 0.0, ddx, ddy,
                     m.Opt(g).kernel.valid ? &m.Opt(g).kernel : nullptr, zf, nullptr, nullptr, &into);
   if (img2)
      RenderPhotonImage(*img2, W, H, partial, f, pixelNm, m.Opt(g).sigmaPx, perFrame, 0.0, ddx, ddy,
                        m.Opt(g).kernel.valid ? &m.Opt(g).kernel : nullptr, zf, nullptr, nullptr, &into);
   return imaging::Drawn::PerDye;
}

// The fiducial beads of the frame (+=).
void FluorescenceMovie::Impl::CpuImager::Beads(const imaging::ImagerFrame& fr, std::vector<float>& img)
{
   RenderFiducials(img, m.S.W, m.S.H, *fid, fr.f, fr.zUm, m.S.p.pixelSizeNm, fr.rigid, fr.dxPx, fr.dyPx);
}

// The fluorescent slide of the frame (+=; under a pattern with the frame's state's fringes).
void FluorescenceMovie::Impl::CpuImager::Slide(const imaging::ImagerFrame& fr, std::vector<float>& img)
{
   const long f = fr.f;
   const SlideFringes* fringes = nullptr;
   if (!slide->fringes.empty())
   {
      auto it = slide->fringes.find(m.light.StateOf(f));
      fringes = it != slide->fringes.end() ? it->second.get() : nullptr;
   }
   RenderSlide(img, *slide, f, fringes);
}

// The test specimen's chrome (+=): the frame's pattern state's image of each component.
void FluorescenceMovie::Impl::CpuImager::TestTarget(const imaging::ImagerFrame& fr, std::vector<float>& img)
{
   const long f = fr.f;
   const size_t n = static_cast<size_t>(m.S.W) * m.S.H;
   size_t sj = 0;   // the frame's pattern state's image
   if (tt->states.size() > 1)
   {
      const long st = m.light.StateOf(f);
      for (size_t j = 0; j < tt->states.size(); ++j)
         if (tt->states[j] == st)
            sj = j;
   }
   for (const TtMovie::Comp& C : tt->comps)
   {
      const std::vector<float>& im = C.imgs[std::min(sj, C.imgs.size() - 1)];
      for (size_t i = 0; i < n && i < im.size(); ++i)
         img[i] += im[i];
   }
}

// The CSLM pinhole (x=): the frame's sweep map on the camera over the fluorescence in img and, when given, img2.
void FluorescenceMovie::Impl::CpuImager::PinholeSweep(const imaging::ImagerFrame& fr, std::vector<float>& img,
                                                      std::vector<float>* img2)
{
   const ScopeSetup& S = m.S;
   const size_t n = static_cast<size_t>(S.W) * S.H;
   const std::shared_ptr<const std::vector<float>> cf = m.light.Spot(fr.f, S.expSec, S.p.pixelSizeNm / 1000.0, S.W, S.H);
   if (cf && cf->size() == n)
   {
      for (size_t i = 0; i < n; ++i)
         img[i] *= (*cf)[i];
      if (img2)
         for (size_t i = 0; i < n; ++i)
            (*img2)[i] *= (*cf)[i];
   }
}

} // namespace sim
