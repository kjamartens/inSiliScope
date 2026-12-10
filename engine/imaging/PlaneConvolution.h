// SPDX-License-Identifier: BSD-3-Clause
// Plane convolution: the image of continuous dyes (every labelled dye emits at once) as their density planes convolved with the emission PSF at each plane's defocus.
//
// The dyes are binned into world-anchored z planes (sample/DensityPlanes.h, per population), each plane is convolved
// with the emission PSF at its defocus (FFT), and the sum is cropped to the FOV and binned to camera pixels. The
// Poisson draw then happens once per camera pixel in the detector's chain. The photophysics in physical units:
// photophysics/WidefieldBleach.h. Was PlaneConvolution.h (the WideField modality, then the WideField label mode's and
// the mean field's renderer) until 2026-12-10.

#pragma once

#include "motion/Drift.h"
#include "base/Fft2d.h"
#include "lightfield/Illumination.h"
#include "lightfield/PlaneLightFactor.h"
#include "sample/DensityPlanes.h"
#include "photophysics/WidefieldBleach.h"
#include "photophysics/BleachWeightMap.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/KernelSplat.h"
#include "imaging/PlanePsf.h"
#include "imaging/PlaneImages.h"

#include <atomic>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace sim {

class SampleSource;
class ParallelPool;
class MemoryReport;

// Stops and joins every scene's basis thread (PlaneConvolution::SetAsyncBasis) and its workers; a host that unloads
// this code (the Micro-Manager DLL; its movie cache is static) calls it first, as ParallelPoolShutdown.
void AsyncBasisShutdown();

struct PlaneConvolutionSpec
{
   // FOV: world um of pixel (0, 0)'s centre (SampleQuery::originX/YUm).
   double originXUm = 0.0, originYUm = 0.0;
   unsigned width = 0, height = 0;
   double pixelUm = 0.1;
   double focusWorldUm = 0.0; // world z of the focal plane
   // Dyes within +/- slabHalfUm of slabCentreUm; slabHalfUm <= 0 = all
   // (the whole [-5, 50] um column).
   double slabCentreUm = 0.0, slabHalfUm = 0.0;
   DensityGridSettings grid;
   double marginUm = 2.0;     // grid margin beyond the FOV, within the illumination support
   double kernelCapUm = 7.0;  // kernel radius cap
   long worldVersion = 0;     // bump when the SampleSource's world changes
   long psfVersion = 0;       // bump when the PlanePsf changes
   WidefieldPhotophysics phot;
   double eta = 0.3;          // collection efficiency
   double exposureSec = 0.05;
   // Issue 16: the structures of each population (bit s = ISC_STRUCT_s; -1 =
   // the SampleSource's label modes: DNA-PAINT dyes persistent, the
   // others bleaching), and the frame dose per dye at illumination 1 (-1 =
   // phot's k_em x exposure). The mean-field image of a structure is
   // persistentMask = its bit, bleachingMask = 0, unitDose = 1, eta = 1:
   // camera photons per (photon per dye).
   int bleachingMask = -1, persistentMask = -1;
   double unitDose = -1.0;
};

// The WideField renderer for one grid rect (a stage pose), any focus.
//
//  * Dye planes are world-anchored (zPlaneNm); each is convolved with the
//    PSF at its defocus by FFT. Its spectrum depends only on its dyes and
//    their weights, so it is cached (per plane, channel and resolution
//    level): a focus change only re-pairs cached plane spectra with cached
//    kernel spectra (one multiply-add per frequency and plane) plus one
//    inverse FFT per channel.
//  * Focus bands: a PSF plane whose spectrum is (almost) confined to the low
//    frequencies is convolved on a 2x or 4x coarser grid (dyes cloud-in-cell
//    binned, the binning deconvolved) and its spectrum embedded back. A plane
//    goes coarse only if the kernel energy it cannot represent plus the
//    binning's alias energy (white source) is below kBandEpsilon of its total
//    (<= 0.1% rms of that plane's light).
//  * Sub-cell stage positions: the image is resampled to the camera by a
//    Fourier phase ramp (exact for band-limited images: pitch <=
//    lambda / (4 NA)), so the dyes' binning does not depend on the pose.
//  * Bleaching: the frame's per-column weights wb are expressed in a basis
//    anchored at some frame: wb = sum_j a_j phi_j. With the stage and the
//    illumination fixed, wb evolves as wb_anchor exp(-t dD / B): columns
//    that share a frame dose dD share a factor (one basis map per distinct dD
//    value, <= kMaxGroups; a square illumination has one), otherwise a
//    Chebyshev expansion in dD (kChebTerms maps). Every frame is checked
//    against the basis (1e-5 of the peak weight) and re-anchored when it
//    does not fit, so the image is always that of wb. A host clock gives
//    its own rates (SetWeightRates: the light now) and weights per tile
//    (SetWeightMap).
class PlaneConvolution
{
public:
   PlaneConvolution();
   // The plane factor of a 3D excitation (nullptr: 1 everywhere, the default). A factor with another key drops the
   // plane spectra; takes effect at the next Update.
   void SetPlaneFactor(std::shared_ptr<const PlaneLightFactor> f);
   // Bleaching weights per height band (a host clock that differs in height: the illumination history's z bands):
   // wb then holds nBands x the grid cells, band b (edges: world um, ascending) for the dye planes whose centre lies in
   // it. Empty (the default): one band, wb per cell.
   void SetWeightBands(const std::vector<double>& edgesUm);
   // Bleaching weights per map entry (2026-10-15, BleachWeightMap: a host clock's entries, read per cell between
   // them): wb holds map.count entries (per band). Null (the default): one weight per cell. Shared (compared by pointer
   // first, then by value; the grid's rect must be the one it was made for).
   void SetWeightMap(std::shared_ptr<const BleachWeightMap> map);
   // The bleach rate of each wb entry (2026-10-14; a host clock under a shaped beam: the light now, relative): with the
   // pose fixed, a frame's weights are wb_anchor exp(-tau rate), so the basis groups by rate (<= kMaxGroups values) or
   // expands in it (Chebyshev in rate / its largest), with as many terms as it takes to hold to tauPerRate x the
   // largest rate before it is rebuilt (kChebTerms at most). Null: by dose.
   void SetWeightRates(std::shared_ptr<const std::vector<float>> rates, double tauPerRate);
   // Shares a dye tile cache (a prefetch scene and the live scene).
   void SetTiles(std::shared_ptr<DensityTiles> tiles) { tiles_ = std::move(tiles); }
   const std::shared_ptr<DensityTiles>& Tiles() const { return tiles_; }

   // (Re)builds whatever changed: the grid rect and dyes (pose, grid
   // settings, world), the kernels (PSF, rect), the illumination and dose
   // maps, the spectra and images of the focus. False (with err) on a
   // failure.
   bool Update(SampleSource& src, const IlluminationPattern& pattern, const PlaneConvolutionSpec& spec,
               const PlanePsf& psf, std::string& err);
   // The same from a dye grid built elsewhere (tests, synthetic samples);
   // its rect must be GridSpecFor(pattern, spec)'s.
   bool UpdateFromGrid(const DensityGrid& grid, const IlluminationPattern& pattern,
                       const PlaneConvolutionSpec& spec, const PlanePsf& psf, std::string& err);
   // The grid a spec renders on: the world-anchored cells covering the FOV at
   // pitch pixel / upscale, grown by the margin where the pattern still
   // excites, and the z slab. fovCellX/Y: grid cell of the FOV corner,
   // fracX/Y: its sub-cell offset in [0, 1).
   static DensityGridSpec GridSpecFor(const IlluminationPattern& pattern, const PlaneConvolutionSpec& spec,
                                        unsigned* fovCellX = nullptr, unsigned* fovCellY = nullptr,
                                        double* fracX = nullptr, double* fracY = nullptr);

   const DensityGridSpec& Grid() const { return rect_; }
   double AxisXUm() const { return axisX_; }
   double AxisYUm() const { return axisY_; }
   // Emitted photons per unbleached dye in one frame, per grid column.
   const std::vector<float>& FrameDose() const { return dD_; }
   long Dyes() const { return dyes_.nBleaching + dyes_.nPersistent; }
   long BleachingDyes() const { return dyes_.nBleaching; }
   long ClampedDyes() const { return clamped_; }
   unsigned FftSize() const { return std::max(nx_, ny_); }
   unsigned FftSizeX() const { return nx_; }
   unsigned FftSizeY() const { return ny_; }
   int KernelRadius() const { return R_; }
   int PsfPlanes() const
   {
      std::lock_guard<std::mutex> lk(kernels_->mutex);
      return static_cast<int>(kernels_->map.size());
   }
   // This scene reads and fills the kernel spectra of `other` (the same PSF and grid: a pattern's state scenes).
   void ShareKernels(const PlaneConvolution& other) { kernels_ = other.kernels_; }
   // Dye planes of the current focus per resolution level (full, 1/2, 1/4).
   const unsigned* PlanesPerLevel() const { return planesPerLevel_; }
   size_t CachedSpectraBytes() const { return cacheBytes_; }
   // Adds what the scene holds to r (MemoryReport.h; the shared tiles and kernel store once).
   void AddMemory(MemoryReport& r) const;

   // Per-column camera photons per bleaching dye for a frame of a fresh sample (D0 = framesBefore x dD).
   void FreshBleachWeights(double framesBefore, std::vector<float>& wb) const;

   // Anchors the bleaching basis at wb (spectra and images of every basis
   // map for the current focus). single: one map, wb itself (it holds that
   // frame only).
   void SetBleachWeights(const std::vector<float>& wb, bool single = false);
   // The dye tiles around the scene's rect made ahead (DensityTiles::Prefetch). True when none is missing.
   bool PrefetchTiles(SampleSource& src, double marginUm, double budgetMs);
   // The basis as the SetBleachWeights that left BasisSerial() == serial made it, its images at the scene's focus now
   // (after an Update that moved the focus alone): no channel is built again, so their plane spectra are the cache's
   // (2026-11-29: a drifting movie anchored the same weights again at every 10 nm of focus). False when that basis
   // no longer stands: SetBleachWeights then.
   bool RefocusBleachImages(unsigned long long serial);
   unsigned long long BasisSerial() const { return basisSerial_; }
   // True (and a) if wb is in the anchored basis: wb = sum_j a_j phi_j.
   bool BleachCoefficients(const std::vector<float>& wb, std::vector<double>& a) const;
   // ... with a Chebyshev basis' first coefTerms_ terms alone (the rest 0), held to the same tolerance: a basis still
   // being made.
   mutable size_t coefTerms_ = ~size_t(0);
   bool stepBasis_ = true;
   // The weight entries (SetWeightMap's, per band) some dye cell of the slab reads: its tile and, interpolated, the four
   // nodes around it, in its plane's band (a population whose weights cost per entry computes these alone; the others
   // stay 0). Empty without a weight map.
   void UsedWeights(std::vector<uint8_t>& used) const;
   // The coefficients of the anchor weights themselves.
   std::vector<double> AnchorCoefficients() const;
   // Kept for one-map bases (a uniform frame dose): wb = c x the anchor.
   bool ScalarOfBleaching(const std::vector<float>& wb, double& c) const;

   // The images of the current focus (thread-safe to read and Render from).
   const PlaneImages& Images() const { return images_; }
   // Adds the frame with bleach coefficients a to cam (width x height).
   void RenderCoefficients(const std::vector<double>& a, std::vector<float>& cam) const { images_.Render(a, cam); }
   // One frame: the basis coefficients when wb fits, else SetBleachWeights
   // first. Adds to cam. With host rates a new basis (the rates, map, groups or
   // bands changed: a new pose) starts single (one image: a stage move or a
   // drag renders one frame per pose), and the full basis follows when a
   // further frame does not fit it (2026-10-14: a Chebyshev basis is 5-9
   // images).
   void RenderFrame(const std::vector<float>& wb, std::vector<float>& cam);
   // One frame at exactly wb: the basis coefficients when wb fits, else a basis of wb alone (one image, never the full
   // basis): a structured pattern's state that a movie draws in a few frames only (2026-11-03). Adds to cam.
   void RenderExact(const std::vector<float>& wb, std::vector<float>& cam);
   // A live frame of a structured pattern's state (2026-11-11; the host: one frame per movie, the state's scene kept
   // across the pattern's cycles): RenderFrame without a pause. The basis in use renders every frame it holds; its
   // successor is made one channel image per frame -- started at kPrebuildAt of the basis' span, or by a frame it no
   // longer holds (that frame from the new basis' first image) --, and each frame neither holds is rendered at its
   // own weights (RenderExact's image, the basis left alone). A function of the frames' requests (no thread), so the
   // viewer's live frames stay reproducible; within the basis' tolerance of RenderExact (a few ADU).
   void RenderFrameProgressive(const std::vector<float>& wb, std::vector<float>& cam);
   // The next window's basis made ahead (2026-11-11; a host whose weight entries change at known times -- a live
   // state's map that changes with height, its bands per window): PrepareNext starts it for that window's bands, map,
   // rates and weights at its start (RenderFrameProgressive makes it an image per frame meanwhile; again with the same
   // inputs: nothing), Prepared says whether it is the one being made, and AdoptPrepared, when the window has come
   // (called before SetWeightBands / SetWeightMap / SetWeightRates with that window's), finishes and takes it: the
   // inputs change without dropping the basis. Windowed: no basis is started late in its span (the next window's is).
   // A plain live scene (no pattern, 2026-11-13): RenderFrameProgressive draws as RenderFrame does (a basis that no
   // longer holds: a new one at once) and only makes the successor ahead, kPendingPlanesPerFrame planes a frame while
   // the basis holds (past kPrebuildAt of its span), its spectra kept: no ~100-170 ms frame where a basis ends.
   void SetSuccessorOnly(bool on) { successorOnly_ = on; }
   // (the basis after a step over several frames, kStepPlanesPerFrame below; false: whole in the next frame)
   void SetStepBasis(bool on) { stepBasis_ = on; }
   // How closely a Chebyshev bleach basis holds its frames, as a fraction of the weights (the terms dropped sum to
   // at most this; a frame is taken from the basis when every weight is within twice it): kBasisTolerance 1e-6 by
   // default (then the check is the 1e-5 of before, bit for bit). A live stepping pattern's states take 1e-4
   // (2026-11-29, the user's choice: 5 images per state and window instead of 7).
   static constexpr double kBasisTolerance = 1e-6;
   void SetBasisTolerance(double rel) { basisTol_ = rel > kBasisTolerance ? rel : kBasisTolerance; }
   void SetWindowed(bool on) { windowed_ = on; }
   // windowSec: the window's start (the host's time): a basis is taken only when its window has begun (2026-11-11:
   // the next window's entries can equal the current ones; taken at once, unmade, LatticeSIM3D stalled 3 s a state).
   bool Prepared(const std::vector<double>& edgesUm, const std::shared_ptr<const BleachWeightMap>& map,
                 const std::shared_ptr<const std::vector<float>>& rates, double windowSec) const;
   void PrepareNext(const std::vector<double>& edgesUm, std::shared_ptr<const BleachWeightMap> map,
                    std::shared_ptr<const std::vector<float>> rates, double tauPerRate, const std::vector<float>& wb,
                    double windowSec);
   bool AdoptPrepared(const std::vector<double>& edgesUm, const std::shared_ptr<const BleachWeightMap>& map,
                      const std::shared_ptr<const std::vector<float>>& rates, double tauPerRate, double windowSec);
   // The same with the sample moved by (dxCells, dyCells) grid cells
   // (RenderShiftedImages; needs SetKeepSpectra, else unshifted).
   void RenderFrameShifted(const std::vector<float>& wb, double dxCells, double dyCells, std::vector<float>& cam);
   bool LastFrameFast() const { return lastFast_; }
   // Live (2026-10-29): a frame past kPrebuildAt of a Chebyshev basis' span (the decay it was made to hold) starts
   // the next basis, anchored at that frame, on a thread of its own (a copy of the scene, half the cores); the
   // frames go on from the basis in use, and the first one after the new basis is made takes it, unless what it was
   // made from has changed (its images made again if the scene refocused or moved). A frame the basis in use no
   // longer holds waits for the one being made. So a steady view no longer stalls for a rebuild (dSTORM: ~0.6 s per
   // scene every few seconds; drift ~0.3 s). A new pose's or weights' basis is still made at once. Off (default):
   // every basis made at once, so a movie's frames do not depend on timing. Native only.
   void SetAsyncBasis(bool on);
   static constexpr double kPrebuildAt = 0.4;
   // Takes a basis made on that thread (wait: waits for one being made); true if one was taken.
   bool TakeAsyncBasis(bool wait = false);
   // The bleach basis no longer describes the dyes' path (another light lit them since it was made): the next frame
   // makes a new one.
   void ForgetBleachBasis() { InvalidateBleach(); }
   // A rate population's frames without a pass over its weights (2026-10-15): frame k of weights wb0 is
   // wb0 x exp(-rate k) (the scene's rates, SetWeightRates). AnchorDecay holds wb0 in a Chebyshev basis (as
   // BleachCoefficients does) and gives its decay from the basis' anchor, its largest deviation from that and the
   // basis; RenderDecayed renders frame k from the basis' images (as RenderFrame / RenderFrameShifted of its weights)
   // while the basis is that one and its series holds the decay to BleachCoefficients' tolerance, else returns false
   // (render the weights).
   struct DecayAnchor
   {
      unsigned long long serial = 0;
      double d0 = 0.0, dev = 0.0;
   };
   bool AnchorDecay(const std::vector<float>& wb0, DecayAnchor& an) const;
   bool RenderDecayed(const DecayAnchor& an, double k, bool shifted, double dxCells, double dyCells,
                      std::vector<float>& cam);

   // Images at other focus positions (world z of the focal plane) for the
   // same pose, weights and basis -- a z series. Computed in parallel over
   // the positions; the scene's own focus is unchanged.
   bool FocusSeries(const std::vector<double>& focusWorldUm, std::vector<PlaneImages>& out, std::string& err);
   // Changes whenever the images of any focus would change other than by the
   // focus itself (pose, weights, bleach basis, PSF): FocusSeries results
   // stay valid while it does not.
   unsigned long long ImagesVersion() const { return imagesVersion_; }
   // Moves the scene to a focus whose images FocusSeries made at `version`
   // (no convolution); false if the version is stale.
   bool AdoptFocus(double focusWorldUm, const PlaneImages& images, unsigned long long version);

   // GPU mode: power-of-two FFT sizes and no coarse bands (what the GPU
   // kernels do). Set before the first Update.
   void SetGpuMode(bool on) { gpuMode_ = on; }
   // Images carry their full-grid spectra (PlaneImages::HasSpectra; a
   // drifting sample). Focus work then runs on the CPU (the accelerator
   // returns images only). Set before an Update.
   void SetKeepSpectra(bool on) { keepSpectra_ = on; }
   bool KeepSpectra() const { return keepSpectra_; }
   // Drop every cached plane spectrum (the next focus work re-makes what it needs): a structured pattern's state
   // scenes (one per state) keep only their images between frames, as 13 scenes' spectra do not fit (2026-10-31).
   void ReleaseSpectra();
   // A scene that keeps no spectra anyway (a structured pattern's state, above): its CPU images make the plane spectra
   // in batches, each added into the channel's sums in plan order and dropped (ChannelImage: the same bits), so a
   // state holds a batch of spectra at its peak instead of the plan's hundreds (2026-10-31). Set before an Update.
   void SetStreamSpectra(bool on) { stream_ = on; }
   // A synchronous GPU host for the focus work (plane spectra, re-pairing,
   // images); nullptr = the CPU. On a host failure the scene keeps rendering
   // on the CPU and GpuError() says why.
   void SetAccelerator(PlaneAccelerator* acc) { accel_ = acc; }
   bool UsingAccelerator() const { return accel_ != nullptr; }
   // The accelerator could not keep this scene's planes (PlaneAccelerator::Fits): it rendered on the CPU.
   bool AccelTooBig() const { return accelTooBig_; }
   const std::string& GpuError() const { return gpuError_; }
   // The GPU job of the current focus (false if it cannot run on the GPU:
   // not GPU mode, or an FFT beyond kMaxGpuFft); the images it yields go to
   // SetImages (one per job channel, in order).
   bool MakeGpuJob(PlaneGpuJob& job) const;
   // Deferred images: Update / SetBleachWeights plan the focus but leave the
   // images to SetImages (a GPU host) or ComputeCpuImages.
   void SetDeferImages(bool on) { defer_ = on; }
   void ComputeCpuImages();
   bool SetImages(std::vector<std::vector<float>>& images);

   static constexpr double kBandEpsilon = 1e-6;
   // Tests only: a looser band criterion, to exercise the coarse levels with
   // a PSF that (rightly) never meets kBandEpsilon.
   void SetBandEpsilonForTesting(double e) { bandEpsilon_ = e; }
   static constexpr unsigned kMaxGroups = 8;
   static constexpr unsigned kChebTerms = 12;
   static constexpr int kLevels = 3;

private:
   // Process-wide serial numbers for channel versions and scene geometries: a GPU host shared by several scenes (a
   // self-check, the live scene, a prefetch) never sees one scene's keys under another's.
   static unsigned long long NextSerial();
   // Plane spectra a scene drops, freed off the live thread (base/AsyncTrash.h).
   static void TrashSpectra(std::vector<std::vector<cfloat>>&& dead);
   struct KernelSpec
   {
      int level = 0; // coarsest usable level
      std::vector<cfloat> spec[kLevels];
   };
   struct Channel
   {
      int pop = 1;                // 0 bleaching, 1 persistent
      std::vector<float> weight;  // per grid cell (mapped: per weight map entry)
      unsigned long long version = 0;
      bool mapped = false;
      // Mapped: a Chebyshev term's index (its cells read wbRef_ and the rates between the entries), else -1 and the
      // log of each weight (-infinity: none) for the cells between the entries.
      int cheb = -1;
      std::vector<float> logw;
   };
   struct FocusPlan
   {
      struct Dep { long k; int p0; float w0, w1; int level; };
      std::vector<Dep> deps;
      long clamped = 0;
      unsigned perLevel[kLevels] = {0, 0, 0};
   };

   bool Finish(const PlaneConvolutionSpec& spec, const IlluminationPattern& pattern, const PlanePsf& psf,
               bool rectChanged, std::string& err);
   void SetupFft(const PlanePsf& psf, double kernelCapUm, bool keepRadius);
   void MakeKernel(const PlanePsf& psf, int p, KernelSpec& ks) const;
   FocusPlan PlanFocus(const PlanePsf& psf, double focusWorldUm);
   // Makes sure the plane spectra the plans need exist for the channels.
   void FillSpectra(const std::vector<const Channel*>& chans, const std::vector<const FocusPlan*>& plans);
   const std::vector<cfloat>* CachedSpectrum(const Channel& c, long k, int level) const;
   void PlaneSpectrum(const Channel& c, long k, const DensityPlane& pl, int level,
                      std::vector<cfloat>& out) const;
   // The weight of a channel's dyes in cell `cell` of plane k (counts x weight x the plane factor).
   float CellValue(const Channel& c, long k, uint32_t cell, float count) const;
   // CellValue at every cell of a plane's list (vals[i] for cells[i]; = CellValue bit for bit, the plane factor's
   // parts made once per plane).
   void CellValues(const Channel& c, long k, const std::vector<uint32_t>& cells, const std::vector<float>& counts,
                   std::vector<float>& vals) const;
   // A mapped channel's weight at grid cell `cell` between its entries (band: the band's first entry; w: its tile's).
   float MappedWeight(const Channel& c, uint32_t cell, size_t band, float w) const;
   void LogWeights(Channel& c) const;
   // Full-resolution spectrum of a channel at a plan, then its image; the
   // spectrum before the sub-cell shift into keep (if given; empty when the
   // channel has no light).
   void ChannelImage(const Channel& c, const FocusPlan& plan, std::vector<float>& img,
                     std::vector<cfloat>* keep = nullptr) const;
   // ChannelImage in parts (2026-11-13): up to maxPlanes of the plan's planes into the job's spectra per call, true when
   // every plane is in; then ChannelImageFinish (the coarse bands, the shift, the inverse FFT). The same bits as one
   // ChannelImage.
   struct ChannelJob
   {
      int L = 0;
      size_t q = 0;
      bool any = false;
      std::vector<cfloat> S[kLevels];
   };
   bool ChannelImageStep(const Channel& c, const FocusPlan& plan, ChannelJob& job, size_t maxPlanes) const;
   void ChannelImageFinish(ChannelJob& job, std::vector<float>& img, std::vector<cfloat>* keep) const;
   // A live basis' planes made per frame while it is held (MakePendingImage's budget, not under a windowed state).
   static constexpr size_t kPendingPlanesPerFrame = 8;
   // A plain live scene's basis after a step (another pose, focus or weights), made over several frames (2026-11-30,
   // the user's choice): kStepPlanesPerFrame planes a frame, the frames meanwhile from the images made so far
   // (RenderFrameProgressive). SetStepBasis(false): the whole basis in the frame after the step, as before (a host
   // whose frames must not depend on the frames rendered before them: `fresh-basis`, a replay check).
   static constexpr size_t kStepPlanesPerFrame = 24;
   // The next maxPlanes planes ChannelImageStep would add for c into the spectrum cache (FillSpectra), so a step of a
   // scene that keeps its spectra (not Streaming) finds them all.
   void FillStepSpectra(const Channel& c, const FocusPlan& plan, const ChannelJob& job, size_t maxPlanes);
   // The CPU's images make their spectra as they go (SetStreamSpectra, no spectra kept).
   bool Streaming() const { return stream_ && !keepSpectra_; }
   void ImagesFor(const FocusPlan& plan, PlaneImages& out) const;
   std::vector<const Channel*> ActiveChannels() const;
   void Refocus(const PlanePsf& psf);
   void DropChannel(const Channel& c);
   void BuildBleachChannels(const std::vector<float>& wb, bool single);
   void RenderBasisShifted(const std::vector<double>& a, double dxCells, double dyCells, std::vector<float>& cam);

   std::shared_ptr<DensityTiles> tiles_;
   std::shared_ptr<const PlaneLightFactor> planeFactor_;
   bool planeFactorChanged_ = false;
   std::vector<double> weightBands_;   // SetWeightBands
   std::shared_ptr<const BleachWeightMap> weightMap_;         // SetWeightMap
   std::shared_ptr<const std::vector<float>> weightRates_;       // SetWeightRates
   double rateTau_ = 0.0;
   // A dose-group basis (not cheb_): each weight's channel (-1: none; the
   // channels' supports are disjoint) and each channel's largest weight.
   std::vector<int32_t> cellChannel_;
   std::vector<size_t> channelMax_;
   PlaneConvolutionSpec spec_;
   bool haveSpec_ = false;
   DensityGridSpec rect_;
   DensityPlanes dyes_;
   const PlanePsf* psf_ = nullptr;
   unsigned fovX0_ = 0, fovY0_ = 0;
   double fracX_ = 0.0, fracY_ = 0.0;
   double axisX_ = 0.0, axisY_ = 0.0;
   std::vector<float> illum_, dD_, wp_;
   // dD_ takes few distinct values (the illumination pattern's levels):
   // dDLevels_ lists them and dDLevel_[i] indexes dD_[i]'s (empty when there
   // are more than kMaxDoseLevels), so FreshBleachWeights evaluates the
   // bleaching integral once per level instead of once per column.
   std::vector<float> dDLevels_;
   std::vector<uint16_t> dDLevel_;
   static constexpr size_t kMaxDoseLevels = 256;
   void IndexFrameDoses();
   // FFT sizes (levels: n / 1, 2, 4), kernel radius.
   unsigned nx_ = 0, ny_ = 0;
   int R_ = 0;
   int levels_ = 1;
   RealFft2d fft_[kLevels];
   // The kernel spectra per PSF plane on this grid, in a store scenes of one PSF and grid can share (a structured
   // pattern's state scenes, ShareKernels; 2026-10-31: 13 stores of ~60 MB at a 40 nm pixel): every access under its
   // mutex (map nodes are stable; the store is cleared only on a new FFT shape, which its sharers change together).
   struct KernelStore
   {
      std::mutex mutex;
      std::map<int, KernelSpec> map;
   };
   std::shared_ptr<KernelStore> kernels_ = std::make_shared<KernelStore>();
   const KernelSpec* KernelAt(int p) const
   {
      std::lock_guard<std::mutex> lk(kernels_->mutex);
      auto it = kernels_->map.find(p);
      return it == kernels_->map.end() ? nullptr : &it->second;
   }
   long kernelsVersion_ = -1;
   // Channels: [0] persistent (may be unused), [1..] bleach basis maps.
   Channel persistent_;
   std::vector<Channel> bleach_;
   // Bleach basis: groups (distinct frame dose values) or Chebyshev in dD (with SetWeightRates: in the rate).
   bool bleachValid_ = false, cheb_ = false;
   std::vector<float> groupDose_;
   float doseMax_ = 0.0f;   // the largest dose (rate) of a weight
   std::vector<float> wbRef_, lwRef_;   // lwRef_: log wbRef_ (-infinity: 0), a mapped Chebyshev basis's cells
   // A Chebyshev basis: its serial, the entry its coefficients read the decay from, its largest weight and each rate
   // bin's (RenderDecayed).
   unsigned long long basisSerial_ = 0;
   size_t chebRef_ = 0;
   double wbRefMax_ = 0.0;
   std::vector<double> rateBinMax_;
   static constexpr size_t kRateBins = 64;
   // The basis's rates: SetWeightRates' at the build (else empty: dD).
   std::shared_ptr<const std::vector<float>> basisRates_;
   float RateOf(size_t i) const { return basisRates_ ? (*basisRates_)[i] : dD_[i % dD_.size()]; }
   // Plane spectra cache: (channel version, plane k, level) -> spectrum.
   struct CacheEntry
   {
      std::vector<cfloat> spec;
      unsigned long long used = 0;
   };
   std::map<std::tuple<unsigned long long, long, int>, CacheEntry> cache_;
   size_t cacheBytes_ = 0, cacheBudget_ = 0;
   mutable unsigned long long cacheClock_ = 0;
   FocusPlan plan_;
   PlaneImages images_;
   long clamped_ = 0;
   unsigned planesPerLevel_[kLevels] = {0, 0, 0};
   bool lastFast_ = false;
   double bandEpsilon_ = kBandEpsilon;
   unsigned long long imagesVersion_ = 1;
   bool gpuMode_ = false, defer_ = false, keepSpectra_ = false, stream_ = false;
   PlaneAccelerator* accel_ = nullptr;
   std::string gpuError_;
   bool accelTooBig_ = false;
   unsigned long long geometry_ = 0;
   // SetAsyncBasis: the basis being made (a copy of the scene and its thread; a copy of a scene has none).
   struct AsyncBasis;
   struct AsyncSlot
   {
      std::unique_ptr<AsyncBasis> p;
      AsyncSlot();
      ~AsyncSlot();
      AsyncSlot(const AsyncSlot&);
      AsyncSlot& operator=(const AsyncSlot&);
      AsyncSlot(AsyncSlot&&) noexcept;
      AsyncSlot& operator=(AsyncSlot&&) noexcept;
   };
   bool asyncOn_ = false;
   AsyncSlot async_;
   // Bumped when the bleach channels' inputs change (weights, map, rates, bands, grid: a basis made before is stale),
   // and when the focus plan or the pose does (its images are).
   unsigned long long basisInputs_ = 0, focusSerial_ = 0;
   // A copy making an async basis: its stop flag and its threads (nullptr: the shared ones).
   const std::atomic<bool>* cancel_ = nullptr;
   ParallelPool* pool_ = nullptr;
   void InvalidateBleach();
   // A frame's weights wb that the basis does not hold: a new basis.
   void NewBasis(const std::vector<float>& wb);
   // BleachCoefficients with the async basis (taken when made; waited for when wb is beyond the basis in use; the
   // next one started late in its span).
   bool FitBasis(const std::vector<float>& wb, std::vector<double>& a);
   // A Chebyshev basis with host rates: the decay (rate x time, at the largest rate) it was made to hold; else 0.
   double spanTau_ = 0.0;
   // RenderFrameProgressive: a basis (its channels, their parameters and images) apart from the scene's, swapped in
   // to build or to draw it (BuildBleachChannels, ChannelImage and MappedWeight read the scene's members).
   struct BasisParts
   {
      std::vector<Channel> bleach;
      std::vector<float> groupDose;
      std::vector<int32_t> cellChannel;
      std::vector<size_t> channelMax;
      bool valid = false, cheb = false;
      float doseMax = 0.0f;
      std::vector<float> wbRef, lwRef;
      size_t chebRef = 0;
      double wbRefMax = 0.0, spanTau = 0.0;
      std::vector<double> rateBinMax;
      std::shared_ptr<const std::vector<float>> basisRates;
      std::vector<std::vector<float>> images;
   };
   void SwapBasis(BasisParts& b);   // the scene's basis <-> b (images_.bleach <-> b.images)
   struct Pending
   {
      BasisParts b;
      size_t made = 0;
      bool active = false;
      unsigned long long inputs = 0, focus = 0;
      // PrepareNext: the window's inputs it is made for (swapped in to make it).
      bool prepared = false;
      std::vector<double> bands;
      std::shared_ptr<const BleachWeightMap> map;
      std::shared_ptr<const std::vector<float>> rates;
      double rateTau = 0.0, windowSec = 0.0;
      ChannelJob job;   // the image being made, between calls
   };
   Pending pending_;
   bool windowed_ = false;
   void SwapPreparedInputs();   // the scene's weight bands, map, rates <-> pending_'s (prepared)
   // The decay (rate x time at the reference entry) of wb from the basis' anchor (BleachCoefficients' tau); -1: none.
   double ChebTau(const std::vector<float>& wb) const;
   void StartPending(const std::vector<float>& wb);
   void MakePendingImage(size_t maxPlanes = std::numeric_limits<size_t>::max());   // (whole: the image done now)
   bool successorOnly_ = false;
   double basisTol_ = kBasisTolerance;
   void AdoptPending();
   // The frame of wb from a basis of wb alone (RenderExact's), the scene's basis untouched; or from the pending
   // basis' first image (fromPending).
   void RenderOneOff(const std::vector<float>& wb, bool fromPending, std::vector<float>& cam);
   void StartAsyncBasis(const std::vector<float>& wb);
   void TrimCache(unsigned long long keepStamp);
   // The bleach channels' images at the plan (the accelerator's, else the CPU's).
   void MakeBleachImages();
   bool JobFor(const FocusPlan& plan, const std::vector<const Channel*>& chans, PlaneGpuJob& job) const;
   // Images of the plan's channels on the accelerator; false (accelerator
   // dropped, gpuError_ set) on a failure.
   bool AccelImages(const FocusPlan& plan, const std::vector<const Channel*>& chans,
                    std::vector<std::vector<float>>& out);
};

// The frames of a drifting sample (Drift.h): the scene's images on the
// drift's focus grid around each base focus (FocusSeries, remade whenever the
// scene's images change), each frame interpolated in z and shifted in xy
// (RenderShiftedImages). The scene must keep spectra (SetKeepSpectra) and
// its illumination cover the FOV grown by the xy drift.
class PlaneDriftFrames
{
public:
   // baseFocusWorldUm: the undrifted focal planes (the Z stage, or each
   // position of a z sequence).
   void Begin(const DriftBounds& b, const std::vector<double>& baseFocusWorldUm);
   // Brings the focus images up to date with the scene; false with err.
   bool Refresh(PlaneConvolution& scene, std::string& err);
   // Adds the frame of base focus `base`, drift d and bleach coefficients a
   // to cam. Thread-safe after Refresh.
   void Render(const PlaneConvolution& scene, size_t base, const DriftNm& d, const std::vector<double>& a,
               std::vector<float>& cam) const;

private:
   DriftFocusGrid grid_;
   std::vector<double> base_;
   std::vector<PlaneImages> series_; // base-major, grid_.n per base
   unsigned long long version_ = 0;
   bool have_ = false;
};

// A stage move keeps a scene's kernel spectra (they depend on its FFT shape and PSF only); true makes them again on
// every rect change, as before 2026-11-13 (the same frames: ctest live_scope's reference, SetScopeShortcuts).
void SetPlaneKernelsPerRect(bool on);

} // namespace sim
