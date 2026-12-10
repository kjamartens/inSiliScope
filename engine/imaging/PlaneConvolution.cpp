// SPDX-License-Identifier: BSD-3-Clause
// The plane convolution's scene (PlaneConvolution.h): its grid and dyes, the FFT sizes, the kernel spectra and the focus plan.

#include "imaging/PlaneConvolution.h"
#include "imaging/ImageShift.h"

#include "sample/Sample.h"
#include "motion/Drift.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/KernelSplat.h"

#include "insiliscope/insiliscope.h"
#include "base/AsyncTrash.h"
#include "base/MemoryReport.h"
#include "base/Parallel.h"
#include "base/Timing.h"

#include <algorithm>
#include <cmath>
#include <atomic>
#include <limits>
#include <deque>
#include <set>
#if !defined(__EMSCRIPTEN__)
#include <condition_variable>
#include <thread>
#endif

namespace sim {

// SetPlaneKernelsPerRect.
static std::atomic<bool> g_kernelsPerRect{false};
void SetPlaneKernelsPerRect(bool on)
{
   g_kernelsPerRect = on;
}

namespace {

const double kPi = 3.14159265358979323846;

size_t DefaultSpectraBudget()
{
#if defined(__EMSCRIPTEN__)
   return size_t(256) << 20;
#else
   return size_t(1024) << 20;
#endif
}

// Floor of x, snapping values within 1e-9 of an integer onto it (world
// coordinates / pitch that should land on a cell boundary).
long SnapFloor(double x)
{
   const double r = std::round(x);
   if (std::fabs(x - r) < 1e-9)
      return static_cast<long>(r);
   return static_cast<long>(std::floor(x));
}

double Sinc(double x)
{
   return std::fabs(x) < 1e-12 ? 1.0 : std::sin(x) / x;
}

} // namespace

unsigned long long PlaneConvolution::NextSerial()
{
   static std::atomic<unsigned long long> next{1};
   return next.fetch_add(1);
}

void PlaneConvolution::TrashSpectra(std::vector<std::vector<cfloat>>&& dead)
{
   if (!dead.empty())
      AsyncTrash::Get().Put(std::make_shared<std::vector<std::vector<cfloat>>>(std::move(dead)));
}

// ---- Scene -------------------------------------------------------------------

PlaneConvolution::PlaneConvolution() : tiles_(std::make_shared<DensityTiles>()), cacheBudget_(DefaultSpectraBudget())
{
}

DensityGridSpec PlaneConvolution::GridSpecFor(const IlluminationPattern& pattern, const PlaneConvolutionSpec& spec,
                                             unsigned* fovCellX, unsigned* fovCellY, double* fracX, double* fracY)
{
   const int u = std::max(1, spec.grid.upscale);
   const double pitch = spec.pixelUm / u;
   // Pixel X's centre is at originX + X pixelUm (the SR renderer's
   // convention), so the FOV spans [originX - pixel/2, ...); the axis is its
   // centre.
   const double axisX = spec.originXUm + (spec.width - 1) / 2.0 * spec.pixelUm;
   const double axisY = spec.originYUm + (spec.height - 1) / 2.0 * spec.pixelUm;
   const double fx0 = spec.originXUm - spec.pixelUm / 2, fy0 = spec.originYUm - spec.pixelUm / 2;
   const double fx1 = fx0 + spec.width * spec.pixelUm, fy1 = fy0 + spec.height * spec.pixelUm;
   // Where the pattern still excites beyond the FOV (dyes elsewhere are
   // dark), at most marginUm.
   double sx0, sy0, sx1, sy1;
   pattern.Support(sx0, sy0, sx1, sy1);
   const double m = std::max(0.0, spec.marginUm);
   const double ex0 = std::min(fx0, std::max(axisX + sx0, fx0 - m)), ex1 = std::max(fx1, std::min(axisX + sx1, fx1 + m));
   const double ey0 = std::min(fy0, std::max(axisY + sy0, fy0 - m)), ey1 = std::max(fy1, std::min(axisY + sy1, fy1 + m));

   DensityGridSpec g;
   g.pitchUm = pitch;
   // World-anchored cells: [i pitch, (i + 1) pitch). One extra cell past the
   // FOV's far edge holds the sub-cell shift.
   g.ix0 = SnapFloor(ex0 / pitch);
   g.iy0 = SnapFloor(ey0 / pitch);
   const long ix1 = std::max(-SnapFloor(-ex1 / pitch), SnapFloor(fx1 / pitch) + 1);
   const long iy1 = std::max(-SnapFloor(-ey1 / pitch), SnapFloor(fy1 / pitch) + 1);
   g.nx = static_cast<unsigned>(ix1 - g.ix0);
   g.ny = static_cast<unsigned>(iy1 - g.iy0);
   g.x0Um = g.ix0 * pitch;
   g.y0Um = g.iy0 * pitch;
   const long cx = SnapFloor(fx0 / pitch), cy = SnapFloor(fy0 / pitch);
   if (fovCellX)
      *fovCellX = static_cast<unsigned>(cx - g.ix0);
   if (fovCellY)
      *fovCellY = static_cast<unsigned>(cy - g.iy0);
   if (fracX)
      *fracX = std::max(0.0, fx0 / pitch - cx);
   if (fracY)
      *fracY = std::max(0.0, fy0 / pitch - cy);
   g.zPlaneUm = std::max(1e-3, spec.grid.zPlaneNm / 1000.0);
   if (spec.slabHalfUm > 0.0)
   {
      g.zMinUm = spec.slabCentreUm - spec.slabHalfUm;
      g.zMaxUm = spec.slabCentreUm + spec.slabHalfUm;
   }
   else
   {
      g.zMinUm = kColumnMinUm;
      g.zMaxUm = kColumnMaxUm;
   }
   return g;
}

void PlaneConvolution::SetPlaneFactor(std::shared_ptr<const PlaneLightFactor> f)
{
   const bool same = (!f && !planeFactor_) || (f && planeFactor_ && f->key == planeFactor_->key);
   planeFactor_ = std::move(f);
   planeFactorChanged_ = planeFactorChanged_ || !same;
}

void PlaneConvolution::SetWeightMap(std::shared_ptr<const BleachWeightMap> map)
{
   if (map && (map->tile.empty() || map->count == 0))
      map.reset();
   if (map == weightMap_)
      return;
   const bool same = map && weightMap_ && *map == *weightMap_;
   weightMap_ = std::move(map);
   if (!same)
      InvalidateBleach();
}

void PlaneConvolution::SetWeightRates(std::shared_ptr<const std::vector<float>> rates, double tauPerRate)
{
   rateTau_ = tauPerRate;
   if (rates && rates->empty())
      rates.reset();
   if (rates == weightRates_)
      return;
   const bool same = rates && weightRates_ && *rates == *weightRates_;
   weightRates_ = std::move(rates);
   if (!same)
      InvalidateBleach();
}

void PlaneConvolution::SetWeightBands(const std::vector<double>& edgesUm)
{
   if (edgesUm == weightBands_)
      return;
   weightBands_ = edgesUm;
   InvalidateBleach();   // the anchored basis was per cell or per other bands
}

void PlaneConvolution::UsedWeights(std::vector<uint8_t>& used) const
{
   used.clear();
   if (!weightMap_)
      return;
   const BleachWeightMap& M = *weightMap_;
   const size_t nc = M.count, n = nc * (weightBands_.size() + 1);
   used.assign(n, 0);
   const DensityGridSpec& g = rect_;
   const double dz = g.zPlaneUm;
   const long kLo = SnapFloor(g.zMinUm / dz), kHi = -SnapFloor(-g.zMaxUm / dz);
   for (auto it = dyes_.planes.lower_bound(kLo); it != dyes_.planes.end() && it->first < kHi; ++it)
   {
      // (CellValue's band of the plane's centre.)
      size_t band = 0;
      if (n > nc && nc > 0)
      {
         const double zc = (it->first + 0.5) * dz;
         band = nc * static_cast<size_t>(std::upper_bound(weightBands_.begin(), weightBands_.end(), zc) - weightBands_.begin());
      }
      for (uint32_t cell : it->second.cell[0])
      {
         used[band + M.tile[cell]] = 1;
         const uint32_t c0 = M.corner[cell];
         if (c0 != BleachWeightMap::kNone)
         {
            used[band + c0] = 1;
            used[band + c0 + 1] = 1;
            used[band + c0 + M.nx] = 1;
            used[band + c0 + M.nx + 1] = 1;
         }
      }
   }
}

float PlaneConvolution::MappedWeight(const Channel& c, uint32_t cell, size_t band, float w) const
{
   const BleachWeightMap& m = *weightMap_;
   const uint32_t c0 = m.corner[cell];
   if (c0 == BleachWeightMap::kNone)
      return w;
   const size_t i0 = band + c0, idx[4] = { i0, i0 + 1, i0 + m.nx, i0 + m.nx + 1 };
   const std::vector<float>& ref = c.cheb >= 0 ? wbRef_ : c.weight;
   const std::vector<float>& lw = c.cheb >= 0 ? lwRef_ : c.logw;
   if (ref[idx[0]] == ref[idx[1]] && ref[idx[0]] == ref[idx[2]] && ref[idx[0]] == ref[idx[3]] &&
       (c.cheb < 0 || (RateOf(idx[0]) == RateOf(idx[1]) && RateOf(idx[0]) == RateOf(idx[2]) &&
                       RateOf(idx[0]) == RateOf(idx[3]))))
      return w;   // (one value: the tile's, exactly)
   const double fx = m.fx[cell], fy = m.fy[cell];
   const double b[4] = { (1.0 - fx) * (1.0 - fy), fx * (1.0 - fy), (1.0 - fx) * fy, fx * fy };
   double l = 0.0, r = 0.0;
   for (int q = 0; q < 4; ++q)
   {
      if (b[q] == 0.0)
         continue;
      const float v = lw[idx[q]];
      if (!(v > -std::numeric_limits<float>::infinity()))
         return w;   // a corner without weight (unlit, another group)
      l += b[q] * v;
      if (c.cheb >= 0)
         r += b[q] * RateOf(idx[q]);
   }
   if (c.cheb < 0)
      return static_cast<float>(std::exp(l));
   // Chebyshev term j at the cell's rate (BuildBleachChannels' recurrence).
   const double y = 2.0 * r / doseMax_ - 1.0;
   double t0 = 1.0, t1 = y, v = 1.0;
   for (int j = 0; j <= c.cheb; ++j)
   {
      v = j == 0 ? t0 : (j == 1 ? t1 : 0.0);
      if (j >= 2)
      {
         v = 2.0 * y * t1 - t0;
         t0 = t1;
         t1 = v;
      }
   }
   return static_cast<float>(std::exp(l) * v);
}

void PlaneConvolution::LogWeights(Channel& c) const
{
   c.logw.resize(c.weight.size());
   for (size_t i = 0; i < c.weight.size(); ++i)
      c.logw[i] = c.weight[i] > 0.0f ? static_cast<float>(std::log(static_cast<double>(c.weight[i])))
                                     : -std::numeric_limits<float>::infinity();
}

float PlaneConvolution::CellValue(const Channel& c, long k, uint32_t cell, float count) const
{
   size_t wi = cell;
   size_t nc = dD_.size();
   if (c.mapped)
   {
      wi = weightMap_->tile[cell];
      nc = weightMap_->count;
   }
   size_t band = 0;
   if (c.weight.size() > nc && nc > 0)
   {
      // Banded weights: the band of plane k's centre.
      const double zc = (k + 0.5) * rect_.zPlaneUm;
      band = nc * static_cast<size_t>(std::upper_bound(weightBands_.begin(), weightBands_.end(), zc) - weightBands_.begin());
      wi += band;
   }
   const float w = c.mapped ? MappedWeight(c, cell, band, c.weight[wi]) : c.weight[wi];
   const float v = count * w;
   if (!planeFactor_ || v == 0.0f)
      return v;
   const DensityGridSpec& g = rect_;
   const double dz = g.zPlaneUm;
   const double x = (g.ix0 + static_cast<long>(cell % g.nx) + 0.5) * g.pitchUm - axisX_;
   const double y = (g.iy0 + static_cast<long>(cell / g.nx) + 0.5) * g.pitchUm - axisY_;
   return v * planeFactor_->At(k, k * dz, (k + 1) * dz, x, y);
}

void PlaneConvolution::CellValues(const Channel& c, long k, const std::vector<uint32_t>& cells,
                                const std::vector<float>& counts, std::vector<float>& vals) const
{
   vals.resize(cells.size());
   if (!planeFactor_)
   {
      for (size_t i = 0; i < cells.size(); ++i)
         vals[i] = CellValue(c, k, cells[i], counts[i]);
      return;
   }
   // CellValue's count x weight per cell, then the plane factor at the cells where it is not 0, all at once.
   size_t nc = dD_.size();
   if (c.mapped)
      nc = weightMap_->count;
   size_t band = 0;
   if (c.weight.size() > nc && nc > 0)
   {
      const double zc = (k + 0.5) * rect_.zPlaneUm;
      band = nc * static_cast<size_t>(std::upper_bound(weightBands_.begin(), weightBands_.end(), zc) - weightBands_.begin());
   }
   const DensityGridSpec& g = rect_;
   thread_local std::vector<double> xs, ys;
   thread_local std::vector<uint32_t> at;
   thread_local std::vector<float> f;
   xs.clear();
   ys.clear();
   at.clear();
   for (size_t i = 0; i < cells.size(); ++i)
   {
      const uint32_t cell = cells[i];
      const size_t wi = (c.mapped ? weightMap_->tile[cell] : cell) + band;
      const float w = c.mapped ? MappedWeight(c, cell, band, c.weight[wi]) : c.weight[wi];
      const float v = counts[i] * w;
      vals[i] = v;
      if (v == 0.0f)
         continue;
      at.push_back(static_cast<uint32_t>(i));
      xs.push_back((g.ix0 + static_cast<long>(cell % g.nx) + 0.5) * g.pitchUm - axisX_);
      ys.push_back((g.iy0 + static_cast<long>(cell / g.nx) + 0.5) * g.pitchUm - axisY_);
   }
   f.resize(at.size());
   const double dz = g.zPlaneUm;
   planeFactor_->AtCells(k, k * dz, (k + 1) * dz, xs.data(), ys.data(), at.size(), f.data());
   for (size_t m = 0; m < at.size(); ++m)
      vals[at[m]] = vals[at[m]] * f[m];
}

bool PlaneConvolution::Update(SampleSource& src, const IlluminationPattern& pattern, const PlaneConvolutionSpec& spec,
                            const PlanePsf& psf, std::string& err)
{
   if (spec.width == 0 || spec.height == 0 || !(spec.pixelUm > 0.0))
   {
      err = "WideField: bad frame";
      return false;
   }
   const DensityGridSpec g = GridSpecFor(pattern, spec);
   const bool rectChanged = !haveSpec_ || !g.SameRect(rect_) || spec.worldVersion != spec_.worldVersion ||
                            spec.bleachingMask != spec_.bleachingMask || spec.persistentMask != spec_.persistentMask;
   if (rectChanged)
   {
      haveSpec_ = false; // a failure below leaves no half-built state
      DensityGridSpec column = g;
      column.zMinUm = kColumnMinUm;
      column.zMaxUm = kColumnMaxUm;
      const auto tTiles = TimingClock::now();
      const int bMask = spec.bleachingMask >= 0 ? spec.bleachingMask : src.BleachingMask();
      const int pMask = spec.persistentMask >= 0 ? spec.persistentMask : src.PersistentMask();
      if (!tiles_->Planes(src, column, spec.worldVersion, bMask, pMask, dyes_, err))
         return false;
      TimingLog("wf.scene.dye-tiles", TimingSince(tTiles));
   }
   rect_ = g;
   const auto tFinish = TimingClock::now();
   const bool ok = Finish(spec, pattern, psf, rectChanged, err);
   TimingLog("wf.scene.finish", TimingSince(tFinish));
   return ok;
}

bool PlaneConvolution::UpdateFromGrid(const DensityGrid& grid, const IlluminationPattern& pattern,
                                    const PlaneConvolutionSpec& spec, const PlanePsf& psf, std::string& err)
{
   if (spec.width == 0 || spec.height == 0 || !(spec.pixelUm > 0.0) ||
       !GridSpecFor(pattern, spec).SameRect(grid.spec))
   {
      err = "WideField: dye grid does not match the scene";
      return false;
   }
   haveSpec_ = false;
   dyes_ = DensityPlanes::FromGrid(grid);
   rect_ = GridSpecFor(pattern, spec);
   return Finish(spec, pattern, psf, true, err);
}

bool PlaneConvolution::Finish(const PlaneConvolutionSpec& spec, const IlluminationPattern& pattern,
                            const PlanePsf& psf, bool rectChanged, std::string& err)
{
   (void)err;
   const DensityGridSpec& g = rect_;
   unsigned fx = 0, fy = 0;
   double frx = 0.0, fry = 0.0;
   GridSpecFor(pattern, spec, &fx, &fy, &frx, &fry);
   const double oldAxisX = axisX_, oldAxisY = axisY_;
   axisX_ = spec.originXUm + (spec.width - 1) / 2.0 * spec.pixelUm;
   axisY_ = spec.originYUm + (spec.height - 1) / 2.0 * spec.pixelUm;
   // The plane factor is read at each cell relative to the axis (CellValue): an axis moved over the world-anchored grid
   // (a sub-cell drift of the FOV) changes every cell's weight though the factor's key (its own frame) stays.
   if (planeFactor_ && haveSpec_ && (axisX_ != oldAxisX || axisY_ != oldAxisY))
      planeFactorChanged_ = true;

   // Illumination and the frame dose per grid column.
   const size_t n2 = static_cast<size_t>(g.nx) * g.ny;
   std::vector<float> ill(n2), dD(n2), wp(n2);
   pattern.Sample(g.x0Um - axisX_, g.y0Um - axisY_, g.pitchUm, g.nx, g.ny, ill.data());
   const double dD1 = spec.unitDose >= 0 ? spec.unitDose : spec.phot.EmissionRatePerSec(1.0) * spec.exposureSec;
   for (size_t i = 0; i < n2; ++i)
   {
      dD[i] = static_cast<float>(dD1 * ill[i]);
      wp[i] = static_cast<float>(spec.eta * dD[i]);
   }

   const bool samePsf = haveSpec_ && psf_ == &psf && spec.psfVersion == spec_.psfVersion;
   const bool psfChanged = rectChanged || !haveSpec_ || spec.psfVersion != spec_.psfVersion ||
                           spec.kernelCapUm != spec_.kernelCapUm || psf_ != &psf || spec.width != spec_.width ||
                           spec.height != spec_.height || spec.grid.upscale != spec_.grid.upscale;
   const bool moved = !haveSpec_ || fx != fovX0_ || fy != fovY0_ || frx != fracX_ || fry != fracY_;
   const bool focusChanged = !haveSpec_ || spec.focusWorldUm != spec_.focusWorldUm ||
                             spec.slabCentreUm != spec_.slabCentreUm || spec.slabHalfUm != spec_.slabHalfUm;
   spec_ = spec;
   psf_ = &psf;
   fovX0_ = fx;
   fovY0_ = fy;
   fracX_ = frx;
   fracY_ = fry;

   bool fftChanged = false;
   if (psfChanged || moved)
   {
      const unsigned oldX = nx_, oldY = ny_;
      const int oldR = R_, oldLevels = levels_;
      const auto tFft = TimingClock::now();
      SetupFft(psf, spec.kernelCapUm, samePsf);
      TimingLog("wf.scene.setup-fft", TimingSince(tFft),
                (std::to_string(nx_) + " x " + std::to_string(ny_) + ", levels " + std::to_string(levels_)).c_str());
      fftChanged = rectChanged || !samePsf || nx_ != oldX || ny_ != oldY || R_ != oldR ||
                   spec.psfVersion != kernelsVersion_;
      // The kernel spectra depend on the FFT shape, R, the levels and the PSF (its version) only, not on where the rect
      // is: a stage move keeps them (2026-11-13; they were made again at every move, 55-140 ms in the viewer's WASM).
      // SetPlaneKernelsPerRect(true): made again on every rect change, as before (a check's reference).
      const bool kernelsChanged = g_kernelsPerRect.load() ? fftChanged
                                                           : (nx_ != oldX || ny_ != oldY || R_ != oldR ||
                                                              levels_ != oldLevels || spec.psfVersion != kernelsVersion_);
      if (kernelsChanged)
      {
         std::lock_guard<std::mutex> lk(kernels_->mutex);
         kernels_->map.clear();
         kernelsVersion_ = spec.psfVersion;
      }
      if (fftChanged || rectChanged)
         geometry_ = NextSerial();
   }
   const bool weightsChanged = fftChanged || rectChanged || wp != wp_ || dD != dD_ || planeFactorChanged_;
   planeFactorChanged_ = false;
   illum_.swap(ill);
   const bool doseChanged = dD != dD_;
   dD_.swap(dD);
   if (doseChanged || dDLevel_.size() != dD_.size())
      IndexFrameDoses();
   if (weightsChanged)
   {
      wp_.swap(wp);
      if (fftChanged || rectChanged)
      {
         cache_.clear();
         cacheBytes_ = 0;
      }
      persistent_.pop = 1;
      persistent_.weight = wp_;
      DropChannel(persistent_);
      persistent_.version = NextSerial();
      for (Channel& c : bleach_)
         DropChannel(c);
      bleach_.clear();
      InvalidateBleach();
   }
   haveSpec_ = true;
   if (weightsChanged || moved || psfChanged)
      ++imagesVersion_;
   if (weightsChanged || focusChanged || moved || psfChanged)
   {
      const auto tRefocus = TimingClock::now();
      Refocus(psf);
      TimingLog("wf.scene.refocus", TimingSince(tRefocus),
                ("planes per level " + std::to_string(plan_.perLevel[0]) + " / " + std::to_string(plan_.perLevel[1]) + " / " +
                 std::to_string(plan_.perLevel[2])).c_str());
   }
   return true;
}

void PlaneConvolution::DropChannel(const Channel& c)
{
   // (The keys sort by version first: the channel's entries are one range.)
   const auto lo = std::make_tuple(c.version, std::numeric_limits<long>::min(), std::numeric_limits<int>::min());
   std::vector<std::vector<cfloat>> dead;
   for (auto it = cache_.lower_bound(lo); it != cache_.end() && std::get<0>(it->first) == c.version;)
   {
      cacheBytes_ -= it->second.spec.size() * sizeof(cfloat);
      if (asyncOn_)
         dead.push_back(std::move(it->second.spec));
      it = cache_.erase(it);
   }
   TrashSpectra(std::move(dead));
}

void PlaneConvolution::SetupFft(const PlanePsf& psf, double kernelCapUm, bool keepRadius)
{
   const DensityGridSpec& g = rect_;
   const int cap = std::max(1, static_cast<int>(std::ceil(kernelCapUm / g.pitchUm - 1e-9)));
   // Natural radius over the planes the column's dyes can map to (constant
   // for the PSFs in use; kept if it would only shrink, so the kernel and
   // plane spectra stay valid across focus changes).
   int pLo = psf.MaxPlane(), pHi = psf.MinPlane();
   if (!dyes_.planes.empty())
   {
      const double dz = g.zPlaneUm;
      const double za = (dyes_.planes.begin()->first + 0.5) * dz, zb = (dyes_.planes.rbegin()->first + 0.5) * dz;
      auto clampP = [&](double t) {
         return static_cast<int>(std::min<double>(psf.MaxPlane(), std::max<double>(psf.MinPlane(), std::floor(t))));
      };
      const int a = clampP(psf.PlaneCoord(za - spec_.focusWorldUm));
      const int b = clampP(psf.PlaneCoord(zb - spec_.focusWorldUm));
      pLo = std::min(a, b);
      pHi = std::min(psf.MaxPlane(), std::max(a, b) + 1);
   }
   const int natural = pLo <= pHi ? psf.Radius(pLo, pHi) : psf.Radius(0, 0);
   const int R = std::max(1, std::min(cap, natural));
   R_ = (keepRadius && R_ >= R && R_ <= cap) ? R_ : R;
   // Linear (not circular) convolution over the FOV cells: the image of the
   // grid spans [-R - 4, n + R + 4) (kernel, cloud-in-cell spread, sub-cell
   // shift), and the wrapped part must miss the FOV cells.
   const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
   auto need = [&](unsigned n, unsigned fov0, unsigned fovN) {
      const unsigned a = fov0 + fovN + static_cast<unsigned>(R_) + 6;
      const unsigned b = n + static_cast<unsigned>(R_) + 6 - std::min(fov0, n);
      const unsigned m = std::max({n + 8, a, b});
      if (gpuMode_)
      {
         unsigned p = 16;
         while (p < m)
            p <<= 1;
         return p;
      }
      return RealFft2d::FastSize(m, 8);
   };
   const unsigned nx = need(g.nx, fovX0_, spec_.width * u), ny = need(g.ny, fovY0_, spec_.height * u);
   if (nx != nx_ || ny != ny_)
   {
      nx_ = nx;
      ny_ = ny;
      levels_ = 1;
      fft_[0] = RealFft2d(nx, ny);
      for (int L = 1; L < kLevels && !gpuMode_; ++L)
      {
         const unsigned f = 1u << L;
         if (nx % (2 * f) != 0 || ny % f != 0 || nx / f < 16 || ny / f < 16)
            break;
         fft_[L] = RealFft2d(nx / f, ny / f);
         levels_ = L + 1;
      }
   }
}

namespace {

// Energy fraction of a kernel spectrum a level-f cloud-in-cell convolution
// gets wrong: out-of-band energy plus the binning's aliases (white source)
// after deconvolution. 1D: sum_m sinc^4(pi (u + m)) = 1 - 2/3 sin^2(pi u).
double BandError(const std::vector<cfloat>& K, unsigned nx, unsigned ny, unsigned f)
{
   const unsigned W = nx / 2 + 1, ncx = nx / f, ncy = ny / f;
   double tot = 0.0, bad = 0.0;
   for (unsigned ky = 0; ky < ny; ++ky)
   {
      const long kys = ky <= ny / 2 ? static_cast<long>(ky) : static_cast<long>(ky) - static_cast<long>(ny);
      for (unsigned kx = 0; kx < W; ++kx)
      {
         const double m = (kx == 0 || kx == nx / 2) ? 1.0 : 2.0;
         const double e = m * std::norm(K[static_cast<size_t>(ky) * W + kx]);
         tot += e;
         const bool in = kx < ncx / 2 && std::labs(kys) < static_cast<long>(ncy / 2);
         if (!in)
         {
            bad += e;
            continue;
         }
         auto ratio = [&](double uu) {
            const double s = std::sin(kPi * uu), p = Sinc(kPi * uu);
            return (1.0 - 2.0 / 3.0 * s * s) / (p * p * p * p);
         };
         bad += e * (ratio(static_cast<double>(kx) / ncx) * ratio(static_cast<double>(kys) / ncy) - 1.0);
      }
   }
   return tot > 0.0 ? bad / tot : 0.0;
}

} // namespace

void PlaneConvolution::MakeKernel(const PlanePsf& psf, int p, KernelSpec& ks) const
{
   const unsigned nx = nx_, ny = ny_, W = nx / 2 + 1;
   const int R = R_, D = 2 * R + 1;
   std::vector<float> k;
   psf.Kernel(p, R, k);
   std::vector<float> img(static_cast<size_t>(nx) * ny, 0.0f);
   for (int dy = -R; dy <= R; ++dy)
      for (int dx = -R; dx <= R; ++dx)
      {
         const size_t at = static_cast<size_t>((dy + static_cast<int>(ny)) % static_cast<int>(ny)) * nx +
                           static_cast<size_t>((dx + static_cast<int>(nx)) % static_cast<int>(nx));
         img[at] = k[static_cast<size_t>(dy + R) * D + (dx + R)];
      }
   ks.spec[0].resize(fft_[0].SpecSize());
   fft_[0].Forward(img.data(), nx, ny, nx, ks.spec[0].data());
   ks.level = 0;
   for (int L = 1; L < levels_; ++L)
   {
      if (BandError(ks.spec[0], nx, ny, 1u << L) > bandEpsilon_)
         break;
      ks.level = L;
   }
   // Coarse levels: the fine spectrum restricted to the coarse band (coarse
   // Nyquist bins dropped), times the phase of the coarse cells' centres
   // ((f - 1) / 2 fine cells from the fine ones) over the cloud-in-cell
   // transfer function.
   for (int L = 1; L <= ks.level; ++L)
   {
      const unsigned f = 1u << L, ncx = nx / f, ncy = ny / f, Wc = ncx / 2 + 1;
      const double delta = (f - 1) / 2.0;
      std::vector<cfloat>& out = ks.spec[L];
      out.assign(static_cast<size_t>(Wc) * ncy, cfloat(0.0f, 0.0f));
      for (unsigned cy = 0; cy < ncy; ++cy)
      {
         if (cy == ncy / 2)
            continue;
         const long kys = cy < ncy / 2 ? static_cast<long>(cy) : static_cast<long>(cy) - static_cast<long>(ncy);
         const unsigned fy = static_cast<unsigned>(kys >= 0 ? kys : kys + static_cast<long>(ny));
         const double wy = Sinc(kPi * kys / ncy);
         for (unsigned cx = 0; cx + 1 < Wc; ++cx)
         {
            const double wx = Sinc(kPi * static_cast<double>(cx) / ncx);
            const double a = -2.0 * kPi * (cx * delta / nx + kys * delta / ny);
            const std::complex<double> ph = std::polar(1.0 / (wx * wx * wy * wy), a);
            const std::complex<double> v = std::complex<double>(ks.spec[0][static_cast<size_t>(fy) * W + cx]) * ph;
            out[static_cast<size_t>(cy) * Wc + cx] = cfloat(static_cast<float>(v.real()), static_cast<float>(v.imag()));
         }
      }
   }
}

PlaneConvolution::FocusPlan PlaneConvolution::PlanFocus(const PlanePsf& psf, double focusWorldUm)
{
   FocusPlan plan;
   const DensityGridSpec& g = rect_;
   const double dz = g.zPlaneUm;
   const long kLo = SnapFloor(g.zMinUm / dz), kHi = -SnapFloor(-g.zMaxUm / dz);
   std::vector<int> missing;
   auto want = [&](int p) {
      if (!KernelAt(p) && std::find(missing.begin(), missing.end(), p) == missing.end())
         missing.push_back(p);
   };
   struct Raw { long k; int p0; double frac; };
   std::vector<Raw> raw;
   for (auto it = dyes_.planes.lower_bound(kLo); it != dyes_.planes.end() && it->first < kHi; ++it)
   {
      const long k = it->first;
      double t = psf.PlaneCoord((k + 0.5) * dz - focusWorldUm);
      if (t < psf.MinPlane() || t > psf.MaxPlane())
      {
         for (int pop = 0; pop < 2; ++pop)
            for (float c : it->second.count[pop])
               plan.clamped += static_cast<long>(c);
         t = std::min<double>(psf.MaxPlane(), std::max<double>(psf.MinPlane(), t));
      }
      int p0 = static_cast<int>(std::floor(t));
      double frac = t - p0;
      if (p0 >= psf.MaxPlane())
      {
         p0 = psf.MaxPlane();
         frac = 0.0;
      }
      raw.push_back({k, p0, frac});
      want(p0);
      if (frac > 0.0)
         want(p0 + 1);
   }
   if (!missing.empty())
   {
      const auto tK = TimingClock::now();
      std::vector<KernelSpec> made(missing.size());
      ParallelFor(static_cast<unsigned>(missing.size()), [&](unsigned i) { MakeKernel(psf, missing[i], made[i]); });
      std::lock_guard<std::mutex> lk(kernels_->mutex);
      for (size_t i = 0; i < missing.size(); ++i)
         if (!kernels_->map.count(missing[i]))   // (a sharer may have made it meanwhile)
            kernels_->map[missing[i]] = std::move(made[i]);
      TimingLog("wf.kernels", TimingSince(tK), std::to_string(missing.size()).c_str());
   }
   for (const Raw& r : raw)
   {
      FocusPlan::Dep d;
      d.k = r.k;
      d.p0 = r.p0;
      d.w0 = static_cast<float>(1.0 - r.frac);
      d.w1 = static_cast<float>(r.frac);
      d.level = KernelAt(r.p0)->level;
      if (r.frac > 0.0)
         d.level = std::min(d.level, KernelAt(r.p0 + 1)->level);
      plan.perLevel[d.level]++;
      plan.deps.push_back(d);
   }
   return plan;
}

} // namespace sim
