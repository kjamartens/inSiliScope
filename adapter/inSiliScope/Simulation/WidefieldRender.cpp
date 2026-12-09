///////////////////////////////////////////////////////////////////////////////
// FILE:          WidefieldRender.cpp
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   See WidefieldRender.h.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "WidefieldRender.h"
#include "imaging/ImageShift.h"

#include "sample/Sample.h"
#include "motion/Drift.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/KernelSplat.h"

#include "insiliscope/insiliscope.h"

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
#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace sim {

// SetWidefieldKernelsPerRect.
static std::atomic<bool> g_kernelsPerRect{false};
void SetWidefieldKernelsPerRect(bool on)
{
   g_kernelsPerRect = on;
}

namespace {

constexpr double kAvogadro = 6.02214076e23;
// Largest dye grid (floats per population) BuildWidefieldDyeGrid allocates.
constexpr double kMaxGridFloats = 400e6;
// The z column dye tiles cover (world um): every cell of the model sits in it.
constexpr double kColumnMinUm = -5.0, kColumnMaxUm = 50.0;
// A tile's counts over its whole column in one pass while that grid is at most this many cells (9 MB of floats: the
// default 100 nm planes; finer planes take the histogram first, as before).
constexpr size_t kOnePassCells = 2400000;
const double kPi = 3.14159265358979323846;

size_t DefaultTileBudget()
{
#if defined(__EMSCRIPTEN__)
   return size_t(256) << 20;
#else
   return size_t(1536) << 20;
#endif
}

size_t DefaultSpectraBudget()
{
#if defined(__EMSCRIPTEN__)
   return size_t(256) << 20;
#else
   return size_t(1024) << 20;
#endif
}

long FloorDiv(long a, long b)
{
   return a >= 0 ? a / b : -((-a + b - 1) / b);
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

// Process-wide serial numbers for channel versions and scene geometries: a
// GPU host shared by several scenes (a self-check, the live scene, a
// prefetch) never sees one scene's keys under another's.
unsigned long long NextSerial()
{
   static std::atomic<unsigned long long> next{1};
   return next.fetch_add(1);
}

double Sinc(double x)
{
   return std::fabs(x) < 1e-12 ? 1.0 : std::sin(x) / x;
}

} // namespace

// ---- Photophysics ----------------------------------------------------------

double WidefieldPhotophysics::CrossSectionUm2() const
{
   // ln(10) * 1000 * eps / N_A in cm^2, x 1e8 um^2/cm^2.
   return std::log(10.0) * 1000.0 * extinctionCoeff / kAvogadro * 1e8;
}

double WidefieldPhotophysics::EmissionRatePerSec(double I) const
{
   return quantumYield * CrossSectionUm2() * excitationPhotonsPerUm2PerSec * I;
}

double WidefieldPhotophysics::HalfTimeSec(double I) const
{
   const double k = EmissionRatePerSec(I);
   if (!Bleaches() || !(k > 0.0))
      return std::numeric_limits<double>::infinity();
   return photonBudget * std::log(2.0) / k;
}

double WidefieldCollectionEfficiency(double na, double immersionIndex)
{
   const double r = std::min(1.0, std::max(0.0, na / std::max(1e-6, immersionIndex)));
   return 0.5 * (1.0 - std::sqrt(1.0 - r * r));
}

double WidefieldBleachingPhotons(double eta, double budget, double d0, double dD)
{
   if (!(budget > 0.0))
      return eta * dD;
   return eta * budget * std::exp(-d0 / budget) * (1.0 - std::exp(-dD / budget));
}

double WidefieldGaussianSigmaUm(double defocusUm, double lambdaNm, double na, double immersionIndex)
{
   // Limitation (docs/roadmap.md): the emission PSF's width at a defocus. This is
   // the in-focus sigma (the cli's 0.21 lambda / NA) and ignores z, so the
   // Gaussian WideField image has no out-of-focus haze yet. Candidates:
   //   Gaussian-beam law     sigma0 * sqrt(1 + (dz / zR)^2)
   //   geometric defocus cone sqrt(sigma0^2 + (dz NA / (2 sqrt(n^2 - NA^2)))^2)
   //   or a blend of the two.
   (void)defocusUm;
   (void)immersionIndex;
   return 0.21 * lambdaNm / std::max(0.01, na) / 1000.0;
}

// ---- Dye grid --------------------------------------------------------------

bool BuildWidefieldDyeGrid(SampleSource& src, const WidefieldGridSpec& spec, WidefieldDyeGrid& out,
                           std::string& err)
{
   out = WidefieldDyeGrid();
   out.spec = spec;
   const double dz = spec.zPlaneUm;
   if (!(dz > 0.0) || spec.nx == 0 || spec.ny == 0 || !(spec.zMaxUm > spec.zMinUm))
   {
      err = "WideField: bad dye grid";
      return false;
   }
   const long kLo = static_cast<long>(std::floor(spec.zMinUm / dz));
   const long kHi = static_cast<long>(std::ceil(spec.zMaxUm / dz));
   const long nH = kHi - kLo;
   if (nH <= 0 || nH > 4000000)
   {
      err = "WideField: too many z planes (raise the plane thickness or narrow the z range)";
      return false;
   }
   const double x1 = spec.x0Um + spec.nx * spec.pitchUm, y1 = spec.y0Um + spec.ny * spec.pitchUm;
   std::vector<float> hist(static_cast<size_t>(nH));
   const long n = src.Density3d(spec.x0Um, spec.y0Um, x1, y1, kLo * dz, kHi * dz, 1, 1, static_cast<int>(nH),
                                SampleSource::AllStructures(), hist.data());
   if (n < 0)
   {
      err = "WideField: dye density query failed";
      return false;
   }
   if (n == 0)
      return true;
   long first = 0, last = nH - 1;
   while (first < nH && hist[static_cast<size_t>(first)] == 0.0f)
      ++first;
   while (last > first && hist[static_cast<size_t>(last)] == 0.0f)
      --last;
   // One spare plane each side: a dye on a plane boundary may bin either way.
   first = std::max(0L, first - 1);
   last = std::min(nH - 1, last + 1);
   out.k0 = kLo + first;
   out.nz = static_cast<unsigned>(last - first + 1);
   const double cells = static_cast<double>(spec.nx) * spec.ny * out.nz;
   if (cells > kMaxGridFloats)
   {
      err = "WideField: dye grid too large (lower the upscaling, raise the plane thickness or set a z range)";
      return false;
   }
   const double zA = out.k0 * dz, zB = (out.k0 + static_cast<long>(out.nz)) * dz;
   for (int pop = 0; pop < 2; ++pop)
   {
      std::vector<float>& g = pop == 0 ? out.bleaching : out.persistent;
      g.assign(static_cast<size_t>(cells), 0.0f);
      const long c = src.Density3d(spec.x0Um, spec.y0Um, x1, y1, zA, zB, static_cast<int>(spec.nx),
                                   static_cast<int>(spec.ny), static_cast<int>(out.nz),
                                   pop == 0 ? src.BleachingMask() : src.PersistentMask(), g.data());
      if (c < 0)
      {
         err = "WideField: dye density query failed";
         return false;
      }
      if (c == 0)
         std::vector<float>().swap(g);
      (pop == 0 ? out.nBleaching : out.nPersistent) = c;
   }
   return true;
}

// ---- PSF providers -----------------------------------------------------------

GaussianWidefieldPsf::GaussianWidefieldPsf(double pitchUm, double lambdaNm, double na, double immersionIndex,
                                           double stepUm)
   : pitch_(pitchUm), lambdaNm_(lambdaNm), na_(na), n_(immersionIndex), step_(stepUm > 0.0 ? stepUm : 0.1)
{
}

double GaussianWidefieldPsf::Sigma(int p) const
{
   return WidefieldGaussianSigmaUm(p * step_, lambdaNm_, na_, n_);
}

int GaussianWidefieldPsf::Radius(int pLo, int pHi) const
{
   double s = std::max(Sigma(pLo), Sigma(pHi));
   if (pLo <= 0 && pHi >= 0)
      s = std::max(s, Sigma(0));
   return std::max(1, static_cast<int>(std::ceil(3.0 * s / pitch_)));
}

void GaussianWidefieldPsf::Kernel(int p, int R, std::vector<float>& out) const
{
   const int D = 2 * R + 1;
   out.assign(static_cast<size_t>(D) * D, 0.0f);
   const double s = Sigma(p) / pitch_, twoS2 = 2.0 * s * s;
   std::vector<double> k(out.size());
   double sum = 0.0;
   for (int y = -R; y <= R; ++y)
      for (int x = -R; x <= R; ++x)
      {
         const double v = std::exp(-(static_cast<double>(x) * x + static_cast<double>(y) * y) / twoS2);
         k[static_cast<size_t>(y + R) * D + (x + R)] = v;
         sum += v;
      }
   for (size_t i = 0; i < k.size(); ++i)
      out[i] = static_cast<float>(k[i] / sum);
}

int KernelWidefieldPsf::ValidUpscale(int oversampling, int requested)
{
   const int os = std::max(1, oversampling);
   for (int u = std::max(1, std::min(requested, os)); u > 1; --u)
      if (os % u == 0)
         return u;
   return 1;
}

KernelWidefieldPsf::KernelWidefieldPsf(const PsfKernelCache& cache, int upscale) : c_(cache)
{
   const int os = std::max(1, cache.oversampling);
   r_ = std::max(1, os / ValidUpscale(os, upscale));
   // As SplatSetup (Nearest) for a dye at a cell centre: tx = kc - r/2 + 0.5,
   // rounded half up.
   const double kc = (cache.sizeOversampled - 1) / 2.0;
   s0_ = static_cast<int>(std::floor(kc - r_ / 2.0 + 1.0));
}

double KernelWidefieldPsf::PlaneCoord(double defocusUm) const
{
   if (c_.nz <= 1 || !(c_.zStepNm > 0.0))
      return 0.0;
   return defocusUm * 1000.0 / c_.zStepNm + (c_.nz - 1) / 2.0;
}

int KernelWidefieldPsf::MaxPlane() const
{
   return std::max(0, c_.nz - 1);
}

int KernelWidefieldPsf::Radius(int, int) const
{
   const int n = c_.sizeOversampled;
   // Grid cells d whose block [s0 + d r, s0 + d r + r - 1] overlaps [0, n).
   const int dMin = static_cast<int>(std::ceil((-s0_ - r_ + 1) / static_cast<double>(r_)));
   const int dMax = static_cast<int>(std::floor((n - 1 - s0_) / static_cast<double>(r_)));
   return std::max(1, std::max(-dMin, dMax));
}

void KernelWidefieldPsf::Kernel(int p, int R, std::vector<float>& out) const
{
   const int D = 2 * R + 1, n = c_.sizeOversampled;
   out.assign(static_cast<size_t>(D) * D, 0.0f);
   if (p < 0 || p >= static_cast<int>(c_.Planes().size()))
      return;
   const std::vector<float>& P = c_.Planes()[static_cast<size_t>(p)];
   for (int dy = -R; dy <= R; ++dy)
   {
      const int ya = s0_ + dy * r_, yb = std::min(n, ya + r_);
      for (int dx = -R; dx <= R; ++dx)
      {
         const int xa = s0_ + dx * r_, xb = std::min(n, xa + r_);
         double acc = 0.0;
         for (int y = std::max(0, ya); y < yb; ++y)
            for (int x = std::max(0, xa); x < xb; ++x)
               acc += P[static_cast<size_t>(y) * n + x];
         out[static_cast<size_t>(dy + R) * D + (dx + R)] = static_cast<float>(acc);
      }
   }
}

// ---- Sparse dye planes and tiles ---------------------------------------------

WidefieldDyePlanes WidefieldDyePlanes::FromGrid(const WidefieldDyeGrid& g)
{
   WidefieldDyePlanes out;
   out.rect = g.spec;
   const size_t n2 = static_cast<size_t>(g.spec.nx) * g.spec.ny;
   for (unsigned i = 0; i < g.nz; ++i)
   {
      WidefieldSparsePlane pl;
      for (int pop = 0; pop < 2; ++pop)
      {
         const std::vector<float>& src = pop == 0 ? g.bleaching : g.persistent;
         if (src.empty())
            continue;
         for (size_t c = 0; c < n2; ++c)
         {
            const float v = src[i * n2 + c];
            if (v == 0.0f)
               continue;
            pl.cell[pop].push_back(static_cast<uint32_t>(c));
            pl.count[pop].push_back(v);
            (pop == 0 ? out.nBleaching : out.nPersistent) += static_cast<long>(v);
         }
      }
      if (!pl.Empty(0) || !pl.Empty(1))
         out.planes[g.k0 + static_cast<long>(i)] = std::move(pl);
   }
   return out;
}

WidefieldDyeTiles::WidefieldDyeTiles(size_t budgetBytes)
   : budget_(budgetBytes > 0 ? budgetBytes : DefaultTileBudget())
{
}

size_t WidefieldDyeTiles::Bytes() const
{
   std::lock_guard<std::mutex> g(mutex_);
   return bytes_;
}

void WidefieldDyeTiles::Clear()
{
   std::lock_guard<std::mutex> g(mutex_);
   tiles_.clear();
   bytes_ = 0;
}

bool WidefieldDyeTiles::Fill(SampleSource& src, long tx, long ty, int bleachingMask, int persistentMask, Tile& t,
                             std::string& err) const
{
   const double p = pitch_, dz = zPlane_;
   const double x0 = static_cast<double>(tx * kTile) * p, x1 = static_cast<double>((tx + 1) * kTile) * p;
   const double y0 = static_cast<double>(ty * kTile) * p, y1 = static_cast<double>((ty + 1) * kTile) * p;
   const long kLo = SnapFloor(zMin_ / dz), kHi = -SnapFloor(-zMax_ / dz);
   const long nH = kHi - kLo;
   if (nH <= 0 || nH > 4000000)
   {
      err = "WideField: too many z planes (raise the plane thickness)";
      return false;
   }
   const size_t n2All = static_cast<size_t>(kTile) * kTile;
   t.bytes = sizeof(Tile);
   if (static_cast<size_t>(nH) * n2All <= kOnePassCells)
   {
      // One pass per population over the column's whole height (2026-11-29; the second one's walk is the core's
      // memo of the first, the window being the same): the height histogram first and then each population over
      // the planes it found were three walks of the tile's dye blocks -- most of a large field's cold start. The
      // planes are the same: plane k is [k dz, (k + 1) dz) either way, and no dye lies on a plane's edge (the dye
      // lattice's phase, core dyes at (g + kPhase) / 1e4 um).
      thread_local std::vector<float> all;
      all.resize(n2All * static_cast<size_t>(nH));
      for (int pop = 0; pop < 2; ++pop)
      {
         const int mask = pop == 0 ? bleachingMask : persistentMask;
         long c = 0;
         if (mask)
            c = src.Density3d(x0, y0, x1, y1, kLo * dz, kHi * dz, kTile, kTile, static_cast<int>(nH), mask, all.data());
         if (c < 0)
         {
            err = "WideField: dye density query failed";
            return false;
         }
         (pop == 0 ? t.nBleaching : t.nPersistent) = c;
         if (c == 0)
            continue;
         for (long i = 0; i < nH; ++i)
         {
            const float* row = all.data() + static_cast<size_t>(i) * n2All;
            for (size_t cell = 0; cell < n2All; ++cell)
            {
               const float v = row[cell];
               if (v == 0.0f)
                  continue;
               WidefieldSparsePlane& pl = t.planes[kLo + i];
               pl.cell[pop].push_back(static_cast<uint32_t>(cell));
               pl.count[pop].push_back(v);
            }
         }
      }
      for (const auto& kv : t.planes)
         for (int pop = 0; pop < 2; ++pop)
            t.bytes += kv.second.cell[pop].size() * (sizeof(uint32_t) + sizeof(float)) + 64;
      return true;
   }
   std::vector<float> hist(static_cast<size_t>(nH));
   const long n = src.Density3d(x0, y0, x1, y1, kLo * dz, kHi * dz, 1, 1, static_cast<int>(nH),
                                bleachingMask | persistentMask, hist.data());
   if (n < 0)
   {
      err = "WideField: dye density query failed";
      return false;
   }
   if (n == 0)
      return true;
   long first = 0, last = nH - 1;
   while (first < nH && hist[static_cast<size_t>(first)] == 0.0f)
      ++first;
   while (last > first && hist[static_cast<size_t>(last)] == 0.0f)
      --last;
   // One spare plane each side: a dye on a plane boundary may bin either way.
   first = std::max(0L, first - 1);
   last = std::min(nH - 1, last + 1);
   const long k0 = kLo + first;
   const unsigned nz = static_cast<unsigned>(last - first + 1);
   const size_t n2 = static_cast<size_t>(kTile) * kTile;
   std::vector<float> g(n2 * nz);
   for (int pop = 0; pop < 2; ++pop)
   {
      std::fill(g.begin(), g.end(), 0.0f);
      const long c = src.Density3d(x0, y0, x1, y1, k0 * dz, (k0 + static_cast<long>(nz)) * dz, kTile, kTile,
                                   static_cast<int>(nz), pop == 0 ? bleachingMask : persistentMask, g.data());
      if (c < 0)
      {
         err = "WideField: dye density query failed";
         return false;
      }
      (pop == 0 ? t.nBleaching : t.nPersistent) = c;
      if (c == 0)
         continue;
      for (unsigned i = 0; i < nz; ++i)
         for (size_t cell = 0; cell < n2; ++cell)
         {
            const float v = g[i * n2 + cell];
            if (v == 0.0f)
               continue;
            WidefieldSparsePlane& pl = t.planes[k0 + static_cast<long>(i)];
            pl.cell[pop].push_back(static_cast<uint32_t>(cell));
            pl.count[pop].push_back(v);
         }
   }
   for (const auto& kv : t.planes)
      for (int pop = 0; pop < 2; ++pop)
         t.bytes += kv.second.cell[pop].size() * (sizeof(uint32_t) + sizeof(float)) + 64;
   return true;
}

bool WidefieldDyeTiles::Prefetch(SampleSource& src, const WidefieldGridSpec& rect, long world, int bleachingMask,
                                 int persistentMask, double marginUm, double budgetMs)
{
   const auto t0 = TimingClock::now();
   const long m = static_cast<long>(std::ceil(std::max(0.0, marginUm) / rect.pitchUm));
   const long tx0 = FloorDiv(rect.ix0 - m, kTile), tx1 = FloorDiv(rect.ix0 + static_cast<long>(rect.nx) - 1 + m, kTile);
   const long ty0 = FloorDiv(rect.iy0 - m, kTile), ty1 = FloorDiv(rect.iy0 + static_cast<long>(rect.ny) - 1 + m, kTile);
   const double cx = (rect.ix0 + 0.5 * rect.nx) / kTile - 0.5, cy = (rect.iy0 + 0.5 * rect.ny) / kTile - 0.5;
   std::vector<std::pair<double, std::pair<long, long>>> missing;
   {
      std::lock_guard<std::mutex> g(mutex_);
      if (pitch_ != rect.pitchUm || zPlane_ != rect.zPlaneUm || zMin_ != rect.zMinUm || zMax_ != rect.zMaxUm ||
          world_ != world || bleachingMask_ != bleachingMask || persistentMask_ != persistentMask)
         return true;
      for (long ty = ty0; ty <= ty1; ++ty)
         for (long tx = tx0; tx <= tx1; ++tx)
            if (!tiles_.count({ tx, ty }))
               missing.push_back({ std::hypot(tx - cx, ty - cy), { tx, ty } });
   }
   std::sort(missing.begin(), missing.end());
   size_t made = 0;
   for (const auto& mt : missing)
   {
      const double left = budgetMs - 1000.0 * TimingSince(t0);
      {
         std::lock_guard<std::mutex> g(mutex_);
         if (bytes_ > budget_)
            break;   // (no room: nothing is let go for a tile that may never be looked at)
      }
      // (At least most of what the last tile took; a refusal lowers the bar, so a slow tile -- new cells -- does not
      // keep every later one out: a tile now and then runs over the spare time rather than land in a frame.)
      if (!(left > 0) || left < 0.6 * lastFillMs_)
      {
         lastFillMs_ *= 0.7;
         TimingLog("wf.tiles-ahead", TimingSince(t0), (std::to_string(made) + " made, " + std::to_string(missing.size() - made) + " left").c_str());
         return false;
      }
      const auto tf = TimingClock::now();
      auto fresh = std::make_shared<Tile>();
      std::string err;
      if (!Fill(src, mt.second.first, mt.second.second, bleachingMask, persistentMask, *fresh, err))
         return true;
      lastFillMs_ = 1000.0 * TimingSince(tf);
      std::lock_guard<std::mutex> g(mutex_);
      if (pitch_ != rect.pitchUm || world_ != world || bleachingMask_ != bleachingMask || persistentMask_ != persistentMask)
         return true;
      fresh->used = clock_;
      if (tiles_.insert({ mt.second, fresh }).second)
         bytes_ += fresh->bytes;
      ++made;
   }
   if (made)
      TimingLog("wf.tiles-ahead", TimingSince(t0), (std::to_string(made) + " made, 0 left").c_str());
   return true;
}

bool WidefieldDyeTiles::Planes(SampleSource& src, const WidefieldGridSpec& rect, long world, int bleachingMask,
                               int persistentMask, WidefieldDyePlanes& out, std::string& err)
{
   const long tx0 = FloorDiv(rect.ix0, kTile), tx1 = FloorDiv(rect.ix0 + static_cast<long>(rect.nx) - 1, kTile);
   const long ty0 = FloorDiv(rect.iy0, kTile), ty1 = FloorDiv(rect.iy0 + static_cast<long>(rect.ny) - 1, kTile);
   std::vector<std::pair<std::pair<long, long>, std::shared_ptr<Tile>>> use;
   unsigned long long stamp;
   {
      std::lock_guard<std::mutex> g(mutex_);
      if (pitch_ != rect.pitchUm || zPlane_ != rect.zPlaneUm || zMin_ != rect.zMinUm || zMax_ != rect.zMaxUm ||
          world_ != world || bleachingMask_ != bleachingMask || persistentMask_ != persistentMask)
      {
         bleachingMask_ = bleachingMask;
         persistentMask_ = persistentMask;
         tiles_.clear();
         bytes_ = 0;
         pitch_ = rect.pitchUm;
         zPlane_ = rect.zPlaneUm;
         zMin_ = rect.zMinUm;
         zMax_ = rect.zMaxUm;
         world_ = world;
      }
      stamp = ++clock_;
   }
   for (long ty = ty0; ty <= ty1; ++ty)
      for (long tx = tx0; tx <= tx1; ++tx)
      {
         std::shared_ptr<Tile> t;
         {
            std::lock_guard<std::mutex> g(mutex_);
            auto it = tiles_.find({tx, ty});
            if (it != tiles_.end())
            {
               t = it->second;
               t->used = stamp;
            }
         }
         if (!t)
         {
            // Filled outside the lock; a concurrent fill of the same tile
            // gives the same content, the first insert wins.
            auto fresh = std::make_shared<Tile>();
            if (!Fill(src, tx, ty, bleachingMask, persistentMask, *fresh, err))
               return false;
            fresh->used = stamp;
            std::lock_guard<std::mutex> g(mutex_);
            if (pitch_ != rect.pitchUm || world_ != world || bleachingMask_ != bleachingMask ||
                persistentMask_ != persistentMask)
            {
               err = "WideField: dye tile cache reconfigured concurrently";
               return false;
            }
            auto ins = tiles_.insert({{tx, ty}, fresh});
            if (ins.second)
               bytes_ += fresh->bytes;
            t = ins.first->second;
         }
         use.push_back({{tx, ty}, t});
      }
   {
      // Least recently used first, never the ones this call uses.
      std::lock_guard<std::mutex> g(mutex_);
      while (bytes_ > budget_)
      {
         auto victim = tiles_.end();
         for (auto it = tiles_.begin(); it != tiles_.end(); ++it)
            if (it->second->used < stamp && (victim == tiles_.end() || it->second->used < victim->second->used))
               victim = it;
         if (victim == tiles_.end())
            break;
         bytes_ -= victim->second->bytes;
         tiles_.erase(victim);
      }
   }

   out = WidefieldDyePlanes();
   out.rect = rect;
   const long gx1 = rect.ix0 + static_cast<long>(rect.nx), gy1 = rect.iy0 + static_cast<long>(rect.ny);
   for (const auto& e : use)
   {
      const long bx = e.first.first * kTile, by = e.first.second * kTile;
      for (const auto& kv : e.second->planes)
      {
         WidefieldSparsePlane* dst = nullptr;
         for (int pop = 0; pop < 2; ++pop)
         {
            const std::vector<uint32_t>& cells = kv.second.cell[pop];
            const std::vector<float>& counts = kv.second.count[pop];
            for (size_t i = 0; i < cells.size(); ++i)
            {
               const long wx = bx + static_cast<long>(cells[i] % kTile), wy = by + static_cast<long>(cells[i] / kTile);
               if (wx < rect.ix0 || wx >= gx1 || wy < rect.iy0 || wy >= gy1)
                  continue;
               if (!dst)
                  dst = &out.planes[kv.first];
               dst->cell[pop].push_back(static_cast<uint32_t>((wy - rect.iy0) * static_cast<long>(rect.nx) + (wx - rect.ix0)));
               dst->count[pop].push_back(counts[i]);
               (pop == 0 ? out.nBleaching : out.nPersistent) += static_cast<long>(counts[i]);
            }
         }
      }
   }
   return true;
}

// ---- Images ------------------------------------------------------------------

void WidefieldImages::Render(const std::vector<double>& a, std::vector<float>& cam) const
{
   const bool useP = !persistent.empty();
   size_t nb = 0;
   for (size_t j = 0; j < bleach.size() && j < a.size(); ++j)
      if (!bleach[j].empty() && a[j] != 0.0)
         nb = j + 1;
   if (!useP && nb == 0)
      return;
   const unsigned u = std::max(1u, upscale), W = cw / u, H = ch / u;
   cam.resize(static_cast<size_t>(W) * H, 0.0f);
   std::vector<float> af(nb);
   for (size_t j = 0; j < nb; ++j)
      af[j] = static_cast<float>(a[j]);
   for (unsigned Y = 0; Y < H; ++Y)
      for (unsigned X = 0; X < W; ++X)
      {
         double acc = 0.0;
         for (unsigned sy = 0; sy < u; ++sy)
         {
            const size_t row = static_cast<size_t>(Y * u + sy) * cw + X * u;
            for (unsigned sx = 0; sx < u; ++sx)
            {
               const size_t i = row + sx;
               float v = useP ? persistent[i] : 0.0f;
               for (size_t j = 0; j < nb; ++j)
                  if (!bleach[j].empty())
                     v += af[j] * bleach[j][i];
               acc += std::max(0.0f, v);
            }
         }
         cam[static_cast<size_t>(Y) * W + X] += static_cast<float>(acc);
      }
}

// ---- Scene -------------------------------------------------------------------

WidefieldScene::WidefieldScene() : tiles_(std::make_shared<WidefieldDyeTiles>()), cacheBudget_(DefaultSpectraBudget())
{
}

// ---- Async basis (SetAsyncBasis) -------------------------------------------

namespace {
struct AsyncStoppable
{
   virtual ~AsyncStoppable() = default;
   virtual void Stop() = 0;
};
// The background threads (a basis made ahead, the trash) below the live ones.
void BackgroundPriority()
{
#if defined(_WIN32)
   SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
#endif
}

// Every basis being made, for WidefieldAsyncBasisShutdown (never destroyed: used from static destructors).
std::mutex& AsyncRegistryMutex()
{
   static std::mutex* m = new std::mutex;
   return *m;
}
std::set<AsyncStoppable*>& AsyncRegistry()
{
   static std::set<AsyncStoppable*>* s = new std::set<AsyncStoppable*>;
   return *s;
}

// Frees on a thread of its own what the live scenes (SetAsyncBasis) drop: a basis' plane spectra (releasing them took
// the live thread 0.23 s, 2026-10-29: 1480 of ~1.6 MB) and a basis made ahead once taken (its copy of the scene, 40-50
// ms). WidefieldAsyncBasisShutdown stops it, and it frees on the caller from then on (a static destructor at unload must
// start no thread) until a live scene enables it again.
class Trash
{
public:
   static Trash& Get()
   {
      static Trash* t = new Trash;   // (never destroyed: its thread is joined by the shutdown)
      return *t;
   }
   void Put(std::shared_ptr<void> v)
   {
#if !defined(__EMSCRIPTEN__)
      std::lock_guard<std::mutex> g(m_);
      if (!stop_)
      {
         if (!thread_.joinable())
            thread_ = std::thread([this] {
               BackgroundPriority();
               Run();
            });
         q_.push_back(std::move(v));
         cv_.notify_one();
         return;
      }
#endif
      v.reset();
   }
   void Enable()
   {
#if !defined(__EMSCRIPTEN__)
      std::lock_guard<std::mutex> g(m_);
      stop_ = false;
#endif
   }
   void Stop()
   {
#if !defined(__EMSCRIPTEN__)
      {
         std::lock_guard<std::mutex> g(m_);
         stop_ = true;
      }
      cv_.notify_all();
      if (thread_.joinable())
         thread_.join();
#endif
   }

private:
#if !defined(__EMSCRIPTEN__)
   void Run()
   {
      std::unique_lock<std::mutex> g(m_);
      for (;;)
      {
         cv_.wait(g, [&] { return stop_ || !q_.empty(); });
         if (q_.empty())
            return;   // (stopped, and nothing left)
         std::shared_ptr<void> v = std::move(q_.front());
         q_.pop_front();
         g.unlock();
         v.reset();
         g.lock();
      }
   }
   std::mutex m_;
   std::condition_variable cv_;
   std::deque<std::shared_ptr<void>> q_;
   std::thread thread_;
   bool stop_ = true;   // (until a live scene enables it)
#endif
};

void TrashSpectra(std::vector<std::vector<cfloat>>&& dead)
{
   if (!dead.empty())
      Trash::Get().Put(std::make_shared<std::vector<std::vector<cfloat>>>(std::move(dead)));
}
} // namespace

// The copy of the scene the basis is made on, its thread and its workers (half the cores: the live frames go on).
struct WidefieldScene::AsyncBasis : AsyncStoppable
{
   std::unique_ptr<WidefieldScene> scene;
   std::atomic<bool> cancel{false}, done{false};
   unsigned long long inputs = 0, focus = 0;
   bool keepSpectra = false;
   double seconds = 0.0;
#if !defined(__EMSCRIPTEN__)
   ParallelPool pool{BackgroundPriority, std::max(1u, HardwareThreads() / 2)};
   std::thread thread;
#endif
   AsyncBasis()
   {
      std::lock_guard<std::mutex> g(AsyncRegistryMutex());
      AsyncRegistry().insert(this);
   }
   ~AsyncBasis() override
   {
      {
         std::lock_guard<std::mutex> g(AsyncRegistryMutex());
         AsyncRegistry().erase(this);
      }
      Stop();
   }
   void Join()
   {
#if !defined(__EMSCRIPTEN__)
      if (thread.joinable())
         thread.join();
#endif
   }
   void Stop() override
   {
      cancel = true;
      Join();
#if !defined(__EMSCRIPTEN__)
      pool.Shutdown();
#endif
   }
};

void WidefieldAsyncBasisShutdown()
{
   Trash::Get().Stop();   // (first, and not under the registry's lock: the bases it holds leave the registry)
   std::lock_guard<std::mutex> g(AsyncRegistryMutex());
   for (AsyncStoppable* a : AsyncRegistry())
      a->Stop();
}

WidefieldScene::AsyncSlot::AsyncSlot() = default;
WidefieldScene::AsyncSlot::~AsyncSlot() = default;
WidefieldScene::AsyncSlot::AsyncSlot(const AsyncSlot&) {}
WidefieldScene::AsyncSlot& WidefieldScene::AsyncSlot::operator=(const AsyncSlot&)
{
   p.reset();
   return *this;
}
WidefieldScene::AsyncSlot::AsyncSlot(AsyncSlot&&) noexcept = default;
WidefieldScene::AsyncSlot& WidefieldScene::AsyncSlot::operator=(AsyncSlot&&) noexcept = default;

void WidefieldScene::SetAsyncBasis(bool on)
{
#if defined(__EMSCRIPTEN__)
   on = false;
#endif
   asyncOn_ = on;
   if (!on)
      async_.p.reset();
   else
      Trash::Get().Enable();
}

void WidefieldScene::InvalidateBleach()
{
   bleachValid_ = false;
   ++basisInputs_;
   if (async_.p)
      async_.p->cancel = true;   // (stale: stopped, and dropped at the next take or start)
}

void WidefieldScene::StartAsyncBasis(const std::vector<float>& wb)
{
#if defined(__EMSCRIPTEN__)
   (void)wb;
#else
   if (async_.p)
      Trash::Get().Put(std::shared_ptr<AsyncBasis>(std::move(async_.p)));
   const auto t0 = TimingClock::now();
   std::unique_ptr<AsyncBasis> ab(new AsyncBasis);
   // The copy: without the plane spectra, the bleach channels and the images (its own are new) and the host's parts
   // (accelerator, deferral).
   decltype(cache_) cache;
   std::vector<Channel> bleach;
   WidefieldImages images;
   cache.swap(cache_);
   bleach.swap(bleach_);
   std::swap(images, images_);
   ab->scene.reset(new WidefieldScene(*this));
   cache_.swap(cache);
   bleach_.swap(bleach);
   std::swap(images_, images);
   WidefieldScene& s = *ab->scene;
   s.cacheBytes_ = 0;
   s.accel_ = nullptr;
   s.defer_ = false;
   s.asyncOn_ = false;
   s.cancel_ = &ab->cancel;
   s.pool_ = &ab->pool;
   ab->inputs = basisInputs_;
   ab->focus = focusSerial_;
   ab->keepSpectra = keepSpectra_;
   AsyncBasis* a = ab.get();
   a->thread = std::thread([a, wb] {
      BackgroundPriority();
      const auto t = TimingClock::now();
      a->scene->SetBleachWeights(wb, false);
      a->scene->kernels_ = std::make_shared<KernelStore>();   // (the take reads the basis, its spectra and images only)
      a->scene->dyes_ = WidefieldDyePlanes();
      a->seconds = TimingSince(t);
      a->done.store(true, std::memory_order_release);
   });
   async_.p = std::move(ab);
   TimingLog("wf.basis-async-start", TimingSince(t0));
#endif
}

bool WidefieldScene::TakeAsyncBasis(bool wait)
{
   AsyncBasis* ab = async_.p.get();
   if (!ab)
      return false;
   if (ab->inputs != basisInputs_ || ab->cancel)
   {
      Trash::Get().Put(std::shared_ptr<AsyncBasis>(std::move(async_.p)));
      return false;
   }
   if (!wait && !ab->done.load(std::memory_order_acquire))
      return false;
   const auto t0 = TimingClock::now();
   ab->Join();
   WidefieldScene& s = *ab->scene;
   if (!s.bleachValid_)
   {
      async_.p.reset();
      return false;
   }
   ++imagesVersion_;
   for (Channel& c : bleach_)
      DropChannel(c);
   bleach_ = std::move(s.bleach_);
   groupDose_ = std::move(s.groupDose_);
   cellChannel_ = std::move(s.cellChannel_);
   channelMax_ = std::move(s.channelMax_);
   cheb_ = s.cheb_;
   doseMax_ = s.doseMax_;
   wbRef_ = std::move(s.wbRef_);
   lwRef_ = std::move(s.lwRef_);
   chebRef_ = s.chebRef_;
   wbRefMax_ = s.wbRefMax_;
   spanTau_ = s.spanTau_;
   rateBinMax_ = std::move(s.rateBinMax_);
   basisRates_ = std::move(s.basisRates_);
   ++basisSerial_;   // (a DecayAnchor of the basis used meanwhile is stale)
   bleachValid_ = true;
   // Its plane spectra (keyed by its channels' versions, new), and its images unless the scene refocused or moved since.
   const unsigned long long stamp = ++cacheClock_;
   for (auto& kv : s.cache_)
   {
      CacheEntry& e = cache_[kv.first];
      cacheBytes_ += kv.second.spec.size() * sizeof(cfloat);
      e.spec.swap(kv.second.spec);
      e.used = stamp;
   }
   s.cache_.clear();
   const bool sameImages =
      ab->focus == focusSerial_ && ab->keepSpectra == keepSpectra_ && s.images_.bleach.size() == bleach_.size();
   if (sameImages)
   {
      images_.bleach = std::move(s.images_.bleach);
      images_.specBleach = std::move(s.images_.specBleach);
   }
   else if (haveSpec_ && psf_ && !defer_)
      MakeBleachImages();
   TrimCache(stamp);
   const std::string what = std::to_string(bleach_.size()) + (cheb_ ? " cheb" : " groups") + ", made in " +
                            std::to_string(static_cast<int>(ab->seconds * 1000.0)) + " ms" +
                            (sameImages ? "" : ", images made again");
   Trash::Get().Put(std::shared_ptr<AsyncBasis>(std::move(async_.p)));   // (its copy of the scene)
   TimingLog("wf.basis-async-take", TimingSince(t0), what.c_str());
   return true;
}

WidefieldGridSpec WidefieldScene::GridSpecFor(const IlluminationPattern& pattern, const WidefieldSceneSpec& spec,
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

   WidefieldGridSpec g;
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

void WidefieldScene::SetPlaneFactor(std::shared_ptr<const WidefieldPlaneFactor> f)
{
   const bool same = (!f && !planeFactor_) || (f && planeFactor_ && f->key == planeFactor_->key);
   planeFactor_ = std::move(f);
   planeFactorChanged_ = planeFactorChanged_ || !same;
}

void WidefieldScene::SetWeightMap(std::shared_ptr<const WidefieldWeightMap> map)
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

void WidefieldScene::SetWeightRates(std::shared_ptr<const std::vector<float>> rates, double tauPerRate)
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

void WidefieldScene::SetWeightBands(const std::vector<double>& edgesUm)
{
   if (edgesUm == weightBands_)
      return;
   weightBands_ = edgesUm;
   InvalidateBleach();   // the anchored basis was per cell or per other bands
}

void WidefieldScene::UsedWeights(std::vector<uint8_t>& used) const
{
   used.clear();
   if (!weightMap_)
      return;
   const WidefieldWeightMap& M = *weightMap_;
   const size_t nc = M.count, n = nc * (weightBands_.size() + 1);
   used.assign(n, 0);
   const WidefieldGridSpec& g = rect_;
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
         if (c0 != WidefieldWeightMap::kNone)
         {
            used[band + c0] = 1;
            used[band + c0 + 1] = 1;
            used[band + c0 + M.nx] = 1;
            used[band + c0 + M.nx + 1] = 1;
         }
      }
   }
}

float WidefieldScene::MappedWeight(const Channel& c, uint32_t cell, size_t band, float w) const
{
   const WidefieldWeightMap& m = *weightMap_;
   const uint32_t c0 = m.corner[cell];
   if (c0 == WidefieldWeightMap::kNone)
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

void WidefieldScene::LogWeights(Channel& c) const
{
   c.logw.resize(c.weight.size());
   for (size_t i = 0; i < c.weight.size(); ++i)
      c.logw[i] = c.weight[i] > 0.0f ? static_cast<float>(std::log(static_cast<double>(c.weight[i])))
                                     : -std::numeric_limits<float>::infinity();
}

float WidefieldScene::CellValue(const Channel& c, long k, uint32_t cell, float count) const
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
   const WidefieldGridSpec& g = rect_;
   const double dz = g.zPlaneUm;
   const double x = (g.ix0 + static_cast<long>(cell % g.nx) + 0.5) * g.pitchUm - axisX_;
   const double y = (g.iy0 + static_cast<long>(cell / g.nx) + 0.5) * g.pitchUm - axisY_;
   return v * planeFactor_->At(k, k * dz, (k + 1) * dz, x, y);
}

void WidefieldScene::CellValues(const Channel& c, long k, const std::vector<uint32_t>& cells,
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
   const WidefieldGridSpec& g = rect_;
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

bool WidefieldScene::Update(SampleSource& src, const IlluminationPattern& pattern, const WidefieldSceneSpec& spec,
                            const WidefieldPsf& psf, std::string& err)
{
   if (spec.width == 0 || spec.height == 0 || !(spec.pixelUm > 0.0))
   {
      err = "WideField: bad frame";
      return false;
   }
   const WidefieldGridSpec g = GridSpecFor(pattern, spec);
   const bool rectChanged = !haveSpec_ || !g.SameRect(rect_) || spec.worldVersion != spec_.worldVersion ||
                            spec.bleachingMask != spec_.bleachingMask || spec.persistentMask != spec_.persistentMask;
   if (rectChanged)
   {
      haveSpec_ = false; // a failure below leaves no half-built state
      WidefieldGridSpec column = g;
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

bool WidefieldScene::UpdateFromGrid(const WidefieldDyeGrid& grid, const IlluminationPattern& pattern,
                                    const WidefieldSceneSpec& spec, const WidefieldPsf& psf, std::string& err)
{
   if (spec.width == 0 || spec.height == 0 || !(spec.pixelUm > 0.0) ||
       !GridSpecFor(pattern, spec).SameRect(grid.spec))
   {
      err = "WideField: dye grid does not match the scene";
      return false;
   }
   haveSpec_ = false;
   dyes_ = WidefieldDyePlanes::FromGrid(grid);
   rect_ = GridSpecFor(pattern, spec);
   return Finish(spec, pattern, psf, true, err);
}

bool WidefieldScene::Finish(const WidefieldSceneSpec& spec, const IlluminationPattern& pattern,
                            const WidefieldPsf& psf, bool rectChanged, std::string& err)
{
   (void)err;
   const WidefieldGridSpec& g = rect_;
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
      // SetWidefieldKernelsPerRect(true): made again on every rect change, as before (a check's reference).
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

void WidefieldScene::DropChannel(const Channel& c)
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

void WidefieldScene::SetupFft(const WidefieldPsf& psf, double kernelCapUm, bool keepRadius)
{
   const WidefieldGridSpec& g = rect_;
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

void WidefieldScene::MakeKernel(const WidefieldPsf& psf, int p, KernelSpec& ks) const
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

WidefieldScene::FocusPlan WidefieldScene::PlanFocus(const WidefieldPsf& psf, double focusWorldUm)
{
   FocusPlan plan;
   const WidefieldGridSpec& g = rect_;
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

// Timing only: the cells' values' time in PlaneSpectrum, summed over threads (wf.cell-values).
static std::atomic<long long> cellValueNs_{0}, planeFftNs_{0};

void WidefieldScene::PlaneSpectrum(const Channel& c, long k, const WidefieldSparsePlane& pl, int level,
                                   std::vector<cfloat>& out) const
{
   const WidefieldGridSpec& g = rect_;
   const std::vector<uint32_t>& cells = pl.cell[c.pop];
   const std::vector<float>& counts = pl.count[c.pop];
   // Each cell's value (the plane factor's, once per cell).
   std::vector<float> vals;
   bool any = false;
   const bool timed = TimingEnabled();
   const auto tV = timed ? TimingClock::now() : TimingClock::time_point();
   CellValues(c, k, cells, counts, vals);
   for (size_t i = 0; i < cells.size(); ++i)
      any = any || vals[i] != 0.0f;
   if (timed)
      cellValueNs_.fetch_add(static_cast<long long>(1e9 * TimingSince(tV)), std::memory_order_relaxed);
   if (!any)
   {
      out.clear(); // nothing to add
      return;
   }
   const RealFft2d& fft = fft_[level];
   out.resize(fft.SpecSize());
   if (level == 0)
   {
      // (2026-10-29: a buffer per thread, zero but for this plane's cells, which are cleared after -- a fresh one was
      // 1.6 MB to allocate and clear per plane --, and the transform skips its empty rows; the same values.)
      thread_local std::vector<float> buf;
      const size_t n = static_cast<size_t>(g.nx) * g.ny;
      if (buf.size() != n)
         buf.assign(n, 0.0f);
      for (size_t i = 0; i < cells.size(); ++i)
         buf[cells[i]] = vals[i];
      const auto tF = timed ? TimingClock::now() : TimingClock::time_point();
      fft.Forward(buf.data(), g.nx, g.ny, g.nx, out.data(), true);
      if (timed)
         planeFftNs_.fetch_add(static_cast<long long>(1e9 * TimingSince(tF)), std::memory_order_relaxed);
      for (size_t i = 0; i < cells.size(); ++i)
         buf[cells[i]] = 0.0f;
      return;
   }
   // Cloud-in-cell onto the coarse cells (centres (f - 1) / 2 fine cells
   // from their first fine cell); cell -1 wraps (the padding is empty).
   const unsigned f = 1u << level, ncx = fft.Nx(), ncy = fft.Ny();
   const double delta = (f - 1) / 2.0;
   std::vector<float> buf(static_cast<size_t>(ncx) * ncy, 0.0f);
   for (size_t i = 0; i < cells.size(); ++i)
   {
      const float v = vals[i];
      if (v == 0.0f)
         continue;
      const double ux = (static_cast<double>(cells[i] % g.nx) - delta) / f;
      const double uy = (static_cast<double>(cells[i] / g.nx) - delta) / f;
      const long cx = static_cast<long>(std::floor(ux)), cy = static_cast<long>(std::floor(uy));
      const float fx = static_cast<float>(ux - cx), fy = static_cast<float>(uy - cy);
      const size_t x0 = static_cast<size_t>((cx + static_cast<long>(ncx)) % static_cast<long>(ncx));
      const size_t x1 = static_cast<size_t>((cx + 1 + static_cast<long>(ncx)) % static_cast<long>(ncx));
      const size_t y0 = static_cast<size_t>((cy + static_cast<long>(ncy)) % static_cast<long>(ncy));
      const size_t y1 = static_cast<size_t>((cy + 1 + static_cast<long>(ncy)) % static_cast<long>(ncy));
      buf[y0 * ncx + x0] += v * (1.0f - fx) * (1.0f - fy);
      buf[y0 * ncx + x1] += v * fx * (1.0f - fy);
      buf[y1 * ncx + x0] += v * (1.0f - fx) * fy;
      buf[y1 * ncx + x1] += v * fx * fy;
   }
   fft.Forward(buf.data(), ncx, ncy, ncx, out.data());
}

const std::vector<cfloat>* WidefieldScene::CachedSpectrum(const Channel& c, long k, int level) const
{
   auto it = cache_.find(std::make_tuple(c.version, k, level));
   return it == cache_.end() ? nullptr : &it->second.spec;
}

void WidefieldScene::FillSpectra(const std::vector<const Channel*>& chans, const std::vector<const FocusPlan*>& plans)
{
   const unsigned long long stamp = ++cacheClock_;
   struct Job { const Channel* c; long k; int level; };
   std::vector<Job> jobs;
   for (const Channel* c : chans)
      for (const FocusPlan* plan : plans)
         for (const FocusPlan::Dep& d : plan->deps)
         {
            const auto& pl = dyes_.planes.at(d.k);
            if (pl.Empty(c->pop))
               continue;
            auto key = std::make_tuple(c->version, d.k, d.level);
            auto it = cache_.find(key);
            if (it != cache_.end())
            {
               it->second.used = stamp;
               continue;
            }
            bool dup = false;
            for (const Job& j : jobs)
               dup = dup || (j.c == c && j.k == d.k && j.level == d.level);
            if (!dup)
               jobs.push_back({c, d.k, d.level});
         }
   if (jobs.empty())
      return;
   const auto tS = TimingClock::now();
   std::vector<std::vector<cfloat>> made(jobs.size());
   ParallelForOn(pool_, static_cast<unsigned>(jobs.size()), [&](unsigned i) {
      if (cancel_ && cancel_->load(std::memory_order_relaxed))
         return;   // (a stale async basis: never taken)
      PlaneSpectrum(*jobs[i].c, jobs[i].k, dyes_.planes.at(jobs[i].k), jobs[i].level, made[i]);
   });
   TimingLog(cancel_ ? "wf.plane-spectra-async" : "wf.plane-spectra", TimingSince(tS),
             std::to_string(jobs.size()).c_str());
   for (size_t i = 0; i < jobs.size(); ++i)
   {
      CacheEntry& e = cache_[std::make_tuple(jobs[i].c->version, jobs[i].k, jobs[i].level)];
      cacheBytes_ += made[i].size() * sizeof(cfloat);
      e.spec.swap(made[i]);
      e.used = stamp;
   }
   TrimCache(stamp);
}

void WidefieldScene::AddMemory(MemoryReport& r) const
{
   double spectra = 0.0;
   for (const auto& kv : cache_)
      spectra += VectorBytes(kv.second.spec);
   r.Add("mf.plane-spectra", spectra);
   if (r.Once(kernels_.get()))
   {
      std::lock_guard<std::mutex> lk(kernels_->mutex);
      double k = 0.0;
      for (const auto& kv : kernels_->map)
         for (const std::vector<cfloat>& s : kv.second.spec)
            k += VectorBytes(s);
      r.Add("mf.kernel-spectra", k);
   }
   if (r.Once(tiles_.get()))
      r.Add("mf.dye-tiles", static_cast<double>(tiles_->Bytes()));
   double planes = 0.0;
   for (const auto& kv : dyes_.planes)
      for (int pop = 0; pop < 2; ++pop)
         planes += VectorBytes(kv.second.cell[pop]) + VectorBytes(kv.second.count[pop]) + 64.0;
   r.Add("mf.dye-planes", planes);
   double cells = VectorBytes(illum_) + VectorBytes(dD_) + VectorBytes(wp_) + VectorBytes(dDLevel_) +
                  VectorBytes(cellChannel_) + VectorBytes(wbRef_) + VectorBytes(lwRef_) +
                  VectorBytes(persistent_.weight) + VectorBytes(persistent_.logw);
   for (const Channel& c : bleach_)
      cells += VectorBytes(c.weight) + VectorBytes(c.logw);
   if (weightMap_ && r.Once(weightMap_.get()))
      cells += VectorBytes(weightMap_->tile) + VectorBytes(weightMap_->corner) + VectorBytes(weightMap_->fx) +
               VectorBytes(weightMap_->fy);
   r.Add("mf.cell-arrays", cells);
   double images = VectorBytes(images_.persistent) + VectorBytes(images_.specPersistent);
   for (const auto& b : images_.bleach)
      images += VectorBytes(b);
   for (const auto& b : images_.specBleach)
      images += VectorBytes(b);
   r.Add("mf.images", images);
}

void WidefieldScene::ReleaseSpectra()
{
   const size_t budget = cacheBudget_;
   cacheBudget_ = 0;
   TrimCache(~0ull);
   cacheBudget_ = budget;
}

void WidefieldScene::TrimCache(unsigned long long keepStamp)
{
   // Least recently used first (ties in key order), never what these plans use (used == keepStamp). (One sort: the
   // scan per victim took ~0.2 s when a basis's 1480 spectra pushed out as many.)
   if (cacheBytes_ <= cacheBudget_)
      return;
   std::vector<std::pair<unsigned long long, decltype(cache_)::iterator>> old;
   for (auto it = cache_.begin(); it != cache_.end(); ++it)
      if (it->second.used < keepStamp)
         old.emplace_back(it->second.used, it);
   std::stable_sort(old.begin(), old.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
   std::vector<std::vector<cfloat>> dead;
   for (const auto& o : old)
   {
      if (cacheBytes_ <= cacheBudget_)
         break;
      cacheBytes_ -= o.second->second.spec.size() * sizeof(cfloat);
      if (asyncOn_)
         dead.push_back(std::move(o.second->second.spec));
      cache_.erase(o.second);
   }
   TrashSpectra(std::move(dead));
}

void WidefieldScene::ChannelImage(const Channel& c, const FocusPlan& plan, std::vector<float>& img,
                                  std::vector<cfloat>* keep) const
{
   ChannelJob job;
   ChannelImageStep(c, plan, job, std::numeric_limits<size_t>::max());
   ChannelImageFinish(job, img, keep);
}

bool WidefieldScene::ChannelImageStep(const Channel& c, const FocusPlan& plan, ChannelJob& job, size_t maxPlanes) const
{
   // Streaming: the plan's spectra a batch at a time (made, added, dropped); the sums take the planes in plan order per
   // bin either way, so a batch boundary -- also one between two calls (2026-11-13: a live basis made a few planes per
   // frame) -- changes no bit.
   const bool stream = Streaming();
   const size_t kStreamBatch = 32;
   double streamSec = 0.0;
   size_t streamMade = 0, budget = maxPlanes;
   for (; job.L < levels_; ++job.L, job.q = 0)
   {
      const int L = job.L;
      std::vector<const FocusPlan::Dep*> all;
      for (const FocusPlan::Dep& d : plan.deps)
         if (d.level == L)
            all.push_back(&d);
      while (job.q < all.size())
      {
         if (budget == 0)
            break;
         const size_t q0 = job.q;
         // (budget >= what is left: no q0 + budget, which wraps for "all" once planes are done)
         const size_t q1 = std::min({ all.size(), q0 + (stream ? kStreamBatch : all.size()),
                                      budget >= all.size() - q0 ? all.size() : q0 + budget });
         budget -= q1 - q0;
         job.q = q1;
         std::vector<const FocusPlan::Dep*> deps;
         std::vector<const std::vector<cfloat>*> specs;
         std::vector<std::vector<cfloat>> made(stream ? q1 - q0 : 0);
         if (stream)
         {
            const auto tS = TimingClock::now();
            ParallelForOn(pool_, static_cast<unsigned>(q1 - q0), [&](unsigned i) {
               const FocusPlan::Dep& d = *all[q0 + i];
               const auto& pl = dyes_.planes.at(d.k);
               if (pl.Empty(c.pop) || CachedSpectrum(c, d.k, L) || (cancel_ && cancel_->load(std::memory_order_relaxed)))
                  return;
               PlaneSpectrum(c, d.k, pl, L, made[i]);
            });
            streamSec += TimingSince(tS);
            streamMade += q1 - q0;
         }
         for (size_t i = q0; i < q1; ++i)
         {
            const FocusPlan::Dep& d = *all[i];
            const std::vector<cfloat>* sp = CachedSpectrum(c, d.k, L);
            if (!sp && stream)
               sp = &made[i - q0];
            if (!sp || sp->empty())
               continue;
            deps.push_back(&d);
            specs.push_back(sp);
         }
         if (deps.empty())
            continue;
         job.any = true;
         const RealFft2d& fft = fft_[L];
         const unsigned W = fft.SpecW(), rows = fft.Ny();
         std::vector<cfloat>& SL = job.S[L];
         if (SL.empty())
            SL.assign(fft.SpecSize(), cfloat(0.0f, 0.0f));
         // Rows of the spectrum in parallel; planes in plan order per bin.
         const unsigned B = 8;
         ParallelForOn(pool_, (rows + B - 1) / B, [&](unsigned blk) {
            const unsigned r0 = blk * B, r1 = std::min(rows, r0 + B);
            const size_t b0 = static_cast<size_t>(r0) * W, b1 = static_cast<size_t>(r1) * W;
            float* s = reinterpret_cast<float*>(SL.data());
            for (size_t j = 0; j < deps.size(); ++j)
            {
               const FocusPlan::Dep& d = *deps[j];
               const float* a = reinterpret_cast<const float*>(specs[j]->data());
               const float* k0 = reinterpret_cast<const float*>(KernelAt(d.p0)->spec[L].data());
               const float* k1 = d.w1 > 0.0f ? reinterpret_cast<const float*>(KernelAt(d.p0 + 1)->spec[L].data()) : nullptr;
               const float w0 = d.w0, w1 = d.w1;
               for (size_t i = b0; i < b1; ++i)
               {
                  float kr = w0 * k0[2 * i], ki = w0 * k0[2 * i + 1];
                  if (k1)
                  {
                     kr += w1 * k1[2 * i];
                     ki += w1 * k1[2 * i + 1];
                  }
                  const float ar = a[2 * i], ai = a[2 * i + 1];
                  s[2 * i] += ar * kr - ai * ki;
                  s[2 * i + 1] += ar * ki + ai * kr;
               }
            }
         });
      }
      if (job.q < all.size())
         break;   // (the budget spent within this level)
   }
   if (stream)
   {
      TimingLog("wf.plane-spectra-streamed", streamSec, std::to_string(streamMade).c_str());
      // The cells' values (count x weight x plane factor) in them, summed over the threads.
      TimingLog("wf.cell-values", 1e-9 * static_cast<double>(cellValueNs_.exchange(0, std::memory_order_relaxed)));
      TimingLog("wf.plane-ffts", 1e-9 * static_cast<double>(planeFftNs_.exchange(0, std::memory_order_relaxed)),
                (std::to_string(nx_) + " x " + std::to_string(ny_)).c_str());
   }
   return job.L >= levels_;
}

void WidefieldScene::FillStepSpectra(const Channel& c, const FocusPlan& plan, const ChannelJob& job, size_t maxPlanes)
{
   // The planes ChannelImageStep(c, plan, job, maxPlanes) takes: from (job.L, job.q) in level order, up to maxPlanes.
   FocusPlan sub;
   size_t budget = maxPlanes;
   for (int L = job.L; L < levels_ && budget > 0; ++L)
   {
      std::vector<const FocusPlan::Dep*> all;
      for (const FocusPlan::Dep& d : plan.deps)
         if (d.level == L)
            all.push_back(&d);
      const size_t start = L == job.L ? job.q : 0;
      for (size_t q = start; q < all.size() && budget > 0; ++q, --budget)
         sub.deps.push_back(*all[q]);
   }
   if (!sub.deps.empty())
      FillSpectra({ &c }, { &sub });
}

void WidefieldScene::ChannelImageFinish(ChannelJob& job, std::vector<float>& img, std::vector<cfloat>* keep) const
{
   if (keep)
      keep->clear();
   const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
   const unsigned cw = spec_.width * u, ch = spec_.height * u;
   img.assign(static_cast<size_t>(cw) * ch, 0.0f);
   std::vector<cfloat>* S = job.S;
   if (!job.any)
      return;
   const unsigned nx = nx_, ny = ny_, W = nx / 2 + 1;
   if (S[0].empty())
      S[0].assign(fft_[0].SpecSize(), cfloat(0.0f, 0.0f));
   // Embed the coarse bands.
   for (int L = 1; L < levels_; ++L)
   {
      if (S[L].empty())
         continue;
      const unsigned ncy = fft_[L].Ny(), Wc = fft_[L].SpecW();
      for (unsigned cy = 0; cy < ncy; ++cy)
      {
         const long kys = cy < ncy / 2 ? static_cast<long>(cy) : static_cast<long>(cy) - static_cast<long>(ncy);
         const unsigned fy = static_cast<unsigned>(kys >= 0 ? kys : kys + static_cast<long>(ny));
         for (unsigned cx = 0; cx < Wc; ++cx)
            S[0][static_cast<size_t>(fy) * W + cx] += S[L][static_cast<size_t>(cy) * Wc + cx];
      }
   }
   if (keep)
      *keep = S[0];
   // Sub-cell shift to the camera: image(j + frac) = spectrum x
   // exp(+2 pi i k frac / n) (Nyquist bins: the real part, so the image
   // stays real).
   ApplyShiftRamp(S[0].data(), nx, ny, fracX_, fracY_);
   fft_[0].Inverse(S[0].data(), img.data(), fovY0_, ch, fovX0_, cw, cw);
}

void WidefieldScene::ImagesFor(const FocusPlan& plan, WidefieldImages& out) const
{
   const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
   out.cw = spec_.width * u;
   out.ch = spec_.height * u;
   out.upscale = u;
   out.persistent.clear();
   out.bleach.clear();
   out.specPersistent.clear();
   out.specBleach.clear();
   out.fft.reset();
   if (dyes_.nPersistent > 0)
      ChannelImage(persistent_, plan, out.persistent, keepSpectra_ ? &out.specPersistent : nullptr);
   if (bleachValid_)
   {
      out.bleach.resize(bleach_.size());
      if (keepSpectra_)
         out.specBleach.resize(bleach_.size());
      for (size_t j = 0; j < bleach_.size(); ++j)
         ChannelImage(bleach_[j], plan, out.bleach[j], keepSpectra_ ? &out.specBleach[j] : nullptr);
   }
   if (keepSpectra_)
   {
      out.fft = std::make_shared<RealFft2d>(fft_[0]);
      out.fovX0 = fovX0_;
      out.fovY0 = fovY0_;
      out.fracX = fracX_;
      out.fracY = fracY_;
   }
}

std::vector<const WidefieldScene::Channel*> WidefieldScene::ActiveChannels() const
{
   std::vector<const Channel*> chans;
   if (dyes_.nPersistent > 0)
      chans.push_back(&persistent_);
   if (bleachValid_)
      for (const Channel& c : bleach_)
         chans.push_back(&c);
   return chans;
}

void WidefieldScene::Refocus(const WidefieldPsf& psf)
{
   plan_ = PlanFocus(psf, spec_.focusWorldUm);
   ++focusSerial_;
   clamped_ = plan_.clamped;
   for (int L = 0; L < kLevels; ++L)
      planesPerLevel_[L] = plan_.perLevel[L];
   if (defer_)
   {
      images_ = WidefieldImages();
      return;
   }
   if (accel_ && !keepSpectra_)
   {
      std::vector<std::vector<float>> imgs;
      if (AccelImages(plan_, ActiveChannels(), imgs))
      {
         SetImages(imgs);
         return;
      }
   }
   ComputeCpuImages();
}

void WidefieldScene::ComputeCpuImages()
{
   if (!Streaming())
      FillSpectra(ActiveChannels(), {&plan_});
   ImagesFor(plan_, images_);
}

bool WidefieldScene::JobFor(const FocusPlan& plan, const std::vector<const Channel*>& chans,
                            WidefieldGpuJob& job) const
{
   job = WidefieldGpuJob();
   if (!gpuMode_ || levels_ != 1 || nx_ > WidefieldGpuJob::kMaxGpuFft || ny_ > WidefieldGpuJob::kMaxGpuFft ||
       (nx_ & (nx_ - 1)) != 0 || (ny_ & (ny_ - 1)) != 0)
      return false;
   const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
   job.NX = nx_;
   job.NY = ny_;
   job.nx = rect_.nx;
   job.ny = rect_.ny;
   job.fovX0 = fovX0_;
   job.fovY0 = fovY0_;
   job.cw = spec_.width * u;
   job.ch = spec_.height * u;
   job.fracX = fracX_;
   job.fracY = fracY_;
   job.geometry = geometry_;
   job.hasPersistent = !chans.empty() && chans[0] == &persistent_;
   std::vector<int> ps;
   auto key = [](const Channel& c, long k) {
      return (static_cast<unsigned long long>(c.version) << 32) ^ static_cast<uint32_t>(k + 0x40000000L);
   };
   // Planes whose weighted dyes are all zero (unlit) have no spectrum: no dep.
   std::map<unsigned long long, bool> planeSeen; // key -> has values
   for (const Channel* c : chans)
   {
      std::vector<WidefieldGpuJob::Dep> deps;
      for (const FocusPlan::Dep& d : plan.deps)
      {
         const WidefieldSparsePlane& pl = dyes_.planes.at(d.k);
         if (pl.Empty(c->pop))
            continue;
         const unsigned long long kk = key(*c, d.k);
         auto seen = planeSeen.find(kk);
         if (seen == planeSeen.end())
         {
            bool any = accel_ && accel_->HasPlane(geometry_, kk);
            if (!any)
            {
               WidefieldGpuJob::Plane jp;
               jp.key = kk;
               const std::vector<uint32_t>& cells = pl.cell[c->pop];
               const std::vector<float>& counts = pl.count[c->pop];
               std::vector<float> vals;
               CellValues(*c, d.k, cells, counts, vals);
               for (size_t i = 0; i < cells.size(); ++i)
               {
                  const float v = vals[i];
                  if (v == 0.0f)
                     continue;
                  jp.cells.push_back(cells[i]);
                  jp.values.push_back(v);
                  jp.absSum += std::fabs(v);
               }
               any = !jp.cells.empty();
               if (any)
                  job.planes.push_back(std::move(jp));
            }
            seen = planeSeen.insert({kk, any}).first;
         }
         if (!seen->second)
            continue;
         const bool two = d.w1 > 0.0f;
         deps.push_back({kk, d.p0, two ? d.p0 + 1 : d.p0, d.w0, two ? d.w1 : 0.0f, two});
         for (int p : {d.p0, d.p0 + 1})
            if ((p == d.p0 || two) && std::find(ps.begin(), ps.end(), p) == ps.end())
               ps.push_back(p);
      }
      job.channels.push_back(std::move(deps));
   }
   std::sort(ps.begin(), ps.end());
   for (int p : ps)
      job.kernels.push_back({p, &KernelAt(p)->spec[0]});
   return true;
}

bool WidefieldScene::MakeGpuJob(WidefieldGpuJob& job) const
{
   return JobFor(plan_, ActiveChannels(), job);
}

bool WidefieldScene::AccelImages(const FocusPlan& plan, const std::vector<const Channel*>& chans,
                                 std::vector<std::vector<float>>& out)
{
   // The planes the job needs (resident or not): one per channel and dye plane.
   size_t need = 0;
   std::vector<long> ks;
   for (const Channel* c : chans)
   {
      ks.clear();
      for (const FocusPlan::Dep& d : plan.deps)
         if (!dyes_.planes.at(d.k).Empty(c->pop))
            ks.push_back(d.k);
      std::sort(ks.begin(), ks.end());
      need += static_cast<size_t>(std::unique(ks.begin(), ks.end()) - ks.begin());
   }
   if (!accel_->Fits(geometry_, nx_, ny_, need))
   {
      accelTooBig_ = true;
      gpuError_ = "WideField GPU: " + std::to_string(need) + " plane spectra do not fit on the GPU beside the other "
                  "scenes'; this scene renders on the CPU";
      accel_ = nullptr;
      return false;
   }
   WidefieldGpuJob job;
   if (!JobFor(plan, chans, job))
   {
      gpuError_ = "WideField GPU: this scene cannot run on the GPU (FFT " + std::to_string(nx_) + "x" +
                  std::to_string(ny_) + ")";
      accel_ = nullptr;
      return false;
   }
   std::string err;
   const auto tG = TimingClock::now();
   const bool ok = accel_->Images(job, out, err);
   TimingLog("wf.accel-images", TimingSince(tG), (std::to_string(job.planes.size()) + " new planes, " +
                                                  std::to_string(job.channels.size()) + " channels").c_str());
   if (!ok || out.size() != job.channels.size())
   {
      gpuError_ = "WideField GPU failed: " + err;
      accel_ = nullptr;
      return false;
   }
   return true;
}

bool WidefieldScene::SetImages(std::vector<std::vector<float>>& imgs)
{
   const std::vector<const Channel*> chans = ActiveChannels();
   if (imgs.size() != chans.size())
      return false;
   const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
   images_.cw = spec_.width * u;
   images_.ch = spec_.height * u;
   images_.upscale = u;
   images_.persistent.clear();
   images_.bleach.clear();
   images_.specPersistent.clear();
   images_.specBleach.clear();
   images_.fft.reset();
   size_t i = 0;
   if (!chans.empty() && chans[0] == &persistent_)
      images_.persistent.swap(imgs[i++]);
   for (; i < imgs.size(); ++i)
      images_.bleach.push_back(std::move(imgs[i]));
   return true;
}

// ---- Bleaching -----------------------------------------------------------------

void WidefieldScene::IndexFrameDoses()
{
   dDLevels_.clear();
   dDLevel_.clear();
   std::vector<float> levels(dD_.begin(), dD_.end());
   std::sort(levels.begin(), levels.end());
   levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
   if (levels.size() > kMaxDoseLevels)
      return;
   dDLevels_ = levels;
   dDLevel_.resize(dD_.size());
   for (size_t i = 0; i < dD_.size(); ++i)
      dDLevel_[i] = static_cast<uint16_t>(std::lower_bound(levels.begin(), levels.end(), dD_[i]) - levels.begin());
}

void WidefieldScene::FreshBleachWeights(double framesBefore, std::vector<float>& wb) const
{
   wb.resize(dD_.size());
   const double B = spec_.phot.photonBudget;
   if (dDLevel_.size() == dD_.size() && !dDLevels_.empty())
   {
      // The same expression per column as below, evaluated once per distinct
      // dose (dDLevels_[dDLevel_[i]] == dD_[i] exactly).
      std::vector<float> perLevel(dDLevels_.size());
      for (size_t l = 0; l < dDLevels_.size(); ++l)
         perLevel[l] = static_cast<float>(
            WidefieldBleachingPhotons(spec_.eta, B, framesBefore * dDLevels_[l], dDLevels_[l]));
      for (size_t i = 0; i < dD_.size(); ++i)
         wb[i] = perLevel[dDLevel_[i]];
      return;
   }
   for (size_t i = 0; i < dD_.size(); ++i)
      wb[i] = static_cast<float>(WidefieldBleachingPhotons(spec_.eta, B, framesBefore * dD_[i], dD_[i]));
}

namespace {

// Chebyshev coefficients (y in [-1, 1]) of exp(-tau (y + 1) / 2), n terms,
// by interpolation at the Chebyshev nodes.
std::vector<double> ChebExp(double tau, unsigned n)
{
   std::vector<double> c(n, 0.0);
   for (unsigned j = 0; j < n; ++j)
   {
      double s = 0.0;
      for (unsigned k = 0; k < n; ++k)
      {
         const double th = kPi * (k + 0.5) / n;
         s += std::exp(-tau * (std::cos(th) + 1.0) / 2.0) * std::cos(j * th);
      }
      c[j] = (j == 0 ? 1.0 : 2.0) * s / n;
   }
   return c;
}

// The terms of a Chebyshev basis that holds exp(-tau (y + 1) / 2) to 1e-6 (the dropped coefficients' sum bounds the
// error; BleachCoefficients checks to 1e-5 of the largest weight): 3 .. kChebTerms. 5 terms hold to tau ~ 0.5, 6 to 1,
// 8 to 2, 12 to ~9.
unsigned ChebTermsFor(double tau, double tol = WidefieldScene::kBasisTolerance)
{
   const std::vector<double> c = ChebExp(std::max(0.0, tau), 2 * WidefieldScene::kChebTerms);
   double tail = 0.0;   // sum of |c_j|, j >= m
   unsigned m = static_cast<unsigned>(c.size());
   while (m > 3 && tail + std::fabs(c[m - 1]) <= tol)
      tail += std::fabs(c[--m]);
   return std::min(m, WidefieldScene::kChebTerms);
}

} // namespace

void WidefieldScene::BuildBleachChannels(const std::vector<float>& wb, bool single)
{
   for (Channel& c : bleach_)
      DropChannel(c);
   bleach_.clear();
   groupDose_.clear();
   cellChannel_.clear();
   channelMax_.clear();
   cheb_ = false;
   doseMax_ = 0.0f;
   ++basisSerial_;
   chebRef_ = 0;
   wbRefMax_ = 0.0;
   spanTau_ = 0.0;
   rateBinMax_.clear();
   wbRef_ = wb;
   const size_t n = wb.size();
   // The rates: SetWeightRates' (one per weight), else the frame dose (banded weights: per band, the same cells;
   // mapped weights: their cells').
   const bool hostRates = weightRates_ && weightRates_->size() == n;
   basisRates_ = hostRates ? weightRates_ : nullptr;
   if (dyes_.nBleaching == 0)
      return;
   if (!basisRates_ && weightMap_)
   {
      // (A uniform frame dose -- the mapped scenes' flat illumination -- for every entry, the lattice's nodes beyond the
      // grid too: one group.)
      const bool uniform = !dD_.empty() && std::all_of(dD_.begin(), dD_.end(), [&](float v) { return v == dD_[0]; });
      auto d = std::make_shared<std::vector<float>>(n, uniform ? dD_[0] : 0.0f);
      const size_t nw = weightMap_->count;
      for (size_t c = 0; !uniform && c < dD_.size() && c < weightMap_->tile.size(); ++c)
         for (size_t b = 0; weightMap_->tile[c] + nw * b < n; ++b)
            (*d)[weightMap_->tile[c] + nw * b] = dD_[c];
      basisRates_ = d;
   }
   // A group: a rate; single: one for every weight.
   auto groupOf = [&](size_t i) { return single ? 0.0f : RateOf(i); };
   std::vector<float> groups;
   for (size_t i = 0; i < n; ++i)
   {
      if (wb[i] == 0.0f)
         continue;
      doseMax_ = std::max(doseMax_, RateOf(i));
      if (groups.size() <= kMaxGroups && std::find(groups.begin(), groups.end(), groupOf(i)) == groups.end())
         groups.push_back(groupOf(i));
   }
   if (groups.size() <= kMaxGroups)
   {
      std::sort(groups.begin(), groups.end());
      for (float g : groups)
         groupDose_.push_back(g);   // (per channel)
      for (float g : groups)
      {
         Channel c;
         c.pop = 0;
         c.mapped = weightMap_ != nullptr;
         c.weight.assign(n, 0.0f);
         for (size_t i = 0; i < n; ++i)
            if (wb[i] != 0.0f && groupOf(i) == g)
               c.weight[i] = wb[i];
         if (c.mapped)
            LogWeights(c);
         c.version = NextSerial();
         bleach_.push_back(std::move(c));
      }
      // Each weight's channel and each channel's largest |weight| (the first
      // in index order), as BleachCoefficients would find them.
      cellChannel_.assign(n, -1);
      channelMax_.assign(bleach_.size(), 0);
      for (size_t i = 0; i < n; ++i)
         for (size_t g = 0; g < bleach_.size(); ++g)
            if (bleach_[g].weight[i] != 0.0f)
            {
               cellChannel_[i] = static_cast<int32_t>(g);
               if (std::fabs(bleach_[g].weight[i]) > std::fabs(bleach_[g].weight[channelMax_[g]]))
                  channelMax_[g] = i;
               break;
            }
      return;
   }
   cheb_ = true;
   // (Rates: the terms the host's decay span needs at the largest rate; few for a slow bleach, and every term is an
   // image to make at each refocus.)
   const unsigned terms = hostRates ? ChebTermsFor(rateTau_ * doseMax_, basisTol_) : kChebTerms;
   spanTau_ = hostRates ? rateTau_ * doseMax_ : 0.0;
   for (unsigned j = 0; j < terms; ++j)
   {
      Channel c;
      c.pop = 0;
      c.mapped = weightMap_ != nullptr;
      c.cheb = static_cast<int>(j);
      c.weight.assign(n, 0.0f);
      c.version = NextSerial();
      bleach_.push_back(std::move(c));
   }
   // The entry the coefficients read the decay from (BleachCoefficients): the largest weight x rate (the largest-rate
   // entries may be all but bleached, their weights denormal floats); and for RenderDecayed the largest weight and each
   // rate bin's.
   chebRef_ = n;
   double best = 0.0;
   rateBinMax_.assign(kRateBins, 0.0);
   for (size_t i = 0; i < n; ++i)
   {
      const double m = static_cast<double>(wb[i]) * RateOf(i);
      if (m > best)
      {
         best = m;
         chebRef_ = i;
      }
      const double w = std::fabs(static_cast<double>(wb[i]));
      wbRefMax_ = std::max(wbRefMax_, w);
      const double u = doseMax_ > 0.0f ? std::max(0.0, static_cast<double>(RateOf(i))) / doseMax_ : 0.0;
      const size_t bin = std::min<size_t>(kRateBins - 1, static_cast<size_t>(u * kRateBins));
      rateBinMax_[bin] = std::max(rateBinMax_[bin], w);
   }
   if (weightMap_)
   {
      lwRef_.resize(n);
      for (size_t i = 0; i < n; ++i)
         lwRef_[i] = wb[i] > 0.0f ? static_cast<float>(std::log(static_cast<double>(wb[i])))
                                  : -std::numeric_limits<float>::infinity();
   }
   for (size_t i = 0; i < n; ++i)
   {
      if (wb[i] == 0.0f)
         continue;
      const double y = 2.0 * RateOf(i) / doseMax_ - 1.0;
      double t0 = 1.0, t1 = y;
      for (unsigned j = 0; j < terms; ++j)
      {
         const double tj = j == 0 ? t0 : (j == 1 ? t1 : 0.0);
         double v = tj;
         if (j >= 2)
         {
            v = 2.0 * y * t1 - t0;
            t0 = t1;
            t1 = v;
         }
         bleach_[j].weight[i] = static_cast<float>(wb[i] * v);
      }
   }
}

void WidefieldScene::SetBleachWeights(const std::vector<float>& wb, bool single)
{
   ++imagesVersion_;
   BuildBleachChannels(wb, single);
   bleachValid_ = true;
   if (!haveSpec_ || !psf_ || defer_)
      return;
   MakeBleachImages();
}

void WidefieldScene::MakeBleachImages()
{
   std::vector<const Channel*> chans;
   for (const Channel& c : bleach_)
      chans.push_back(&c);
   if (accel_ && !keepSpectra_)
   {
      std::vector<std::vector<float>> imgs;
      if (AccelImages(plan_, chans, imgs))
      {
         images_.bleach = std::move(imgs);
         return;
      }
   }
   if (!Streaming())
      FillSpectra(chans, {&plan_});
   images_.bleach.resize(bleach_.size());
   images_.specBleach.assign(keepSpectra_ ? bleach_.size() : 0, std::vector<cfloat>());
   for (size_t j = 0; j < bleach_.size(); ++j)
      ChannelImage(bleach_[j], plan_, images_.bleach[j], keepSpectra_ ? &images_.specBleach[j] : nullptr);
}

bool WidefieldScene::PrefetchTiles(SampleSource& src, double marginUm, double budgetMs)
{
   if (!haveSpec_ || !tiles_)
      return true;
   WidefieldGridSpec column = rect_;
   column.zMinUm = kColumnMinUm;
   column.zMaxUm = kColumnMaxUm;
   const int bMask = spec_.bleachingMask >= 0 ? spec_.bleachingMask : src.BleachingMask();
   const int pMask = spec_.persistentMask >= 0 ? spec_.persistentMask : src.PersistentMask();
   return tiles_->Prefetch(src, column, spec_.worldVersion, bMask, pMask, marginUm, budgetMs);
}

bool WidefieldScene::RefocusBleachImages(unsigned long long serial)
{
   if (!bleachValid_ || serial != basisSerial_ || !haveSpec_ || !psf_ || defer_)
      return false;
   ++imagesVersion_;
   MakeBleachImages();
   return true;
}

bool WidefieldScene::BleachCoefficients(const std::vector<float>& wb, std::vector<double>& a) const
{
   a.clear();
   if (!bleachValid_ || wb.size() != wbRef_.size())
      return false;
   if (bleach_.empty())
      return true; // no bleaching dyes: the weights draw nothing
   const size_t n = wb.size();
   a.assign(bleach_.size(), 0.0);
   const bool indexed = !cheb_ && cellChannel_.size() == n && channelMax_.size() == bleach_.size();
   if (indexed)
   {
      for (size_t g = 0; g < bleach_.size(); ++g)
      {
         const std::vector<float>& phi = bleach_[g].weight;
         const size_t iMax = channelMax_[g];
         a[g] = phi[iMax] != 0.0f ? static_cast<double>(wb[iMax]) / phi[iMax] : 0.0;
      }
   }
   else if (!cheb_)
   {
      for (size_t g = 0; g < bleach_.size(); ++g)
      {
         const std::vector<float>& phi = bleach_[g].weight;
         size_t iMax = 0;
         for (size_t i = 1; i < n; ++i)
            if (std::fabs(phi[i]) > std::fabs(phi[iMax]))
               iMax = i;
         a[g] = phi[iMax] != 0.0f ? static_cast<double>(wb[iMax]) / phi[iMax] : 0.0;
      }
   }
   else
   {
      // exp(-tau x), x = dD (rate) / doseMax, tau from the entry whose weight moves the most (chebRef_), at its own
      // rate.
      const size_t iRef = chebRef_;
      if (iRef >= n)
         return false;
      const double r = static_cast<double>(wb[iRef]) / wbRef_[iRef];
      if (!(r > 0.0))
         return false;
      a = ChebExp(-std::log(r) * doseMax_ / RateOf(iRef), static_cast<unsigned>(bleach_.size()));
      for (size_t j = coefTerms_; j < a.size(); ++j)
         a[j] = 0.0;   // (a basis still being made: its first terms, checked below like the whole one)
   }
   float wMax = 0.0f;
   for (float v : wb)
      wMax = std::max(wMax, std::fabs(v));
   // (the default tolerance: 1e-5, as before it was a setting; a looser one: twice it)
   const double tol = (basisTol_ > kBasisTolerance ? 2.0 * basisTol_ : 1e-5) * std::max(static_cast<double>(wMax), 1e-30);
   if (indexed)
   {
      // Disjoint supports: the sum has one term (the others add 0).
      for (size_t i = 0; i < n; ++i)
      {
         const int32_t g = cellChannel_[i];
         const double v = g < 0 ? 0.0 : a[static_cast<size_t>(g)] * bleach_[static_cast<size_t>(g)].weight[i];
         if (std::fabs(wb[i] - v) > tol)
            return false;
      }
      return true;
   }
   // (Each entry its own; a drifting movie asks per population and frame: on all cores. A nested call runs serially.)
   constexpr size_t kRun = 1 << 14;
   std::atomic<bool> off{ false };
   ParallelFor(static_cast<unsigned>((n + kRun - 1) / kRun), [&](unsigned c) {
      if (off.load(std::memory_order_relaxed))
         return;
      const size_t e = std::min(n, (static_cast<size_t>(c) + 1) * kRun);
      for (size_t i = static_cast<size_t>(c) * kRun; i < e; ++i)
      {
         double v = 0.0;
         for (size_t j = 0; j < bleach_.size(); ++j)
            v += a[j] * bleach_[j].weight[i];
         if (std::fabs(wb[i] - v) > tol)
         {
            off.store(true, std::memory_order_relaxed);
            return;
         }
      }
   });
   return !off.load();
}

bool WidefieldScene::ScalarOfBleaching(const std::vector<float>& wb, double& c) const
{
   std::vector<double> a;
   if (!BleachCoefficients(wb, a) || a.size() > 1)
      return false;
   c = a.empty() ? 0.0 : a[0];
   return true;
}

std::vector<double> WidefieldScene::AnchorCoefficients() const
{
   std::vector<double> a(bleach_.size(), cheb_ ? 0.0 : 1.0);
   if (cheb_ && !a.empty())
      a[0] = 1.0;
   return a;
}

void WidefieldScene::NewBasis(const std::vector<float>& wb)
{
   // Not a combination of the basis: a new one (every channel's image; with host rates a new pose's first: wb alone).
   const auto t0 = TimingClock::now();
   const bool single = weightRates_ && !bleachValid_;
   SetBleachWeights(wb, single);
   lastFast_ = false;
   TimingLog(single ? "wf.basis-single" : "wf.basis", TimingSince(t0),
             (std::to_string(bleach_.size()) + (cheb_ ? " cheb" : " groups")).c_str());
}

bool WidefieldScene::FitBasis(const std::vector<float>& wb, std::vector<double>& a)
{
   TakeAsyncBasis(false);   // (one made: its anchor is before this frame)
   if (!BleachCoefficients(wb, a))
      return TakeAsyncBasis(true) && BleachCoefficients(wb, a);
   // Late in a Chebyshev basis' span: the next one, anchored here, made meanwhile.
   if (asyncOn_ && cheb_ && spanTau_ > 0.0 && !async_.p && chebRef_ < wb.size() && !defer_)
   {
      const double r = static_cast<double>(wb[chebRef_]) / wbRef_[chebRef_];
      if (r > 0.0 && -std::log(r) * doseMax_ / RateOf(chebRef_) > kPrebuildAt * spanTau_)
         StartAsyncBasis(wb);
   }
   return true;
}

void WidefieldScene::RenderFrame(const std::vector<float>& wb, std::vector<float>& cam)
{
   std::vector<double> a;
   lastFast_ = true;
   if (!FitBasis(wb, a))
   {
      NewBasis(wb);
      a = AnchorCoefficients();
   }
   images_.Render(a, cam);
}

void WidefieldScene::RenderExact(const std::vector<float>& wb, std::vector<float>& cam)
{
   std::vector<double> a;
   lastFast_ = true;
   if (!BleachCoefficients(wb, a))
   {
      const auto t0 = TimingClock::now();
      SetBleachWeights(wb, true);
      lastFast_ = false;
      TimingLog("wf.basis-single", TimingSince(t0), "exact frame");
      a = AnchorCoefficients();
   }
   images_.Render(a, cam);
}

void WidefieldScene::SwapBasis(BasisParts& b)
{
   std::swap(bleach_, b.bleach);
   std::swap(groupDose_, b.groupDose);
   std::swap(cellChannel_, b.cellChannel);
   std::swap(channelMax_, b.channelMax);
   std::swap(bleachValid_, b.valid);
   std::swap(cheb_, b.cheb);
   std::swap(doseMax_, b.doseMax);
   std::swap(wbRef_, b.wbRef);
   std::swap(lwRef_, b.lwRef);
   std::swap(chebRef_, b.chebRef);
   std::swap(wbRefMax_, b.wbRefMax);
   std::swap(spanTau_, b.spanTau);
   std::swap(rateBinMax_, b.rateBinMax);
   std::swap(basisRates_, b.basisRates);
   std::swap(images_.bleach, b.images);
}

double WidefieldScene::ChebTau(const std::vector<float>& wb) const
{
   if (!bleachValid_ || !cheb_ || chebRef_ >= wb.size() || chebRef_ >= wbRef_.size() || !(wbRef_[chebRef_] > 0.0f))
      return -1.0;
   const double r = static_cast<double>(wb[chebRef_]) / wbRef_[chebRef_];
   return r > 0.0 ? -std::log(r) * doseMax_ / RateOf(chebRef_) : -1.0;
}

void WidefieldScene::StartPending(const std::vector<float>& wb)
{
   // BuildBleachChannels on an empty basis swapped in (it reads the scene's rates, map and doses), then swapped out.
   const unsigned long long serial = basisSerial_;
   pending_ = Pending();
   SwapBasis(pending_.b);
   BuildBleachChannels(wb, false);
   bleachValid_ = true;
   SwapBasis(pending_.b);
   basisSerial_ = serial;   // (the basis in use is still the one its DecayAnchors read)
   pending_.b.images.assign(pending_.b.bleach.size(), std::vector<float>());
   pending_.active = true;
   pending_.inputs = basisInputs_;
   pending_.focus = focusSerial_;
}

void WidefieldScene::MakePendingImage(size_t maxPlanes)
{
   if (!pending_.active || pending_.made >= pending_.b.bleach.size())
      return;
   const auto t0 = TimingClock::now();
   const size_t j = pending_.made;
   if (pending_.prepared)
      SwapPreparedInputs();
   SwapBasis(pending_.b);
   bool done = true;
   if (haveSpec_ && psf_)
   {
      // (The image's partial sums kept between calls: a few planes per frame, the same bits as one call. A scene that
      // keeps its spectra makes those of the planes this step adds first.)
      if (!Streaming())
         FillStepSpectra(bleach_[j], plan_, pending_.job, maxPlanes);
      done = ChannelImageStep(bleach_[j], plan_, pending_.job, maxPlanes);
      if (done)
      {
         ChannelImageFinish(pending_.job, images_.bleach[j], nullptr);
         pending_.job = ChannelJob();
      }
   }
   SwapBasis(pending_.b);
   if (pending_.prepared)
      SwapPreparedInputs();
   if (!done)
   {
      TimingLog("wf.basis-progressive", TimingSince(t0),
                (std::to_string(pending_.made) + " / " + std::to_string(pending_.b.bleach.size()) + ", part").c_str());
      return;
   }
   ++pending_.made;
   TimingLog("wf.basis-progressive", TimingSince(t0),
             (std::to_string(pending_.made) + " / " + std::to_string(pending_.b.bleach.size())).c_str());
}

void WidefieldScene::AdoptPending()
{
   TimingLog("wf.basis-progressive-adopt", 0.0, (std::to_string(pending_.b.bleach.size()) + " terms, span tau " +
                                                std::to_string(pending_.b.spanTau)).c_str());
   for (Channel& c : bleach_)
      DropChannel(c);
   SwapBasis(pending_.b);
   pending_ = Pending();
   ++basisSerial_;
   ++imagesVersion_;
}

void WidefieldScene::RenderOneOff(const std::vector<float>& wb, bool fromPending, std::vector<float>& cam)
{
   if (fromPending)
   {
      // The pending basis at its anchor: its first image alone (AnchorCoefficients: 1, 0, 0, ...).
      std::vector<double> a(pending_.b.bleach.size(), 0.0);
      if (!a.empty())
         a[0] = 1.0;
      if (!pending_.b.cheb)
         std::fill(a.begin(), a.end(), 1.0);
      std::swap(images_.bleach, pending_.b.images);
      images_.Render(a, cam);
      std::swap(images_.bleach, pending_.b.images);
      return;
   }
   // RenderExact's frame (SetBleachWeights(wb, true): its channel images, AnchorCoefficients) on a basis apart.
   const auto t0 = TimingClock::now();
   const unsigned long long serial = basisSerial_;
   BasisParts one;
   SwapBasis(one);
   BuildBleachChannels(wb, true);
   bleachValid_ = true;
   images_.bleach.assign(bleach_.size(), std::vector<float>());
   if (haveSpec_ && psf_)
      for (size_t j = 0; j < bleach_.size(); ++j)
         ChannelImage(bleach_[j], plan_, images_.bleach[j], nullptr);
   images_.Render(AnchorCoefficients(), cam);
   for (Channel& c : bleach_)
      DropChannel(c);
   SwapBasis(one);
   basisSerial_ = serial;
   TimingLog("wf.basis-single", TimingSince(t0), "one-off");
}

void WidefieldScene::SwapPreparedInputs()
{
   std::swap(weightBands_, pending_.bands);
   std::swap(weightMap_, pending_.map);
   std::swap(weightRates_, pending_.rates);
   std::swap(rateTau_, pending_.rateTau);
}

bool WidefieldScene::Prepared(const std::vector<double>& edgesUm, const std::shared_ptr<const WidefieldWeightMap>& map,
                              const std::shared_ptr<const std::vector<float>>& rates, double windowSec) const
{
   if (!pending_.active || !pending_.prepared || pending_.inputs != basisInputs_ || pending_.focus != focusSerial_ ||
       pending_.windowSec != windowSec)
      return false;
   std::shared_ptr<const WidefieldWeightMap> m = map && !map->tile.empty() && map->count ? map : nullptr;
   std::shared_ptr<const std::vector<float>> r = rates && !rates->empty() ? rates : nullptr;
   return pending_.bands == edgesUm && (pending_.map == m || (m && pending_.map && *m == *pending_.map)) &&
          (pending_.rates == r || (r && pending_.rates && *r == *pending_.rates));
}

void WidefieldScene::PrepareNext(const std::vector<double>& edgesUm, std::shared_ptr<const WidefieldWeightMap> map,
                                 std::shared_ptr<const std::vector<float>> rates, double tauPerRate,
                                 const std::vector<float>& wb, double windowSec)
{
   if (Prepared(edgesUm, map, rates, windowSec) || defer_ || accel_ || keepSpectra_ || asyncOn_)
      return;
   if (map && (map->tile.empty() || map->count == 0))
      map.reset();
   if (rates && rates->empty())
      rates.reset();
   // StartPending with the window's inputs in the scene's place (it resets pending_: the inputs are held aside).
   std::vector<double> bands = edgesUm;
   double tau = tauPerRate;
   std::swap(weightBands_, bands);
   std::swap(weightMap_, map);
   std::swap(weightRates_, rates);
   std::swap(rateTau_, tau);
   StartPending(wb);
   // The scene's own back; pending_ holds the window's.
   std::swap(weightBands_, bands);
   std::swap(weightMap_, map);
   std::swap(weightRates_, rates);
   std::swap(rateTau_, tau);
   pending_.prepared = true;
   pending_.bands = std::move(bands);
   pending_.map = std::move(map);
   pending_.rates = std::move(rates);
   pending_.rateTau = tau;
   pending_.windowSec = windowSec;
   TimingLog("wf.basis-prepare", 0.0, (std::to_string(pending_.b.bleach.size()) + " terms").c_str());
}

bool WidefieldScene::AdoptPrepared(const std::vector<double>& edgesUm,
                                   const std::shared_ptr<const WidefieldWeightMap>& map,
                                   const std::shared_ptr<const std::vector<float>>& rates, double tauPerRate,
                                   double windowSec)
{
   if (!Prepared(edgesUm, map, rates, windowSec) || pending_.rateTau != tauPerRate)
      return false;
   const auto t0 = TimingClock::now();
   const size_t left = pending_.b.bleach.size() - pending_.made;
   while (pending_.made < pending_.b.bleach.size())
      MakePendingImage();
   SwapPreparedInputs();   // the window's inputs are the scene's now (no InvalidateBleach: its basis comes with them)
   AdoptPending();
   TimingLog("wf.basis-prepared-taken", TimingSince(t0), (std::to_string(left) + " images left to make").c_str());
   return true;
}

void WidefieldScene::RenderFrameProgressive(const std::vector<float>& wb, std::vector<float>& cam)
{
   lastFast_ = true;
   if (defer_ || accel_ || keepSpectra_ || asyncOn_)
   {
      RenderFrame(wb, cam);   // (the hosts that make their images elsewhere)
      return;
   }
   if (pending_.active && (pending_.inputs != basisInputs_ || pending_.focus != focusSerial_))
   {
      TimingLog("wf.basis-progressive-drop", 0.0, pending_.inputs != basisInputs_ ? "inputs" : "focus");
      pending_ = Pending();   // (made for other inputs or another focus)
   }
   std::vector<double> a;
   bool held = BleachCoefficients(wb, a);
   if (successorOnly_ && stepBasis_ && !held && !(pending_.active && pending_.made == pending_.b.bleach.size()))
   {
      // A plain scene after a step (2026-11-30, the user's choice: the whole basis in the frame after a step was
      // ~0.6-0.9 s in the viewer): a basis anchored here, its first image this frame's; the frames after it from the
      // images made so far while those hold the weights to the basis' tolerance (the first terms of the same
      // expansion: right after the anchor two do), another whole image where they do not, and
      // kStepPlanesPerFrame planes of the rest per frame. The frames are within that tolerance of the whole basis',
      // not bit for bit, and depend on how many frames were drawn since the step.
      lastFast_ = false;
      auto partial = [&]() {
         if (!pending_.active || !pending_.b.cheb || pending_.prepared || pending_.made == 0)
            return false;
         SwapBasis(pending_.b);
         coefTerms_ = pending_.made;
         const bool ok = BleachCoefficients(wb, a);
         coefTerms_ = ~size_t(0);
         SwapBasis(pending_.b);
         return ok;
      };
      // (whether the pending basis, were it whole, holds these weights: its weights say, the images are not read)
      auto whole = [&]() {
         if (!pending_.active || !pending_.b.cheb || pending_.prepared)
            return false;
         std::vector<double> all;
         SwapBasis(pending_.b);
         const bool ok = BleachCoefficients(wb, all);
         SwapBasis(pending_.b);
         return ok;
      };
      if (!whole())
      {
         // (none, or one anchored elsewhere or under other weights: a new one here)
         StartPending(wb);
         if (!pending_.b.cheb)
         {
            pending_ = Pending();
            RenderFrame(wb, cam);   // (dose groups need all their images)
            return;
         }
      }
      // (kRest: the rest of an image begun a few planes at a time; not the default "all", whose sum with the planes
      // done overflows in ChannelImageStep)
      constexpr size_t kRest = size_t(1) << 30;
      if (pending_.made == 0)
         MakePendingImage(kRest);
      bool ok = partial();
      while (!ok && pending_.made < pending_.b.bleach.size())
      {
         MakePendingImage(kRest);
         ok = partial();
      }
      if (ok && pending_.made < pending_.b.bleach.size())
      {
         std::swap(images_.bleach, pending_.b.images);
         images_.Render(a, cam);
         std::swap(images_.bleach, pending_.b.images);
         MakePendingImage(kStepPlanesPerFrame);
         return;
      }
      if (!ok)
      {
         pending_ = Pending();
         RenderFrame(wb, cam);
         return;
      }
      // (all made: adopted below)
   }
   else if (successorOnly_ && !held && !(pending_.active && pending_.made == pending_.b.bleach.size()))
   {
      // (A plain scene: the basis ended before its successor was made, or another pose or weights: RenderFrame's new
      // basis at once, the partial successor dropped. Made an image per frame instead, as a stepping pattern's state
      // below, a frame would depend on the frames rendered before it: ctest live_scope's replay and recording checks,
      // tried 2026-11-29.)
      pending_ = Pending();
      lastFast_ = false;
      RenderFrame(wb, cam);
      return;
   }
   if (!held && pending_.active && pending_.made == pending_.b.bleach.size())
   {
      AdoptPending();
      held = BleachCoefficients(wb, a);
   }
   if (held)
   {
      // Late in the span: the successor, an image per frame (a stepping pattern's windowed state, whose frames are few),
      // or kPendingPlanesPerFrame of its planes per frame (2026-11-13: an image per frame was ~100 ms each of a plain
      // WideField's frames, the whole basis at once ~170 ms every ~14 s).
      if (!pending_.active && !windowed_ && cheb_ && spanTau_ > 0.0 && ChebTau(wb) > kPrebuildAt * spanTau_)
         StartPending(wb);
      MakePendingImage(windowed_ ? std::numeric_limits<size_t>::max() : kPendingPlanesPerFrame);
      images_.Render(a, cam);
      return;
   }
   lastFast_ = false;
   if (!pending_.active)
   {
      // A new basis anchored here: a Chebyshev one's first image holds this frame; dose groups (disjoint channels) need
      // all of theirs, made now (RenderFrame's new basis).
      StartPending(wb);
      if (pending_.b.cheb)
      {
         MakePendingImage();
         RenderOneOff(wb, true, cam);
         return;
      }
      while (pending_.made < pending_.b.bleach.size())
         MakePendingImage();
      AdoptPending();
      if (!BleachCoefficients(wb, a))
         a = AnchorCoefficients();
      images_.Render(a, cam);
      return;
   }
   MakePendingImage();
   RenderOneOff(wb, false, cam);
}

void WidefieldScene::RenderFrameShifted(const std::vector<float>& wb, double dxCells, double dyCells,
                                        std::vector<float>& cam)
{
   std::vector<double> a;
   lastFast_ = true;
   if (!FitBasis(wb, a))
   {
      NewBasis(wb);
      a = AnchorCoefficients();
   }
   RenderBasisShifted(a, dxCells, dyCells, cam);
}

void WidefieldScene::RenderBasisShifted(const std::vector<double>& a, double dxCells, double dyCells,
                                        std::vector<float>& cam)
{
   // Images made before SetKeepSpectra (or adopted from a series made
   // without it) carry none: make them again, with spectra.
   if (keepSpectra_ && !images_.HasSpectra() && haveSpec_ && psf_ && !defer_)
      ComputeCpuImages();
   if (images_.HasSpectra())
      RenderShiftedImages(images_, nullptr, 0.0, a, dxCells, dyCells, cam);
   else
      images_.Render(a, cam);
}

bool WidefieldScene::AnchorDecay(const std::vector<float>& wb0, DecayAnchor& an) const
{
   std::vector<double> a;
   if (!cheb_ || bleach_.empty() || !BleachCoefficients(wb0, a))
      return false;
   const size_t iRef = chebRef_;
   const double r = static_cast<double>(wb0[iRef]) / wbRef_[iRef];
   an.serial = basisSerial_;
   an.d0 = -std::log(r) / RateOf(iRef);
   // wb0's largest deviation from the anchor decayed by d0 (the frames carry it, decayed).
   double dev = 0.0;
   for (size_t i = 0; i < wb0.size(); ++i)
      if (wb0[i] != 0.0f || wbRef_[i] != 0.0f)
         dev = std::max(dev, std::fabs(static_cast<double>(wb0[i]) -
                                       static_cast<double>(wbRef_[i]) * std::exp(-an.d0 * RateOf(i))));
   an.dev = dev;
   return true;
}

bool WidefieldScene::RenderDecayed(const DecayAnchor& an, double k, bool shifted, double dxCells, double dyCells,
                                   std::vector<float>& cam)
{
   if (!cheb_ || !bleachValid_ || bleach_.empty() || an.serial != basisSerial_ || !(doseMax_ > 0.0f))
      return false;
   // The frame's weights are the anchor's at decay d = d0 + k (+ the decayed deviation). The basis holds them when the
   // dropped Chebyshev terms (their coefficients' sum, twice for an interpolant, bounds each weight's error relative to
   // the anchor's) and the deviation stay within BleachCoefficients' tolerance, 1e-5 of the frame's largest weight --
   // from below: each rate bin's largest anchor weight at the bin's top rate, less the deviation.
   const double d = an.d0 + k, x = d * doseMax_;
   const unsigned m = static_cast<unsigned>(bleach_.size());
   const std::vector<double> c = ChebExp(x, 2 * kChebTerms);
   double tail = 0.0;
   for (size_t j = m; j < c.size(); ++j)
      tail += std::fabs(c[j]);
   double low = 0.0;
   for (size_t b = 0; b < rateBinMax_.size(); ++b)
      if (rateBinMax_[b] > 0.0)
         low = std::max(low, rateBinMax_[b] * std::exp(-d * doseMax_ * (b + 1.0) / kRateBins));
   if (!(an.dev + 2.0 * tail * wbRefMax_ <= 1e-5 * (low - an.dev)))
      return false;
   lastFast_ = true;
   const std::vector<double> a = ChebExp(x, m);
   if (shifted)
      RenderBasisShifted(a, dxCells, dyCells, cam);
   else
      images_.Render(a, cam);
   return true;
}

bool WidefieldScene::AdoptFocus(double focusWorldUm, const WidefieldImages& images, unsigned long long version)
{
   if (!haveSpec_ || !psf_ || version != imagesVersion_)
      return false;
   if (spec_.slabHalfUm > 0.0)
   {
      const double shift = focusWorldUm - spec_.focusWorldUm;
      spec_.slabCentreUm += shift;
      rect_.zMinUm += shift;
      rect_.zMaxUm += shift;
   }
   spec_.focusWorldUm = focusWorldUm;
   plan_ = PlanFocus(*psf_, focusWorldUm);
   ++focusSerial_;
   clamped_ = plan_.clamped;
   for (int L = 0; L < kLevels; ++L)
      planesPerLevel_[L] = plan_.perLevel[L];
   images_ = images;
   return true;
}

bool WidefieldScene::FocusSeries(const std::vector<double>& focusWorldUm, std::vector<WidefieldImages>& out,
                                 std::string& err)
{
   out.clear();
   if (!haveSpec_ || !psf_)
   {
      err = "WideField: scene not set up";
      return false;
   }
   // The slab follows the focus when it is limited, as for Update.
   const WidefieldGridSpec keep = rect_;
   std::vector<FocusPlan> plans(focusWorldUm.size());
   for (size_t i = 0; i < focusWorldUm.size(); ++i)
   {
      if (spec_.slabHalfUm > 0.0)
      {
         const double shift = focusWorldUm[i] - spec_.focusWorldUm;
         rect_.zMinUm = keep.zMinUm + shift;
         rect_.zMaxUm = keep.zMaxUm + shift;
      }
      plans[i] = PlanFocus(*psf_, focusWorldUm[i]);
   }
   rect_ = keep;
   out.resize(plans.size());
   if (accel_ && !keepSpectra_)
   {
      // One job per focus; the plane spectra stay resident between them.
      const std::vector<const Channel*> chans = ActiveChannels();
      bool ok = true;
      for (size_t i = 0; i < plans.size() && ok; ++i)
      {
         std::vector<std::vector<float>> imgs;
         ok = AccelImages(plans[i], chans, imgs);
         if (ok)
         {
            const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
            WidefieldImages& o = out[i];
            o.cw = spec_.width * u;
            o.ch = spec_.height * u;
            o.upscale = u;
            size_t j = 0;
            if (!chans.empty() && chans[0] == &persistent_)
               o.persistent.swap(imgs[j++]);
            for (; j < imgs.size(); ++j)
               o.bleach.push_back(std::move(imgs[j]));
         }
      }
      if (ok)
         return true;
   }
   std::vector<const FocusPlan*> pp;
   for (const FocusPlan& p : plans)
      pp.push_back(&p);
   FillSpectra(ActiveChannels(), pp);
   ParallelFor(static_cast<unsigned>(plans.size()), [&](unsigned i) { ImagesFor(plans[i], out[i]); });
   return true;
}

// ---- Drift ---------------------------------------------------------------------

void RenderShiftedImages(const WidefieldImages& i0, const WidefieldImages* i1, double w, const std::vector<double>& a,
                         double dxCells, double dyCells, std::vector<float>& cam)
{
   if (!i0.HasSpectra())
      return;
   const size_t n = i0.fft->SpecSize();
   std::vector<cfloat> S(n, cfloat(0.0f, 0.0f));
   bool any = false;
   // S += c x spec (c a float, as WidefieldImages::Render's coefficients).
   auto add = [&](const std::vector<cfloat>& spec, float c) {
      if (spec.size() != n || c == 0.0f)
         return;
      any = true;
      for (size_t i = 0; i < n; ++i)
         S[i] += c * spec[i];
   };
   auto addImages = [&](const WidefieldImages& im, double wi) {
      const float cw = static_cast<float>(wi);
      add(im.specPersistent, cw);
      for (size_t j = 0; j < im.specBleach.size() && j < a.size(); ++j)
         if (a[j] != 0.0)
            add(im.specBleach[j], static_cast<float>(a[j]) * cw);
   };
   addImages(i0, i1 ? 1.0 - w : 1.0);
   if (i1 && w != 0.0 && i1->HasSpectra() && i1->fft->SpecSize() == n)
      addImages(*i1, w);
   if (!any)
      return;
   ShiftedCamera(*i0.fft, S, i0.fracX - dxCells, i0.fracY - dyCells, i0.fovX0, i0.fovY0, i0.cw, i0.ch,
                 std::max(1u, i0.upscale), 1.0f, cam);
}

void WidefieldDriftFrames::Begin(const DriftBounds& b, const std::vector<double>& baseFocusWorldUm)
{
   grid_ = DriftFocusGrid::For(b);
   base_ = baseFocusWorldUm;
   series_.clear();
   have_ = false;
}

bool WidefieldDriftFrames::Refresh(WidefieldScene& scene, std::string& err)
{
   if (have_ && version_ == scene.ImagesVersion())
      return true;
   // The sample sits dz higher: the focal plane is dz lower in it.
   std::vector<double> foci;
   for (double f : base_)
      for (int k = 0; k < grid_.n; ++k)
         foci.push_back(f - grid_.DzNm(k) / 1000.0);
   if (!scene.FocusSeries(foci, series_, err))
   {
      have_ = false;
      return false;
   }
   version_ = scene.ImagesVersion();
   have_ = true;
   return true;
}

void WidefieldDriftFrames::Render(const WidefieldScene& scene, size_t base, const DriftNm& d,
                                  const std::vector<double>& a, std::vector<float>& cam) const
{
   if (!have_ || base >= base_.size())
      return;
   int k = 0;
   double w = 0.0;
   grid_.Weights(d.z, k, w);
   const size_t i = base * static_cast<size_t>(grid_.n) + static_cast<size_t>(k);
   const WidefieldImages* i1 = (w != 0.0 && k + 1 < grid_.n) ? &series_[i + 1] : nullptr;
   const double pitchNm = scene.Grid().pitchUm * 1000.0;
   RenderShiftedImages(series_[i], i1, i1 ? w : 0.0, a, d.x / pitchNm, d.y / pitchNm, cam);
}

} // namespace sim
