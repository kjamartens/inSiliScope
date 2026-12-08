// SPDX-License-Identifier: BSD-3-Clause
// The splat of a cached PSF kernel (KernelSplat.h): the block sums a splat reads, the halo cut's spans, and the splat
// itself. (Was in PsfGeneratorBridge.cpp; a file of its own since 2026-12-08.)
#include "imaging/KernelSplat.h"
#include "base/FftRadix2.h"
#include "imaging/SplatKernel.h"
#include "base/MemoryReport.h"
#include "base/Parallel.h"
#include "base/Timing.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iomanip>
#include <memory>
#include <mutex>
#include <sstream>
#include <thread>
#if !defined(__EMSCRIPTEN__)
#include <filesystem>
#include <fstream>
#endif

namespace sim {

int PsfKernelCache::NearestZIndex(double zUm, bool* outClamped) const
{
   if (outClamped)
      *outClamped = false;
   if (nz <= 1 || zStepNm <= 0.0)
      return 0;
   double idxF = zUm * 1000.0 / zStepNm + (nz - 1) / 2.0;
   int idx = static_cast<int>(std::lround(idxF));
   if (idx < 0)
   {
      idx = 0;
      if (outClamped)
         *outClamped = true;
   }
   if (idx >= nz)
   {
      idx = nz - 1;
      if (outClamped)
         *outClamped = true;
   }
   return idx;
}

std::vector<float> BuildBlockSums(const float* kernel, int n, int os)
{
   // Port of webSMLM's buildSummedKernel(): horizontal block sums per kernel
   // row, then vertical sums of those. B spans a in [-(os-1), n-1] (every
   // block that overlaps the kernel at all), stored with offset off = os-1.
   const int off = os - 1, bw = n + off;
   std::vector<double> hsum(static_cast<size_t>(bw) * n);
   for (int y = 0; y < n; ++y)
      for (int bi = 0; bi < bw; ++bi)
      {
         const int b = bi - off, x0 = std::max(0, b), x1 = std::min(n - 1, b + off);
         double acc = 0.0;
         for (int x = x0; x <= x1; ++x)
            acc += kernel[static_cast<size_t>(y) * n + x];
         hsum[static_cast<size_t>(y) * bw + bi] = acc;
      }
   std::vector<float> out(static_cast<size_t>(bw) * bw);
   for (int ai = 0; ai < bw; ++ai)
   {
      const int a = ai - off, y0 = std::max(0, a), y1 = std::min(n - 1, a + off);
      for (int bi = 0; bi < bw; ++bi)
      {
         double acc = 0.0;
         for (int y = y0; y <= y1; ++y)
            acc += hsum[static_cast<size_t>(y) * bw + bi];
         out[static_cast<size_t>(ai) * bw + bi] = static_cast<float>(acc);
      }
   }
   return out;
}

std::vector<float> BuildPolyphaseSums(const float* blockSums, int bw, int os)
{
   std::vector<float> out;
   if (bw <= 0 || os <= 0 || bw % os != 0)
      return out;
   const int qw = bw / os;
   out.resize(static_cast<size_t>(bw) * bw);
   for (int r = 0; r < bw; ++r)
   {
      const float* src = blockSums + static_cast<size_t>(r) * bw;
      float* dst = out.data() + static_cast<size_t>(r) * os * qw;
      for (int c = 0; c < bw; ++c)
         dst[static_cast<size_t>(c % os) * qw + c / os] = src[c];
   }
   return out;
}

const PsfKernelPlanes::SplatSums& PsfKernelPlanes::Sums() const
{
   std::call_once(sums->once, [&] {
      const auto t0 = TimingClock::now();
      const int os = std::max(1, oversampling), bw = blockSumWidth, n = bw - os + 1;
      const size_t nz = planes.size();
      const bool poly = bw > 0 && bw % os == 0;
      (poly ? sums->poly : sums->block).assign(nz, std::vector<float>());
      ParallelFor(static_cast<unsigned>(nz), [&](unsigned z) {
         std::vector<float> B = BuildBlockSums(planes[z].data(), n, os);
         if (poly)
            sums->poly[z] = BuildPolyphaseSums(B.data(), bw, os);
         else
            sums->block[z] = std::move(B);
      });
      sums->built = true;
      TimingLog("psf.block-sums", TimingSince(t0));
   });
   return *sums;
}

std::vector<float> BlockSumsView::RowMajor() const
{
   if (B)
      return std::vector<float>(B, B + static_cast<size_t>(bw) * bw);
   std::vector<float> out(P ? static_cast<size_t>(bw) * bw : 0);
   if (P)
      for (int r = 0; r < bw; ++r)
         for (int c = 0; c < bw; ++c)
            out[static_cast<size_t>(r) * bw + c] = At(r, c);
   return out;
}

BlockSumsView PsfKernelCache::BlockSums(int z) const
{
   BlockSumsView v;
   if (!data || z < 0 || static_cast<size_t>(z) >= data->planes.size())
      return v;
   const PsfKernelPlanes::SplatSums& s = data->Sums();
   v.bw = data->blockSumWidth;
   v.os = std::max(1, data->oversampling);
   v.qw = v.bw / v.os;
   if (!s.poly.empty())
      v.P = s.poly[static_cast<size_t>(z)].data();
   else
      v.B = s.block[static_cast<size_t>(z)].data();
   return v;
}

namespace {
std::atomic<uint64_t> g_kernelSerial{0};
} // namespace

void PsfKernelCache::SetData(PsfKernelPlanes&& d)
{
   d.serial = ++g_kernelSerial;
   d.oversampling = std::max(1, oversampling);
   d.blockSumWidth = blockSumWidth > 0 ? blockSumWidth : sizeOversampled + d.oversampling - 1;
   data = std::make_shared<const PsfKernelPlanes>(std::move(d));
}

namespace {

// The spans of PsfHaloSpans for one plane's block sums B (bw x bw). Camera
// pixel dx of a splat reads block-sum columns c0 + i, c0 = bx + dx*os + os-1,
// taps i < nTaps; over every sub-pixel position and interpolation (bx in
// [kc - os - 1, kc] with kc = halfOv, SplatSetup) that is
// [kc - 2 + dx*os, kc + os + 1 + dx*os]; rows likewise.
void HaloPlaneSpans(const BlockSumsView& B, int halfOv, int camRad, double thr, int16_t* lo, int16_t* hi,
                    long& kept, int32_t& radius2)
{
   const int n = 2 * camRad + 1, bw = B.bw, os = B.os;
   std::vector<float> colMax(static_cast<size_t>(bw) * n);   // [r][dx]: max over the pixel's columns
   std::vector<float> rowBuf(static_cast<size_t>(bw));
   for (int r = 0; r < bw; ++r)
   {
      for (int c = 0; c < bw; ++c)
         rowBuf[c] = B.At(r, c);
      const float* row = rowBuf.data();
      for (int dx = -camRad; dx <= camRad; ++dx)
      {
         const int c0 = std::max(0, halfOv - 2 + dx * os), c1 = std::min(bw - 1, halfOv + os + 1 + dx * os);
         float m = 0.0f;
         for (int c = c0; c <= c1; ++c)
            m = std::max(m, row[c]);
         colMax[static_cast<size_t>(r) * n + (dx + camRad)] = m;
      }
   }
   kept = 0;
   radius2 = -1;
   for (int dy = -camRad; dy <= camRad; ++dy)
   {
      const int r0 = std::max(0, halfOv - 2 + dy * os), r1 = std::min(bw - 1, halfOv + os + 1 + dy * os);
      int l = camRad + 1, h = -camRad - 1;
      for (int dx = -camRad; dx <= camRad; ++dx)
      {
         float m = 0.0f;
         for (int r = r0; r <= r1; ++r)
            m = std::max(m, colMax[static_cast<size_t>(r) * n + (dx + camRad)]);
         if (static_cast<double>(m) >= thr)
         {
            l = std::min(l, dx);
            h = std::max(h, dx);
         }
      }
      lo[dy + camRad] = static_cast<int16_t>(l);
      hi[dy + camRad] = static_cast<int16_t>(h);
      if (l <= h)
      {
         kept += h - l + 1;
         radius2 = std::max(radius2, dy * dy + std::max(l * l, h * h));
      }
   }
}

} // namespace

PsfKernelCache WithHaloCut(const PsfKernelCache& cache, double threshold)
{
   PsfKernelCache out = cache;
   out.halo.reset();
   const int os = std::max(1, cache.oversampling);
   const int camRad = cache.halfWidthOversampled / os;
   if (!(threshold > 0.0) || !cache.valid || cache.Planes().size() != static_cast<size_t>(cache.nz) ||
       camRad < 1 || camRad > 16000)
      return out;
   static std::mutex mutex;
   static std::vector<std::pair<std::pair<uint64_t, double>, std::shared_ptr<const PsfHaloSpans>>> memo;   // newest first
   const std::pair<uint64_t, double> key(cache.Serial(), threshold + 10.0 * static_cast<int>(cache.interpMode));
   {
      std::lock_guard<std::mutex> lock(mutex);
      for (const auto& e : memo)
         if (e.first == key)
         {
            out.halo = e.second;
            return out;
         }
   }
   auto h = std::make_shared<PsfHaloSpans>();
   h->threshold = threshold;
   h->camRad = camRad;
   h->nz = cache.nz;
   const size_t n = static_cast<size_t>(2 * camRad + 1);
   h->lo.assign(n * cache.nz, 0);
   h->hi.assign(n * cache.nz, 0);
   h->radius2.assign(static_cast<size_t>(cache.nz), -1);
   std::vector<long> kept(static_cast<size_t>(cache.nz), 0);
   // Catmull-Rom weights sum to at most 1.25 in absolute value per axis, so a
   // cubic (or Fourier-shifted) read can exceed the largest block sum it
   // reads by 1.25^2: the spans keep a margin for it.
   const double overshoot =
      cache.interpMode == PsfInterpMode::Cubic || cache.interpMode == PsfInterpMode::Fft ? 1.5625 : 1.0;
   cache.PrepareSplat();
   ParallelFor(static_cast<unsigned>(cache.nz), [&](unsigned z) {
      HaloPlaneSpans(cache.BlockSums(static_cast<int>(z)), cache.halfWidthOversampled, camRad,
                     threshold / overshoot, h->lo.data() + z * n, h->hi.data() + z * n, kept[z], h->radius2[z]);
   });
   double sum = 0.0;
   for (long k : kept)
      sum += static_cast<double>(k);
   h->keptFraction = sum / (static_cast<double>(n) * n * cache.nz);
   h->serial = ++g_kernelSerial;
   std::shared_ptr<const PsfHaloSpans> hc = h;
   {
      std::lock_guard<std::mutex> lock(mutex);
      memo.insert(memo.begin(), { key, hc });
      if (memo.size() > 8)
         memo.pop_back();
   }
   out.halo = hc;
   return out;
}

namespace {

// JS Math.round (ties toward +infinity), which webSMLM's splat uses.
double RoundHalfUp(double v)
{
   return std::floor(v + 0.5);
}

void CatmullRomWeights(double f, double* w)
{
   const double f2 = f * f, f3 = f2 * f;
   w[0] = -0.5 * f3 + f2 - 0.5 * f;
   w[1] = 1.5 * f3 - 2.5 * f2 + 1.0;
   w[2] = -1.5 * f3 + 2.0 * f2 + 0.5 * f;
   w[3] = 0.5 * f3 - 0.5 * f2;
}

// Shifts one zero-padded complex line (length N, first n entries live) by
// `shift` samples via the Fourier shift theorem: g(i) = f(i+shift), wrapped
// (k >= N/2 -> k-N) frequencies. phase[k] = exp(+2*pi*i*kk*shift/N) is
// precomputed by the caller (one table per axis), and so are the forward and
// inverse twiddles.
void FourierShiftLine(std::vector<double>& re, std::vector<double>& im, int N, const std::vector<double>& pc,
                      const std::vector<double>& ps, const FftTwiddles& fwd, const FftTwiddles& inv)
{
   Fft1d(re.data(), im.data(), fwd);
   for (int k = 0; k < N; ++k)
   {
      const double r = re[k], i = im[k];
      re[k] = r * pc[k] - i * ps[k];
      im[k] = r * ps[k] + i * pc[k];
   }
   Fft1d(re.data(), im.data(), inv);
   const double norm = 1.0 / N;
   for (int k = 0; k < N; ++k)
   {
      re[k] *= norm;
      im[k] *= norm;
   }
}

// Port of webSMLM's fftShiftKernelTile(): shifts a real n x n kernel tile by
// a continuous (shiftX, shiftY), in kernel-grid units, via the Fourier
// shift theorem on a zero-padded (>= 2x) buffer -- g(i) = f(i+shift),
// using wrapped (k >= N/2 -> k-N) frequencies. webSMLM does one N x N 2D
// FFT pair plus N^2 phase factors; the shift phase exp(i(kx sx + ky sy)) is
// separable, so this does the IDENTICAL linear operation as 1D shifts along
// every row and then every column (the intermediate kept complex, outputs
// outside the n x n tile never needed) -- the same result, ~N/n times less
// work and 2N instead of N^2 trig pairs. Still one transform per emitter,
// so Fft remains the slowest placement mode.
std::vector<float> FftShiftKernelTile(const float* kernel, int n, double shiftX, double shiftY, bool parallel)
{
   int N = 1;
   while (N < 2 * n)
      N <<= 1;
   const int half = N / 2;
   auto phaseTable = [&](double shift, std::vector<double>& pc, std::vector<double>& ps) {
      pc.resize(N);
      ps.resize(N);
      for (int k = 0; k < N; ++k)
      {
         const int kk = k < half ? k : k - N;
         const double ang = 2.0 * 3.14159265358979323846 * kk * shift / N;
         pc[k] = std::cos(ang);
         ps[k] = std::sin(ang);
      }
   };
   std::vector<double> xc, xs, yc, ys;
   phaseTable(shiftX, xc, xs);
   phaseTable(shiftY, yc, ys);
   static const FftTwiddles* cached[2] = {nullptr, nullptr};
   static std::mutex cachedMutex;
   const FftTwiddles *fwd, *inv;
   {
      // One pair per process for the current N (N depends only on the
      // kernel size); rebuilt, never freed while in use, when N changes.
      std::lock_guard<std::mutex> g(cachedMutex);
      static std::vector<std::unique_ptr<FftTwiddles>> keep;
      if (!cached[0] || cached[0]->n != N)
      {
         keep.emplace_back(new FftTwiddles(MakeTwiddles(N, -1)));
         cached[0] = keep.back().get();
         keep.emplace_back(new FftTwiddles(MakeTwiddles(N, 1)));
         cached[1] = keep.back().get();
      }
      fwd = cached[0];
      inv = cached[1];
   }
   // Lines are independent (each with its own buffers), so they run on any
   // number of threads with the same result.
   auto forLines = [&](const std::function<void(int, std::vector<double>&, std::vector<double>&)>& line) {
      if (!parallel)
      {
         std::vector<double> re(N), im(N);
         for (int k = 0; k < n; ++k)
            line(k, re, im);
         return;
      }
      const unsigned chunks = 16;
      ParallelFor(chunks, [&](unsigned c) {
         std::vector<double> re(N), im(N);
         for (int k = static_cast<int>(c * n / chunks); k < static_cast<int>((c + 1) * n / chunks); ++k)
            line(k, re, im);
      });
   };

   // Row pass: n rows, each zero-padded to N; keep the first n (complex) outputs.
   std::vector<double> midRe(static_cast<size_t>(n) * n), midIm(static_cast<size_t>(n) * n);
   forLines([&](int y, std::vector<double>& re, std::vector<double>& im) {
      std::fill(re.begin(), re.end(), 0.0);
      std::fill(im.begin(), im.end(), 0.0);
      for (int x = 0; x < n; ++x)
         re[x] = kernel[static_cast<size_t>(y) * n + x];
      FourierShiftLine(re, im, N, xc, xs, *fwd, *inv);
      for (int x = 0; x < n; ++x)
      {
         midRe[static_cast<size_t>(y) * n + x] = re[x];
         midIm[static_cast<size_t>(y) * n + x] = im[x];
      }
   });
   // Column pass on the complex intermediate; the real part is the answer.
   std::vector<float> out(static_cast<size_t>(n) * n);
   forLines([&](int x, std::vector<double>& re, std::vector<double>& im) {
      std::fill(re.begin(), re.end(), 0.0);
      std::fill(im.begin(), im.end(), 0.0);
      for (int y = 0; y < n; ++y)
      {
         re[y] = midRe[static_cast<size_t>(y) * n + x];
         im[y] = midIm[static_cast<size_t>(y) * n + x];
      }
      FourierShiftLine(re, im, N, yc, ys, *fwd, *inv);
      for (int y = 0; y < n; ++y)
         out[static_cast<size_t>(y) * n + x] = static_cast<float>(re[y]);
   });
   return out;
}

} // namespace

SplatSetupResult SplatSetup(const PsfKernelCache& cache, double xPx, double yPx, PsfInterpMode interpMode)
{
   // tx,ty: kernel-grid coordinate of camera pixel (x0,y0)'s first sub-cell
   // centre, mapped straight from the emitter position (never rounded to a
   // whole camera pixel first -- that is what gives genuine sub-pixel
   // placement). Pixel (x0+dx)'s is tx + dx*os, an integer step away, so the
   // fraction and every tap weight are shared by the whole splat.
   SplatSetupResult r;
   const int os = std::max(1, cache.oversampling);
   const double kc = (cache.sizeOversampled - 1) / 2.0;
   r.x0 = static_cast<int>(RoundHalfUp(xPx));
   r.y0 = static_cast<int>(RoundHalfUp(yPx));
   const double tx = kc + (r.x0 - xPx - 0.5) * os + 0.5;
   const double ty = kc + (r.y0 - yPx - 0.5) * os + 0.5;
   if (interpMode == PsfInterpMode::Nearest || interpMode == PsfInterpMode::Fft)
   {
      r.bx = static_cast<int>(std::floor(tx + 0.5));
      r.by = static_cast<int>(std::floor(ty + 0.5));
      r.nTaps = 1;
      return r;
   }
   const int bx = static_cast<int>(std::floor(tx)), by = static_cast<int>(std::floor(ty));
   const double fx = tx - bx, fy = ty - by;
   if (interpMode == PsfInterpMode::Cubic)
   {
      r.bx = bx - 1; // taps -1..2
      r.by = by - 1;
      r.nTaps = 4;
      CatmullRomWeights(fx, r.wx);
      CatmullRomWeights(fy, r.wy);
      return r;
   }
   r.bx = bx;
   r.by = by;
   r.nTaps = 2;
   r.wx[0] = 1.0 - fx;
   r.wx[1] = fx;
   r.wy[0] = 1.0 - fy;
   r.wy[1] = fy;
   return r;
}

bool PlanSplat(const PsfKernelCache& cache, int zIndex, double xPx, double yPx, double totalPhotons,
               PsfInterpMode interpMode, SplatPlan& plan, bool parallelFft)
{
   if (!cache.valid || totalPhotons <= 0.0)
      return false;
   if (zIndex < 0 || zIndex >= cache.nz || cache.Planes().size() != static_cast<size_t>(cache.nz))
      return false;

   const int os = std::max(1, cache.oversampling);
   const int n = cache.sizeOversampled;
   plan.zIndex = zIndex;
   plan.B = nullptr;
   plan.P = nullptr;
   if (interpMode != PsfInterpMode::Fft)
   {
      const BlockSumsView v = cache.BlockSums(zIndex);   // the plane's sums in the stack's one layout
      plan.B = v.B;
      plan.P = v.P;
   }
   if (interpMode == PsfInterpMode::Fft)
   {
      // Align the shared sub-cell fraction onto the grid with ONE Fourier
      // shift of the raw kernel, then read its block sums nearest.
      plan.st = SplatSetup(cache, xPx, yPx, PsfInterpMode::Nearest);
      const double kc = (n - 1) / 2.0;
      const double tx = kc + (plan.st.x0 - xPx - 0.5) * os + 0.5, ty = kc + (plan.st.y0 - yPx - 0.5) * os + 0.5;
      const double rx = RoundHalfUp(tx), ry = RoundHalfUp(ty);
      std::vector<float> shifted =
         FftShiftKernelTile(cache.Planes()[static_cast<size_t>(zIndex)].data(), n, tx - rx, ty - ry, parallelFft);
      plan.shiftedSums = BuildBlockSums(shifted.data(), n, os);
      plan.B = plan.shiftedSums.data();
      plan.P = nullptr;
      plan.st.bx = static_cast<int>(rx);
      plan.st.by = static_cast<int>(ry);
   }
   else
   {
      plan.st = SplatSetup(cache, xPx, yPx, interpMode);
   }
   return true;
}

void SplatRows(std::vector<float>& img, unsigned width, unsigned height, int rowLo, int rowHi,
               const PsfKernelCache& cache, const SplatPlan& plan, double totalPhotons)
{
   // The per-pixel arithmetic lives in SplatKernel.inl (two copies: the
   // baseline instruction set and AVX2, chosen here at run time; identical
   // results, ctest sr_render).
   SplatArgs a;
   a.img = img.data();
   a.width = width;
   a.yLo = std::max(0, rowLo);
   a.yHi = std::min(static_cast<int>(height), rowHi);
   a.os = std::max(1, cache.oversampling);
   a.camRad = cache.halfWidthOversampled / a.os;
   a.bw = cache.blockSumWidth;
   a.qw = a.bw % a.os == 0 ? a.bw / a.os : 0;
   a.B = plan.B;
   a.P = a.qw > 0 ? plan.P : nullptr;
   a.x0 = plan.st.x0;
   a.y0 = plan.st.y0;
   a.bx = plan.st.bx;
   a.by = plan.st.by;
   a.nTaps = plan.st.nTaps;
   a.wx = plan.st.wx;
   a.wy = plan.st.wy;
   a.photons = totalPhotons;
   if (cache.halo && plan.zIndex >= 0 && plan.zIndex < cache.halo->nz && cache.halo->camRad == a.camRad)
   {
      const size_t row0 = static_cast<size_t>(plan.zIndex) * (2 * a.camRad + 1);
      a.spanLo = cache.halo->lo.data() + row0;
      a.spanHi = cache.halo->hi.data() + row0;
   }
   if (splat_avx2::Available())
      splat_avx2::SplatRows(a);
   else
      splat_sse2::SplatRows(a);
}

void SplatPsfKernel(std::vector<float>& img, unsigned width, unsigned height, const PsfKernelCache& cache,
                     int zIndex, double xPx, double yPx, double totalPhotons, PsfInterpMode interpMode)
{
   SplatPlan plan;
   if (PlanSplat(cache, zIndex, xPx, yPx, totalPhotons, interpMode, plan))
      SplatRows(img, width, height, 0, static_cast<int>(height), cache, plan, totalPhotons);
}

} // namespace sim
