// Fiducials.cpp -- see Fiducials.h.
// LICENSE: BSD-3-Clause (see LICENSE at the repository root)

#include "Fiducials.h"
#include "imaging/KernelBoxPart.h"
#include "base/MemoryReport.h"
#include "photons/LabelPhysics.h"
#include "base/Parallel.h"
#include "catalog/Spectra.h"
#include "imaging/ZernikePsf.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <limits>

namespace sim {

namespace {

constexpr double kLn2 = 0.6931471805599453;   // JS Math.LN2
constexpr double kPiF = 3.141592653589793;

struct Tap
{
   int dx, dy;
   double w;
};

// The projected sphere of radius rS (kernel samples) as normalized taps, each tap's weight its kBeadLateralSub^2
// sub-samples of sqrt(r^2 - rho^2) (JS sphereTaps).
std::vector<Tap> SphereTaps(double rS)
{
   const int R = static_cast<int>(std::ceil(rS + 0.5)), n = kBeadLateralSub;
   std::vector<Tap> taps;
   double sum = 0.0;
   for (int dy = -R; dy <= R; dy++)
      for (int dx = -R; dx <= R; dx++)
      {
         double w = 0.0;
         for (int sy = 0; sy < n; sy++)
            for (int sx = 0; sx < n; sx++)
            {
               const double u = dx + (sx + 0.5) / n - 0.5, v = dy + (sy + 0.5) / n - 0.5, q = rS * rS - (u * u + v * v);
               if (q > 0.0)
                  w += std::sqrt(q);
            }
         if (w > 0.0)
         {
            taps.push_back({ dx, dy, w });
            sum += w;
         }
      }
   if (!(sum > 0.0))
      return { { 0, 0, 1.0 } };
   for (Tap& t : taps)
      t.w /= sum;
   return taps;
}

// Row-major block sums (a bead core's, the halo's planes) as a view of the geometry g.
BlockSumsView RowView(const std::vector<float>& B, const PsfKernelCache& g)
{
   BlockSumsView v;
   v.B = B.data();
   v.os = std::max(1, g.oversampling);
   v.bw = g.blockSumWidth > 0 ? g.blockSumWidth : g.sizeOversampled + v.os - 1;
   v.qw = v.bw / v.os;
   return v;
}

// img += photons x the block sums B (of geometry cache) at setup st over the camera pixels (x0 + dx, y0 + dy), dx in
// [dxLo, dxHi], dy in [dyLo, dyHi], clipped to the image's rows [rowLo, rowHi) and the block sums (JS splatRect, every
// row; SplatRows' arithmetic). A pixel's sum does not depend on the rows: bands of rows give the whole image's numbers.
void SplatRect(std::vector<float>& img, unsigned W, int rowLo, int rowHi, const PsfKernelCache& cache,
               const SplatSetupResult& st, const BlockSumsView& B, double photons, int dxLo, int dxHi, int dyLo,
               int dyHi)
{
   const int os = std::max(1, cache.oversampling), off = os - 1, bw = cache.blockSumWidth, NT = st.nTaps;
   const int yLo = std::max(dyLo, rowLo - st.y0), yHi = std::min(dyHi, rowHi - 1 - st.y0);
   const int xLo = std::max(dxLo, -st.x0), xHi = std::min(dxHi, static_cast<int>(W) - 1 - st.x0);
   if (NT == 1 && st.wx[0] == 1.0 && st.wy[0] == 1.0)
   {
      // Nearest (the halo, the point kernel's ring): sum = 1 x (0 + 1 x b) = b, so one product per pixel, bit for bit
      // the loop below (a bead's halo spans the frame: that loop's per-pixel bounds took ~4 ns a pixel).
      // The columns whose sample lies in the block sums: 0 <= bx + off + dx os < bw.
      auto floorDiv = [](int a, int b) { return a >= 0 ? a / b : -((-a + b - 1) / b); };
      const int c = st.bx + off, xa = std::max(xLo, -floorDiv(c, os)), xb = std::min(xHi, floorDiv(bw - 1 - c, os));
      for (int dy = yLo; dy <= yHi && xa <= xb; ++dy)
      {
         const int r0 = st.by + dy * os + off;
         if (r0 < 0 || r0 >= bw)
            continue;
         // Row r0's samples c + dx os: os apart in the row-major sums, adjacent in the polyphase ones.
         const int q = floorDiv(c, os), ph = c - q * os;
         const float* brow = B.B ? B.B + static_cast<size_t>(r0) * bw + c
                                 : B.P + (static_cast<size_t>(r0) * os + static_cast<size_t>(ph)) * B.qw + q;
         float* rowOut = img.data() + static_cast<size_t>(st.y0 + dy) * W + st.x0;
         if (os == 1 || !B.B)
            for (int dx = xa; dx <= xb; ++dx)
               rowOut[dx] += static_cast<float>(photons * static_cast<double>(brow[dx]));
         else
            for (int dx = xa; dx <= xb; ++dx)
               rowOut[dx] += static_cast<float>(photons * static_cast<double>(brow[dx * os]));
      }
      return;
   }
   for (int dy = yLo; dy <= yHi; ++dy)
   {
      const int r0 = st.by + dy * os + off, jLo = std::max(0, -r0), jHi = std::min(NT, bw - r0);
      float* rowOut = img.data() + static_cast<size_t>(st.y0 + dy) * W;
      for (int dx = xLo; dx <= xHi; ++dx)
      {
         const int c0 = st.bx + dx * os + off, iLo = std::max(0, -c0), iHi = std::min(NT, bw - c0);
         double sum = 0.0;
         for (int j = jLo; j < jHi; ++j)
         {
            double row = 0.0;
            if (B.B)
            {
               const float* brow = B.B + static_cast<size_t>(r0 + j) * bw + c0;
               for (int i = iLo; i < iHi; ++i)
                  row += st.wx[i] * brow[i];
            }
            else
               for (int i = iLo; i < iHi; ++i)
                  row += st.wx[i] * B.At(r0 + j, c0 + i);
            sum += st.wy[j] * row;
         }
         rowOut[st.x0 + dx] += static_cast<float>(photons * sum);
      }
   }
}

// A photon-conserving 2D Gaussian of any sign into the rows [rowLo, rowHi) (JS renderGaussian; RenderGaussianPSF takes
// only positive photons). Separable: one exp per column and per row (a far-defocus blur spans the frame: an exp per
// pixel took the viewer's bead layer to ~110 ms a frame).
void GaussianSigned(std::vector<float>& img, unsigned W, int rowLo, int rowHi, double xPx, double yPx, double sigmaPx,
                    double photons)
{
   if (photons == 0.0 || !(sigmaPx > 0.0))
      return;
   const int rad = static_cast<int>(std::ceil(3.0 * sigmaPx));
   const int cx = static_cast<int>(std::lround(xPx)), cy = static_cast<int>(std::lround(yPx));
   const double amplitude = photons / (2.0 * kPiF * sigmaPx * sigmaPx), twoSigmaSq = 2.0 * sigmaPx * sigmaPx;
   const int yLo = std::max(rowLo, cy - rad), yHi = std::min(rowHi - 1, cy + rad);
   const int xLo = std::max(0, cx - rad), xHi = std::min(static_cast<int>(W) - 1, cx + rad);
   if (xHi < xLo || yHi < yLo)
      return;
   thread_local std::vector<double> ex;
   ex.resize(static_cast<size_t>(xHi - xLo + 1));
   for (int px = xLo; px <= xHi; ++px)
   {
      const double ddx = px - xPx;
      ex[static_cast<size_t>(px - xLo)] = std::exp(-(ddx * ddx) / twoSigmaSq);
   }
   for (int py = yLo; py <= yHi; ++py)
   {
      const double ddy = py - yPx, wy = amplitude * std::exp(-(ddy * ddy) / twoSigmaSq);
      float* row = img.data() + static_cast<size_t>(py) * W + xLo;
      const double* e = ex.data();
      for (int i = 0, n = xHi - xLo + 1; i < n; ++i)
         row[i] += static_cast<float>(wy * e[i]);
   }
}

double MeanPhotonsOf(double ratePerSec, double lambda, double t0, double t1)
{
   return lambda > 0 ? ratePerSec * (std::exp(-lambda * t0) - std::exp(-lambda * t1)) / lambda
                     : ratePerSec * (t1 - t0);
}

} // namespace

double BeadBinNm(double dNm)
{
   return std::max(kBeadBinNm, kBeadBinNm * std::floor(dNm / kBeadBinNm + 0.5));
}

BeadHalo::BeadHalo(const PsfKernelCache& wide) : geom_(wide)
{
   // One sample per pixel: the planes are their own block sums (BuildBlockSums at os 1 copies them), shared with the
   // kernel memo; any other oversampling a row-major copy of the sums.
   if (wide.data && std::max(1, wide.oversampling) == 1)
      sums_ = std::shared_ptr<const std::vector<std::vector<float>>>(wide.data, &wide.data->planes);
   else
   {
      auto own = std::make_shared<std::vector<std::vector<float>>>();
      for (int z = 0; z < static_cast<int>(wide.Planes().size()); ++z)
         own->push_back(wide.BlockSums(z).RowMajor());
      sums_ = own;
      ownSums_ = true;
   }
   static std::atomic<uint64_t> next{ 0 };
   id_ = ++next;
   geom_.data.reset();
   geom_.halo.reset();
   const int n = geom_.sizeOversampled, c = geom_.halfWidthOversampled;
   beyond_.assign(sums_->size(), std::vector<float>(static_cast<size_t>(c) + 1, 0.0f));
   for (size_t k = 0; k < sums_->size(); ++k)
   {
      std::vector<float>& b = beyond_[k];
      const float* p = (*sums_)[k].data();
      for (int y = 0; y < n; ++y)
         for (int x = 0; x < n; ++x)
         {
            const size_t r = static_cast<size_t>(std::max(std::abs(x - c), std::abs(y - c)));
            b[r] = std::max(b[r], p[static_cast<size_t>(y) * n + x]);
         }
      for (int r = c - 1; r >= 0; --r)
         b[static_cast<size_t>(r)] = std::max(b[static_cast<size_t>(r)], b[static_cast<size_t>(r) + 1]);
   }
}

double BeadHalo::Bytes() const
{
   double b = 0.0;
   if (ownSums_)   // else the kernel memo's planes (psf.planes)
      for (const auto& p : *sums_)
         b += VectorBytes(p);
   for (const auto& p : beyond_)
      b += VectorBytes(p);
   return b;
}

double BeadKernel::CoreBytes()
{
   std::lock_guard<std::mutex> lock(mu_);
   double b = 0.0;
   for (const auto& kv : cores_)
      b += VectorBytes(kv.second->blockSums) + VectorBytes(kv.second->plane);
   return b;
}

double BeadHalo::SigmaPx(int k) const
{
   const int n = geom_.sizeOversampled, c = geom_.halfWidthOversampled;
   const float* p = (*sums_)[static_cast<size_t>(k)].data();
   double s = 0.0, s2 = 0.0;
   for (int y = 0; y < n; ++y)
      for (int x = 0; x < n; ++x)
      {
         const double v = p[static_cast<size_t>(y) * n + x];
         s += v;
         s2 += v * ((x - c) * (x - c) + (y - c) * (y - c));
      }
   return s > 0.0 ? std::sqrt(s2 / s / 2.0) : 0.0;
}

int BeadHalo::Extent(int k, double photons) const
{
   const std::vector<float>& b = beyond_[static_cast<size_t>(k)];
   const double a = std::fabs(photons);
   // The largest r whose samples (or any beyond) reach the floor; b falls with r.
   int lo = -1, hi = static_cast<int>(b.size()) - 1;
   while (lo < hi)
   {
      const int mid = (lo + hi + 1) / 2;
      if (b[static_cast<size_t>(mid)] * a >= kFiducialHaloMinPhotons)
         lo = mid;
      else
         hi = mid - 1;
   }
   return std::min(geom_.halfWidthOversampled, lo + 1);
}

namespace {
// BeadHaloFor's: the movie's components and the next movie's (gold: its photoluminescence and a scatter per laser
// line), most recent first.
std::mutex g_haloMu;
std::vector<std::pair<PsfGeneratorRequest, std::shared_ptr<const BeadHalo>>> g_haloMemo;
// BeadKernelFor's: a few recent (kernel, interpolation, pixel) entries.
struct BeadKernelEntry
{
   uint64_t serial;
   PsfInterpMode interp;
   double pixelNm;
   std::shared_ptr<BeadKernel> B;
};
std::mutex g_beadMu;
std::vector<BeadKernelEntry> g_beadMemo;
} // namespace

bool BeadHaloFor(const PsfGeneratorRequest& req, std::shared_ptr<const BeadHalo>& out, std::string& err)
{
   std::lock_guard<std::mutex> lock(g_haloMu);
   auto& memo = g_haloMemo;
   for (size_t i = 0; i < memo.size(); ++i)
      if (PsfRequestsSameKernel(memo[i].first, req))
      {
         std::rotate(memo.begin(), memo.begin() + i, memo.begin() + i + 1);
         out = memo.front().second;
         return true;
      }
   PsfKernelCache wide;
   if (!BuildZernikePsfKernelCache(req, wide, err))
      return false;
   out = std::make_shared<const BeadHalo>(wide);
   memo.insert(memo.begin(), { req, out });
   if (memo.size() > 6)
      memo.pop_back();
   return true;
}

int BeadHaloHalfWidthPx(unsigned W, unsigned H, double pixelNm, int camRad)
{
   const int fov = static_cast<int>(std::max(W, H)), cap = static_cast<int>(std::lround(kFiducialHaloMaxUm * 1000.0 / pixelNm));
   return std::max(camRad, std::min(fov, cap));
}

BeadKernel::BeadKernel(const PsfKernelCache& K, double pixelNm) : K_(K), pixelNm_(pixelNm)
{
   const int os = std::max(1, K.oversampling), camRad = K.halfWidthOversampled / os;
   rc_ = std::min(camRad, static_cast<int>(std::ceil(kBeadCoreUm * 1000.0 / pixelNm)));
   h_ = std::min(K.halfWidthOversampled, (rc_ + 2) * os);
   interp_ = K.interpMode == PsfInterpMode::Fft ? PsfInterpMode::Cubic : K.interpMode;
   const double sampleNm = pixelNm / os;
   const std::vector<std::vector<float>>& planes = K.Planes();
   sigmaNm2_.assign(planes.size(), 0.0);
   for (size_t k = 0; k < planes.size(); ++k)
   {
      float peak = 0.0f;
      for (float v : planes[k])
         peak = std::max(peak, v);
      double sum = 0.0;
      for (float v : planes[k])
         sum += v;
      sigmaNm2_[k] = peak > 0.0f ? sum / (2.0 * kPiF * peak) * sampleNm * sampleNm : 0.0;
   }
}

// The bead kernel's plane: a bead of diameter dNm at plane k, (2 h + 1)^2 samples (JS beadPlane).
std::vector<float> BeadKernel::Plane(int k, double dNm) const
{
   const PsfKernelCache& K = K_;
   const int n = K.sizeOversampled, c = K.halfWidthOversampled, os = std::max(1, K.oversampling), h = h_;
   const std::vector<std::vector<float>>& planes = K.Planes();
   const double sampleNm = pixelNm_ / os, rNm = dNm / 2.0;
   const std::vector<Tap> taps = SphereTaps(rNm / sampleNm);
   int R = 0;
   for (const Tap& t : taps)
      R = std::max(R, std::max(std::abs(t.dx), std::abs(t.dy)));
   // z average: per plane j its weight (the slabs' disc areas x their interpolation weights).
   const int nS = std::max(1, static_cast<int>(std::ceil(dNm / kBeadSlabNm)));
   std::vector<double> wz(static_cast<size_t>(K.nz), 0.0);
   double wsum = 0.0;
   for (int j = 0; j < nS; j++)
   {
      const double zr = -rNm + (j + 0.5) * dNm / nS, w = std::max(0.0, rNm * rNm - zr * zr);
      wsum += w;
      if (K.nz < 2)
      {
         wz[0] += w;
         continue;
      }
      const double u = std::min(static_cast<double>(K.nz - 1), std::max(0.0, k + zr / K.zStepNm));
      const int i0 = std::min(K.nz - 2, static_cast<int>(std::floor(u)));
      const double f = u - i0;
      wz[static_cast<size_t>(i0)] += w * (1.0 - f);
      wz[static_cast<size_t>(i0) + 1] += w * f;
   }
   const int Hh = h + R, m = 2 * Hh + 1;
   std::vector<double> avg(static_cast<size_t>(m) * m, 0.0);
   for (int j = 0; j < K.nz; j++)
   {
      if (!(wz[static_cast<size_t>(j)] > 0))
         continue;
      const float* pl = planes[static_cast<size_t>(j)].data();
      const double w = wz[static_cast<size_t>(j)] / wsum;
      for (int y = -Hh; y <= Hh; y++)
      {
         const int ky = c + y;
         if (ky < 0 || ky >= n)
            continue;
         for (int x = -Hh; x <= Hh; x++)
         {
            const int kx = c + x;
            if (kx >= 0 && kx < n)
               avg[static_cast<size_t>(y + Hh) * m + x + Hh] += w * pl[static_cast<size_t>(ky) * n + kx];
         }
      }
   }
   const int size = 2 * h + 1;
   std::vector<float> out(static_cast<size_t>(size) * size);
   const float* pk = planes[static_cast<size_t>(k)].data();
   const double fadeIn = (kBeadCoreUm - kBeadFadeUm) * 1000.0 / sampleNm, fadeLen = kBeadFadeUm * 1000.0 / sampleNm;
   for (int y = -h; y <= h; y++)
      for (int x = -h; x <= h; x++)
      {
         const int ky = c + y, kx = c + x;
         const double p = ky >= 0 && ky < n && kx >= 0 && kx < n ? pk[static_cast<size_t>(ky) * n + kx] : 0.0;
         const double rho = std::sqrt(static_cast<double>(x * x + y * y));
         const double fade = rho <= fadeIn ? 1.0 : std::max(0.0, 1.0 - (rho - fadeIn) / fadeLen);
         double b = p;
         if (fade > 0.0)
         {
            double s = 0.0;
            for (const Tap& t : taps)
               s += t.w * avg[static_cast<size_t>(y + t.dy + Hh) * m + x + t.dx + Hh];
            b = p + fade * (s - p);
         }
         out[static_cast<size_t>(y + h) * size + x + h] = static_cast<float>(b);
      }
   // The sphere's light that the z average spreads beyond the core: given back in the core, in proportion to the point
   // PSF there (the bead keeps the point's photons).
   double sp = 0.0, sb = 0.0;
   for (int y = -h; y <= h; y++)
      for (int x = -h; x <= h; x++)
      {
         const int ky = c + y, kx = c + x;
         if (ky >= 0 && ky < n && kx >= 0 && kx < n)
            sp += pk[static_cast<size_t>(ky) * n + kx];
         sb += out[static_cast<size_t>(y + h) * size + x + h];
      }
   if (sp > 0.0)
   {
      const double g = (sp - sb) / sp;
      for (int y = -h; y <= h; y++)
         for (int x = -h; x <= h; x++)
         {
            const int ky = c + y, kx = c + x;
            if (ky >= 0 && ky < n && kx >= 0 && kx < n)
            {
               float& o = out[static_cast<size_t>(y + h) * size + x + h];
               o = static_cast<float>(o + g * pk[static_cast<size_t>(ky) * n + kx]);
            }
         }
   }
   return out;
}

std::shared_ptr<const BeadKernel::Core> BeadKernel::CoreAt(int k, double dBin)
{
   const double r = dBin / 2.0;
   if (r * r / 5.0 < kBeadSphereTol * sigmaNm2_[static_cast<size_t>(k)])
      return nullptr;
   const long long key = static_cast<long long>(k) * 100000 + static_cast<long long>(dBin);
   {
      std::lock_guard<std::mutex> lock(mu_);
      auto it = cores_.find(key);
      if (it != cores_.end())
         return it->second;
   }
   // Built outside the lock (the other bands' beads go on; two threads may build the same core: the first kept).
   const int os = std::max(1, K_.oversampling), size = 2 * h_ + 1;
   std::shared_ptr<Core> C(new Core());
   const std::vector<float> plane = Plane(k, dBin);
   C->geom.oversampling = os;
   C->geom.halfWidthOversampled = h_;
   C->geom.sizeOversampled = size;
   C->geom.blockSumWidth = size + os - 1;
   C->blockSums = BuildBlockSums(plane.data(), size, os);
   C->plane = plane;
   std::lock_guard<std::mutex> lock(mu_);
   auto ins = cores_.emplace(key, C);
   if (ins.second)
   {
      coreOrder_.push_back(key);
      if (coreOrder_.size() > kBeadCoreCache)
      {
         cores_.erase(coreOrder_.front());
         coreOrder_.erase(coreOrder_.begin());
      }
   }
   return ins.first->second;
}

double BeadKernel::InnerScale(const BeadHalo& halo, int k)
{
   std::lock_guard<std::mutex> lock(mu_);
   if (scales_.size() > 16 && !scales_.count(halo.Id()))
      scales_.clear();
   std::vector<double>& s = scales_[halo.Id()];
   if (s.empty())
      s.assign(static_cast<size_t>(K_.nz), std::numeric_limits<double>::quiet_NaN());
   double& v = s[static_cast<size_t>(k)];
   if (v == v)
      return v;
   const int rc = InnerRadius(), n = 2 * rc + 1;
   std::vector<float> a(static_cast<size_t>(n) * n, 0.0f), b(static_cast<size_t>(n) * n, 0.0f);
   const PsfKernelCache& G = halo.Geom();
   SplatRect(a, n, 0, n, K_, SplatSetup(K_, rc, rc, PsfInterpMode::Nearest), K_.BlockSums(k), 1.0, -rc, rc, -rc, rc);
   SplatRect(b, n, 0, n, G, SplatSetup(G, rc, rc, PsfInterpMode::Nearest), RowView(halo.Plane(k), G), 1.0, -rc, rc, -rc,
             rc);
   double sa = 0.0, sb = 0.0;
   for (size_t i = 0; i < a.size(); ++i)
   {
      sa += a[i];
      sb += b[i];
   }
   v = sa > 0.0 ? sb / sa : 1.0;
   return v;
}

void BeadKernel::Splat(std::vector<float>& img, unsigned W, unsigned H, int k, double dNm, double xPx, double yPx,
                       double photons, const BeadHalo* halo, int rowLo, int rowHi)
{
   const PsfKernelCache& K = K_;
   if (photons == 0.0 || !K.valid || k < 0 || k >= K.nz)
      return;
   const int r0 = std::max(0, rowLo), r1 = rowHi < 0 ? static_cast<int>(H) : std::min(rowHi, static_cast<int>(H));
   const int rc = rc_;
   int camRad = K.halfWidthOversampled / std::max(1, K.oversampling);
   // With a halo: the point kernel's window but its outermost ring of pixels (which its samples cover only half of)
   // scaled to the halo's share there, then the halo beyond it.
   const bool withHalo = halo && halo->Nz() == K.nz;
   if (withHalo)
      camRad = InnerRadius();
   const std::shared_ptr<const Core> C = CoreAt(k, BeadBinNm(dNm));
   const double inner = withHalo ? photons * InnerScale(*halo, k) : photons;
   const BlockSumsView P = K.BlockSums(k);
   if (C)
      SplatRect(img, W, r0, r1, C->geom, SplatSetup(C->geom, xPx, yPx, interp_), RowView(C->blockSums, C->geom), inner, -rc,
                rc, -rc, rc);
   else
      SplatRect(img, W, r0, r1, K, SplatSetup(K, xPx, yPx, interp_), P, inner, -rc, rc, -rc, rc);
   const SplatSetupResult st = SplatSetup(K, xPx, yPx, PsfInterpMode::Nearest);
   SplatRect(img, W, r0, r1, K, st, P, inner, -camRad, camRad, -camRad, -rc - 1);
   SplatRect(img, W, r0, r1, K, st, P, inner, -camRad, camRad, rc + 1, camRad);
   SplatRect(img, W, r0, r1, K, st, P, inner, -camRad, -rc - 1, -rc, rc);
   SplatRect(img, W, r0, r1, K, st, P, inner, rc + 1, camRad, -rc, rc);
   if (!withHalo)
      return;
   const int R = halo->Extent(k, photons);
   if (R <= camRad)
      return;
   const PsfKernelCache& G = halo->Geom();
   const SplatSetupResult sh = SplatSetup(G, xPx, yPx, PsfInterpMode::Nearest);
   const BlockSumsView Q = RowView(halo->Plane(k), G);
   SplatRect(img, W, r0, r1, G, sh, Q, photons, -R, R, -R, -camRad - 1);
   SplatRect(img, W, r0, r1, G, sh, Q, photons, -R, R, camRad + 1, R);
   SplatRect(img, W, r0, r1, G, sh, Q, photons, -R, -camRad - 1, -camRad, camRad);
   SplatRect(img, W, r0, r1, G, sh, Q, photons, camRad + 1, R, -camRad, camRad);
}

double BeadKernel::BoxPart(unsigned W, unsigned H, int k, double dNm, double xPx, double yPx, double half,
                           const BeadHalo* halo)
{
   const PsfKernelCache& K = K_;
   if (!K.valid || k < 0 || k >= K.nz)
      return 0.0;
   const bool withHalo = halo && halo->Nz() == K.nz;
   const double inner = withHalo ? InnerScale(*halo, k) : 1.0;
   // the square lies within the core's rc camera px (kBeadCoreUm); the core's plane there, else the point plane's
   const std::shared_ptr<const Core> C = CoreAt(k, BeadBinNm(dNm));
   if (C)
      return inner * PlaneBoxPart(C->plane.data(), C->geom.sizeOversampled, C->geom.halfWidthOversampled,
                                  C->geom.oversampling, W, H, xPx, yPx, std::min(half, static_cast<double>(rc_)));
   return inner * KernelBoxPart(K, k, W, H, xPx, yPx, half);
}

std::shared_ptr<BeadKernel> BeadKernelFor(const PsfKernelCache& K, double pixelNm)
{
   // A movie's components and the next movie's.
   std::lock_guard<std::mutex> lock(g_beadMu);
   auto& memo = g_beadMemo;
   for (const BeadKernelEntry& e : memo)
      if (e.serial == K.Serial() && e.interp == K.interpMode && e.pixelNm == pixelNm)
         return e.B;
   if (memo.size() >= 8)
      memo.erase(memo.begin());
   memo.push_back({ K.Serial(), K.interpMode, pixelNm, std::make_shared<BeadKernel>(K, pixelNm) });
   return memo.back().B;
}

void AddFiducialMemory(MemoryReport& r)
{
   {
      std::lock_guard<std::mutex> lock(g_haloMu);
      for (const auto& e : g_haloMemo)
         if (e.second && r.Once(e.second.get()))
            r.Add("psf.bead-halo", e.second->Bytes());
   }
   std::lock_guard<std::mutex> lock(g_beadMu);
   for (const BeadKernelEntry& e : g_beadMemo)
      if (e.B)
      {
         AddPsfStackMemory(r, e.B->Point());
         r.Add("psf.bead-cores", e.B->CoreBytes());
      }
}

double GoldScatteringUm2(double lambdaNm, double dNm)
{
   const GoldMieData& M = GoldMie();
   auto at = [](double minNm, double maxNm, double stepNm, double v, int& i, double& f) {
      const int n = static_cast<int>(std::floor((maxNm - minNm) / stepNm + 0.5));
      const double x = std::min(static_cast<double>(n), std::max(0.0, (v - minNm) / stepNm));
      i = std::min(n - 1, static_cast<int>(std::floor(x)));
      f = x - i;
      return n;
   };
   int i, j;
   double fi, fj;
   at(M.diameterMinNm, M.diameterMaxNm, M.diameterStepNm, dNm, i, fi);
   const int nL = at(M.lambdaMinNm, M.lambdaMaxNm, M.lambdaStepNm, lambdaNm, j, fj) + 1;
   auto S = [&](int a, int b) { return M.scatteringUm2[static_cast<size_t>(a) * nL + b]; };
   const double v = (S(i, j) * (1 - fj) + S(i, j + 1) * fj) * (1 - fi) + (S(i + 1, j) * (1 - fj) + S(i + 1, j + 1) * fj) * fi;
   // Below the table's smallest sphere: the dipole limit, sigma ~ d^6.
   return dNm < M.diameterMinNm ? v * std::pow(dNm / M.diameterMinNm, 6.0) : v;
}

bool FiducialPhotophysics(int t, const LightPath& lp, const FiducialLightOptions& o, std::vector<FiducialComponent>& out,
                          std::string& err)
{
   out.clear();
   if (t < 0 || t >= static_cast<int>(FiducialTypeIds().size()))
   {
      err = "fid-type " + std::to_string(t) + ": not one of 0.." + std::to_string(FiducialTypeIds().size() - 1);
      return false;
   }
   const FiducialTypeData& T = FiducialTypeAt(t);
   const double eqExt = FiducialEquivalentExtCoeff(), eqQy = FiducialEquivalentQy();
   for (int ci = 0; ci < T.componentCount; ++ci)
   {
      const FiducialComponentData& c = FiducialComponentAt(T.firstComponent + ci);
      const Spectrum* ex = SpectrumByKey(c.ex);
      const Spectrum* em = SpectrumByKey(c.em);
      if (!ex || !em)
      {
         err = std::string("fiducial component ") + c.id + ": no spectra";
         return false;
      }
      double emMaxNm = 0, best = -1;
      for (int i = 0; i < kSpectraGridN; i++)
         if ((*em)[static_cast<size_t>(i)] > best)
         {
            best = (*em)[static_cast<size_t>(i)];
            emMaxNm = SpectraGridNm(i);
         }
      const StateData sd = { true, 0.0, emMaxNm, eqExt, eqQy, false, c.ex, c.em, nullptr, false, 0.0, 0.0, 0.0, 0.0 };
      StatePhysics st;
      if (!StatePhotophysics(sd, lp, st, err))
         return false;
      const double kEmRef = eqQy * CrossSectionUm2(eqExt, *ex, c.exPeakNm) * PhotonFluxPerUm2(o.refKWcm2, c.exPeakNm);
      FiducialComponent fc;
      fc.id = c.id;
      fc.name = c.name;
      fc.lambdaNm = st.lambdaNm;
      fc.detectedPerSec = st.detectedPerSec;
      fc.detectedFraction = st.detectedFraction;
      for (const StatePhysics::LineShare& l : st.lineShares)
         fc.lineShares.push_back({ l.nm, l.share });
      fc.bleachPerSec = c.bleaches && o.halfSec > 0 && kEmRef > 0 ? st.emissionPerSec / kEmRef * kLn2 / o.halfSec : 0.0;
      fc.emitters = o.dyes > 0 ? o.dyes : c.emitters;
      fc.refDiameterNm = T.refDiameterNm;
      out.push_back(fc);
   }
   if (T.scatterGold)
   {
      const double floorT = std::pow(10.0, -std::max(0.0, o.blockingOD));
      for (const LaserLine& l : lp.lasers)
      {
         const double flux = PhotonFluxPerUm2(l.kWPerCm2 * (1 - SampleAt(lp.dichroicT, l.nm)), l.nm);
         const double tr = std::max(SampleAt(lp.dichroicT, l.nm) * SampleAt(lp.emissionT, l.nm), floorT) * SampleAt(lp.qe, l.nm);
         if (!(flux > 0))
            continue;
         char b[64];
         FiducialComponent fc;
         std::snprintf(b, sizeof b, "scatter%g", l.nm);
         fc.id = b;
         std::snprintf(b, sizeof b, "scattered %g nm", l.nm);
         fc.name = b;
         fc.scatter = true;
         fc.lambdaNm = l.nm;
         fc.perUm2 = flux * lp.eta * tr;
         fc.lineShares.push_back({ l.nm, 1.0 });
         out.push_back(fc);
      }
   }
   return true;
}

double BeadRatePerSec(const FiducialComponent& c, double dNm)
{
   return c.scatter ? c.perUm2 * GoldScatteringUm2(c.lambdaNm, dNm)
                    : c.emitters * std::pow(dNm / c.refDiameterNm, 3.0) * c.detectedPerSec;
}

namespace {

// One bead into img's rows [r0, r1) with `photons` at the focus zf and drift (dx, dy) px (JS splatFiducial).
void SplatFiducial(std::vector<float>& img, unsigned W, unsigned H, int r0, int r1, const FiducialMovieComponent& F,
                   const FiducialBeadSite& e, double zf, double pixelNm, double photons, double dx, double dy)
{
   const double xPx = e.xUm * 1000.0 / pixelNm + dx, yPx = e.yUm * 1000.0 / pixelNm + dy;
   if (!F.B)
   {
      // The Gaussian PSF: the sphere's projection adds r^2 / 5 to the variance per axis.
      const double rPx = e.d / 2.0 / pixelNm;
      GaussianSigned(img, W, r0, r1, xPx, yPx, std::sqrt(F.sigmaPx * F.sigmaPx + rPx * rPx / 5.0), photons);
      return;
   }
   // Off the kernel's z span (half-width edgeUm): the growing Gaussian, faded in over its last kBeadFarFadeUm, or
   // nothing (fid-far-defocus off).
   const double dz = e.zNm / 1000.0 - zf, adz = std::fabs(dz);
   const double edgeUm = (F.kernel.nz - 1) / 2.0 * F.kernel.zStepNm / 1000.0, sigmaPerUm = F.farSigmaPxPerUm[dz > 0];
   if (F.kernel.nz > 1 && adz > edgeUm && !(sigmaPerUm > 0))
      return;
   const double w = F.kernel.nz > 1 && sigmaPerUm > 0
                       ? std::min(1.0, std::max(0.0, (adz - (edgeUm - kBeadFarFadeUm)) / kBeadFarFadeUm))
                       : 0.0;
   if (w < 1.0)
      F.B->Splat(img, W, H, F.kernel.NearestZIndex(dz), e.d, xPx, yPx, photons * (1.0 - w), F.halo.get(), r0, r1);
   if (w > 0.0)
      GaussianSigned(img, W, r0, r1, xPx, yPx, adz * sigmaPerUm, photons * w);
}

// The beads of F into img with photons(e) each (0: skipped), in bands of rows on all cores: every pixel adds the beads
// in their order, as one pass over the whole image would (a bright bead's halo reaches over the whole frame).
template <class PhotonsOf>
void SplatFiducials(std::vector<float>& img, unsigned W, unsigned H, const FiducialMovieComponent& F, double zf,
                    double pixelNm, double dx, double dy, PhotonsOf photonsOf)
{
   std::vector<double> w(F.beads.size());
   for (size_t i = 0; i < F.beads.size(); ++i)
      w[i] = photonsOf(F.beads[i]);
   const unsigned bands = std::max(1u, std::min(H, 64u));
   ParallelFor(bands, [&](unsigned b) {
      const int r0 = static_cast<int>(static_cast<unsigned long long>(H) * b / bands);
      const int r1 = static_cast<int>(static_cast<unsigned long long>(H) * (b + 1) / bands);
      for (size_t i = 0; i < F.beads.size(); ++i)
         if (w[i] != 0.0)
            SplatFiducial(img, W, H, r0, r1, F, F.beads[i], zf, pixelNm, w[i], dx, dy);
   });
}

} // namespace

void RenderFiducials(std::vector<float>& img, unsigned W, unsigned H, FiducialMovie& FM, long f, double zf,
                     double pixelNm, bool staticFocus, double dx, double dy)
{
   const double exp = FM.expSec, tm = (FM.N - 1) * exp / 2;
   if (FM.frameScale)
      staticFocus = false;   // (a per-frame light: no Taylor images)
   for (FiducialMovieComponent& F : FM.comps)
   {
      if (staticFocus && F.taylorState < 0)
      {
         double lMax = 0.0;
         for (const FiducialBeadSite& e : F.beads)
            lMax = std::max(lMax, e.lambda);
         const double x = lMax * tm;
         int D = 0;
         double rem = x;   // x^(D+1) / (D+1)!
         while (rem > kFiducialTaylorTol && D < kFiducialTaylorMaxOrder)
         {
            D++;
            rem *= x / (D + 1);
         }
         F.taylorState = rem > kFiducialTaylorTol ? 0 : 1;
         F.taylorZ = zf;
         for (int k = 0; F.taylorState == 1 && k <= D; k++)
         {
            std::vector<float> image(static_cast<size_t>(W) * H, 0.0f);
            SplatFiducials(image, W, H, F, zf, pixelNm, 0.0, 0.0, [&](const FiducialBeadSite& e) {
               // rate x e^-L (t0 + tm) x the frame integral's factor (1 - e^-L exp) / L, x (-L)^k.
               const double q = e.lambda > 0 ? (1.0 - std::exp(-e.lambda * exp)) / e.lambda : exp;
               return e.rate * std::exp(-e.lambda * (e.t0Sec + tm)) * q * std::pow(-e.lambda, static_cast<double>(k));
            });
            F.taylor.push_back(std::move(image));
         }
      }
      if (staticFocus && F.taylorState == 1 && zf == F.taylorZ)
      {
         const double u = f * exp - tm;
         double c = 1.0;
         for (size_t k = 0; k < F.taylor.size(); k++)
         {
            if (k > 0)
               c = c * u / static_cast<double>(k);
            const float mc = static_cast<float>(c);
            const std::vector<float>& image = F.taylor[k];
            for (size_t i = 0; i < img.size(); i++)
               if (image[i] != 0)
                  img[i] += static_cast<float>(static_cast<double>(mc) * image[i]);
         }
         continue;
      }
      SplatFiducials(img, W, H, F, zf, pixelNm, dx, dy, [&](const FiducialBeadSite& e) {
         const double tf = e.t0Sec + f * exp;
         const double v = MeanPhotonsOf(e.rate, e.lambda, tf, tf + exp);
         return FM.frameScale ? v * FM.frameScale(f, F, e) : v;
      });
   }
}

double FiducialBeadCore(const FiducialMovieComponent& F, const FiducialBeadSite& e, double zf, double pixelNm, double dx,
                        double dy, unsigned W, unsigned H, double half)
{
   // As SplatFiducial draws it: the Gaussian PSF with the sphere's r^2 / 5; else the kernel, blended into the growing
   // Gaussian beyond its z span.
   const double xPx = e.xUm * 1000.0 / pixelNm + dx, yPx = e.yUm * 1000.0 / pixelNm + dy;
   if (!F.B)
   {
      const double rPx = e.d / 2.0 / pixelNm;
      return GaussianBoxPart(std::sqrt(F.sigmaPx * F.sigmaPx + rPx * rPx / 5.0), W, H, xPx, yPx, half);
   }
   const double dz = e.zNm / 1000.0 - zf, adz = std::fabs(dz);
   const double edgeUm = (F.kernel.nz - 1) / 2.0 * F.kernel.zStepNm / 1000.0, sigmaPerUm = F.farSigmaPxPerUm[dz > 0];
   if (F.kernel.nz > 1 && adz > edgeUm && !(sigmaPerUm > 0))
      return 0.0;
   const double w = F.kernel.nz > 1 && sigmaPerUm > 0
                       ? std::min(1.0, std::max(0.0, (adz - (edgeUm - kBeadFarFadeUm)) / kBeadFarFadeUm))
                       : 0.0;
   double part = 0.0;
   if (w < 1.0)
      part += (1.0 - w) * F.B->BoxPart(W, H, F.kernel.NearestZIndex(dz), e.d, xPx, yPx, half, F.halo.get());
   if (w > 0.0)
      part += w * GaussianBoxPart(adz * sigmaPerUm, W, H, xPx, yPx, half);
   return part;
}

double FiducialBeadPhotons(const FiducialMovie& FM, const FiducialMovieComponent& F, const FiducialBeadSite& e, long f)
{
   const double tf = e.t0Sec + f * FM.expSec;
   const double v = MeanPhotonsOf(e.rate, e.lambda, tf, tf + FM.expSec);
   return FM.frameScale ? v * FM.frameScale(f, F, e) : v;
}

void SplatFiducialBead(std::vector<float>& img, unsigned W, unsigned H, const FiducialMovieComponent& F,
                       const FiducialBeadSite& e, double zf, double pixelNm, double photons, double dx, double dy)
{
   SplatFiducial(img, W, H, 0, static_cast<int>(H), F, e, zf, pixelNm, photons, dx, dy);
}

} // namespace sim
