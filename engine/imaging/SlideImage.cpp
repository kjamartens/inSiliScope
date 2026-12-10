// SPDX-License-Identifier: BSD-3-Clause
// The fluorescent slide's photons of a frame (SlideImage.h). (Was in Slide.cpp until 2026-12-09.)
#include "imaging/SlideImage.h"

#include "base/Parallel.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <mutex>
#include <tuple>

namespace sim {

void RenderSlide(std::vector<float>& img, const SlideMovie& M, long f, const SlideFringes* fringes)
{
   const size_t n = static_cast<size_t>(M.W) * M.H;
   const double T = M.expSec, tf = f * T;
   for (const SlideMovie::Comp& C : M.comps)
   {
      const SlideMovie::Geometry& G = M.geos[C.geo];
      const double k = C.c.bleachPerSec;
      const std::vector<SlideFringes::Term>* fr =
         fringes && C.geo < fringes->geos.size() && !fringes->geos[C.geo].empty() ? &fringes->geos[C.geo] : nullptr;
      ParallelFor(M.H, [&](unsigned y) {
         for (size_t i = static_cast<size_t>(y) * M.W, e = i + M.W; i < e; ++i)
         {
            const float b = C.base[i];
            if (!(b > 0))
               continue;
            double s = 1.0;
            if (fr)
            {
               // The frame's fringes over the mean (SlideFringes): the pattern's frame coordinates of this pixel.
               const double px = fringes->x0Um + (i - static_cast<size_t>(y) * M.W) * fringes->pxUm;
               const double py = fringes->y0Um + y * fringes->pxUm;
               double mod = 1.0;
               for (const SlideFringes::Term& t : *fr)
               {
                  const double th = t.qx * px + t.qy * py;
                  const std::complex<float>& c = t.c[i];
                  mod += c.real() * std::cos(th) - c.imag() * std::sin(th);
               }
               s = std::max(0.0, mod);
            }
            if (k > 0)
            {
               // The column's mean survival over [t, t + T], each height weighted by its excitation (its emission).
               const double t = M.t0Sec + tf + (M.pastSec.empty() ? 0.0 : M.pastSec[i]);
               const double past = M.pastExc.empty() ? 0.0 : k * M.pastExc[i];
               double num = 0.0, den = 0.0;
               for (int j = 0; j < G.nodes; ++j)
               {
                  const double a = G.a[static_cast<size_t>(j) * n + i];
                  if (!(a > 0))
                     continue;
                  const double h = k * a, hT = h * T;
                  const double q = hT > 1e-9 ? -std::expm1(-hT) / hT : 1.0;
                  num += a * std::exp(-past - h * t) * q;
                  den += a;
               }
               s *= den > 0 ? num / den : 1.0;
            }
            img[i] += static_cast<float>(b * s);
         }
      });
   }
}

namespace {
std::mutex g_slideOtfMutex;
std::map<std::tuple<unsigned long long, long, long>, std::shared_ptr<const std::vector<std::complex<double>>>> g_slideOtf;
} // namespace

// The PSF's OTF at lateral frequency (qx, qy) (rad/um) per z plane of a kernel: the sum over the plane of
// K e^{-i q . r} (the planes are sum 1, r from the plane's centre). Cached per kernel and q (rounded to 1e-6 rad/um),
// 64 entries (the slide's fringes, SlideFringesFor: a live frame re-begins its movie).
std::shared_ptr<const std::vector<std::complex<double>>> SlideOtf(const PsfKernelCache& K, double qx, double qy,
                                                                  double pixelNm)
{
   const auto key = std::make_tuple(K.data ? K.data->serial : 0ull, std::lround(qx * 1e6), std::lround(qy * 1e6));
   {
      std::lock_guard<std::mutex> lk(g_slideOtfMutex);
      auto it = g_slideOtf.find(key);
      if (it != g_slideOtf.end())
         return it->second;
   }
   const int n = K.sizeOversampled, nz = std::max(1, K.nz);
   const double pitch = pixelNm / 1000.0 / std::max(1, K.oversampling), c0 = (n - 1) / 2.0;
   std::vector<std::complex<double>> ex(static_cast<size_t>(n)), ey(static_cast<size_t>(n));
   for (int i = 0; i < n; ++i)
   {
      ex[static_cast<size_t>(i)] = std::polar(1.0, -qx * (i - c0) * pitch);
      ey[static_cast<size_t>(i)] = std::polar(1.0, -qy * (i - c0) * pitch);
   }
   auto out = std::make_shared<std::vector<std::complex<double>>>(static_cast<size_t>(nz), std::complex<double>(1.0, 0.0));
   const std::vector<std::vector<float>>& planes = K.Planes();
   ParallelFor(static_cast<unsigned>(std::min<size_t>(planes.size(), static_cast<size_t>(nz))), [&](unsigned z) {
      const std::vector<float>& P = planes[z];
      if (P.size() < static_cast<size_t>(n) * n)
         return;
      std::complex<double> s = 0.0;
      for (int j = 0; j < n; ++j)
      {
         const float* row = P.data() + static_cast<size_t>(j) * n;
         std::complex<double> r = 0.0;
         for (int i = 0; i < n; ++i)
            r += static_cast<double>(row[i]) * ex[static_cast<size_t>(i)];
         s += r * ey[static_cast<size_t>(j)];
      }
      (*out)[z] = s;
   });
   std::lock_guard<std::mutex> lk(g_slideOtfMutex);
   if (g_slideOtf.size() >= 64)
      g_slideOtf.clear();
   g_slideOtf[key] = out;
   return out;
}

} // namespace sim
