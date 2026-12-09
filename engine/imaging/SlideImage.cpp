// SPDX-License-Identifier: BSD-3-Clause
// The fluorescent slide's photons of a frame (SlideImage.h). (Was in Slide.cpp until 2026-12-09.)
#include "imaging/SlideImage.h"

#include "base/Parallel.h"

#include <algorithm>
#include <cmath>
#include <complex>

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

} // namespace sim
