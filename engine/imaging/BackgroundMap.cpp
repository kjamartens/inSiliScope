// SPDX-License-Identifier: BSD-3-Clause
// The shaped background maps: the flat background under the beam and the free imagers' collected light per pixel, made
// at foci on a grid, kept in a small cache (a worker thread makes the neighbours ahead), blended between the two foci
// around the focus asked; and the last finished maps.
// (Was in ScopeMovie.cpp; a file of image formation since 2026-12-10.)
#include "imaging/BackgroundMap.h"

#include "base/Parallel.h"

#include <cmath>

namespace sim {

BgSlice MakeBgSlice(const BgJob& j)
{
   const Excitation ex(j.es);
   const std::vector<double> imMap =
      ex.ImagerMap(j.W, j.H, j.um, j.axisX, j.axisY, j.H0, j.sources, j.nodesPerScale, j.rowY0, j.sensorH);
   BgSlice s;
   const size_t n = static_cast<size_t>(j.W) * j.H;
   s.lat.resize(n);
   s.im.resize(n);
   ParallelFor(j.H, [&](unsigned y) {
      for (unsigned x = 0; x < j.W; x++)
      {
         const double dx = x * j.um - j.axisX, dy = y * j.um - j.axisY;
         const size_t k = static_cast<size_t>(y) * j.W + x;
         double im = imMap[k];
         im *= j.expSec;
         s.im[k] = im;
         // (A beam set: its first frame's pattern on the coverslip; the movie makes the other frames' itself.)
         s.lat[k] = j.backgroundPhotons *
                    (ex.Patterned() ? ex.At(dx, dy, 0.0, ExcitationShares{ { ex.Spec().lambdaRefNm, 1.0 } })
                                    : ex.Lateral(dx, dy, 0.0));
      }
   });
   return s;
}

void BlendedBgSlice(const BgJob& job, std::vector<double>& im, std::vector<double>& lat)
{
   const double step = kBackgroundFocusStepUm, pivot = job.es.pivotUm;
   const double k0 = std::floor(pivot / step), t = (pivot - k0 * step) / step;
   auto at = [&](double k) {
      BgJob jk = job;
      jk.es.pivotUm = k * step;
      jk.key.push_back(k);
      return jk;
   };
   const std::shared_ptr<const BgSlice> A = BgMapCache::Get().Slice(at(k0));
   const std::shared_ptr<const BgSlice> B = t > 0.0 ? BgMapCache::Get().Slice(at(k0 + 1)) : nullptr;
   BgMapCache::Get().Prefetch({ at(k0 + 1), at(k0 - 1), at(k0 + 2) });
   const size_t n = A->im.size();
   im.resize(n);
   lat.resize(n);
   for (size_t k = 0; k < n; ++k)
   {
      im[k] = B ? (1.0 - t) * A->im[k] + t * B->im[k] : A->im[k];
      lat[k] = B ? (1.0 - t) * A->lat[k] + t * B->lat[k] : A->lat[k];
   }
}

} // namespace sim
