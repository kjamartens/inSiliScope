// SPDX-License-Identifier: BSD-3-Clause
// The frame from a focus' channel images (PlaneImages.h): the weighted sum binned to camera pixels, and the same through the spectra with a shift.

#include "imaging/PlaneImages.h"

#include "imaging/ImageShift.h"
#include "base/Parallel.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

namespace sim {

// ---- Images ------------------------------------------------------------------

void PlaneImages::Render(const std::vector<double>& a, std::vector<float>& cam) const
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

// ---- Drift ---------------------------------------------------------------------

void RenderShiftedImages(const PlaneImages& i0, const PlaneImages* i1, double w, const std::vector<double>& a,
                         double dxCells, double dyCells, std::vector<float>& cam)
{
   if (!i0.HasSpectra())
      return;
   const size_t n = i0.fft->SpecSize();
   std::vector<cfloat> S(n, cfloat(0.0f, 0.0f));
   bool any = false;
   // S += c x spec (c a float, as PlaneImages::Render's coefficients).
   auto add = [&](const std::vector<cfloat>& spec, float c) {
      if (spec.size() != n || c == 0.0f)
         return;
      any = true;
      for (size_t i = 0; i < n; ++i)
         S[i] += c * spec[i];
   };
   auto addImages = [&](const PlaneImages& im, double wi) {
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

} // namespace sim
