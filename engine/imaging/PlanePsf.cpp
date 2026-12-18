// SPDX-License-Identifier: BSD-3-Clause
// The PSF planes on a density grid (PlanePsf.h).

#include "imaging/PlanePsf.h"

#include "imaging/KernelSplat.h"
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

double GaussianDefocusSigmaUm(double defocusUm, double lambdaNm, double na, double immersionIndex)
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

// ---- PSF providers -----------------------------------------------------------

GaussianPlanePsf::GaussianPlanePsf(double pitchUm, double lambdaNm, double na, double immersionIndex,
                                           double stepUm)
   : pitch_(pitchUm), lambdaNm_(lambdaNm), na_(na), n_(immersionIndex), step_(stepUm > 0.0 ? stepUm : 0.1)
{
}

double GaussianPlanePsf::Sigma(int p) const
{
   return GaussianDefocusSigmaUm(p * step_, lambdaNm_, na_, n_);
}

int GaussianPlanePsf::Radius(int pLo, int pHi) const
{
   double s = std::max(Sigma(pLo), Sigma(pHi));
   if (pLo <= 0 && pHi >= 0)
      s = std::max(s, Sigma(0));
   return std::max(1, static_cast<int>(std::ceil(3.0 * s / pitch_)));
}

void GaussianPlanePsf::Kernel(int p, int R, std::vector<float>& out) const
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

int KernelPlanePsf::ValidUpscale(int oversampling, int requested)
{
   const int os = std::max(1, oversampling);
   for (int u = std::max(1, std::min(requested, os)); u > 1; --u)
      if (os % u == 0)
         return u;
   return 1;
}

KernelPlanePsf::KernelPlanePsf(const PsfKernelCache& cache, int upscale) : c_(cache)
{
   const int os = std::max(1, cache.oversampling);
   r_ = std::max(1, os / ValidUpscale(os, upscale));
   // As SplatSetup (Nearest) for a dye at a cell centre: tx = kc - r/2 + 0.5,
   // rounded half up.
   const double kc = (cache.sizeOversampled - 1) / 2.0;
   s0_ = static_cast<int>(std::floor(kc - r_ / 2.0 + 1.0));
}

double KernelPlanePsf::PlaneCoord(double defocusUm) const
{
   if (c_.nz <= 1 || !(c_.zStepNm > 0.0))
      return 0.0;
   return defocusUm * 1000.0 / c_.zStepNm + (c_.nz - 1) / 2.0;
}

int KernelPlanePsf::MaxPlane() const
{
   return std::max(0, c_.nz - 1);
}

int KernelPlanePsf::Radius(int, int) const
{
   const int n = c_.sizeOversampled;
   // Grid cells d whose block [s0 + d r, s0 + d r + r - 1] overlaps [0, n).
   const int dMin = static_cast<int>(std::ceil((-s0_ - r_ + 1) / static_cast<double>(r_)));
   const int dMax = static_cast<int>(std::floor((n - 1 - s0_) / static_cast<double>(r_)));
   return std::max(1, std::max(-dMin, dMax));
}

void KernelPlanePsf::Kernel(int p, int R, std::vector<float>& out) const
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

} // namespace sim
