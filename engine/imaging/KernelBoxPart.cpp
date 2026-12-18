// SPDX-License-Identifier: BSD-3-Clause
// The part of one photon of a PSF that lands in the square core around its emitter (KernelBoxPart.h), from a kernel
// plane or a Gaussian. (Was in GroundTruth.cpp; a file of its own since 2026-12-08.)
#include "imaging/KernelBoxPart.h"

#include "imaging/PsfTypes.h"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace sim {

namespace {

// The overlap of [a0, a1] and [b0, b1] (0 when apart).
double Overlap(double a0, double a1, double b0, double b1)
{
   return std::max(0.0, std::min(a1, b1) - std::max(a0, b0));
}

} // namespace

double PlaneBoxPart(const float* plane, int n, int c, int os, unsigned W, unsigned H, double xPx, double yPx,
                    double half)
{
   if (!plane || n <= 0 || !(half > 0) || !std::isfinite(xPx) || !std::isfinite(yPx))
      return 0.0;
   os = std::max(1, os);
   const double cell = 1.0 / os;
   // the window of the square and the camera, relative to the plane's centre (camera px)
   const double x0 = std::max(-half, -0.5 - xPx), x1 = std::min(half, W - 0.5 - xPx);
   const double y0 = std::max(-half, -0.5 - yPx), y1 = std::min(half, H - 0.5 - yPx);
   if (!(x1 > x0) || !(y1 > y0))
      return 0.0;
   const int i0 = std::max(0, c + static_cast<int>(std::floor(x0 * os + 0.5)));
   const int i1 = std::min(n - 1, c + static_cast<int>(std::ceil(x1 * os - 0.5)));
   const int j0 = std::max(0, c + static_cast<int>(std::floor(y0 * os + 0.5)));
   const int j1 = std::min(n - 1, c + static_cast<int>(std::ceil(y1 * os - 0.5)));
   double sum = 0;
   for (int j = j0; j <= j1; ++j)
   {
      const double d = (j - c) * cell, oy = Overlap(d - cell / 2, d + cell / 2, y0, y1) / cell;
      if (oy <= 0)
         continue;
      const float* row = plane + static_cast<size_t>(j) * n;
      double rs = 0;
      for (int i = i0; i <= i1; ++i)
      {
         const double e = (i - c) * cell, ox = Overlap(e - cell / 2, e + cell / 2, x0, x1) / cell;
         if (ox > 0)
            rs += ox * row[i];
      }
      sum += oy * rs;
   }
   return sum;
}

double GaussianBoxPart(double sigma, unsigned W, unsigned H, double xPx, double yPx, double half)
{
   if (!(sigma > 0) || !(half > 0) || !std::isfinite(xPx) || !std::isfinite(yPx))
      return 0.0;
   const double s = sigma * std::sqrt(2.0);
   const auto part = [&](double c, unsigned N) {
      const double a = std::max(c - half, -0.5), b = std::min(c + half, N - 0.5);
      return b > a ? 0.5 * (std::erf((b - c) / s) - std::erf((a - c) / s)) : 0.0;
   };
   return part(xPx, W) * part(yPx, H);
}

double KernelBoxPart(const PsfKernelCache& k, int zIndex, unsigned W, unsigned H, double xPx, double yPx, double half)
{
   const auto& planes = k.Planes();
   if (zIndex < 0 || zIndex >= static_cast<int>(planes.size()))
      return 0.0;
   return PlaneBoxPart(planes[static_cast<size_t>(zIndex)].data(), k.sizeOversampled, k.halfWidthOversampled,
                       k.oversampling, W, H, xPx, yPx, half);
}

} // namespace sim
