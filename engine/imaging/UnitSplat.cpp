// SPDX-License-Identifier: BSD-3-Clause
// Unit splats into a running image in double: one emitter's Gaussian or PSF kernel footprint added or taken away
// (sign), each pixel's term rounded to float first, as a frame's splat sums them.
// (Was in scope/Movie.cpp; a file of image formation since 2026-12-10.)
#include "imaging/UnitSplat.h"

#include <algorithm>
#include <cmath>

namespace sim {

// The running image's unit splats (sign +1 or -1) in double, each pixel's
// term rounded to float first (JS splatRows / renderGaussian into a
// Float64Array: img += fround(sign x sum)).
void GaussianUnitInto(std::vector<double>& img, unsigned width, unsigned height, double xPx, double yPx,
                      double sigmaPx, double totalPhotons)
{
   if (totalPhotons == 0.0 || !(sigmaPx > 0.0))
      return;
   constexpr double kPi = 3.14159265358979323846;
   const int rad = static_cast<int>(std::ceil(3.0 * sigmaPx));
   const int cx = static_cast<int>(std::lround(xPx)), cy = static_cast<int>(std::lround(yPx));
   const double amplitude = totalPhotons / (2.0 * kPi * sigmaPx * sigmaPx);
   const double twoSigmaSq = 2.0 * sigmaPx * sigmaPx;
   const int yLo = std::max(0, cy - rad), yHi = std::min(static_cast<int>(height) - 1, cy + rad);
   const int xLo = std::max(0, cx - rad), xHi = std::min(static_cast<int>(width) - 1, cx + rad);
   for (int py = yLo; py <= yHi; ++py)
   {
      const double ddy = py - yPx;
      double* row = img.data() + static_cast<size_t>(py) * width;
      for (int px = xLo; px <= xHi; ++px)
      {
         const double ddx = px - xPx;
         row[px] += static_cast<double>(static_cast<float>(amplitude * std::exp(-(ddx * ddx + ddy * ddy) / twoSigmaSq)));
      }
   }
}

void SplatUnitInto(std::vector<double>& img, unsigned width, unsigned height, const PsfKernelCache& cache,
                   const SplatPlan& plan, double sign, int yLo, int yHi)
{
   if (yHi < 0)
      yHi = static_cast<int>(height);
   const int os = std::max(1, cache.oversampling);
   const int camRad = cache.halfWidthOversampled / os;
   const int off = os - 1, bw = cache.blockSumWidth, qw = bw / os;
   const SplatSetupResult& st = plan.st;
   const int NT = st.nTaps;
   const float* B = plan.B;
   const int dyLo = std::max(-camRad, yLo - st.y0), dyHi = std::min(camRad, yHi - 1 - st.y0);
   const int dxLo = std::max(-camRad, -st.x0), dxHi = std::min(camRad, static_cast<int>(width) - 1 - st.x0);
   for (int dy = dyLo; dy <= dyHi; ++dy)
   {
      const int r0 = st.by + dy * os + off;
      const int jLo = std::max(0, -r0), jHi = std::min(NT, bw - r0);
      double* rowOut = img.data() + static_cast<size_t>(st.y0 + dy) * width;
      for (int dx = dxLo; dx <= dxHi; ++dx)
      {
         const int c0 = st.bx + dx * os + off;
         const int iLo = std::max(0, -c0), iHi = std::min(NT, bw - c0);
         double sum = 0.0;
         for (int j = jLo; j < jHi; ++j)
         {
            double row = 0.0;
            if (B)
            {
               const float* brow = B + static_cast<size_t>(r0 + j) * bw;
               for (int i = iLo; i < iHi; ++i)
                  row += st.wx[i] * brow[c0 + i];
            }
            else
            {
               // The stack's polyphase layout (PsfKernelPlanes::SplatSums): the same numbers.
               const float* prow = plan.P + static_cast<size_t>(r0 + j) * os * qw;
               for (int i = iLo; i < iHi; ++i)
               {
                  const int c = c0 + i;
                  row += st.wx[i] * prow[static_cast<size_t>(c % os) * qw + c / os];
               }
            }
            sum += st.wy[j] * row;
         }
         rowOut[st.x0 + dx] += static_cast<double>(static_cast<float>(sign * sum));
      }
   }
}

} // namespace sim
