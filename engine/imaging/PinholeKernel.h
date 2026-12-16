// SPDX-License-Identifier: BSD-3-Clause
// A PSF kernel stack seen through the confocal pinhole (PinholeKernel: each plane x the pass of the scanned spot and
// the pinhole disk, with a re-scan magnification) and such a kernel's pass over defocus (PinholePass).
// (Was in scope/Movie.cpp; a file of image formation since 2026-12-10.)
#pragma once

#include "base/Parallel.h"
#include "imaging/PsfKernelCache.h"
#include "lightfield/BfpField.h"
#include "lightfield/Excitation.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <list>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

namespace sim {

// A kernel stack seen through the pinhole: each plane (defocus dz) x sum over the scan's lines of the line's share x
// the pass P_l(r, |dz|) (FocusedSpot::PinholePassProfile), r the sample's distance from the emitter; a plane's sum is
// then the light the pinhole passes from a dye that far from the focus (< 1). Memoised (the base's serial, the radius,
// the weights, the scan light, the re-scan).
// With a re-scan magnification M != 1 (cslm-rescan, 2026-11-29; spec/ALGORITHM.md "CSLM pinhole", re-scan): the light
// passing the pinhole at p (sample units, from the spot) reaches the camera at M s + p, s the spot's place; in the
// sample's units on the camera (the pixel size / M) a dye's image is K(u) = int_{|p| < a} h_ex(u - p / M) h_em(u +
// (1 - 1/M) p) dp (M = 1: h_em(u) P(u), the plain pinhole), made by a quadrature over the disk (rings).
// The pinhole kernels made last and the passes (plane sums) of the kernels asked for last. A host holds one
// (scope::Context).
struct PinholeMemo
{
   struct Entry
   {
      uint64_t serial = 0;
      double a = 0, pixelNm = 0;
      std::vector<double> w;
      std::shared_ptr<const BfpLight> light;
      PsfKernelCache kernel;
      double rescan = 1.0;
   };
   std::mutex mu;
   std::list<Entry> kernels;
   std::mutex passMu;
   std::list<std::pair<uint64_t, std::vector<double>>> passes;
};
PsfKernelCache PinholeKernel(PinholeMemo& memos, const PsfKernelCache& base, const std::shared_ptr<const BfpLight>& light,
                             double aUm, const ExcitationShares& shares, double pixelNm, double rescan = 1.0);

// A pinhole kernel's pass at a defocus dzUm (the light of a dye that far from the focus that reaches the camera, per
// detected photon without one): its planes' sums, linear between them; beyond the stack the geometric 1 / z^2 from
// its end plane.
struct PinholePass
{
   std::vector<double> sums;   // per plane
   double zStepUm = 0;
   void Of(PinholeMemo& memos, const PsfKernelCache& K)
   {
      // (memoised by the kernel's serial: a live frame's movie finds its kernels in the memo, the sums too)
      std::mutex& mu = memos.passMu;
      std::list<std::pair<uint64_t, std::vector<double>>>& memo = memos.passes;
      zStepUm = K.zStepNm / 1000.0;
      {
         std::lock_guard<std::mutex> lk(mu);
         for (const auto& e : memo)
            if (e.first == K.Serial())
            {
               sums = e.second;
               return;
            }
      }
      const auto& planes = K.Planes();
      sums.assign(planes.size(), 0.0);
      ParallelFor(static_cast<unsigned>(planes.size()), [&](unsigned z) {
         double s = 0.0;
         for (float v : planes[z])
            s += v;
         sums[z] = s;
      });
      std::lock_guard<std::mutex> lk(mu);
      memo.emplace_front(K.Serial(), sums);
      while (memo.size() > 8)
         memo.pop_back();
   }
   bool Empty() const { return sums.empty(); }
   double At(double dzUm) const
   {
      if (sums.empty())
         return 1.0;
      const int nz = static_cast<int>(sums.size()), c = nz / 2;
      const double zEnd = std::max(1e-9, std::min(c, nz - 1 - c) * zStepUm);
      if (std::fabs(dzUm) > zEnd || zStepUm <= 0)
      {
         const double end = dzUm < 0 ? sums.front() : sums.back();
         const double r = zEnd / std::max(zEnd, std::fabs(dzUm));
         return end * r * r;
      }
      const double u = c + dzUm / zStepUm;
      const int i = std::max(0, std::min(nz - 2, static_cast<int>(std::floor(u))));
      const double t = std::min(1.0, std::max(0.0, u - i));
      return (1 - t) * sums[static_cast<size_t>(i)] + t * sums[static_cast<size_t>(i) + 1];
   }
   // Its integral over defocus [lo, hi] (um): the light a uniform layer passes, per its photons per um.
   double Integral(double lo, double hi) const
   {
      if (!(hi > lo))
         return 0.0;
      if (sums.empty())
         return hi - lo;
      const int nz = static_cast<int>(sums.size()), c = nz / 2;
      const double zEnd = std::max(1e-9, std::min(c, nz - 1 - c) * zStepUm);
      double s = 0.0;
      // Beyond the stack: end x zEnd^2 / z^2, exactly.
      auto tail = [&](double z1, double z2, double end) { return end * zEnd * zEnd * (1.0 / z1 - 1.0 / z2); };
      if (hi > zEnd)
      {
         s += tail(std::max(lo, zEnd), hi, sums.back());
         hi = std::min(hi, zEnd);
      }
      if (lo < -zEnd)
      {
         s += tail(std::max(zEnd, -hi), -lo, sums.front());
         lo = std::max(lo, -zEnd);
      }
      if (hi > lo)
      {
         const int n = std::max(1, static_cast<int>(std::ceil((hi - lo) / std::max(1e-6, zStepUm / 2))));
         const double h = (hi - lo) / n;
         for (int i = 0; i < n; ++i)
            s += h * At(lo + (i + 0.5) * h);
      }
      return s;
   }
};

} // namespace sim
