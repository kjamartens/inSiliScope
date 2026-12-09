// SPDX-License-Identifier: BSD-3-Clause
// The confocal pinhole on the scanned spot: the light a pinhole disk passes off the spot's axis
// (FocusedSpot::PassOf, PinholePassProfile) and a frame's sweep of a pinhole-sized disk (ScanLight::SweepAt,
// SweepImageOf). Members of lightfield/ScanSpot.h's classes, defined here: image formation uses them, the light field
// does not. (Was in ScanSpot.cpp; a file of its own since 2026-12-09.)
#include "lightfield/ScanSpot.h"

#include "lightfield/BfpMaps.h"
#include "base/Parallel.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <list>
#include <memory>
#include <mutex>
#include <vector>

namespace sim {

namespace {
constexpr double kPi = 3.14159265358979323846;
} // namespace

// ---------------------------------------------------------------------------------------------------------------------
// The pinhole pass: P(r) = int rho I(rho) Phi(rho) d rho, Phi the arc of the circle of radius rho about the spot's axis
// that lies in the disk (radius a, centre r off the axis): the circles inside it whole (r < a: rho < a - r, through the
// profile's cumulative power), the cut ones in (|r - a|, r + a) by midpoints.

const FocusedSpot::Pass& FocusedSpot::PassOf(int j, double aUm) const
{
   std::lock_guard<std::mutex> lock(passMutex_);
   for (const Pass& p : passes_)
      if (p.j == j && p.a == aUm)
         return p;
   const Plane& q = planes_[static_cast<size_t>(j)];
   const int nI = static_cast<int>(q.I.size());
   const double hr = q.hr;
   auto Iat = [&](double rho) {
      const double f = rho / hr;
      const int i = static_cast<int>(f);
      if (i + 1 >= nI)
         return 0.0;
      const double t = f - i;
      return (1.0 - t) * q.I[static_cast<size_t>(i)] + t * q.I[static_cast<size_t>(i + 1)];
   };
   // M(rho) = int_0^rho 2 pi rho' I d rho' (exact for the profile's linear interpolation).
   std::vector<double> M(static_cast<size_t>(std::max(1, nI)), 0.0);
   for (int i = 1; i < nI; ++i)
   {
      const double r0 = (i - 1) * hr, r1 = i * hr, I0 = q.I[static_cast<size_t>(i - 1)], I1 = q.I[static_cast<size_t>(i)];
      const double s2 = 0.5 * (r1 * r1 - r0 * r0), s3 = (r1 * r1 * r1 - r0 * r0 * r0) / 3.0;
      M[static_cast<size_t>(i)] = M[static_cast<size_t>(i - 1)] + 2.0 * kPi * (I0 * s2 + (I1 - I0) / hr * (s3 - r0 * s2));
   }
   auto Mat = [&](double rho) {
      const double f = rho / hr;
      const int i = static_cast<int>(f);
      if (i + 1 >= nI)
         return M.back();
      const double t = f - i;
      return (1.0 - t) * M[static_cast<size_t>(i)] + t * M[static_cast<size_t>(i + 1)];
   };
   Pass p;
   p.j = j;
   p.a = aUm;
   const double reach = (nI - 1) * hr + aUm;
   p.dr = std::max(reach / 4096.0, std::min(hr, aUm / 16.0));
   const int n = static_cast<int>(std::ceil(reach / p.dr)) + 2;
   p.P.assign(static_cast<size_t>(n), 0.0);
   constexpr int kArc = 48;
   for (int i = 0; i < n; ++i)
   {
      const double r = i * p.dr;
      double v = r < aUm ? Mat(aUm - r) : 0.0;
      if (r > 0.0)
      {
         const double lo = std::fabs(r - aUm), hi = r + aUm, h = (hi - lo) / kArc;
         for (int k = 0; k < kArc; ++k)
         {
            const double rho = lo + (k + 0.5) * h;
            const double c = std::max(-1.0, std::min(1.0, (rho * rho + r * r - aUm * aUm) / (2.0 * rho * r)));
            v += h * rho * Iat(rho) * 2.0 * std::acos(c);
         }
      }
      p.P[static_cast<size_t>(i)] = v;
   }
   passes_.push_back(std::move(p));
   return passes_.back();
}

void FocusedSpot::PinholePassProfile(double aUm, double zRel, double dr, int n, std::vector<double>& out) const
{
   out.assign(static_cast<size_t>(std::max(0, n)), 0.0);
   if (!(aUm > 0.0) || planes_.empty())
      return;
   auto add = [&](int j, double w, double rScale, double vScale) {
      const Pass& p = PassOf(j, aUm);
      const int m = static_cast<int>(p.P.size());
      for (int i = 0; i < n; ++i)
      {
         const double f = i * dr * rScale / p.dr;
         const int k = static_cast<int>(f);
         if (k + 1 >= m)
            break;
         const double t = f - k;
         out[static_cast<size_t>(i)] += w * vScale * ((1.0 - t) * p.P[static_cast<size_t>(k)] + t * p.P[static_cast<size_t>(k + 1)]);
      }
   };
   const double az = std::fabs(zRel), zLast = planes_.back().z;
   if (az > zLast && planes_.size() > 1)
   {
      const double s = zLast / az;
      add(PlaneCount() - 1, 1.0, s, s * s);
      return;
   }
   int j0, j1;
   double t;
   Bracket(zRel, j0, j1, t);
   add(j0, j1 == j0 ? 1.0 : 1.0 - t, 1.0, 1.0);
   if (j1 != j0 && t > 0.0)
      add(j1, t, 1.0, 1.0);
}

double ScanLight::SweepAt(double aUm, const std::vector<ScanRun>& runs, double norm, double x, double y) const
{
   if (!(aUm > 0.0))
      return 0.0;
   const ScanProgram& g = prog_;
   double s = 0.0;
   for (const ScanRun& r : runs)
   {
      if (!(r.xe > r.xs))
         continue;
      const int kLo = std::max(r.k1, static_cast<int>(std::ceil((y - aUm - g.y0) / g.p - 0.5)));
      const int kHi = std::min(r.k2, static_cast<int>(std::floor((y + aUm - g.y0) / g.p - 0.5)));
      for (int k = kLo; k <= kHi; ++k)
      {
         const double dy = g.LineY(k) - y;
         if (!(std::fabs(dy) < aUm))
            continue;
         const double w = std::sqrt(aUm * aUm - dy * dy);
         const double lo = std::max(r.xs, x - w), hi = std::min(r.xe, x + w);
         if (hi > lo)
            s += r.w * (hi - lo);
      }
   }
   return norm * s / (kPi * aUm * aUm);
}

std::shared_ptr<const std::vector<float>> ScanLight::SweepImageOf(double aUm, const std::vector<ScanRun>& runs,
                                                                  double norm, double x0, double y0, double dx, int nx,
                                                                  int ny) const
{
   uint64_t h = BfpHashBytes(&aUm, sizeof aUm);
   const double grid[4] = { norm, x0, y0, dx };
   h = BfpHashBytes(grid, sizeof grid, h);
   const int dims[2] = { nx, ny };
   h = BfpHashBytes(dims, sizeof dims, h);
   for (const ScanRun& r : runs)
   {
      const double v[5] = { static_cast<double>(r.k1), static_cast<double>(r.k2), r.xs, r.xe, r.w };
      h = BfpHashBytes(v, sizeof v, h);
   }
   {
      std::lock_guard<std::mutex> lock(sweepMutex_);
      for (auto it = sweeps_.begin(); it != sweeps_.end(); ++it)
         if (it->first == h)
         {
            sweeps_.splice(sweeps_.begin(), sweeps_, it);
            return sweeps_.front().second;
         }
   }
   // Samples a pixel: at least 2 x 2, finer than half the disk and the line spacing (the sweep changes on those).
   const int sub = std::max(2, std::min(8, static_cast<int>(std::ceil(dx / (0.5 * std::min(aUm, prog_.p))))));
   auto img = std::make_shared<std::vector<float>>(static_cast<size_t>(nx) * ny, 0.0f);
   ParallelFor(static_cast<unsigned>(ny), [&](unsigned jy) {
      for (int i = 0; i < nx; ++i)
      {
         double s = 0.0;
         for (int b = 0; b < sub; ++b)
            for (int c = 0; c < sub; ++c)
               s += SweepAt(aUm, runs, norm, x0 + (i + (c + 0.5) / sub - 0.5) * dx, y0 + (jy + (b + 0.5) / sub - 0.5) * dx);
         (*img)[static_cast<size_t>(jy) * nx + i] = static_cast<float>(s / (sub * sub));
      }
   });
   constexpr size_t kSweepImages = 8;
   std::lock_guard<std::mutex> lock(sweepMutex_);
   sweeps_.emplace_front(h, img);
   while (sweeps_.size() > kSweepImages)
      sweeps_.pop_back();
   return img;
}

} // namespace sim
