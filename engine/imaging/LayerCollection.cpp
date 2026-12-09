// SPDX-License-Identifier: BSD-3-Clause
// The light collected from a fluorescent layer above the coverslip (the free DNA-PAINT imager, the slide): the
// collection rings of the objective, the depth intervals and the defocused collection of the excitation over them
// (Excitation::ImagerColumnAt, ImagerMap). Members of lightfield/Excitation.h's class, defined here: image formation
// uses them, the light field does not. (Was in Excitation.cpp; a file of its own since 2026-12-09.)
#include "lightfield/Excitation.h"

#include "base/Parallel.h"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace sim {

namespace {
constexpr double kPi = 3.14159265358979323846;
} // namespace

namespace {
// Gauss-Legendre, 16 points on [-1, 1]: the positive nodes and their weights (= excitation.js GL16_X / GL16_W).
const double kGl16X[8] = { 0.09501250983763744, 0.2816035507792589, 0.45801677765722737, 0.6178762444026438,
                           0.755404408355003,   0.8656312023878318, 0.9445750230732326,  0.9894009349916499 };
const double kGl16W[8] = { 0.18945061045506864, 0.18260341504492364, 0.16915651939500265, 0.1495959888165767,
                           0.12462897125553407, 0.0951585116824926,  0.062253523938647456, 0.027152459411754176 };

// The ring directions: (cos, sin) of 2 pi (k + 0.5) / nd, interleaved.
std::vector<double> RingDirs(int nd)
{
   std::vector<double> ds;
   for (int k = 0; k < nd; k++)
   {
      const double a = 2.0 * kPi * (k + 0.5) / nd;
      ds.push_back(std::cos(a));
      ds.push_back(std::sin(a));
   }
   return ds;
}
} // namespace

CollectionRings CollectionRingsFor(double nS, double nI, double na, int n, bool fresnel)
{
   const double cMin = na >= nS ? 0.0 : std::sqrt(1.0 - (na / nS) * (na / nS));
   const int kSteps = 4096;
   const double dc = (1.0 - cMin) / kSteps;
   auto T = [&](double c) {
      if (!fresnel)
         return 1.0;
      const double s = std::sqrt(1.0 - c * c), sg = nS * s / nI, cg = std::sqrt(1.0 - sg * sg);
      const double ts = 2.0 * nS * c / (nS * c + nI * cg), tp = 2.0 * nS * c / (nI * c + nS * cg);
      return (nI * cg) / (nS * c) * (ts * ts + tp * tp) / 2.0;
   };
   std::vector<double> cum(kSteps + 1, 0.0);
   for (int k = 0; k < kSteps; k++)
      cum[k + 1] = cum[k] + T(1.0 - (k + 0.5) * dc) * dc;
   std::vector<double> qs;
   CollectionRings r;
   if (n == 0)
   {
      for (int j = 7; j >= 0; j--)
      {
         qs.push_back(0.5 - 0.5 * kGl16X[j]);
         r.weights.push_back(0.5 * kGl16W[j]);
      }
      for (int j = 0; j < 8; j++)
      {
         qs.push_back(0.5 + 0.5 * kGl16X[j]);
         r.weights.push_back(0.5 * kGl16W[j]);
      }
   }
   else
      for (int j = 0; j < n; j++)
      {
         qs.push_back((j + 0.5) / n);
         r.weights.push_back(1.0 / n);
      }
   int k = 0;
   for (double qq : qs)
   {
      const double q = qq * cum[kSteps];
      while (k < kSteps - 1 && cum[k + 1] < q)
         k++;
      const double c = 1.0 - (k + (q - cum[k]) / (cum[k + 1] - cum[k])) * dc;
      r.tans.push_back(std::sqrt(1.0 - c * c) / c);
   }
   return r;
}

std::vector<Excitation::Interval> Excitation::Intervals(double Hc, const std::vector<ImagerSource>& imagers,
                                                         double ratio, int nTirf) const
{
   // The intervals of component 0 (the legacy beam; a beam set: every component is at the same focus, and the TIRF
   // decays are those of the components themselves: CollectedAt weighs each with its own depth mean).
   std::vector<Interval> out;
   const Component& c = comps_[0];
   auto add = [&](double a, double b) {
      if (!(b > a))
         return;
      double w = 0.0;
      for (const ImagerSource& L : imagers)
         w += L.rate * (ComponentDepthMean(0, a, b, L.shares) * (b - a));
      out.push_back({ 0.5 * (a + b), w });
   };
   if (c.tirf)
   {
      double dMax = 0.0;
      for (const ImagerSource& L : imagers)
         for (const ExcitationLine& l : L.shares)
            dMax = std::max(dMax, ComponentDecayUm(0, l.nm));
      const double top = std::min(Hc, 30.0 * dMax);
      for (int i = 0; i < nTirf; i++)
         add(top * i / nTirf, top * (i + 1) / nTirf);
      return out;
   }
   const double f = std::min(Hc, std::max(0.0, zp_)), reach = std::max(f, Hc - f);
   double e0 = 0.0, e1 = kCollectDz0;
   while (e0 < reach)
   {
      add(std::max(0.0, f - e1), f - e0);
      add(f + e0, std::min(Hc, f + e1));
      e0 = e1;
      e1 *= ratio;
   }
   return out;
}

double Excitation::CollectedAt(double x, double y, const std::vector<Interval>& ivs, const CollectionRings& rings,
                               const std::vector<double>& ds, double small) const
{
   // Component 0's collected light with component 0's intervals (the legacy path, bit for bit); a beam set adds the
   // other components over the same intervals (their weights component 0's depth means: components at other TIRF
   // depths are approximate here -- the imager background is on the cycle mean anyway, spec/ALGORITHM.md).
   const size_t nr = rings.tans.size(), nd = ds.size() / 2;
   double total = 0.0;
   for (size_t j = 0; j < comps_.size(); ++j)
   {
      const Component& c = comps_[j];
      if (c.clipped)
         continue;
      const int ji = static_cast<int>(j);
      double s = 0.0;
      for (const Interval& iv : ivs)
      {
         if (iv.w == 0.0)
            continue;
         const double dz = std::fabs(iv.zm - zp_);
         double b = 0.0;
         for (size_t r = 0; r < nr; ++r)
         {
            const double rho = dz * rings.tans[r];
            if (rho < small)
            {
               b += rings.weights[r] * ComponentLateral(ji, x, y, iv.zm);
               continue;
            }
            double rr = 0.0;
            for (size_t k = 0; k < nd; k++)
               rr += ComponentLateral(ji, x + rho * ds[2 * k], y + rho * ds[2 * k + 1], iv.zm);
            b += rings.weights[r] * (rr / static_cast<double>(nd));
         }
         s += iv.w * b;
      }
      total += c.F * s;
   }
   return total;
}

double Excitation::ImagerColumnAt(double x, double y, double Hc, const std::vector<ImagerSource>& imagers, int rings,
                                  int dirs, double ratio, int tirfSteps, bool fresnel) const
{
   if (clipped_ || !(Hc > 0.0))
      return 0.0;
   if (mapped_)
      return MappedCollected(x, y, Hc, imagers, CollectionRingsFor(nS_, nI_, na_, rings, fresnel), RingDirs(dirs), ratio,
                             tirfSteps, 0.0);
   return CollectedAt(x, y, Intervals(Hc, imagers, ratio, tirfSteps), CollectionRingsFor(nS_, nI_, na_, rings, fresnel),
                      RingDirs(dirs), 0.0);
}

std::vector<double> Excitation::ImagerMap(unsigned W, unsigned H, double um, double axisX, double axisY, double Hc,
                                          const std::vector<ImagerSource>& imagers, double nodesPerScale,
                                          unsigned rowY0, unsigned sensorH) const
{
   // A window of a sensor (sensorH > 0): the grid over the sensor's rows, the window's rows taken from it (axisY is in
   // the window's frame: a sensor row's node sits rowY0 rows above).
   const bool window = sensorH > 0;
   const unsigned HS = window ? sensorH : H, R0 = window ? rowY0 : 0;
   const double shiftY = window ? R0 * um : 0.0;
   std::vector<double> out(static_cast<size_t>(W) * H, 0.0);
   if (clipped_ || !(Hc > 0.0) || imagers.empty())
      return out;
   if (profile_ == ILLUM_FLAT && !mapped_)
   {
      for (unsigned j = 0; j < H; j++)
         for (unsigned i = 0; i < W; i++)
         {
            double v = 0.0;
            for (const ImagerSource& L : imagers)
               v += L.rate * Column(i * um - axisX, j * um - axisY, Hc, L.shares);
            out[static_cast<size_t>(j) * W + i] = v;
         }
      return out;
   }
   double scaleUm = profile_ == ILLUM_GAUSSIAN ? envs_[0].sig : envs_[0].edge;
   if (mapped_)
   {
      // The maps' light: its curvature sets the scale (a scale s has curvature ~1 / s^2), at most the beam's.
      const double k = MaxCurvature();
      scaleUm = profile_ == ILLUM_GAUSSIAN ? sig_ : (profile_ == ILLUM_FLATTOP ? edge_ : 2.0);
      if (k > 0)
         scaleUm = std::min(scaleUm, 1.0 / std::sqrt(k));
   }
   else
      for (const Envelope& e : envs_)
         scaleUm = std::min(scaleUm, profile_ == ILLUM_GAUSSIAN ? e.sig : e.edge);
   const double g = std::max(um, scaleUm / nodesPerScale);
   auto axis = [&](unsigned n) -> unsigned {
      if (n <= 1)
         return 1;
      return static_cast<unsigned>(
         std::min(static_cast<double>(mapped_ ? (Scan() ? kScanCollectNodes : kMapCollectNodes) : kCollectNodes), std::max(2.0, std::ceil((n - 1) * um / g) + 1)));
   };
   const unsigned nx = axis(W), ny = axis(HS);
   auto nodeAt = [&](unsigned k, unsigned nn, unsigned n) { return nn <= 1 ? 0.0 : (n - 1) * um * k / (nn - 1); };
   const std::vector<Interval> ivs = Intervals(Hc, imagers, kCollectRatio, kCollectTirfSteps);
   const double small = 0.125 * g;
   const CollectionRings rings = CollectionRingsFor(nS_, nI_, na_, 0, true);
   const std::vector<double> ds = RingDirs(kCollectDirs);
   std::vector<double> node(static_cast<size_t>(nx) * ny);
   ParallelFor(ny, [&](unsigned b) {
      for (unsigned a = 0; a < nx; a++)
      {
         const double yNode = window ? nodeAt(b, ny, HS) - shiftY - axisY : nodeAt(b, ny, H) - axisY;
         node[static_cast<size_t>(b) * nx + a] =
            mapped_ ? MappedCollected(nodeAt(a, nx, W) - axisX, yNode, Hc, imagers, rings, ds,
                                      kCollectRatio, kCollectTirfSteps, small)
                    : CollectedAt(nodeAt(a, nx, W) - axisX, yNode, ivs, rings, ds, small);
      }
   });
   // Pixel p of n on nn nodes: the node below it and the fraction towards the next.
   auto cellOf = [](unsigned p, unsigned n, unsigned nn, unsigned& k, double& fr) {
      if (nn <= 1)
      {
         k = 0;
         fr = 0.0;
         return;
      }
      const double f = static_cast<double>(p) * (nn - 1) / (n - 1);
      k = std::min(nn - 2, static_cast<unsigned>(std::floor(f)));
      fr = f - k;
   };
   for (unsigned j = 0; j < H; j++)
   {
      unsigned b = 0;
      double fy = 0.0;
      cellOf(j + R0, HS, ny, b, fy);
      const unsigned b1 = ny > 1 ? b + 1 : b;
      for (unsigned i = 0; i < W; i++)
      {
         unsigned a = 0;
         double fx = 0.0;
         cellOf(i, W, nx, a, fx);
         const unsigned a1 = nx > 1 ? a + 1 : a;
         const double v00 = node[static_cast<size_t>(b) * nx + a], v10 = node[static_cast<size_t>(b) * nx + a1];
         const double v01 = node[static_cast<size_t>(b1) * nx + a], v11 = node[static_cast<size_t>(b1) * nx + a1];
         out[static_cast<size_t>(j) * W + i] = (1.0 - fy) * ((1.0 - fx) * v00 + fx * v10) + fy * ((1.0 - fx) * v01 + fx * v11);
      }
   }
   return out;
}

double Excitation::MappedCollected(double x, double y, double Hc, const std::vector<ImagerSource>& imagers,
                                   const CollectionRings& rings, const std::vector<double>& ds, double ratio, int nTirf,
                                   double small) const
{
   // The maps' light per imager (the shares differ): intervals fine over the evanescent decays (when there are any),
   // then growing from the focus as the beam's; each interval's light at its middle, defocused onto (x, y) by the rings.
   const BfpLight* L = spec_.maps.get();
   std::vector<std::pair<double, double>> ivs;   // (middle, width)
   double top = 0.0;
   if (L->Evanescent())
   {
      double dMax = 0.0;
      for (const ImagerSource& im : imagers)
         for (const ExcitationLine& l : im.shares)
            dMax = std::max(dMax, L->DecayPerNm() * l.nm);
      top = std::min(Hc, 30.0 * dMax);
      for (int i = 0; i < nTirf; i++)
         ivs.push_back({ top * (i + 0.5) / nTirf, top / nTirf });
   }
   if (L->Propagating())
   {
      auto add = [&](double a, double b) {
         a = std::max(a, top);
         if (b > a)
            ivs.push_back({ 0.5 * (a + b), b - a });
      };
      const double f = std::min(Hc, std::max(0.0, zp_)), reach = std::max(f, Hc - f);
      double e0 = 0.0, e1 = kCollectDz0;
      while (e0 < reach)
      {
         add(std::max(0.0, f - e1), f - e0);
         add(f + e0, std::min(Hc, f + e1));
         e0 = e1;
         e1 *= ratio;
      }
   }
   const size_t nr = rings.tans.size(), nd = ds.size() / 2;
   double total = 0.0;
   for (const ImagerSource& im : imagers)
   {
      double s = 0.0;
      for (const auto& iv : ivs)
      {
         const double dz = std::fabs(iv.first - zp_);
         double b = 0.0;
         for (size_t r = 0; r < nr; ++r)
         {
            const double rho = dz * rings.tans[r];
            if (rho < small)
            {
               b += rings.weights[r] * MapAt(x, y, iv.first, im.shares, true);
               continue;
            }
            double rr = 0.0;
            for (size_t k = 0; k < nd; k++)
               rr += MapAt(x + rho * ds[2 * k], y + rho * ds[2 * k + 1], iv.first, im.shares, true);
            b += rings.weights[r] * (rr / static_cast<double>(nd));
         }
         s += iv.second * b;
      }
      total += im.rate * s;
   }
   return total;
}

} // namespace sim
