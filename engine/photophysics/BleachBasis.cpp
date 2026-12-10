// SPDX-License-Identifier: BSD-3-Clause
// The bleach basis (BleachBasis.h): its maps from an anchor's weights, a frame's coefficients, the decay of a rate population.

#include "photophysics/BleachBasis.h"

#include "base/Parallel.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

namespace sim {

namespace {
const double kPi = 3.14159265358979323846;
}

std::vector<double> BleachBasis::ChebExp(double tau, unsigned n)
{
   std::vector<double> c(n, 0.0);
   for (unsigned j = 0; j < n; ++j)
   {
      double s = 0.0;
      for (unsigned k = 0; k < n; ++k)
      {
         const double th = kPi * (k + 0.5) / n;
         s += std::exp(-tau * (std::cos(th) + 1.0) / 2.0) * std::cos(j * th);
      }
      c[j] = (j == 0 ? 1.0 : 2.0) * s / n;
   }
   return c;
}

unsigned BleachBasis::ChebTermsFor(double tau, double tol)
{
   const std::vector<double> c = ChebExp(std::max(0.0, tau), 2 * kChebTerms);
   double tail = 0.0;   // sum of |c_j|, j >= m
   unsigned m = static_cast<unsigned>(c.size());
   while (m > 3 && tail + std::fabs(c[m - 1]) <= tol)
      tail += std::fabs(c[--m]);
   return std::min(m, kChebTerms);
}

void BleachBasis::LogWeights(BleachChannel& c)
{
   c.logw.resize(c.weight.size());
   for (size_t i = 0; i < c.weight.size(); ++i)
      c.logw[i] = c.weight[i] > 0.0f ? static_cast<float>(std::log(static_cast<double>(c.weight[i])))
                                     : -std::numeric_limits<float>::infinity();
}

void BleachBasis::Build(const std::vector<float>& wb, bool single, const std::vector<float>& frameDose,
                        const Inputs& in)
{
   bleach.clear();
   groupDose.clear();
   cellChannel.clear();
   channelMax.clear();
   cheb = false;
   doseMax = 0.0f;
   chebRef = 0;
   wbRefMax = 0.0;
   spanTau = 0.0;
   rateBinMax.clear();
   wbRef = wb;
   const size_t n = wb.size();
   // The rates: SetWeightRates' (one per weight), else the frame dose (banded weights: per band, the same cells;
   // mapped weights: their cells').
   const bool hostRates = in.rates && in.rates->size() == n;
   basisRates = hostRates ? in.rates : nullptr;
   if (in.bleachingDyes == 0)
      return;
   if (!basisRates && in.map)
   {
      // (A uniform frame dose -- the mapped scenes' flat illumination -- for every entry, the lattice's nodes beyond the
      // grid too: one group.)
      const bool uniform = !frameDose.empty() && std::all_of(frameDose.begin(), frameDose.end(), [&](float v) { return v == frameDose[0]; });
      auto d = std::make_shared<std::vector<float>>(n, uniform ? frameDose[0] : 0.0f);
      const size_t nw = in.map->count;
      for (size_t c = 0; !uniform && c < frameDose.size() && c < in.map->tile.size(); ++c)
         for (size_t b = 0; in.map->tile[c] + nw * b < n; ++b)
            (*d)[in.map->tile[c] + nw * b] = frameDose[c];
      basisRates = d;
   }
   // A group: a rate; single: one for every weight.
   auto groupOf = [&](size_t i) { return single ? 0.0f : RateOf(i, frameDose); };
   std::vector<float> groups;
   for (size_t i = 0; i < n; ++i)
   {
      if (wb[i] == 0.0f)
         continue;
      doseMax = std::max(doseMax, RateOf(i, frameDose));
      if (groups.size() <= kMaxGroups && std::find(groups.begin(), groups.end(), groupOf(i)) == groups.end())
         groups.push_back(groupOf(i));
   }
   if (groups.size() <= kMaxGroups)
   {
      std::sort(groups.begin(), groups.end());
      for (float g : groups)
         groupDose.push_back(g);   // (per channel)
      for (float g : groups)
      {
         BleachChannel c;
         c.pop = 0;
         c.mapped = in.map != nullptr;
         c.weight.assign(n, 0.0f);
         for (size_t i = 0; i < n; ++i)
            if (wb[i] != 0.0f && groupOf(i) == g)
               c.weight[i] = wb[i];
         if (c.mapped)
            LogWeights(c);
         c.version = in.nextSerial();
         bleach.push_back(std::move(c));
      }
      // Each weight's channel and each channel's largest |weight| (the first
      // in index order), as BleachCoefficients would find them.
      cellChannel.assign(n, -1);
      channelMax.assign(bleach.size(), 0);
      for (size_t i = 0; i < n; ++i)
         for (size_t g = 0; g < bleach.size(); ++g)
            if (bleach[g].weight[i] != 0.0f)
            {
               cellChannel[i] = static_cast<int32_t>(g);
               if (std::fabs(bleach[g].weight[i]) > std::fabs(bleach[g].weight[channelMax[g]]))
                  channelMax[g] = i;
               break;
            }
      return;
   }
   cheb = true;
   // (Rates: the terms the host's decay span needs at the largest rate; few for a slow bleach, and every term is an
   // image to make at each refocus.)
   const unsigned terms = hostRates ? ChebTermsFor(in.rateTau * doseMax, in.tolerance) : kChebTerms;
   spanTau = hostRates ? in.rateTau * doseMax : 0.0;
   for (unsigned j = 0; j < terms; ++j)
   {
      BleachChannel c;
      c.pop = 0;
      c.mapped = in.map != nullptr;
      c.cheb = static_cast<int>(j);
      c.weight.assign(n, 0.0f);
      c.version = in.nextSerial();
      bleach.push_back(std::move(c));
   }
   // The entry the coefficients read the decay from (BleachCoefficients): the largest weight x rate (the largest-rate
   // entries may be all but bleached, their weights denormal floats); and for RenderDecayed the largest weight and each
   // rate bin's.
   chebRef = n;
   double best = 0.0;
   rateBinMax.assign(kRateBins, 0.0);
   for (size_t i = 0; i < n; ++i)
   {
      const double m = static_cast<double>(wb[i]) * RateOf(i, frameDose);
      if (m > best)
      {
         best = m;
         chebRef = i;
      }
      const double w = std::fabs(static_cast<double>(wb[i]));
      wbRefMax = std::max(wbRefMax, w);
      const double u = doseMax > 0.0f ? std::max(0.0, static_cast<double>(RateOf(i, frameDose))) / doseMax : 0.0;
      const size_t bin = std::min<size_t>(kRateBins - 1, static_cast<size_t>(u * kRateBins));
      rateBinMax[bin] = std::max(rateBinMax[bin], w);
   }
   if (in.map)
   {
      lwRef.resize(n);
      for (size_t i = 0; i < n; ++i)
         lwRef[i] = wb[i] > 0.0f ? static_cast<float>(std::log(static_cast<double>(wb[i])))
                                  : -std::numeric_limits<float>::infinity();
   }
   for (size_t i = 0; i < n; ++i)
   {
      if (wb[i] == 0.0f)
         continue;
      const double y = 2.0 * RateOf(i, frameDose) / doseMax - 1.0;
      double t0 = 1.0, t1 = y;
      for (unsigned j = 0; j < terms; ++j)
      {
         const double tj = j == 0 ? t0 : (j == 1 ? t1 : 0.0);
         double v = tj;
         if (j >= 2)
         {
            v = 2.0 * y * t1 - t0;
            t0 = t1;
            t1 = v;
         }
         bleach[j].weight[i] = static_cast<float>(wb[i] * v);
      }
   }
}

bool BleachBasis::Coefficients(const std::vector<float>& wb, std::vector<double>& a,
                               const std::vector<float>& frameDose, size_t coefTerms, double tolerance) const
{
   a.clear();
   if (!valid || wb.size() != wbRef.size())
      return false;
   if (bleach.empty())
      return true; // no bleaching dyes: the weights draw nothing
   const size_t n = wb.size();
   a.assign(bleach.size(), 0.0);
   const bool indexed = !cheb && cellChannel.size() == n && channelMax.size() == bleach.size();
   if (indexed)
   {
      for (size_t g = 0; g < bleach.size(); ++g)
      {
         const std::vector<float>& phi = bleach[g].weight;
         const size_t iMax = channelMax[g];
         a[g] = phi[iMax] != 0.0f ? static_cast<double>(wb[iMax]) / phi[iMax] : 0.0;
      }
   }
   else if (!cheb)
   {
      for (size_t g = 0; g < bleach.size(); ++g)
      {
         const std::vector<float>& phi = bleach[g].weight;
         size_t iMax = 0;
         for (size_t i = 1; i < n; ++i)
            if (std::fabs(phi[i]) > std::fabs(phi[iMax]))
               iMax = i;
         a[g] = phi[iMax] != 0.0f ? static_cast<double>(wb[iMax]) / phi[iMax] : 0.0;
      }
   }
   else
   {
      // exp(-tau x), x = dD (rate) / doseMax, tau from the entry whose weight moves the most (chebRef), at its own
      // rate.
      const size_t iRef = chebRef;
      if (iRef >= n)
         return false;
      const double r = static_cast<double>(wb[iRef]) / wbRef[iRef];
      if (!(r > 0.0))
         return false;
      a = ChebExp(-std::log(r) * doseMax / RateOf(iRef, frameDose), static_cast<unsigned>(bleach.size()));
      for (size_t j = coefTerms; j < a.size(); ++j)
         a[j] = 0.0;   // (a basis still being made: its first terms, checked below like the whole one)
   }
   float wMax = 0.0f;
   for (float v : wb)
      wMax = std::max(wMax, std::fabs(v));
   // (the default tolerance: 1e-5, as before it was a setting; a looser one: twice it)
   const double tol = (tolerance > kBasisTolerance ? 2.0 * tolerance : 1e-5) * std::max(static_cast<double>(wMax), 1e-30);
   if (indexed)
   {
      // Disjoint supports: the sum has one term (the others add 0).
      for (size_t i = 0; i < n; ++i)
      {
         const int32_t g = cellChannel[i];
         const double v = g < 0 ? 0.0 : a[static_cast<size_t>(g)] * bleach[static_cast<size_t>(g)].weight[i];
         if (std::fabs(wb[i] - v) > tol)
            return false;
      }
      return true;
   }
   // (Each entry its own; a drifting movie asks per population and frame: on all cores. A nested call runs serially.)
   constexpr size_t kRun = 1 << 14;
   std::atomic<bool> off{ false };
   ParallelFor(static_cast<unsigned>((n + kRun - 1) / kRun), [&](unsigned c) {
      if (off.load(std::memory_order_relaxed))
         return;
      const size_t e = std::min(n, (static_cast<size_t>(c) + 1) * kRun);
      for (size_t i = static_cast<size_t>(c) * kRun; i < e; ++i)
      {
         double v = 0.0;
         for (size_t j = 0; j < bleach.size(); ++j)
            v += a[j] * bleach[j].weight[i];
         if (std::fabs(wb[i] - v) > tol)
         {
            off.store(true, std::memory_order_relaxed);
            return;
         }
      }
   });
   return !off.load();
}

std::vector<double> BleachBasis::AnchorCoefficients() const
{
   std::vector<double> a(bleach.size(), cheb ? 0.0 : 1.0);
   if (cheb && !a.empty())
      a[0] = 1.0;
   return a;
}

double BleachBasis::ChebTau(const std::vector<float>& wb, const std::vector<float>& frameDose) const
{
   if (!valid || !cheb || chebRef >= wb.size() || chebRef >= wbRef.size() || !(wbRef[chebRef] > 0.0f))
      return -1.0;
   const double r = static_cast<double>(wb[chebRef]) / wbRef[chebRef];
   return r > 0.0 ? -std::log(r) * doseMax / RateOf(chebRef, frameDose) : -1.0;
}

bool BleachBasis::DecayFrom(const std::vector<float>& wb0, const std::vector<float>& frameDose, size_t coefTerms,
                            double tolerance, double& d0, double& dev) const
{
   std::vector<double> a;
   if (!cheb || bleach.empty() || !Coefficients(wb0, a, frameDose, coefTerms, tolerance))
      return false;
   const size_t iRef = chebRef;
   const double r = static_cast<double>(wb0[iRef]) / wbRef[iRef];
   d0 = -std::log(r) / RateOf(iRef, frameDose);
   // wb0's largest deviation from the anchor decayed by d0 (the frames carry it, decayed).
   dev = 0.0;
   for (size_t i = 0; i < wb0.size(); ++i)
      if (wb0[i] != 0.0f || wbRef[i] != 0.0f)
         dev = std::max(dev, std::fabs(static_cast<double>(wb0[i]) -
                                       static_cast<double>(wbRef[i]) * std::exp(-d0 * RateOf(i, frameDose))));
   return true;
}

bool BleachBasis::DecayCoefficients(double d0, double dev, double k, std::vector<double>& a) const
{
   if (!cheb || !valid || bleach.empty() || !(doseMax > 0.0f))
      return false;
   // The frame's weights are the anchor's at decay d = d0 + k (+ the decayed deviation). The basis holds them when the
   // dropped Chebyshev terms (their coefficients' sum, twice for an interpolant, bounds each weight's error relative to
   // the anchor's) and the deviation stay within BleachCoefficients' tolerance, 1e-5 of the frame's largest weight --
   // from below: each rate bin's largest anchor weight at the bin's top rate, less the deviation.
   const double d = d0 + k, x = d * doseMax;
   const unsigned m = static_cast<unsigned>(bleach.size());
   const std::vector<double> c = ChebExp(x, 2 * kChebTerms);
   double tail = 0.0;
   for (size_t j = m; j < c.size(); ++j)
      tail += std::fabs(c[j]);
   double low = 0.0;
   for (size_t b = 0; b < rateBinMax.size(); ++b)
      if (rateBinMax[b] > 0.0)
         low = std::max(low, rateBinMax[b] * std::exp(-d * doseMax * (b + 1.0) / kRateBins));
   if (!(dev + 2.0 * tail * wbRefMax <= 1e-5 * (low - dev)))
      return false;
   a = ChebExp(x, m);
   return true;
}

} // namespace sim
