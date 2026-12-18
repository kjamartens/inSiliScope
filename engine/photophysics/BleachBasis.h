// SPDX-License-Identifier: BSD-3-Clause
// The bleach basis: a frame's bleaching weights (one per grid cell or weight-map entry) as a few basis maps, so a frame is a weighted sum of a few images.
//
// With the stage and the light fixed, the weights evolve as wb_anchor exp(-t rate): entries that share a rate share a
// factor (one basis map per distinct rate, <= kMaxGroups), otherwise a Chebyshev expansion in the rate (kChebTerms
// maps at most). Every frame is checked against the basis and the host makes a new one when it does not fit, so the
// image is always that of the weights. The host (imaging/PlaneConvolution.h) owns the images of the maps and decides
// when a basis is made; this class owns the maps and the arithmetic. Was WidefieldScene's members until 2026-12-10.

#pragma once

#include "photophysics/BleachWeightMap.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace sim {

// One linear channel of a plane convolution: a weight per grid cell (the persistent dyes' channel, or one basis map).
struct BleachChannel
{
   int pop = 1;                // 0 bleaching, 1 persistent
   std::vector<float> weight;  // per grid cell (mapped: per weight map entry)
   unsigned long long version = 0;
   bool mapped = false;
   // Mapped: a Chebyshev term's index (its cells read the basis' wbRef and the rates between the entries), else -1
   // and the log of each weight (-infinity: none) for the cells between the entries.
   int cheb = -1;
   std::vector<float> logw;
};

class BleachBasis
{
public:
   // How closely a Chebyshev basis holds its frames, as a fraction of the weights (the terms dropped sum to at most
   // this; a frame is taken from the basis when every weight is within twice it): 1e-6 by default (then the check is
   // the 1e-5 of before it was a setting, bit for bit).
   static constexpr double kBasisTolerance = 1e-6;
   static constexpr unsigned kMaxGroups = 8;
   static constexpr unsigned kChebTerms = 12;
   static constexpr size_t kRateBins = 64;

   // What a build reads from its host.
   struct Inputs
   {
      // The host's weight map (null: one weight per cell) and its rates per weight with the decay they must hold per
      // unit rate (null: by the frame dose).
      std::shared_ptr<const BleachWeightMap> map;
      std::shared_ptr<const std::vector<float>> rates;
      double rateTau = 0.0;
      long bleachingDyes = 0;
      double tolerance = kBasisTolerance;
      // Process-wide serial numbers for the channels' versions.
      unsigned long long (*nextSerial)() = nullptr;
   };
   // Anchors the basis at wb (frameDose: emitted photons per unbleached dye in one frame, per grid column). single:
   // one map, wb itself. The channels it held are dropped (the host frees what it keeps per channel first).
   void Build(const std::vector<float>& wb, bool single, const std::vector<float>& frameDose, const Inputs& in);
   // True (and a) if wb is in the basis: wb = sum_j a_j phi_j. coefTerms: a Chebyshev basis' first terms alone (the
   // rest 0), held to the same tolerance: a basis still being made.
   bool Coefficients(const std::vector<float>& wb, std::vector<double>& a, const std::vector<float>& frameDose,
                     size_t coefTerms, double tolerance) const;
   // The coefficients of the anchor weights themselves.
   std::vector<double> AnchorCoefficients() const;
   // The decay (rate x time at the reference entry) of wb from a Chebyshev basis' anchor; -1: none.
   double ChebTau(const std::vector<float>& wb, const std::vector<float>& frameDose) const;
   // A rate population's frames without a pass over its weights: frame k of weights wb0 is wb0 x exp(-rate k).
   // DecayFrom holds wb0 in a Chebyshev basis (as Coefficients does) and gives its decay d0 from the anchor and its
   // largest deviation from that; DecayCoefficients gives frame k's coefficients while the basis' series holds the
   // decay to Coefficients' tolerance, else false (render the weights).
   bool DecayFrom(const std::vector<float>& wb0, const std::vector<float>& frameDose, size_t coefTerms,
                  double tolerance, double& d0, double& dev) const;
   bool DecayCoefficients(double d0, double dev, double k, std::vector<double>& a) const;
   // The rate of weight i: the basis' rates at its build, else the frame dose.
   float RateOf(size_t i, const std::vector<float>& frameDose) const
   {
      return basisRates ? (*basisRates)[i] : frameDose[i % frameDose.size()];
   }
   // c.logw from c.weight (a mapped channel's cells between the entries).
   static void LogWeights(BleachChannel& c);
   // Chebyshev coefficients (y in [-1, 1]) of exp(-tau (y + 1) / 2), n terms, by interpolation at the Chebyshev nodes.
   static std::vector<double> ChebExp(double tau, unsigned n);
   // The terms of a Chebyshev basis that holds exp(-tau (y + 1) / 2) to tol (the dropped coefficients' sum bounds
   // the error): 3 .. kChebTerms. 5 terms hold to tau ~ 0.5, 6 to 1, 8 to 2, 12 to ~9.
   static unsigned ChebTermsFor(double tau, double tol = kBasisTolerance);

   // The basis maps, and whether one is anchored.
   std::vector<BleachChannel> bleach;
   bool valid = false;
   // Groups (distinct rates) or Chebyshev in the rate.
   bool cheb = false;
   std::vector<float> groupDose;
   // A group basis: each weight's channel (-1: none; the channels' supports are disjoint) and each channel's largest
   // weight.
   std::vector<int32_t> cellChannel;
   std::vector<size_t> channelMax;
   float doseMax = 0.0f;   // the largest dose (rate) of a weight
   std::vector<float> wbRef, lwRef;   // the anchor; lwRef: its log (-infinity: 0), a mapped Chebyshev basis's cells
   // A Chebyshev basis: the entry its coefficients read the decay from, its largest weight and each rate bin's
   // (DecayCoefficients), and with host rates the decay (rate x time, at the largest rate) it was made to hold.
   size_t chebRef = 0;
   double wbRefMax = 0.0, spanTau = 0.0;
   std::vector<double> rateBinMax;
   // The basis's rates: the host's at the build (else empty: the frame dose).
   std::shared_ptr<const std::vector<float>> basisRates;
};

} // namespace sim
