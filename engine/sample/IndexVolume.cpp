// SPDX-License-Identifier: BSD-3-Clause
// The index volume's screens from the world (IndexVolume.h): the optical-volume query per group of slices, the test specimen's chrome, the edge taper.

#include "sample/IndexVolume.h"

#include "sample/Sample.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>

namespace sim {

namespace {

const double kPi = 3.14159265358979323846;
// Slices held by one optical-volume query (bounds its 3-channel buffer).
constexpr double kVolumeQueryFloats = 48e6;

// The test specimen's chrome: its amplitude transmission (OD 3 in intensity, 1e-3: a typical chrome layer of a
// resolution target; *estimate*, thorlabsR1L1S1P). Its phase is left out.
constexpr double kChromeAmplitude = 0.031622776601683794;
constexpr int kTtMaxSlices = 24;

} // namespace

bool BuildIndexVolume(SampleSource& src, const IndexVolumeSpec& spec, IndexVolume& out, std::string& err)
{
   const unsigned nx_ = spec.nx, ny_ = spec.ny;
   const double k0_ = spec.k0;
   int& slices_ = out.slices;
   double& dz_ = out.dzUm;
   double& objectZ_ = out.objectZUm;
   std::vector<float>& phase_ = out.phase;
   std::vector<float>& atten_ = out.atten;
   const size_t N = static_cast<size_t>(nx_) * ny_;
   const double gx0 = spec.x0Um, gy0 = spec.y0Um;
   const double gx1 = spec.x1Um, gy1 = spec.y1Um;

   // Slices over [0, tallest cell] (the test specimen: its highest chrome).
   const bool tt = src.TestTarget();
   const double zTop = tt ? src.TestTargetTopUm(gx0, gy0, gx1, gy1) : src.MaxCellHeight(gx0, gy0, gx1, gy1);
   if (zTop < 0)
   {
      err = "BrightField: the cell query failed.";
      return false;
   }
   slices_ = (spec.sliceUm > 0.0 && zTop > 0.0) ? std::max(1, static_cast<int>(std::ceil(zTop / spec.sliceUm))) : 1;
   // (the test specimen's ring matrix reaches 41 um: its slices at most kTtMaxSlices, so the screens stay in memory)
   if (tt)
      slices_ = std::min(slices_, kTtMaxSlices);
   dz_ = zTop > 0.0 ? zTop / slices_ : 1.0;
   objectZ_ = 0.5 * dz_;
   // One thin screen: queried as kThinSub sub-slices, summed, and placed at
   // the phase-weighted mean height (a flat lamella stays near the
   // coverslip, not at half the tallest cell).
   constexpr int kThinSub = 8;
   const int qSlices = slices_ == 1 && zTop > 0.0 ? kThinSub : slices_;
   const double qDz = zTop > 0.0 ? zTop / qSlices : 1.0;
   double phaseSum = 0.0, phaseZ = 0.0;
   phase_.assign(N * slices_, 0.0f);
   atten_.clear();
   if (spec.absorptionPerUm > 0.0 || tt)
      atten_.assign(N * slices_, 1.0f);
   if (tt && zTop > 0.0)
   {
      // The test specimen's chrome (engine/structure/testtarget.h): an opaque layer, amplitude kChromeAmplitude where it
      // covers a cell (x its gradation level), per slice; one screen at the cover-weighted height when thin.
      std::vector<float> cov(N, 0.0f);
      for (int k = 0; k < qSlices; ++k)
      {
         std::fill(cov.begin(), cov.end(), 0.0f);
         if (src.TestTargetCover(gx0, gy0, gx1, gy1, k * qDz, k + 1 == qSlices ? zTop : (k + 1) * qDz,
                                 static_cast<int>(nx_), static_cast<int>(ny_), 1, ISC_TT_COVER_BF, cov.data()) < 0)
         {
            err = "BrightField: the test specimen query failed.";
            return false;
         }
         for (size_t i = 0; i < N; ++i)
         {
            const double c = std::min(1.0, static_cast<double>(cov[i]));
            if (!(c > 0.0))
               continue;
            const size_t o = (slices_ == 1 ? 0 : static_cast<size_t>(k) * N) + i;
            atten_[o] = static_cast<float>(atten_[o] * (1.0 - c * (1.0 - kChromeAmplitude)));
            if (slices_ == 1)
            {
               phaseSum += c;
               phaseZ += c * (k + 0.5) * qDz;
            }
         }
      }
   }
   else if (zTop > 0.0)
   {
      const int group = std::max(1, std::min(qSlices, static_cast<int>(kVolumeQueryFloats / (3.0 * N))));
      std::vector<float> vol;
      const double dnC = spec.nCytoplasm - spec.nMedium, dnN = spec.nNucleus - spec.nMedium;
      const double dnM = spec.nMicrotubule - spec.nCytoplasm; // a tube displaces cytoplasm
      for (int g0 = 0; g0 < qSlices; g0 += group)
      {
         const int G = std::min(group, qSlices - g0);
         vol.assign(3 * N * G, 0.0f);
         const double zMax = g0 + G == qSlices ? zTop : (g0 + G) * qDz;
         if (src.OpticalVolume(gx0, gy0, gx1, gy1, g0 * qDz, zMax, nx_, ny_, G, std::max(1, spec.sub), vol.data()) < 0)
         {
            err = "BrightField: the optical volume query failed.";
            return false;
         }
         const size_t chan = N * G;
         for (int k = 0; k < G; ++k)
            for (size_t i = 0; i < N; ++i)
            {
               const size_t v = static_cast<size_t>(k) * N + i;
               const double fc = vol[v], fn = vol[chan + v], fm = vol[2 * chan + v];
               const double ph = k0_ * qDz * (fc * dnC + fn * dnN + fm * dnM);
               const size_t o = (slices_ == 1 ? 0 : static_cast<size_t>(g0 + k) * N) + i;
               phase_[o] = static_cast<float>(phase_[o] + ph);
               if (slices_ == 1)
               {
                  phaseSum += std::fabs(ph);
                  phaseZ += std::fabs(ph) * (g0 + k + 0.5) * qDz;
               }
               if (!atten_.empty())
                  atten_[o] = static_cast<float>(atten_[o] * std::exp(-0.5 * spec.absorptionPerUm * qDz * (fc + fn)));
            }
      }
   }
   if (slices_ == 1 && phaseSum > 0.0)
      objectZ_ = phaseZ / phaseSum;
   // The grid is periodic: cells cut by its edge would wrap with a phase
   // jump and ring into the FOV. Fade the specimen out over the outer half
   // of the margin (cosine taper), so the wrap is seamless.
   {
      const unsigned t = spec.taperCells;
      auto ramp = [&](unsigned i, unsigned n) {
         const unsigned d = std::min(i, n - 1 - i);
         return d >= t ? 1.0 : 0.5 - 0.5 * std::cos(kPi * (d + 0.5) / std::max(1u, t));
      };
      if (t > 0)
         for (unsigned y = 0; y < ny_; ++y)
         {
            const double wy = ramp(y, ny_);
            for (unsigned x = 0; x < nx_; ++x)
            {
               const double wgt = wy * ramp(x, nx_);
               if (wgt >= 1.0)
                  continue;
               for (int k = 0; k < slices_; ++k)
               {
                  const size_t i = static_cast<size_t>(k) * N + static_cast<size_t>(y) * nx_ + x;
                  phase_[i] = static_cast<float>(phase_[i] * wgt);
                  if (!atten_.empty())
                     atten_[i] = static_cast<float>(std::pow(static_cast<double>(atten_[i]), wgt));
               }
            }
         }
   }
   return true;
}

} // namespace sim
