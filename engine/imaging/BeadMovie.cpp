// SPDX-License-Identifier: BSD-3-Clause
// The beads' photons of a frame (BeadMovie.h). (Was in Fiducials.cpp until 2026-12-09.)
#include "imaging/BeadMovie.h"

#include "base/Parallel.h"
#include "imaging/KernelBoxPart.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace sim {

namespace {

constexpr double kPiF = 3.141592653589793;

// A photon-conserving 2D Gaussian of any sign into the rows [rowLo, rowHi) (JS renderGaussian; RenderGaussianPSF takes
// only positive photons). Separable: one exp per column and per row (a far-defocus blur spans the frame: an exp per
// pixel took the viewer's bead layer to ~110 ms a frame).
void GaussianSigned(std::vector<float>& img, unsigned W, int rowLo, int rowHi, double xPx, double yPx, double sigmaPx,
                    double photons)
{
   if (photons == 0.0 || !(sigmaPx > 0.0))
      return;
   const int rad = static_cast<int>(std::ceil(3.0 * sigmaPx));
   const int cx = static_cast<int>(std::lround(xPx)), cy = static_cast<int>(std::lround(yPx));
   const double amplitude = photons / (2.0 * kPiF * sigmaPx * sigmaPx), twoSigmaSq = 2.0 * sigmaPx * sigmaPx;
   const int yLo = std::max(rowLo, cy - rad), yHi = std::min(rowHi - 1, cy + rad);
   const int xLo = std::max(0, cx - rad), xHi = std::min(static_cast<int>(W) - 1, cx + rad);
   if (xHi < xLo || yHi < yLo)
      return;
   thread_local std::vector<double> ex;
   ex.resize(static_cast<size_t>(xHi - xLo + 1));
   for (int px = xLo; px <= xHi; ++px)
   {
      const double ddx = px - xPx;
      ex[static_cast<size_t>(px - xLo)] = std::exp(-(ddx * ddx) / twoSigmaSq);
   }
   for (int py = yLo; py <= yHi; ++py)
   {
      const double ddy = py - yPx, wy = amplitude * std::exp(-(ddy * ddy) / twoSigmaSq);
      float* row = img.data() + static_cast<size_t>(py) * W + xLo;
      const double* e = ex.data();
      for (int i = 0, n = xHi - xLo + 1; i < n; ++i)
         row[i] += static_cast<float>(wy * e[i]);
   }
}

double MeanPhotonsOf(double ratePerSec, double lambda, double t0, double t1)
{
   return lambda > 0 ? ratePerSec * (std::exp(-lambda * t0) - std::exp(-lambda * t1)) / lambda
                     : ratePerSec * (t1 - t0);
}

} // namespace

namespace {

// One bead into img's rows [r0, r1) with `photons` at the focus zf and drift (dx, dy) px (JS splatFiducial).
void SplatFiducial(std::vector<float>& img, unsigned W, unsigned H, int r0, int r1, const FiducialMovieComponent& F,
                   const FiducialBeadSite& e, double zf, double pixelNm, double photons, double dx, double dy)
{
   const double xPx = e.xUm * 1000.0 / pixelNm + dx, yPx = e.yUm * 1000.0 / pixelNm + dy;
   if (!F.B)
   {
      // The Gaussian PSF: the sphere's projection adds r^2 / 5 to the variance per axis.
      const double rPx = e.d / 2.0 / pixelNm;
      GaussianSigned(img, W, r0, r1, xPx, yPx, std::sqrt(F.sigmaPx * F.sigmaPx + rPx * rPx / 5.0), photons);
      return;
   }
   // Off the kernel's z span (half-width edgeUm): the growing Gaussian, faded in over its last kBeadFarFadeUm, or
   // nothing (fid-far-defocus off).
   const double dz = e.zNm / 1000.0 - zf, adz = std::fabs(dz);
   const double edgeUm = (F.kernel.nz - 1) / 2.0 * F.kernel.zStepNm / 1000.0, sigmaPerUm = F.farSigmaPxPerUm[dz > 0];
   if (F.kernel.nz > 1 && adz > edgeUm && !(sigmaPerUm > 0))
      return;
   const double w = F.kernel.nz > 1 && sigmaPerUm > 0
                       ? std::min(1.0, std::max(0.0, (adz - (edgeUm - kBeadFarFadeUm)) / kBeadFarFadeUm))
                       : 0.0;
   if (w < 1.0)
      F.B->Splat(img, W, H, F.kernel.NearestZIndex(dz), e.d, xPx, yPx, photons * (1.0 - w), F.halo.get(), r0, r1);
   if (w > 0.0)
      GaussianSigned(img, W, r0, r1, xPx, yPx, adz * sigmaPerUm, photons * w);
}

// The beads of F into img with photons(e) each (0: skipped), in bands of rows on all cores: every pixel adds the beads
// in their order, as one pass over the whole image would (a bright bead's halo reaches over the whole frame).
template <class PhotonsOf>
void SplatFiducials(std::vector<float>& img, unsigned W, unsigned H, const FiducialMovieComponent& F, double zf,
                    double pixelNm, double dx, double dy, PhotonsOf photonsOf)
{
   std::vector<double> w(F.beads.size());
   for (size_t i = 0; i < F.beads.size(); ++i)
      w[i] = photonsOf(F.beads[i]);
   const unsigned bands = std::max(1u, std::min(H, 64u));
   ParallelFor(bands, [&](unsigned b) {
      const int r0 = static_cast<int>(static_cast<unsigned long long>(H) * b / bands);
      const int r1 = static_cast<int>(static_cast<unsigned long long>(H) * (b + 1) / bands);
      for (size_t i = 0; i < F.beads.size(); ++i)
         if (w[i] != 0.0)
            SplatFiducial(img, W, H, r0, r1, F, F.beads[i], zf, pixelNm, w[i], dx, dy);
   });
}

} // namespace

void RenderFiducials(std::vector<float>& img, unsigned W, unsigned H, FiducialMovie& FM, long f, double zf,
                     double pixelNm, bool staticFocus, double dx, double dy)
{
   const double exp = FM.expSec, tm = (FM.N - 1) * exp / 2;
   if (FM.frameScale)
      staticFocus = false;   // (a per-frame light: no Taylor images)
   for (FiducialMovieComponent& F : FM.comps)
   {
      if (staticFocus && F.taylorState < 0)
      {
         double lMax = 0.0;
         for (const FiducialBeadSite& e : F.beads)
            lMax = std::max(lMax, e.lambda);
         const double x = lMax * tm;
         int D = 0;
         double rem = x;   // x^(D+1) / (D+1)!
         while (rem > kFiducialTaylorTol && D < kFiducialTaylorMaxOrder)
         {
            D++;
            rem *= x / (D + 1);
         }
         F.taylorState = rem > kFiducialTaylorTol ? 0 : 1;
         F.taylorZ = zf;
         for (int k = 0; F.taylorState == 1 && k <= D; k++)
         {
            std::vector<float> image(static_cast<size_t>(W) * H, 0.0f);
            SplatFiducials(image, W, H, F, zf, pixelNm, 0.0, 0.0, [&](const FiducialBeadSite& e) {
               // rate x e^-L (t0 + tm) x the frame integral's factor (1 - e^-L exp) / L, x (-L)^k.
               const double q = e.lambda > 0 ? (1.0 - std::exp(-e.lambda * exp)) / e.lambda : exp;
               return e.rate * std::exp(-e.lambda * (e.t0Sec + tm)) * q * std::pow(-e.lambda, static_cast<double>(k));
            });
            F.taylor.push_back(std::move(image));
         }
      }
      if (staticFocus && F.taylorState == 1 && zf == F.taylorZ)
      {
         const double u = f * exp - tm;
         double c = 1.0;
         for (size_t k = 0; k < F.taylor.size(); k++)
         {
            if (k > 0)
               c = c * u / static_cast<double>(k);
            const float mc = static_cast<float>(c);
            const std::vector<float>& image = F.taylor[k];
            for (size_t i = 0; i < img.size(); i++)
               if (image[i] != 0)
                  img[i] += static_cast<float>(static_cast<double>(mc) * image[i]);
         }
         continue;
      }
      SplatFiducials(img, W, H, F, zf, pixelNm, dx, dy, [&](const FiducialBeadSite& e) {
         const double tf = e.t0Sec + f * exp;
         const double v = MeanPhotonsOf(e.rate, e.lambda, tf, tf + exp);
         return FM.frameScale ? v * FM.frameScale(f, F, e) : v;
      });
   }
}

double FiducialBeadCore(const FiducialMovieComponent& F, const FiducialBeadSite& e, double zf, double pixelNm, double dx,
                        double dy, unsigned W, unsigned H, double half)
{
   // As SplatFiducial draws it: the Gaussian PSF with the sphere's r^2 / 5; else the kernel, blended into the growing
   // Gaussian beyond its z span.
   const double xPx = e.xUm * 1000.0 / pixelNm + dx, yPx = e.yUm * 1000.0 / pixelNm + dy;
   if (!F.B)
   {
      const double rPx = e.d / 2.0 / pixelNm;
      return GaussianBoxPart(std::sqrt(F.sigmaPx * F.sigmaPx + rPx * rPx / 5.0), W, H, xPx, yPx, half);
   }
   const double dz = e.zNm / 1000.0 - zf, adz = std::fabs(dz);
   const double edgeUm = (F.kernel.nz - 1) / 2.0 * F.kernel.zStepNm / 1000.0, sigmaPerUm = F.farSigmaPxPerUm[dz > 0];
   if (F.kernel.nz > 1 && adz > edgeUm && !(sigmaPerUm > 0))
      return 0.0;
   const double w = F.kernel.nz > 1 && sigmaPerUm > 0
                       ? std::min(1.0, std::max(0.0, (adz - (edgeUm - kBeadFarFadeUm)) / kBeadFarFadeUm))
                       : 0.0;
   double part = 0.0;
   if (w < 1.0)
      part += (1.0 - w) * F.B->BoxPart(W, H, F.kernel.NearestZIndex(dz), e.d, xPx, yPx, half, F.halo.get());
   if (w > 0.0)
      part += w * GaussianBoxPart(adz * sigmaPerUm, W, H, xPx, yPx, half);
   return part;
}

double FiducialBeadPhotons(const FiducialMovie& FM, const FiducialMovieComponent& F, const FiducialBeadSite& e, long f)
{
   const double tf = e.t0Sec + f * FM.expSec;
   const double v = MeanPhotonsOf(e.rate, e.lambda, tf, tf + FM.expSec);
   return FM.frameScale ? v * FM.frameScale(f, F, e) : v;
}

void SplatFiducialBead(std::vector<float>& img, unsigned W, unsigned H, const FiducialMovieComponent& F,
                       const FiducialBeadSite& e, double zf, double pixelNm, double photons, double dx, double dy)
{
   SplatFiducial(img, W, H, 0, static_cast<int>(H), F, e, zf, pixelNm, photons, dx, dy);
}

} // namespace sim
