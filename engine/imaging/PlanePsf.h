// SPDX-License-Identifier: BSD-3-Clause
// The emission PSF on a density grid's pitch, as planes over defocus: a Gaussian, or the diffraction kernel stack resampled.

#pragma once

#include "imaging/PsfKernelCache.h"

#include <vector>

namespace sim {

// Width (sigma, um) of the emission PSF -- the image of one dye -- at a
// defocus (um from the focal plane), for the Gaussian PSF model.
double GaussianDefocusSigmaUm(double defocusUm, double lambdaNm, double na, double immersionIndex);

// Emission PSF on the grid's pitch, as a set of planes indexed by an integer
// p at defocus PlaneDefocusUm(p). Dye planes between two PSF planes are
// deposited on both with linear weights (= convolving with a linearly
// z-blended PSF).
class PlanePsf
{
public:
   virtual ~PlanePsf() = default;
   virtual double PlaneCoord(double defocusUm) const = 0; // continuous plane index
   virtual int MinPlane() const = 0;
   virtual int MaxPlane() const = 0;
   // Natural kernel radius (grid cells) covering planes [pLo, pHi].
   virtual int Radius(int pLo, int pHi) const = 0;
   // (2R+1)^2 kernel of plane p, row-major, centred on cell (R, R).
   virtual void Kernel(int p, int R, std::vector<float>& out) const = 0;
};

// Gaussian of GaussianDefocusSigmaUm, planes every stepUm of defocus
// (unbounded), normalised to sum 1.
class GaussianPlanePsf : public PlanePsf
{
public:
   GaussianPlanePsf(double pitchUm, double lambdaNm, double na, double immersionIndex, double stepUm = 0.1);
   double PlaneCoord(double defocusUm) const override { return defocusUm / step_; }
   int MinPlane() const override { return -1000000; }
   int MaxPlane() const override { return 1000000; }
   int Radius(int pLo, int pHi) const override;
   void Kernel(int p, int R, std::vector<float>& out) const override;

private:
   double Sigma(int p) const;
   double pitch_, lambdaNm_, na_, n_, step_;
};

// The diffraction kernel planes (PsfKernelCache), resampled to the grid pitch:
// each grid cell is the sum of its (os/upscale)^2 oversampled cells, placed
// exactly as SplatPsfKernel centres them (Nearest). Planes are the cache's
// own z planes; not renormalised (as the SR splat).
class KernelPlanePsf : public PlanePsf
{
public:
   // upscale must divide cache.oversampling (see ValidUpscale).
   KernelPlanePsf(const PsfKernelCache& cache, int upscale);
   // The largest divisor of oversampling that is <= requested (>= 1).
   static int ValidUpscale(int oversampling, int requested);
   double PlaneCoord(double defocusUm) const override;
   int MinPlane() const override { return 0; }
   int MaxPlane() const override;
   int Radius(int pLo, int pHi) const override;
   void Kernel(int p, int R, std::vector<float>& out) const override;

private:
   PsfKernelCache c_; // a copy: the arrays are shared, so this keeps the stack alive
   int r_; // oversampled cells per grid cell
   int s0_; // first oversampled index of grid cell 0
};

} // namespace sim
