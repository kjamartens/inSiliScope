// SPDX-License-Identifier: BSD-3-Clause
// Multislice propagation of the condenser's plane waves through the sample's index screens: the exit spectrum per source (spec/BRIGHTFIELD.md).
//
// Each source's tilted plane wave goes down through the slices (screen, then an angular-spectrum step to the next);
// a thin object (one screen) is one transmittance spectrum that every source shifts. The exit spectra are kept while
// they fit, so a focus change is one inverse FFT per source. Was part of BrightfieldScene until 2026-12-10.

#pragma once

#include "base/Fft2d.h"
#include "lightfield/Condenser.h"
#include "sample/IndexVolume.h"

#include <cstddef>
#include <vector>

namespace sim {

// u[i] *= m[i] with std::complex's operations written out (ar*br - ai*bi,
// ar*bi + ai*br): the same bits for finite values, and a plain loop the
// compiler vectorises (libstdc++/libc++ route operator* through __mulsc3).
inline void MulInPlace(cfloat* u, const cfloat* m, size_t n)
{
   for (size_t i = 0; i < n; ++i)
   {
      const float ar = u[i].real(), ai = u[i].imag(), br = m[i].real(), bi = m[i].imag();
      u[i] = cfloat(ar * br - ai * bi, ar * bi + ai * br);
   }
}

class Multislice
{
public:
   // The grid (nx x ny cells of pitchUm, periodic), its FFTs, the columns of the propagating band and the medium's
   // axial wavenumber (k0 = 2 pi / lambda, rad per um).
   void Setup(unsigned nx, unsigned ny, double pitchUm, double k0, double nMedium);
   // The object and the sources: the thin spectrum, or the slice step, the slice transmittances and the exit spectra
   // (deferSources: empty slots, filled by EnsureExitFields / EnsureExitField). vol must be the one given to the
   // later calls.
   void SetObject(const IndexVolume& vol, std::vector<CondenserSource> sources, bool deferSources);
   // The deferred per-source propagation (parallel over the sources).
   void EnsureExitFields(const IndexVolume& vol);
   // Source s's alone, when the exit spectra are kept.
   void EnsureExitField(const IndexVolume& vol, int s);
   // Source s's spectrum just below the lowest screen: the thin spectrum shifted, the kept exit spectrum, or the
   // propagation now.
   void ExitSpectrum(const IndexVolume& vol, int s, std::vector<cfloat>& u, std::vector<cfloat>& work) const;

   // 2D complex FFTs, cache-blocked (16 rows / columns at a time). The
   // propagating field lives in |k| < k0 n_medium: `band` transforms only the
   // columns that can hold it (the forward transform leaves the others
   // undefined; the inverse expects them zero). The inverse writes rows
   // [row0, row1) only (the rest undefined), normalised.
   void FftForward(cfloat* a, std::vector<cfloat>& work, bool band) const;
   // cols: the columns that can be nonzero (default: the band).
   void FftInverse(cfloat* a, std::vector<cfloat>& work, unsigned row0, unsigned row1,
                   const std::vector<unsigned>* cols = nullptr) const;

   unsigned Nx() const { return nx_; }
   unsigned Ny() const { return ny_; }
   double LxUm() const { return nx_ * pitch_; }
   double LyUm() const { return ny_ * pitch_; }
   // Axial wavenumber in the medium per k (< 0: evanescent).
   const std::vector<float>& Kz() const { return kz_; }
   int Sources() const { return static_cast<int>(src_.size()); }
   int Slices() const { return slices_; }

private:
   void FftRows(cfloat* a, std::vector<cfloat>& work, unsigned row0, unsigned row1, bool conjIn, float outScale,
                bool conjOut) const;
   void FftCols(cfloat* a, std::vector<cfloat>& work, const std::vector<unsigned>& cols, bool conjIn,
                bool conjOut) const;
   void ExitField(const IndexVolume& vol, const CondenserSource& s, std::vector<cfloat>& u,
                  std::vector<cfloat>& work) const;

   unsigned nx_ = 0, ny_ = 0;
   double pitch_ = 0.1, dz_ = 0.0;
   int slices_ = 1;
   FftPlan1d planX_, planY_;
   std::vector<CondenserSource> src_;
   std::vector<float> kz_;            // axial wavenumber in the medium (< 0: evanescent)
   std::vector<cfloat> prop_;         // one slice step dz: exp(i kz dz), 0 where evanescent
   std::vector<cfloat> trans_;        // per slice transmittance exp(i phase) * amplitude (empty: on the fly)
   std::vector<unsigned> allCols_, bandCols_; // FFT columns: all, and those with |kx| < k0 n_medium
   std::vector<cfloat> thinSpec_;     // one slice: the transmittance spectrum (every source shifts it)
   std::vector<std::vector<cfloat>> exit_; // multislice: per source exit spectrum (empty: recompute)
};

} // namespace sim
