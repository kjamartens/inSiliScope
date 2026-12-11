// SPDX-License-Identifier: BSD-3-Clause
// The field propagation's stage interface: the exit fields of a sample, one spectrum per condenser source, on their grid.
// (2026-12-11, the engine as libraries, phase 5c: what image formation reads of a Multislice and the index volume it
// was given; every call forwards inline.)
#pragma once

#include "fieldprop/Multislice.h"
#include "sample/IndexVolume.h"

#include <vector>

namespace sim {
namespace fieldprop {

class ExitFields
{
public:
   // ms with the object vol set (Multislice::SetObject; the deferred sources made: EnsureExitFields / EnsureExitField).
   ExitFields(const Multislice& ms, const IndexVolume& vol) : ms_(&ms), vol_(&vol) {}
   // The grid (periodic) and its medium's axial wavenumber per k (< 0: evanescent).
   unsigned Nx() const { return ms_->Nx(); }
   unsigned Ny() const { return ms_->Ny(); }
   double LxUm() const { return ms_->LxUm(); }
   double LyUm() const { return ms_->LyUm(); }
   const std::vector<float>& Kz() const { return ms_->Kz(); }
   int Sources() const { return ms_->Sources(); }
   // Source s's exit spectrum (Multislice::ExitSpectrum).
   void Spectrum(int s, std::vector<cfloat>& u, std::vector<cfloat>& work) const
   {
      ms_->ExitSpectrum(*vol_, s, u, work);
   }
   // The grid's inverse FFT of rows row0 .. row1 - 1 (Multislice::FftInverse).
   void FftInverse(cfloat* a, std::vector<cfloat>& work, unsigned row0, unsigned row1,
                   const std::vector<unsigned>* cols = nullptr) const
   {
      ms_->FftInverse(a, work, row0, row1, cols);
   }

private:
   const Multislice* ms_;
   const IndexVolume* vol_;
};

} // namespace fieldprop
} // namespace sim
