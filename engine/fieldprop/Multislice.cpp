// SPDX-License-Identifier: BSD-3-Clause
// The multislice propagation (Multislice.h): the grid's FFTs, the band and kz, the slice step and transmittances, the exit spectra.

#include "fieldprop/Multislice.h"

#include "base/Parallel.h"

#include <algorithm>
#include <cmath>

namespace sim {

namespace {

const double kPi = 3.14159265358979323846;
// Exit spectra kept per scene; above this they are recomputed per focus.
constexpr double kExitCacheBytes = 768e6;
// Slice transmittances kept per scene; above this they are made per source.
constexpr double kTransCacheBytes = 512e6;

// Signed frequency index of FFT bin i of n.
inline int Freq(unsigned i, unsigned n) { return i <= n / 2 ? static_cast<int>(i) : static_cast<int>(i) - static_cast<int>(n); }

} // namespace

// Rows [row0, row1): 1D FFTs along x, 16 rows at a time in a small
// interleaved buffer (cache resident).
void Multislice::FftRows(cfloat* a, std::vector<cfloat>& work, unsigned row0, unsigned row1, bool conjIn,
                               float outScale, bool conjOut) const
{
   constexpr unsigned B = 16;
   const unsigned nx = nx_;
   work.resize(2 * static_cast<size_t>(std::max(nx_, ny_)) * B);
   cfloat* buf = work.data();
   cfloat* tmp = buf + static_cast<size_t>(std::max(nx_, ny_)) * B;
   for (unsigned r0 = row0; r0 < row1; r0 += B)
   {
      const unsigned rb = std::min(B, row1 - r0);
      for (unsigned b = 0; b < B; ++b)
      {
         if (b >= rb)
         {
            for (unsigned x = 0; x < nx; ++x)
               buf[static_cast<size_t>(x) * B + b] = cfloat(0.0f, 0.0f);
            continue;
         }
         const cfloat* row = a + static_cast<size_t>(r0 + b) * nx;
         if (conjIn)
            for (unsigned x = 0; x < nx; ++x)
               buf[static_cast<size_t>(x) * B + b] = std::conj(row[x]);
         else
            for (unsigned x = 0; x < nx; ++x)
               buf[static_cast<size_t>(x) * B + b] = row[x];
      }
      const cfloat* r = planX_.Forward(buf, tmp, B);
      for (unsigned b = 0; b < rb; ++b)
      {
         cfloat* row = a + static_cast<size_t>(r0 + b) * nx;
         for (unsigned x = 0; x < nx; ++x)
         {
            const cfloat v = r[static_cast<size_t>(x) * B + b];
            row[x] = (conjOut ? std::conj(v) : v) * outScale;
         }
      }
   }
}

// The listed columns: 1D FFTs along y, 16 columns at a time.
void Multislice::FftCols(cfloat* a, std::vector<cfloat>& work, const std::vector<unsigned>& cols, bool conjIn,
                               bool conjOut) const
{
   constexpr unsigned B = 16;
   const unsigned nx = nx_, ny = ny_;
   work.resize(2 * static_cast<size_t>(std::max(nx_, ny_)) * B);
   cfloat* buf = work.data();
   cfloat* tmp = buf + static_cast<size_t>(std::max(nx_, ny_)) * B;
   const unsigned nc = static_cast<unsigned>(cols.size());
   for (unsigned c0 = 0; c0 < nc; c0 += B)
   {
      const unsigned cb = std::min(B, nc - c0);
      const unsigned* cl = &cols[c0];
      for (unsigned y = 0; y < ny; ++y)
      {
         const cfloat* row = a + static_cast<size_t>(y) * nx;
         cfloat* d = buf + static_cast<size_t>(y) * B;
         for (unsigned b = 0; b < cb; ++b)
            d[b] = conjIn ? std::conj(row[cl[b]]) : row[cl[b]];
         for (unsigned b = cb; b < B; ++b)
            d[b] = cfloat(0.0f, 0.0f);
      }
      const cfloat* r = planY_.Forward(buf, tmp, B);
      for (unsigned y = 0; y < ny; ++y)
      {
         cfloat* row = a + static_cast<size_t>(y) * nx;
         const cfloat* sv = r + static_cast<size_t>(y) * B;
         for (unsigned b = 0; b < cb; ++b)
            row[cl[b]] = conjOut ? std::conj(sv[b]) : sv[b];
      }
   }
}

void Multislice::FftForward(cfloat* a, std::vector<cfloat>& work, bool band) const
{
   FftRows(a, work, 0, ny_, false, 1.0f, false);
   FftCols(a, work, band ? bandCols_ : allCols_, false, false);
}

// Inverse = conj(F(conj(X))) / N; the input is zero outside the band columns.
void Multislice::FftInverse(cfloat* a, std::vector<cfloat>& work, unsigned row0, unsigned row1,
                                  const std::vector<unsigned>* cols) const
{
   FftCols(a, work, cols ? *cols : bandCols_, true, false);
   FftRows(a, work, row0, row1, false, 1.0f / (static_cast<float>(nx_) * static_cast<float>(ny_)), true);
}

void Multislice::Setup(unsigned nx, unsigned ny, double pitchUm, double k0, double nMedium)
{
   nx_ = nx;
   ny_ = ny;
   pitch_ = pitchUm;
   planX_ = FftPlan1d(nx_);
   planY_ = FftPlan1d(ny_);
   const size_t N = static_cast<size_t>(nx_) * ny_;
   const double Lx = nx_ * pitch_, Ly = ny_ * pitch_;

   // FFT column sets: all, and the propagating band |kx| < k0 n_medium.
   allCols_.resize(nx_);
   bandCols_.clear();
   for (unsigned ix = 0; ix < nx_; ++ix)
   {
      allCols_[ix] = ix;
      if (std::fabs(2 * kPi * Freq(ix, nx_) / Lx) < k0 * nMedium)
         bandCols_.push_back(ix);
   }

   // The medium's kz (rows in parallel: per element).
   kz_.assign(N, -1.0f);
   const double kMed = k0 * nMedium;
   ParallelFor(ny_, [&](unsigned iy) {
      for (unsigned ix = 0; ix < nx_; ++ix)
      {
         const double kx = 2 * kPi * Freq(ix, nx_) / Lx, ky = 2 * kPi * Freq(iy, ny_) / Ly;
         const double kr2 = kx * kx + ky * ky;
         const size_t i = static_cast<size_t>(iy) * nx_ + ix;
         if (kr2 < kMed * kMed)
            kz_[i] = static_cast<float>(std::sqrt(kMed * kMed - kr2));
      }
   });
}

void Multislice::SetObject(const IndexVolume& vol, std::vector<CondenserSource> sources, bool deferSources)
{
   const size_t N = static_cast<size_t>(nx_) * ny_;
   src_ = std::move(sources);
   slices_ = vol.slices;
   dz_ = vol.dzUm;
   const std::vector<float>& phase_ = vol.phase;
   const std::vector<float>& atten_ = vol.atten;

   // Thin object: one transmittance spectrum that every source shifts.
   thinSpec_.clear();
   exit_.clear();
   prop_.clear();
   trans_.clear();
   if (slices_ == 1)
   {
      thinSpec_.resize(N);
      for (size_t i = 0; i < N; ++i)
      {
         const float a = atten_.empty() ? 1.0f : atten_[i];
         thinSpec_[i] = std::polar(a, phase_[i]);
      }
      std::vector<cfloat> work;
      FftForward(thinSpec_.data(), work, false);
   }
   else
   {
      // Shared by every source: the slice step and the slice transmittances
      // (per element; rows in parallel).
      prop_.resize(N);
      ParallelFor(ny_, [&](unsigned y) {
         for (size_t i = static_cast<size_t>(y) * nx_; i < static_cast<size_t>(y + 1) * nx_; ++i)
            prop_[i] = kz_[i] >= 0 ? std::polar(1.0f, static_cast<float>(kz_[i] * dz_)) : cfloat(0, 0);
      });
      trans_.clear();
      if (static_cast<double>(N) * slices_ * sizeof(cfloat) <= kTransCacheBytes)
      {
         trans_.resize(N * slices_);
         ParallelFor(static_cast<unsigned>(slices_) * ny_, [&](unsigned r) {
            for (size_t i = static_cast<size_t>(r) * nx_; i < static_cast<size_t>(r + 1) * nx_; ++i)
               trans_[i] = std::polar(atten_.empty() ? 1.0f : atten_[i], phase_[i]);
         });
      }
   }
   if (slices_ > 1 && static_cast<double>(src_.size()) * N * sizeof(cfloat) <= kExitCacheBytes)
   {
      exit_.assign(src_.size(), std::vector<cfloat>());
      if (!deferSources)
         EnsureExitFields(vol);
   }
}

void Multislice::EnsureExitFields(const IndexVolume& vol)
{
   if (slices_ == 1 || exit_.size() != src_.size())
      return;
   ParallelFor(static_cast<unsigned>(src_.size()), [&](unsigned s) {
      if (exit_[s].empty())
      {
         std::vector<cfloat> work;
         ExitField(vol, src_[s], exit_[s], work);
      }
   });
}

void Multislice::EnsureExitField(const IndexVolume& vol, int s)
{
   if (slices_ > 1 && exit_.size() == src_.size() && exit_[static_cast<size_t>(s)].empty())
   {
      std::vector<cfloat> work;
      ExitField(vol, src_[static_cast<size_t>(s)], exit_[static_cast<size_t>(s)], work);
   }
}

// Propagates source s's plane wave down through the slices (top first):
// screen, then dz to the next screen. Leaves the spectrum just below the
// lowest screen (its mid-plane) in u.
void Multislice::ExitField(const IndexVolume& vol, const CondenserSource& s, std::vector<cfloat>& u,
                           std::vector<cfloat>& work) const
{
   const std::vector<float>& phase_ = vol.phase;
   const std::vector<float>& atten_ = vol.atten;
   const size_t N = static_cast<size_t>(nx_) * ny_;
   u.resize(N);
   // The tilted plane wave, separable in x and y.
   std::vector<cfloat> ex(nx_);
   for (unsigned x = 0; x < nx_; ++x)
      ex[x] = std::polar(1.0f, static_cast<float>(2 * kPi * static_cast<double>(s.mx) * x / nx_));
   for (unsigned y = 0; y < ny_; ++y)
   {
      const cfloat ey = std::polar(1.0f, static_cast<float>(2 * kPi * static_cast<double>(s.my) * y / ny_));
      cfloat* row = &u[static_cast<size_t>(y) * nx_];
      for (unsigned x = 0; x < nx_; ++x)
         row[x] = ex[x] * ey;
   }
   for (int k = slices_ - 1; k >= 0; --k)
   {
      if (!trans_.empty())
         MulInPlace(u.data(), &trans_[static_cast<size_t>(k) * N], N);
      else
      {
         const float* ph = &phase_[static_cast<size_t>(k) * N];
         const float* at = atten_.empty() ? nullptr : &atten_[static_cast<size_t>(k) * N];
         for (size_t i = 0; i < N; ++i)
            u[i] *= std::polar(at ? at[i] : 1.0f, ph[i]);
      }
      // Only the propagating band is needed: prop_ (and later the pupil)
      // is zero elsewhere.
      FftForward(u.data(), work, true);
      if (k == 0)
         break;
      MulInPlace(u.data(), prop_.data(), N);
      FftInverse(u.data(), work, 0, ny_);
   }
}

void Multislice::ExitSpectrum(const IndexVolume& vol, int s, std::vector<cfloat>& u, std::vector<cfloat>& work) const
{
   const size_t N = static_cast<size_t>(nx_) * ny_;
   const CondenserSource& sp = src_[s];
   if (slices_ == 1)
   {
      // E(k) = T(k - k_s): a circular shift of the transmittance spectrum
      // (the shifted column index tabulated once per source).
      u.resize(N);
      std::vector<unsigned> sxs(nx_);
      for (unsigned x = 0; x < nx_; ++x)
         sxs[x] = static_cast<unsigned>(((static_cast<int>(x) - sp.mx) % static_cast<int>(nx_) + static_cast<int>(nx_)) % static_cast<int>(nx_));
      for (unsigned y = 0; y < ny_; ++y)
      {
         const unsigned sy = static_cast<unsigned>(((static_cast<int>(y) - sp.my) % static_cast<int>(ny_) + static_cast<int>(ny_)) % static_cast<int>(ny_));
         const cfloat* src = &thinSpec_[static_cast<size_t>(sy) * nx_];
         cfloat* dst = &u[static_cast<size_t>(y) * nx_];
         for (unsigned x = 0; x < nx_; ++x)
            dst[x] = src[sxs[x]];
      }
   }
   else if (!exit_.empty() && !exit_[s].empty())
      u = exit_[s];
   else
      ExitField(vol, sp, u, work);
}

} // namespace sim
