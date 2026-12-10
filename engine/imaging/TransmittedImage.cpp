// SPDX-License-Identifier: BSD-3-Clause
// The transmitted-light image (TransmittedImage.h): the detection pupil, the defocus, each source's image and their mean.

#include "imaging/TransmittedImage.h"

#include "base/Parallel.h"
#include "imaging/ZernikePsf.h"

#include <atomic>
#include <cmath>

namespace sim {

namespace {

const double kPi = 3.14159265358979323846;

// Signed frequency index of FFT bin i of n.
inline int Freq(unsigned i, unsigned n) { return i <= n / 2 ? static_cast<int>(i) : static_cast<int>(i) - static_cast<int>(n); }

} // namespace

void TransmittedImage::Setup(const Multislice& ms, double k0, double na, const ZernikeCoefficients& zernike,
                             unsigned width, unsigned height, unsigned up, unsigned marginCells)
{
   width_ = width;
   height_ = height;
   up_ = up;
   margin_ = marginCells;
   const unsigned nx_ = ms.Nx(), ny_ = ms.Ny();
   const size_t N = static_cast<size_t>(nx_) * ny_;
   const double Lx = ms.LxUm(), Ly = ms.LyUm();
   const std::vector<float>& kz_ = ms.Kz();

   // Detection pupil (rows in parallel: per element).
   pupil_.assign(N, cfloat(0, 0));
   const double kNa = k0 * na;
   const ZernikeModeTable zmodes(zernike);
   ParallelFor(ny_, [&](unsigned iy) {
      for (unsigned ix = 0; ix < nx_; ++ix)
      {
         const double kx = 2 * kPi * Freq(ix, nx_) / Lx, ky = 2 * kPi * Freq(iy, ny_) / Ly;
         const double kr2 = kx * kx + ky * ky;
         const size_t i = static_cast<size_t>(iy) * nx_ + ix;
         const double rho = std::sqrt(kr2) / kNa;
         if (rho <= 1.0 && kz_[i] >= 0)
         {
            const double w = 2 * kPi * zmodes.Waves(rho, std::atan2(ky, kx));
            pupil_[i] = cfloat(static_cast<float>(std::cos(w)), static_cast<float>(std::sin(w)));
         }
      }
   });

   pupilCols_.clear();
   for (unsigned ix = 0; ix < nx_; ++ix)
      for (unsigned iy = 0; iy < ny_; ++iy)
         if (pupil_[static_cast<size_t>(iy) * nx_ + ix] != cfloat(0, 0))
         {
            pupilCols_.push_back(ix);
            break;
         }
}

void TransmittedImage::Defocus(const Multislice& ms, double distanceUm, std::vector<cfloat>& defocus,
                               ParallelPool* pool) const
{
   const unsigned nx_ = ms.Nx(), ny_ = ms.Ny();
   const std::vector<float>& kz_ = ms.Kz();
   const size_t N = static_cast<size_t>(nx_) * ny_;
   const double d = distanceUm;
   defocus.resize(N);
   ParallelForOn(pool, ny_, [&](unsigned y) {
      for (size_t i = static_cast<size_t>(y) * nx_; i < static_cast<size_t>(y + 1) * nx_; ++i)
         defocus[i] = kz_[i] >= 0 ? pupil_[i] * std::polar(1.0f, static_cast<float>(kz_[i] * d)) : cfloat(0, 0);
   });
}

void TransmittedImage::SourceFocalSpectrum(const Multislice& ms, const IndexVolume& vol, int s,
                                           const std::vector<cfloat>& defocus, std::vector<cfloat>& u,
                                           std::vector<cfloat>& work) const
{
   const size_t N = static_cast<size_t>(ms.Nx()) * ms.Ny();
   ms.ExitSpectrum(vol, s, u, work);
   // Pupil and defocus to the focal plane (Image), zero outside the band.
   MulInPlace(u.data(), defocus.data(), N);
}

void TransmittedImage::SourceImage(const Multislice& ms, const IndexVolume& vol, int s,
                                   const std::vector<cfloat>& defocus, std::vector<cfloat>& u,
                                   std::vector<cfloat>& work, float* camOut) const
{
   SourceFocalSpectrum(ms, vol, s, defocus, u, work);
   const unsigned nx_ = ms.Nx();
   const unsigned W = width_, H = height_;
   ms.FftInverse(u.data(), work, margin_, margin_ + H * up_, &pupilCols_);
   const float norm = 1.0f / static_cast<float>(up_ * up_);
   for (unsigned j = 0; j < H; ++j)
      for (unsigned i = 0; i < W; ++i)
      {
         float acc = 0.0f;
         for (unsigned b = 0; b < up_; ++b)
            for (unsigned a = 0; a < up_; ++a)
            {
               const cfloat v = u[static_cast<size_t>(margin_ + j * up_ + b) * nx_ + margin_ + i * up_ + a];
               acc += v.real() * v.real() + v.imag() * v.imag();   // std::norm's operations
            }
         camOut[static_cast<size_t>(j) * W + i] = acc * norm;
      }
}

bool TransmittedImage::ComputeImage(const Multislice& ms, const IndexVolume& vol, double distanceUm,
                                    std::vector<float>& out, const std::function<bool()>& cancel,
                                    ParallelPool* pool) const
{
   const size_t P = static_cast<size_t>(width_) * height_;
   std::vector<cfloat> defocus;
   Defocus(ms, distanceUm, defocus, pool);
   const unsigned S = static_cast<unsigned>(ms.Sources());
   std::vector<float> slots(P * S);
   std::atomic<bool> stopped{false};
   ParallelForOn(pool, S, [&](unsigned s) {
      if (cancel && (stopped.load() || cancel()))
      {
         stopped = true;
         return;
      }
      std::vector<cfloat> u, work;
      SourceImage(ms, vol, static_cast<int>(s), defocus, u, work, &slots[s * P]);
   });
   if (stopped.load())
      return false;
   // SetImageFromSources' sum: the sources in order, then the mean.
   out.assign(P, 0.0f);
   for (size_t s = 0; s < S; ++s)
      for (size_t i = 0; i < P; ++i)
         out[i] += slots[s * P + i];
   const float inv = 1.0f / static_cast<float>(S);
   for (float& v : out)
      v *= inv;
   return true;
}

void TransmittedImage::FineSpectrum(const Multislice& ms, const IndexVolume& vol, double distanceUm,
                                    const RealFft2d& fft, std::vector<cfloat>& spec) const
{
   const unsigned nx_ = ms.Nx(), ny_ = ms.Ny();
   const size_t N = static_cast<size_t>(nx_) * ny_;
   std::vector<cfloat> defocus;
   Defocus(ms, distanceUm, defocus);
   // Sources in blocks (parallel within a block), summed in source order.
   const unsigned S = static_cast<unsigned>(ms.Sources()), B = 8;
   std::vector<float> slots(N * std::min(B, S)), img(N, 0.0f);
   for (unsigned s0 = 0; s0 < S; s0 += B)
   {
      const unsigned nb = std::min(B, S - s0);
      ParallelFor(nb, [&](unsigned k) {
         std::vector<cfloat> u, work;
         SourceFocalSpectrum(ms, vol, static_cast<int>(s0 + k), defocus, u, work);
         ms.FftInverse(u.data(), work, 0, ny_, &pupilCols_);
         float* o = &slots[k * N];
         for (size_t i = 0; i < N; ++i)
            o[i] = u[i].real() * u[i].real() + u[i].imag() * u[i].imag();
      });
      for (unsigned k = 0; k < nb; ++k)
         for (size_t i = 0; i < N; ++i)
            img[i] += slots[k * N + i];
   }
   const float inv = 1.0f / static_cast<float>(S);
   for (float& v : img)
      v *= inv;
   spec.resize(fft.SpecSize());
   fft.Forward(img.data(), nx_, ny_, nx_, spec.data());
}

} // namespace sim
