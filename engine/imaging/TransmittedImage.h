// SPDX-License-Identifier: BSD-3-Clause
// The transmitted-light image: the detection pupil and defocus applied to each condenser source's exit spectrum, the intensities summed on the camera (spec/BRIGHTFIELD.md).
//
// The detection pupil is the objective's aperture with the PSF's Zernike terms; the image is the mean over the
// sources of |field|^2, binned to camera pixels. TransmittedDriftFrames keeps the whole grid's intensity spectra on
// the drift's focus grid, so a drifting sample's frame is a spectrum shifted. Was part of BrightfieldScene until
// 2026-12-10.

#pragma once

#include "base/Fft2d.h"
#include "fieldprop/Multislice.h"
#include "imaging/ImageShift.h"
#include "imaging/ZernikeModes.h"
#include "motion/Drift.h"

#include <algorithm>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace sim {

class ParallelPool;

class TransmittedImage
{
public:
   // The detection pupil (aperture NA `na` + aberration, per k of ms's grid; k0 = 2 pi / lambda, rad per um) and the
   // camera: width x height pixels of `up` cells each, `marginCells` in from the grid's corner.
   void Setup(const Multislice& ms, double k0, double na, const ZernikeCoefficients& zernike, unsigned width,
              unsigned height, unsigned up, unsigned marginCells);
   // Pupil x the propagation over distanceUm (from the lowest screen down to the focal plane: its height - the
   // focus), per k. Shared by every source.
   void Defocus(const Multislice& ms, double distanceUm, std::vector<cfloat>& defocus,
                ParallelPool* pool = nullptr) const;
   // Source s's field spectrum at the focal plane (pupil and defocus applied).
   void SourceFocalSpectrum(const Multislice& ms, const IndexVolume& vol, int s, const std::vector<cfloat>& defocus,
                            std::vector<cfloat>& u, std::vector<cfloat>& work) const;
   // Source s's transmitted intensity per camera pixel.
   void SourceImage(const Multislice& ms, const IndexVolume& vol, int s, const std::vector<cfloat>& defocus,
                    std::vector<cfloat>& u, std::vector<cfloat>& work, float* camOut) const;
   // Transmitted intensity per camera pixel (1 = the empty field): the sources in order, then the mean. Touches
   // nothing, so several threads may call it at once. cancel() is asked before each source, on any thread (true: the
   // image is dropped, false returned). pool: the threads to use (nullptr: the shared ParallelFor pool).
   bool ComputeImage(const Multislice& ms, const IndexVolume& vol, double distanceUm, std::vector<float>& out,
                     const std::function<bool()>& cancel = nullptr, ParallelPool* pool = nullptr) const;
   // The transmitted intensity on the whole grid (margins included; mean of the sources, summed in source order),
   // as its spectrum (fft's layout; fft of the grid's size).
   void FineSpectrum(const Multislice& ms, const IndexVolume& vol, double distanceUm, const RealFft2d& fft,
                     std::vector<cfloat>& spec) const;

private:
   unsigned width_ = 0, height_ = 0, up_ = 1, margin_ = 0;
   std::vector<cfloat> pupil_;        // detection pupil (aperture + aberration), per k
   // The columns the pupil leaves nonzero (|kx| <= k0 NA): the final inverse
   // FFTs (after the pupil) transform only these.
   std::vector<unsigned> pupilCols_;
};

// The frames of a drifting sample (Drift.h): the scene's fine spectra on the drift's focus grid around each base
// focus (made when first needed, remade whenever the scene changes), each frame the two nearest interpolated and
// shifted by the drift's xy (ShiftedCamera). Scene: BrightfieldScene (Version, FineSpectrum, Spec, Upscale,
// MarginCells, PitchUm, FineFft).
class TransmittedDriftFrames
{
public:
   void Begin(const DriftBounds& b, const std::vector<double>& baseFocusUm)
   {
      grid_ = DriftFocusGrid::For(b);
      base_ = baseFocusUm;
      spec_.assign(base_.size() * static_cast<size_t>(grid_.n), std::vector<cfloat>());
      version_ = 0;
   }
   // Every focus of base's grid (a movie that will draw them all).
   template <class Scene> bool Refresh(Scene& scene, size_t base, std::string& err)
   {
      if (version_ != scene.Version())
      {
         for (auto& s : spec_)
            s.clear();
         version_ = scene.Version();
      }
      if (base >= base_.size())
         return false;
      // The sample sits dz higher: the focal plane is dz lower in it.
      for (int k = 0; k < grid_.n; ++k)
      {
         std::vector<cfloat>& s = spec_[base * static_cast<size_t>(grid_.n) + static_cast<size_t>(k)];
         if (s.empty() && !scene.FineSpectrum(base_[base] - grid_.DzNm(k) / 1000.0, s, err))
            return false;
      }
      return true;
   }
   // The two foci a frame at dzNm reads (live: one frame at a time).
   template <class Scene> bool Ensure(Scene& scene, size_t base, double dzNm, std::string& err)
   {
      if (version_ != scene.Version())
      {
         for (auto& s : spec_)
            s.clear();
         version_ = scene.Version();
      }
      if (base >= base_.size())
         return false;
      int k = 0;
      double w = 0.0;
      grid_.Weights(dzNm, k, w);
      for (int j = k; j <= std::min(k + 1, grid_.n - 1); ++j)
      {
         std::vector<cfloat>& s = spec_[base * static_cast<size_t>(grid_.n) + static_cast<size_t>(j)];
         if (s.empty() && !scene.FineSpectrum(base_[base] - grid_.DzNm(j) / 1000.0, s, err))
            return false;
      }
      return true;
   }
   template <class Scene> void Image(const Scene& scene, size_t base, const DriftNm& d, std::vector<float>& out) const
   {
      const auto& sp = scene.Spec();
      out.assign(static_cast<size_t>(sp.width) * sp.height, 0.0f);
      if (base >= base_.size())
         return;
      int k = 0;
      double w = 0.0;
      grid_.Weights(d.z, k, w);
      const size_t i = base * static_cast<size_t>(grid_.n) + static_cast<size_t>(k);
      const std::vector<cfloat>& s0 = spec_[i];
      if (s0.empty())
         return;
      std::vector<cfloat> S(s0.size());
      const bool two = w != 0.0 && k + 1 < grid_.n && spec_[i + 1].size() == s0.size();
      const float c0 = static_cast<float>(two ? 1.0 - w : 1.0), c1 = static_cast<float>(w);
      for (size_t j = 0; j < S.size(); ++j)
         S[j] = two ? c0 * s0[j] + c1 * spec_[i + 1][j] : s0[j];
      const unsigned up = scene.Upscale(), m = scene.MarginCells();
      const double pitchNm = scene.PitchUm() * 1000.0;
      ShiftedCamera(scene.FineFft(), S, -d.x / pitchNm, -d.y / pitchNm, m, m, sp.width * up, sp.height * up, up,
                    1.0f / static_cast<float>(up * up), out);
   }

private:
   DriftFocusGrid grid_;
   std::vector<double> base_;
   std::vector<std::vector<cfloat>> spec_; // base-major, grid_.n per base (empty: not made)
   uint64_t version_ = 0;
};

} // namespace sim
