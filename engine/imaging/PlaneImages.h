// SPDX-License-Identifier: BSD-3-Clause
// The plane convolution's images of one focus as linear channels, the frame made from them (also shifted, for a drifting sample), and the GPU's share of a focus.

#pragma once

#include "base/Fft2d.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace sim {

// The camera image (before background and noise) of one focus, as linear
// channels: the persistent dyes, and the bleaching dyes split over a small
// basis of weight maps (see PlaneConvolution). A frame is
// bin(max(0, P + sum_j a_j B_j)); cells are the FOV's grid cells (width x
// upscale by height x upscale), already shifted to the camera's sub-cell
// position.
struct PlaneImages
{
   unsigned cw = 0, ch = 0, upscale = 1; // cell grid of the FOV
   std::vector<float> persistent;        // empty: none
   std::vector<std::vector<float>> bleach;
   // Adds the frame with bleach coefficients a (a.size() == bleach.size())
   // to cam (cw/upscale x ch/upscale camera pixels).
   void Render(const std::vector<double>& a, std::vector<float>& cam) const;

   // With PlaneConvolution::SetKeepSpectra: the same channels as full-grid
   // spectra before the sub-cell shift (empty: a channel without light), the
   // transform, and where the FOV sits in the grid -- what a drifting
   // sample's frames are made from (PlaneDriftFrames).
   std::vector<cfloat> specPersistent;
   std::vector<std::vector<cfloat>> specBleach;
   std::shared_ptr<const RealFft2d> fft;
   unsigned fovX0 = 0, fovY0 = 0;
   double fracX = 0.0, fracY = 0.0;
   bool HasSpectra() const { return fft != nullptr; }
};

// The frame with bleach coefficients a, interpolated between the images of
// two foci ((1 - w) i0 + w i1; i1 may be null when w = 0), with the sample
// moved by (dxCells, dyCells) grid cells: the channels' spectra summed, the
// sub-cell pose and the drift as one phase ramp (exact: the image is
// band-limited and the grid periodic), cropped, max(0, .) and binned per
// camera pixel. Adds to cam. Both need spectra.
void RenderShiftedImages(const PlaneImages& i0, const PlaneImages* i1, double w, const std::vector<double>& a,
                         double dxCells, double dyCells, std::vector<float>& cam);

// The GPU's share of one focus (WidefieldGpu.wgsl): which dye planes of
// which channels meet which kernels, for a host (web/wf_gpu.js,
// WidefieldGpuD3D11) that keeps plane spectra resident across jobs by key.
// Keys are valid within one geometry value.
struct PlaneGpuJob
{
   unsigned NX = 0, NY = 0;                       // FFT grid (powers of two, <= kMaxGpuFft)
   unsigned nx = 0, ny = 0;                       // dye grid; cell = y * nx + x
   unsigned fovX0 = 0, fovY0 = 0, cw = 0, ch = 0; // FOV cells in the grid
   double fracX = 0.0, fracY = 0.0;               // sub-cell shift
   unsigned long long geometry = 0;
   struct Kernel
   {
      int p;
      const std::vector<cfloat>* spec; // half spectrum, (NX / 2 + 1) x NY
   };
   std::vector<Kernel> kernels;
   struct Plane
   {
      unsigned long long key;
      std::vector<uint32_t> cells;
      std::vector<float> values; // count x weight
      float absSum = 0.0f;
   };
   std::vector<Plane> planes; // every plane the channels need, once (see PlaneAccelerator::HasPlane)
   struct Dep
   {
      unsigned long long key;
      int p0, p1; // kernel planes; p1 only if two
      float w0, w1;
      bool two;
   };
   std::vector<std::vector<Dep>> channels; // [persistent if hasPersistent], then the bleach maps
   bool hasPersistent = false;
   static constexpr unsigned kMaxGpuFft = 2048;
};

// A synchronous GPU host the scene hands its focus work to (the adapter's
// D3D11 one). Images: one cw x ch image per job channel. False (err) on a
// failure: the scene then renders on the CPU from then on.
class PlaneAccelerator
{
public:
   virtual ~PlaneAccelerator() = default;
   // Whether the plane spectrum of key (in geometry) is resident: its dyes
   // are then left out of the job.
   virtual bool HasPlane(unsigned long long geometry, unsigned long long key) const = 0;
   virtual bool Images(const PlaneGpuJob& job, std::vector<std::vector<float>>& out, std::string& err) = 0;
   // Whether the planes (plane spectra) a scene of geometry on an NX x NY grid needs fit beside those of the scenes
   // the host served last; false: the scene renders on the CPU (2026-10-29: two dSTORM initial-ON scenes, 1380 and
   // 990 planes on a pool of 1020, evicted each other's at every job and re-made them at every refocus: a z step
   // 1-1.5 s; on the CPU, its spectra cached, 0.3-0.5 s). A true answer counts the scene as served.
   virtual bool Fits(unsigned long long geometry, unsigned NX, unsigned NY, size_t planes)
   {
      (void)geometry, (void)NX, (void)NY, (void)planes;
      return true;
   }
};

} // namespace sim
