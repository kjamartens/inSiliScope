// SPDX-License-Identifier: BSD-3-Clause
// What a fiducial bead looks like: the bead kernel (the point PSF averaged over the sphere) and its halo.
//
// A bead is one emitter with the PSF of a uniformly bright solid
// sphere, never its ~1e4-1e6 dyes: one splat per bead and
// component per frame. Its image has two parts around its centre
// pixel: the core (|dx|, |dy| <= rc = ceil(kBeadCoreUm / pixel)
// pixels), the bead kernel -- the point PSF averaged over the
// sphere (in z over its slabs, kBeadSlabNm apart, each the PSF
// linearly interpolated between planes and weighted by the slab's
// disc area; then laterally over its projection, column density
// ~ sqrt(r^2 - rho^2)), faded into the point PSF over the core's
// outer kBeadFadeUm, read with the movie's interpolation (Fft:
// Cubic) --, and the halo beyond it: the point PSF of the nearest
// plane at its nearest sub-sample (one tap) out to the point
// kernel's window, and beyond that, with a bead halo (BeadHalo:
// a window twice the FOV, one sample per pixel, one tap), the
// halo's samples out to where the bead's light ends (Extent);
// with a halo the part in the point kernel's window is scaled
// to the halo's share there. Bead kernels are built per (point
// kernel, plane, diameter on a kBeadBinNm grid) and shared
// process-wide (the last kBeadCoreCache), and only where the
// sphere matters: on a plane whose spread sigma^2 = 1 / (2 pi x
// its peak sample) is above (r^2 / 5) / kBeadSphereTol, the
// sphere's lateral variance being under kBeadSphereTol of it, the
// core is the point PSF's plane (the user's choice, 2026-10-30:
// beads through a gel layer built ~1 ms of core per bead per
// focus step).
// (Was in Fiducials.h; a header of its own since 2026-12-09. Where the beads are: structure/beads.*; how bright:
// photons/BeadEmission.h; a movie's beads: imaging/BeadMovie.h.)
#pragma once

#include "imaging/PsfKernelCache.h"
#include "imaging/KernelSplat.h"

#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace sim {

constexpr double kBeadCoreUm = 1.0, kBeadFadeUm = 0.4, kBeadSlabNm = 10, kBeadBinNm = 10, kBeadSphereTol = 0.01;
constexpr size_t kBeadCoreCache = 256;
constexpr int kBeadLateralSub = 4;
// A bead kernel of its own spans at most this half-width (the halo, one sample per pixel, takes the light beyond):
// over the beads' 14 um z stack Micro-Manager's 7 um window took ~1.2 GB per colour (the viewer's window is 3 um).
constexpr double kFiducialKernelHalfWidthNm = 3000;

// The diameter bin of a bead kernel (JS beadBinNm).
double BeadBinNm(double dNm);

// The beads' halo: the point PSF over a window twice the FOV (half-width the FOV's larger side, at least the point
// kernel's, at most kFiducialHaloMaxUm), one sample per camera pixel (so its planes are their own block sums), on the
// point kernel's z planes: a bright or defocused bead lights the whole frame, where the point kernel's window (a few um
// in the viewer) would cut its light off square.
// A splat's halo ends where every sample beyond it gives fewer than kFiducialHaloMinPhotons per pixel (Extent), so a
// dim bead costs little and a bright or defocused one reaches as far as its light shows.
constexpr double kFiducialHaloMaxUm = 30, kFiducialHaloMinPhotons = 0.1;
class BeadHalo
{
public:
   explicit BeadHalo(const PsfKernelCache& wide);   // keeps its geometry and block sums
   const PsfKernelCache& Geom() const { return geom_; }
   const std::vector<float>& Plane(int k) const { return (*sums_)[static_cast<size_t>(k)]; }
   int Nz() const { return geom_.nz; }
   uint64_t Id() const { return id_; }
   double Bytes() const;   // the planes held (MemoryReport.h)
   // Plane k's spread per axis, camera pixels: sqrt(<r^2> / 2) over its window.
   double SigmaPx(int k) const;
   // The camera half-width a splat of `photons` at plane k needs: beyond it every sample x |photons| is below
   // kFiducialHaloMinPhotons (+ 1 for the interpolation's second tap), at most the window's.
   int Extent(int k, double photons) const;

private:
   PsfKernelCache geom_;   // the geometry only (no data)
   std::shared_ptr<const std::vector<std::vector<float>>> sums_;   // the wide kernel's planes (os 1), or a copy
   bool ownSums_ = false;
   std::vector<std::vector<float>> beyond_;   // per plane and Chebyshev radius r: the largest sample at r or beyond
   uint64_t id_;
};
// The halo of a request (oversampling 1, its half-width set by the caller; GibsonLanniZernike; memoized, a few
// entries apart from the point kernels' memo, so the beads do not push the dyes' kernels out). False with err.
struct BeadMemos;
bool BeadHaloFor(BeadMemos& memos, const PsfGeneratorRequest& req, std::shared_ptr<const BeadHalo>& out,
                 std::string& err);
// The halos and bead kernels these memos hold (MemoryReport.h; the bead kernels' point kernel stacks once).
void AddFiducialMemory(BeadMemos& memos, MemoryReport& r);
// The halo's camera half-width for a W x H frame of pixelNm and a point kernel of camRad camera pixels (JS
// beadHaloHalfWidthPx).
int BeadHaloHalfWidthPx(unsigned W, unsigned H, double pixelNm, int camRad);

// The bead kernels of one point kernel at one camera pixel size.
class BeadKernel
{
public:
   BeadKernel(const PsfKernelCache& K, double pixelNm);
   const PsfKernelCache& Point() const { return K_; }
   double CoreBytes();   // the bead cores held (MemoryReport.h)
   // Splat one bead of diameter dNm with `photons` (any sign: a Taylor image's odd orders are negative) at (xPx, yPx)
   // (camera pixels) and plane k into img's rows [rowLo, rowHi) (rowHi < 0: H), its halo from halo when given (on the
   // same z planes) (JS splatBead, which takes every row).
   void Splat(std::vector<float>& img, unsigned W, unsigned H, int k, double dNm, double xPx, double yPx,
              double photons, const BeadHalo* halo = nullptr, int rowLo = 0, int rowHi = -1);
   // Of one photon so splatted, the part in the square of half side half (camera px) centred on it and on the camera
   // (imaging/KernelBoxPart.h PlaneBoxPart: the bead's oversampled plane, scaled to the halo's share as Splat scales it).
   double BoxPart(unsigned W, unsigned H, int k, double dNm, double xPx, double yPx, double half,
                  const BeadHalo* halo = nullptr);

private:
   struct Core
   {
      PsfKernelCache geom;   // oversampling, size, half-width, block-sum width (SplatSetup's inputs)
      std::vector<float> plane, blockSums;   // the bead's plane (the ground truth's core photons) and its sums
   };
   // The bead kernel of plane k and diameter bin dBin, or null where the point PSF's plane serves (kBeadSphereTol).
   std::shared_ptr<const Core> CoreAt(int k, double dBin);
   // With a halo, the point kernel's part ends at this camera radius: its window but the outermost ring, whose pixels
   // reach half a pixel beyond its samples (at least the core's).
   int InnerRadius() const { return std::max(rc_, K_.halfWidthOversampled / std::max(1, K_.oversampling) - 1); }
   // The halo's photons in the point kernel's part (InnerRadius) over the point kernel's, at plane k (one emitter at a
   // pixel centre).
   double InnerScale(const BeadHalo& halo, int k);
   std::vector<float> Plane(int k, double dNm) const;
   PsfKernelCache K_;
   double pixelNm_;
   int rc_ = 0, h_ = 0;
   PsfInterpMode interp_;
   std::mutex mu_;
   std::vector<double> sigmaNm2_;   // per plane: 1 / (2 pi x the peak sample), nm^2 (kBeadSphereTol)
   std::map<long long, std::shared_ptr<const Core>> cores_;
   std::vector<long long> coreOrder_;   // cores_' keys, oldest first (kBeadCoreCache)
   std::map<uint64_t, std::vector<double>> scales_;   // per halo id, per plane (NaN: not yet)
};
// The bead kernels of K at pixelNm (memoized with the kernel's planes and interpolation; JS beadKernel).
std::shared_ptr<BeadKernel> BeadKernelFor(BeadMemos& memos, const PsfKernelCache& K, double pixelNm);

// The halos (BeadHaloFor: a movie's components and the next movie's; gold: its photoluminescence and a scatter per
// laser line; most recent first) and bead kernels (BeadKernelFor: a few recent (kernel, interpolation, pixel)
// entries) made last. A host holds one (scope::Context).
struct BeadMemos
{
   struct KernelEntry
   {
      uint64_t serial;
      PsfInterpMode interp;
      double pixelNm;
      std::shared_ptr<BeadKernel> B;
   };
   std::mutex haloMu;
   std::vector<std::pair<PsfGeneratorRequest, std::shared_ptr<const BeadHalo>>> halos;
   std::mutex beadMu;
   std::vector<KernelEntry> beads;
};

} // namespace sim
