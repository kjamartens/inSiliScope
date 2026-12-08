// SPDX-License-Identifier: BSD-3-Clause
// The PSF types every part of the engine shares: the request for a kernel, its oversampled planes and the kernel cache
// (a z stack with its splat sums and halo-cut spans). No code that computes a kernel.
// (Was in PsfGeneratorBridge.h; a header of its own since 2026-12-08, so a PSF model needs no kernel memo or JVM header.)
#pragma once

#include <cstdint>
#include <functional>
#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace sim {

enum class PsfModelKind
{
   Gaussian = 0,
   RichardsWolf = 1,
   GibsonLanni = 2,
   // Additive extension (not part of EPFL BIG's PSFGenerator): a full 2D
   // pupil-plane generalization of GibsonLanni adding a Zernike pupil-phase
   // aberration term -- see engine/imaging/jvm/psfbridge-java/psfbridge/
   // GibsonLanniZernikePSF.java's class Javadoc for the physics and
   // PsfGeneratorRequest::zernikeCoefficients below for the coefficient
   // format.
   GibsonLanniZernike = 3,
};

// Sub-pixel sampling mode used by SplatPsfKernel when reading the
// oversampled kernel plane -- webSMLM's simulation_psfInterp (see PARITY.md
// in that project). Each camera pixel sums the kernel at its over*over
// sub-cell centres. Nearest reads each at the nearest oversampled grid
// point (sub-pixel placement quantized to 1/oversampling of a camera
// pixel); Linear/Cubic (bilinear / Catmull-Rom bicubic) interpolate at the
// exact continuous position. Fft instead shifts the whole kernel by the
// emitter's fractional offset with one Fourier-shift per emitter (webSMLM's
// fftShiftKernelTile) and then reads it nearest -- exact band-limited
// placement, but one 2D FFT pair per emitter, so it is by far the slowest
// mode (kept, as in webSMLM, for comparison against Cubic) and has no GPU
// path.
enum class PsfInterpMode
{
   Nearest = 0,
   Linear = 1,
   Cubic = 2,
   Fft = 3,
};

// GibsonLanniZernike-only pupil phase mask -- see engine/imaging/jvm/psfbridge-java/
// psfbridge/GibsonLanniZernikePSF.java's pupilMaskPhase(). DoubleHelix is a
// Gauss-Laguerre superposition along l = 2p+1 (webSMLM's
// simulation_psfMaskType='doubleHelix'), added to the Zernike pupil phase.
// Ignored by every other PsfModelKind. (A second GibsonLanniZernike
// evaluator, "Direct", used to be selectable here via a PsfEvalMethod enum;
// it was removed as wrong on wide kernels -- see that class's Javadoc.)
enum class PsfMaskType
{
   None = 0,
   DoubleHelix = 1,
};

// Everything needed to (re)compute one oversampled diffraction PSF kernel via
// the embedded PSFGenerator JVM bridge.
struct PsfGeneratorRequest
{
   PsfModelKind model = PsfModelKind::RichardsWolf;
   double wavelengthNm = 660.0;
   double na = 1.4;
   double immersionIndex = 1.518;
   // GibsonLanni-only parameters (ignored for RichardsWolf, which has no
   // equivalent sample-index/depth/working-distance concept -- see
   // PsfBridge.java). Defaults are chosen to reproduce the no-index-
   // mismatch, particle-exactly-at-focus behavior this bridge used to force
   // unconditionally (see PsfBridge.java's header comment): sampleIndex
   // defaults to matching immersionIndex (not PSFGenerator's own stock
   // default of 1.33) and sampleDepthNm defaults to 0 (not PSFGenerator's
   // own stock default of 2000). workingDistanceUm has no such special
   // case -- this bridge never touched PSFGenerator's own "ti" spinner
   // before, so its default here (150.0) is simply PSFGenerator's own
   // stock default for that spinner, now caller-adjustable instead of
   // implicit.
   double sampleIndex = 1.518;
   double workingDistanceUm = 150.0;
   double sampleDepthNm = 0.0;
   double pixelSizeNm = 100.0;

   // GibsonLanniZernike-only (ignored otherwise): already-formatted
   // 15- or 28-value comma-separated positional Zernike-coefficient string
   // (OSA/ANSI single index 0-27, in waves) -- built via
   // sim::FormatZernikeCoefficients from the PsfZernikeCoefficients
   // property's parsed sim::ZernikeCoefficients. Default is all-zero
   // (unaberrated), reproducing GibsonLanni's own output exactly (up to a
   // constant scale factor -- see GibsonLanniZernikePSF.java's class
   // Javadoc) when this model is selected but no aberration is set.
   std::string zernikeCoefficients = "0,0,0,0,0,0,0,0,0,0,0,0,0,0,0";
   // GibsonLanniZernike-only (ignored otherwise) -- see PsfMaskType above.
   // maskModes: number of Gauss-Laguerre modes (2-8); maskWaist: their waist
   // in pupil radii. Defaults are webSMLM's (5 modes, waist 1.0).
   PsfMaskType maskType = PsfMaskType::None;
   int maskModes = 5;
   double maskWaist = 1.0;
   // Oversampled samples per camera pixel, and the camera-pixel half-width
   // of the kernel (so the oversampled grid is
   // (2*kernelHalfWidthPx*oversampling+1) square).
   int oversampling = 4;
   int kernelHalfWidthPx = 8;
   // Number of Z planes actually wanted (>=1; 1 means "in-focus only", used
   // until per-emitter/global Z is wired up). Internally padded up to
   // PSFGenerator's own minimum of 3 planes -- see ComputePsfKernelCache.
   int nz = 1;
   double zStepNm = 100.0;
   // GibsonLanniZernike-only (ignored otherwise): pupil samples per axis of
   // the chirp-Z evaluation. 0 = as many as the kernel needs
   // (ZernikePupilSamples, 2026-10-07); 64 = webSMLM's PSF_FFT_M (the PSF
   // then repeats every 60 lambda / (2 NA), ~13.7 um in the red, so a wide
   // window held folded-back light; spec/ALGORITHM.md).
   int pupilSamples = 0;

   // JRE/JDK install root (the directory containing bin\server\jvm.dll),
   // used only to locate the JVM to embed -- everything else (PSFGenerator
   // itself, this project's driver class) is baked into this DLL. Empty
   // means auto-detect (JAVA_HOME, then common install locations) -- see
   // FindJavaHome() in PsfKernelCache.cpp.
   std::string javaHome;

   // Sub-pixel splat sampling mode -- see PsfInterpMode's own doc comment
   // below. Copied into PsfKernelCache::interpMode by ComputePsfKernelCache
   // so SplatPsfKernel's caller (RenderPhotonImage) doesn't need a separate
   // parameter of its own for it.
   PsfInterpMode interpMode = PsfInterpMode::Nearest;
};

// One plane's block sums (see PsfKernelPlanes::Sums) read through the layout
// the stack keeps: B row-major, or P the column-polyphase layout,
// B[r*bw + c] = P[(r*os + c%os)*qw + c/os] -- the same numbers.
struct BlockSumsView
{
   const float* B = nullptr;
   const float* P = nullptr;
   int bw = 0, os = 1, qw = 0;
   float At(int r, int c) const
   {
      return B ? B[static_cast<size_t>(r) * bw + c]
               : P[(static_cast<size_t>(r) * os + static_cast<size_t>(c % os)) * qw + c / os];
   }
   // A row-major copy (bw x bw).
   std::vector<float> RowMajor() const;
};

// The arrays of one kernel stack, shared (immutable) by every copy of the
// PsfKernelCache that refers to it: the memo, the camera, the WideField PSF
// and the GPU host hand the same hundreds of MB around by pointer.
struct PsfKernelPlanes
{
   // planes[z] has sizeOversampled*sizeOversampled floats, row-major (x
   // fastest), each normalized to sum 1 (a photon probability mass per
   // oversampled cell) by ComputePsfKernelCache.
   std::vector<std::vector<float>> planes;
   // What the splat reads, made from the planes on first use (Sums(); 2026-10-31: a stack held them from the start,
   // twice -- a WideField label's mean field reads the planes only, and at a 40 nm pixel one stack's copy was 220 MB):
   // the oversampling x oversampling block sums of every plane (webSMLM's
   // buildSummedKernel): block[z][ai*W + bi] = sum over sy,sx in
   // [0,os) of planes[z][a+sy][b+sx], a = ai-(os-1), b = bi-(os-1), kernel
   // = 0 outside the array; W = blockSumWidth = sizeOversampled + os - 1.
   // Every sub-cell centre of a camera pixel sits at the SAME fraction
   // between kernel grid points, so one interpolation of these sums per
   // camera pixel equals interpolating all os^2 sub-cells and summing --
   // 16 reads per pixel instead of 16*os^2 for Cubic. Float, as the GPU
   // holds them too, so CPU and GPU interpolate the same numbers.
   // Kept in ONE layout: the column-polyphase one (2026-10-03, speed) when W is
   // a multiple of os (always for the kernels built here), poly[z][(r*os + p)*qw + q] =
   // block[z][r*W + q*os + p], qw = W / os -- the splat's taps for consecutive camera
   // pixels are os columns apart in the block sums and adjacent here, so a pixel
   // row is a few contiguous multiply-add loops (SplatKernel.h); the block
   // sums row-major otherwise. BlockSumsView reads either.
   struct SplatSums
   {
      std::once_flag once;
      std::atomic<bool> built{false};
      std::vector<std::vector<float>> block, poly;
   };
   std::unique_ptr<SplatSums> sums = std::make_unique<SplatSums>();
   int oversampling = 1, blockSumWidth = 0;   // the sums' (PsfKernelCache::SetData copies them)
   // The sums, made once (thread-safe; a ParallelFor inside a ParallelFor worker runs serially, so a host makes them
   // up front: PsfKernelCache::PrepareSplat).
   const SplatSums& Sums() const;
   // Process-wide unique per stack (PsfKernelCache::SetData), so a consumer
   // can tell a new kernel from a repeat without comparing the arrays.
   uint64_t serial = 0;
};

// The halo cut of a kernel (2026-10-07, spec/ALGORITHM.md "PSF halo cut"):
// per plane and camera-pixel row dy of a splat, the columns [lo, hi] (camera
// pixels from the emitter's pixel) outside which every pixel's share of the
// emitter's photons is below `threshold` -- the largest kernel block sum the
// pixel can read at any sub-pixel position, x 1.5625 for Cubic/Fft placement
// (their interpolation can overshoot). The splat skips those pixels (no
// renormalization: the pixels it keeps are exact, each left-out pixel is off
// by less than threshold x the emitter's photons). Blink splats only; the
// continuous (WideField, mean-field) populations keep the whole kernel.
struct PsfHaloSpans
{
   double threshold = 0.0;
   int camRad = 0;                 // the kernel's half width, camera pixels
   int nz = 0;
   std::vector<int16_t> lo, hi;    // [z * (2 camRad + 1) + dy + camRad]; lo > hi: an empty row
   std::vector<int32_t> radius2;   // per plane: the largest dx^2 + dy^2 kept (-1: none); the GPU's quick reject
   uint64_t serial = 0;            // unique per (kernel, threshold), as PsfKernelPlanes::serial
   double keptFraction = 0.0;      // kept pixels / the square's, mean over planes (reports)
};

// One oversampled PSF kernel (or Z-stack of them), as computed by
// ComputePsfKernelCache (ZernikePsf.h in C++, or the embedded PSFGenerator
// JVM bridge). Every plane is normalized to sum 1 (see PsfKernelPlanes), so
// a splat of N photons deposits N. Cheap to copy: the arrays are shared.
struct PsfKernelCache
{
   bool valid = false;
   int oversampling = 1;
   int halfWidthOversampled = 0; // half-width of each plane, oversampled px
   int sizeOversampled = 0;      // 2*halfWidthOversampled + 1
   int nz = 1;
   double zStepNm = 0.0;
   // Copied from PsfGeneratorRequest::interpMode by ComputePsfKernelCache --
   // SplatPsfKernel's caller (RenderPhotonImage) reads it from here rather
   // than needing its own separate parameter.
   PsfInterpMode interpMode = PsfInterpMode::Nearest;
   int blockSumWidth = 0;
   // The planes, block sums and polyphase sums (shared, immutable).
   std::shared_ptr<const PsfKernelPlanes> data;
   // The halo cut the splat applies (WithHaloCut); nullptr: the whole square.
   std::shared_ptr<const PsfHaloSpans> halo;

   const std::vector<std::vector<float>>& Planes() const { return data ? data->planes : NoPlanes(); }
   // Plane z's block sums (PsfKernelPlanes::Sums: made on first use); an empty view (B = P = nullptr) without data.
   BlockSumsView BlockSums(int z) const;
   // Makes the splat's sums now (a host about to splat, outside its parallel loops).
   void PrepareSplat() const
   {
      if (data)
         data->Sums();
   }
   uint64_t Serial() const { return data ? data->serial : 0; }
   // Serial of what a splat reads: the kernel and its halo cut (a GPU
   // holding the block sums and the spans reloads when it changes).
   uint64_t SplatSerial() const { return halo ? halo->serial : Serial(); }
   // Takes the arrays of a freshly built stack (assigns their serial).
   void SetData(PsfKernelPlanes&& d);
   static const std::vector<std::vector<float>>& NoPlanes()
   {
      static const std::vector<std::vector<float>> none;
      return none;
   }

   // Index of the nominally in-focus plane (nz/2) -- used until per-
   // emitter/global Z is wired up (steps 2-3).
   int CenterZIndex() const { return nz / 2; }

   // Nearest-plane lookup for a Z offset in micrometers (0 = center plane).
   // outClamped (optional), if non-null, is set true when zUm fell outside
   // the cached stack's own range and the returned index was clamped to an
   // end plane -- callers accumulate this across a frame/stack to warn once
   // rather than silently rendering out-of-range emitters at the wrong
   // depth (see RenderPhotonImage's outZClampedCount).
   int NearestZIndex(double zUm, bool* outClamped = nullptr) const;
};

} // namespace sim
