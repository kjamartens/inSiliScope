///////////////////////////////////////////////////////////////////////////////
// FILE:          PsfGeneratorBridge.h
// PROJECT:       demoCam_SMLM_MM
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   Diffraction PSF kernels: GibsonLanniZernike in C++
//                (ZernikePsf.h), RichardsWolf/GibsonLanni by EPFL's PSFGenerator
//                library (https://github.com/Biomedical-Imaging-Group/
//                PSFGenerator, GPL-3.0), embedded directly into this DLL:
//                PSFGenerator's compiled classes plus this project's own
//                small driver class (Simulation/psfbridge-java/psfbridge/
//                PsfBridge.java) are baked into one jar resource compiled
//                into mmgr_dal_inSiliScope.dll (see inSiliScope.rc), loaded
//                into an in-process JVM via the JNI Invocation API on first
//                use -- no external java.exe process, no separate bridge
//                jar file to deploy or configure. Only a JRE/JDK install
//                (to supply jvm.dll) is external. One oversampled PSF
//                kernel (or Z-stack of them) is computed once per parameter
//                change and cached; SplatPsfKernel then cheaply
//                downsamples+places it at every emitter position, every
//                frame -- "oversample once, downsample everywhere".
//
// LICENSE:       PSFGenerator's GPL-3.0 bytecode is linked into this DLL
//                (not merely invoked as an external process), so the
//                resulting mmgr_dal_inSiliScope.dll is a GPL-3.0 combined
//                work, while this project's own source stays BSD-3-Clause
//                (see LICENSE and THIRD_PARTY_NOTICES.md). See
//                psfbridge/PsfBridge.java.

#pragma once

#include "imaging/PsfTypes.h"

#include <cstdint>
#include <functional>
#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace sim {

// Computes one oversampled PSF kernel (or Z-stack), memoized (the last two
// requests; a repeat returns a copy at once). GibsonLanniZernike runs in C++
// (ZernikePsf.h, every platform, no JVM). RichardsWolf/GibsonLanni (Windows
// only) call psfbridge.PsfBridge.computePlanes(...) in an embedded, lazily-created JVM
// (created once per process and reused for the DLL's lifetime -- the JNI
// Invocation API only supports creating one JVM per process). No files
// (config or image) and no subprocess are involved anywhere in this call --
// parameters go in as a direct JNI method call, pixel data comes back as a
// jfloatArray read directly into outCache. Returns false (outCache left
// default/invalid, outError set) on any failure -- no usable JRE found,
// JVM creation failure, or a Java-side exception (its message is included)
// -- so the caller can fall back to the Gaussian renderer instead of
// breaking image acquisition.
//
// logCallback (optional -- this file has no MMDevice dependency, so it
// cannot call CDeviceBase::LogMessage itself) is invoked with a start
// message before the blocking JNI call, a "still computing" heartbeat
// roughly every 2s while it runs, and a completion message with the total
// elapsed time -- entirely for corelog reassurance during a possibly
// long-running computation (the JNI call blocks synchronously with no
// incremental progress available from the C++ side; the C++ model logs only
// start and finish). No-op (default) if unset.
bool ComputePsfKernelCache(const PsfGeneratorRequest& req, PsfKernelCache& outCache, std::string& outError,
                            const std::function<void(const std::string&)>& logCallback = {});

// The kernel half-width in camera pixels for PSFParam_PsfKernelHalfWidthNm:
// the nm value rounded against the pixel size (at least 1), then grown to 3x
// the Rayleigh radius (0.61 lambda / NA, capped at 48 px) so the first Airy
// ring is never truncated. Shared by the adapter's BuildPsfGeneratorRequest
// and the cli/viewer (ScopeMovie) so the two cannot drift.
int PsfKernelHalfWidthPx(double halfWidthNm, double pixelSizeNm, double wavelengthNm, double na);

// The kernel's samples per camera pixel: psf-oversampling (Renderer.PsfOversampling) lowered to the fewest samples
// that keep them at most maxSampleNm apart (psf-max-sample-nm, Renderer.PsfMaxSampleNm; set by Renderer.Quality:
// Fast 30, Realistic 15, Exhaustive 0 = no cap): a small camera pixel no longer multiplies the kernel's size (a 20 nm
// pixel at 6 samples was 3.3 nm, 23x the memory of 10 nm for ~0.1 % of the image; spec/ALGORITHM.md "PSF kernel
// sample spacing"). Shared by the adapter's BuildPsfGeneratorRequest and the cli/viewer (ScopeMovie).
int CappedPsfOversampling(int oversampling, double pixelSizeNm, double maxSampleNm);

// PSF figure of merit: the x/y/z Cramer-Rao lower bound of the cached
// kernel stack at the given per-frame photon count and background (photons/
// camera pixel), summarized as one human-readable line -- best z-CRLB and
// where, z-CRLB and lateral CRLB at focus, and the widest contiguous z span
// whose z-CRLB stays within 3x the best. Port of webSMLM's psfZCramerRao():
// a 5-parameter [x, y, N, bg, z] Poisson Fisher matrix per plane on the
// camera-pixel-binned PSF, derivatives by central differences (laterally on
// the camera grid, axially between neighbouring planes), so nuisance
// parameters are marginalized rather than assumed known. PSF-shape agnostic
// (works for astigmatic and double-helix PSFs alike). Returns an empty
// string if the stack has fewer than 3 planes or is under 5x5 camera px.
// Corelog-only, like webSMLM (which only logs it too) -- a yardstick for
// what any fitter could achieve, not a measurement of one.
std::string DescribePsfCramerRao(const PsfKernelCache& cache, double photons, double bgPerPx, double cameraPxNm);

// Opt-in disk store of the last computed kernel: one file, psf_kernel.bin in
// `dir` (made if needed), rewritten whole after a compute whose planes fit
// in 512 MB (the adapter's default kernel is ~200 MB) and read on a memo miss
// when the request and the kernel code version match (the block and
// polyphase sums are rebuilt from the planes). "" (the default) = none. The
// hosts set it from General_DiskCache = CellsAndPsf / --disk-cache 2
// (CacheDir.h); nothing under Emscripten. ComputePsfKernelCache also makes a
// second requester of a kernel another thread is computing wait for that
// thread (the adapter's start-up preload and its live loop ask for the same
// kernel) instead of computing it twice.
void SetPsfKernelDiskCacheDir(const std::string& dir);
// How many kernels ComputePsfKernelCache's memo keeps (at least 2, the
// default): a movie with several PSF wavelengths (issue 16: one kernel per
// dye state) keeps its groups + 1, so a repeat recomputes none.
void SetPsfKernelMemoEntries(size_t n);
std::string PsfKernelDiskCacheDir();
class MemoryReport;
// A kernel stack's arrays (MemoryReport.h: "psf.planes", "psf.splat-sums"; a stack held by several caches once), and
// those of every stack ComputePsfKernelCache's memo holds.
void AddPsfStackMemory(MemoryReport& r, const PsfKernelCache& c);
void AddPsfKernelMemory(MemoryReport& r);

// Builds the block sums of one plane (see PsfKernelPlanes::SplatSums).
std::vector<float> BuildBlockSums(const float* kernel, int n, int os);
// The column-polyphase copy of one plane's block sums (bw x bw; see
// PsfKernelPlanes::SplatSums). Empty when bw is not a multiple of os.
std::vector<float> BuildPolyphaseSums(const float* blockSums, int bw, int os);

// Everything about one emitter's splat that does not depend on the camera
// pixel -- webSMLM's simSplatSetup(): the centre pixel (x0, y0) =
// round(emitter), the block-sum index (bx, by) of that pixel's first
// interpolation tap, and the tap weights shared by the whole splat (1 tap
// Nearest, 2 Linear, 4 Cubic). ONE function so the GPU packer hands the
// device exactly the indices and weights the CPU splat uses. Not for Fft.
struct SplatSetupResult
{
   int x0 = 0, y0 = 0, bx = 0, by = 0, nTaps = 1;
   double wx[4] = {1, 0, 0, 0};
   double wy[4] = {1, 0, 0, 0};
};
SplatSetupResult SplatSetup(const PsfKernelCache& cache, double xPx, double yPx, PsfInterpMode interpMode);

// Whether two requests give the same planes (everything but interpMode and javaHome; the kernel memo's test).
bool PsfRequestsSameKernel(const PsfGeneratorRequest& a, const PsfGeneratorRequest& b);

// A copy of cache whose splats leave out every camera pixel whose share of the
// emitter's photons is below threshold (PsfHaloSpans); threshold <= 0 or an
// invalid cache: the whole square (halo = nullptr), bit for bit the uncut
// splat. The spans are memoized per (kernel, threshold).
PsfKernelCache WithHaloCut(const PsfKernelCache& cache, double threshold);

// Splats totalPhotons worth of the cached (sum-1) kernel plane at zIndex,
// centred at camera position (xPx, yPx) (pixel X spans [X-0.5, X+0.5)),
// into img: per camera pixel within the kernel's half-width, one
// interpolated read of the block sums (see PsfKernelPlanes::SplatSums and
// SplatSetup). No-op if !cache.valid or totalPhotons <= 0. Photons that
// fall outside the image are lost, as on a real sensor.
void SplatPsfKernel(std::vector<float>& img, unsigned width, unsigned height,
                     const PsfKernelCache& cache, int zIndex,
                     double xPx, double yPx, double totalPhotons,
                     PsfInterpMode interpMode = PsfInterpMode::Nearest);

// SplatPsfKernel in two steps, so one emitter can be splatted a band of rows
// at a time (RenderPhotonImage's parallel mode): PlanSplat does everything
// that does not depend on the camera pixel (false: nothing to splat) -- for
// Fft the shifted plane's block sums, its line transforms on all cores when
// parallelFft --, SplatRows adds the rows [rowLo, rowHi) of the splat. Every
// pixel gets exactly the value SplatPsfKernel gives it.
struct SplatPlan
{
   SplatSetupResult st;
   const float* B = nullptr;        // block sums read (the plane's, or shiftedSums)
   const float* P = nullptr;        // the plane's polySums (nullptr: Fft, or none built)
   std::vector<float> shiftedSums;  // Fft only
   int zIndex = -1;                 // the plane (the halo cut's spans)
};
bool PlanSplat(const PsfKernelCache& cache, int zIndex, double xPx, double yPx, double totalPhotons,
               PsfInterpMode interpMode, SplatPlan& plan, bool parallelFft = false);
void SplatRows(std::vector<float>& img, unsigned width, unsigned height, int rowLo, int rowHi,
               const PsfKernelCache& cache, const SplatPlan& plan, double totalPhotons);

} // namespace sim
