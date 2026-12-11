///////////////////////////////////////////////////////////////////////////////
// FILE:          PsfKernelCache.h
// PROJECT:       demoCam_SMLM_MM
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   Diffraction PSF kernels: GibsonLanniZernike in C++
//                (ZernikePsf.h), RichardsWolf/GibsonLanni by EPFL's PSFGenerator
//                library (https://github.com/Biomedical-Imaging-Group/
//                PSFGenerator, GPL-3.0), embedded directly into this DLL:
//                PSFGenerator's compiled classes plus this project's own
//                small driver class (engine/imaging/jvm/psfbridge-java/psfbridge/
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
#include <condition_variable>
#include <utility>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace sim {

// The kernels computed last (ComputePsfKernelCache), the requests in the making (a second requester of a kernel
// waits for the first), and the opt-in disk store's folder. A host holds one (scope::Context).
class PsfKernelMemo
{
public:
   void SetEntries(size_t n) { keep.store(n < 2 ? 2 : n); }
   void SetDiskDir(const std::string& dir)
   {
      std::lock_guard<std::mutex> g(diskMutex);
      diskDir = dir;
   }
   std::string DiskDir()
   {
      std::lock_guard<std::mutex> g(diskMutex);
      return diskDir;
   }

   // (for PsfKernelCache.cpp)
   std::mutex mutex;
   std::condition_variable cv;
   std::vector<std::pair<PsfGeneratorRequest, std::shared_ptr<const PsfKernelCache>>> entries;   // most recent first
   std::vector<PsfGeneratorRequest> inFlight;
   std::atomic<size_t> keep{ 2 };
   std::mutex diskMutex;
   std::string diskDir;
};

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
bool ComputePsfKernelCache(PsfKernelMemo& memo, const PsfGeneratorRequest& req, PsfKernelCache& outCache,
                           std::string& outError, const std::function<void(const std::string&)>& logCallback = {});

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
// (PsfKernelMemo::SetDiskDir.) How many kernels the memo keeps (SetEntries; at least 2, the
// default): a movie with several PSF wavelengths (issue 16: one kernel per
// dye state) keeps its groups + 1, so a repeat recomputes none.
class MemoryReport;
// A kernel stack's arrays (MemoryReport.h: "psf.planes", "psf.splat-sums"; a stack held by several caches once), and
// those of every stack ComputePsfKernelCache's memo holds.
void AddPsfStackMemory(MemoryReport& r, const PsfKernelCache& c);
void AddPsfKernelMemory(PsfKernelMemo& memo, MemoryReport& r);

// Whether two requests give the same planes (everything but interpMode and javaHome; the kernel memo's test).
bool PsfRequestsSameKernel(const PsfGeneratorRequest& a, const PsfGeneratorRequest& b);

} // namespace sim
