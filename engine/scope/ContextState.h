// SPDX-License-Identifier: BSD-3-Clause
// What a scope::Context holds (private to the orchestrator): the movie cache, the memory estimate's world and memos,
// a live host's lamp, the hosts' PSF request hook, the switches and the default GPU hosts.
// (2026-12-11, engine libraries phase 5b; each was a process-wide object of ScopeMovie.cpp before.)
#pragma once

#include "gpu/SplatGpu.h"
#include "imaging/BackgroundMap.h"
#include "imaging/BeadKernel.h"
#include "imaging/BinnedBlinks.h"
#include "imaging/PinholeKernel.h"
#include "imaging/PlaneConvolution.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/SlideImage.h"
#include "lightfield/BfpField.h"
#include "lightfield/BfpMaps.h"
#include "sample/DyeIndex.h"
#include "sample/Sample.h"
#include "scope/BrightfieldMovie.h"
#include "scope/Cache.h"
#include "scope/Context.h"
#include "scope/ScopeMovie.h"

#include <atomic>
#include <functional>
#include <memory>
#include <mutex>
#include <string>

namespace sim {
namespace scope {

// The memory estimate's (EstimateScopeMemory) world of its own, not the movie cache's: a live frame holds that one's
// lock for its whole render (minutes at the largest fields), and the check is to come before. It keeps only the
// sample windows' cells and dyes.
struct EstimateState
{
   std::mutex mutex;
   SampleSource source;
   // The last count's density, kept while the world and the labels stay, and the field's size while the field is
   // counted whole (a change of the exposure, the light or the camera, a stage move, or a strip height tried by
   // ScopeStripRows, is checked again at no cost; the cell field is taken as uniform at the field's scale, as the
   // sample windows take it).
   struct DensityMemo
   {
      bool have = false;
      SampleSettings cf;
      int blinkMask = 0, contMask = 0;
      double wUm = 0, hUm = 0, perUm2[2] = { 0, 0 };
   };
   DensityMemo density;
   // The movie's blinks (movieEvents): counted in the sample windows over its first kEstEventSpanSec at the uniform
   // clock (no light map: the DNA-PAINT binding runs on the sample's time alone, and a beam lights the field's middle
   // at most at its centre's rate), in the movie's z range, scaled to the field and the movie's length.
   struct EventMemo
   {
      bool have = false;
      SampleSettings cf;
      int blinkMask = 0;
      double wUm = 0, hUm = 0, t0 = 0, sampled = 0, zLo = 0, zHi = 0, perUm2 = 0;
   };
   EventMemo events;
};

// A GPU host a movie takes when it is given none: made by the host's maker at its first use.
template <class Host>
struct DefaultGpuHost
{
   std::mutex mu;
   std::function<std::unique_ptr<Host>(std::string&)> make;
   std::unique_ptr<Host> host;
   std::string info;
   bool tried = false;
};

struct ContextState
{
   // (Members end in the reverse of this order: the movie cache, which the others' scenes refer to, last but for
   // what it points to.)
#if !defined(__EMSCRIPTEN__)
   // The dye indexes made ahead in live (a thread and a world of its own).
   DyeIndexPrefetch dyeIndexAhead;
#endif
   MovieCache movies;
   EstimateState estimate;
   LiveLamp lamp;
   // The BFP light maps' images (ScopeRegisterBfpImage) and the lights made last.
   BfpImageStore bfpImages;
   BfpLightMemo lights;
   // Image formation's: the PSF kernels computed last (never destroyed, as before: the DLL's unload order), the bead
   // kernels and halos, the pinhole kernels, the slide's OTFs, the binned blinks' spectra, the free imager's
   // background maps (with their prefetch thread) and the finished maps (never destroyed, as before).
   PsfKernelMemo* kernels = new PsfKernelMemo;
   BeadMemos beads;
   PinholeMemo pinhole;
   SlideOtfMemo slideOtf;
   BinnedSpectraMemo binned;
   BgMapCache bgMaps;
   BgDoneMemo* bgDone = new BgDoneMemo;
   // SetLiveAsyncBasis.
   std::atomic<bool> liveAsyncBasis{ false };
   // SetScopePsfRequestHook.
   std::mutex psfHookMutex;
   ScopePsfHook psfHook;
   // The default blink splat and live WideField hosts (never destroyed: a GPU host torn down at exit may hang a
   // driver).
   DefaultGpuHost<SplatGpuHost>* splat = new DefaultGpuHost<SplatGpuHost>;
   DefaultGpuHost<PlaneAccelerator>* liveAccel = new DefaultGpuHost<PlaneAccelerator>;
   // The mean-field scenes' background work (never destroyed, as before: the scenes use it as they end, and its
   // threads are joined by AsyncBasisShutdown).
   PlaneBackground* background = new PlaneBackground;

   ContextState()
   {
      movies.background = background;
#if !defined(__EMSCRIPTEN__)
      movies.dyeAhead = &dyeIndexAhead;
#endif
   }
};

} // namespace scope
} // namespace sim
