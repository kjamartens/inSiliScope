// live_bench: live frames of one spec through sim::LiveScope (the viewer's isc_live_frame, one frame per call), timed
// one by one -- the live speed of a scene (2026-11-11: SIM + WideField). Not a test.
//
//   live_bench [--frames N] [--dump file.raw] [--hash] [--zstep um [--zevery k]] spec options...
//                                                                           (e.g. size=256 sim-type=SIM2D ...)
// --xstep um [--xevery k] [--xfrom f]: the stage (x) still for f frames, then moves by um every k frames (one way).
// --zstep: the focus moves by um every k frames (default 1), up and back (a focus scrub).
// --chunk n: n frames per call (LiveScope::Frames: one movie, one events query; --frames counts the calls), ms per
// frame of each call.
//
// Prints ms per frame (each, then the mean over frames 1.. and over the last cycle-worth); --dump writes every frame's
// uint16 pixels one after another (to compare two builds); --hash prints a per-frame FNV-1a of the pixels.
// ISC_TIMING=1 / ISC_THREADS=1 apply as for the cli.
#include "scope/LiveScope.h"
#include "base/MemoryReport.h"
#include "base/Timing.h"
#include "scope/ScopeMovie.h"

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

using namespace sim;

int main(int argc, char** argv)
{
   long frames = 20;
   std::string dump, text;
   bool hash = false;
   double zstep = 0.0, z0 = 0.5, xstep = 0.0, x0 = 0.0;
   long zevery = 1, xevery = 1, xfrom = 0, chunk = 1;
   bool prefetchTiles = false;
   double paceMs = 0, prefetchUm = 0;   // --pace ms: a frame period; --prefetch um: its idle time spent warming
   for (int i = 1; i < argc; ++i)
   {
      const std::string a = argv[i];
      if (a == "--frames" && i + 1 < argc)
         frames = std::atol(argv[++i]);
      else if (a == "--dump" && i + 1 < argc)
         dump = argv[++i];
      else if (a == "--hash")
         hash = true;
      else if (a == "--zstep" && i + 1 < argc)
         zstep = std::atof(argv[++i]);
      else if (a == "--xstep" && i + 1 < argc)
         xstep = std::atof(argv[++i]);
      else if (a == "--xevery" && i + 1 < argc)
         xevery = std::max(1L, std::atol(argv[++i]));
      else if (a == "--pace" && i + 1 < argc)
         paceMs = std::atof(argv[++i]);
      else if (a == "--prefetch" && i + 1 < argc)
         prefetchUm = std::atof(argv[++i]);
      else if (a == "--prefetch-tiles" && i + 1 < argc)   // the dye tiles ahead (LiveScope::PrefetchTiles)
      {
         prefetchUm = std::atof(argv[++i]);
         prefetchTiles = true;
      }
      else if (a == "--x0" && i + 1 < argc)
         x0 = std::atof(argv[++i]);
      else if (a == "--xfrom" && i + 1 < argc)
         xfrom = std::atol(argv[++i]);
      else if (a == "--chunk" && i + 1 < argc)
         chunk = std::max(1L, std::atol(argv[++i]));
      else if (a == "--zevery" && i + 1 < argc)
         zevery = std::max(1L, std::atol(argv[++i]));
      else
         text += a + " ";
   }
   ScopeSpec spec;
   std::string err;
   if (!ParseScopeSpec(text, spec, err))
   {
      std::fprintf(stderr, "spec: %s\n", err.c_str());
      return 2;
   }
   std::FILE* out = dump.empty() ? nullptr : std::fopen(dump.c_str(), "wb");
   LiveScope live;
   std::vector<double> ms;
   for (long f = 0; f < frames; ++f)
   {
      std::vector<uint16_t> adu;
      LiveFrameInfo info;
      if (zstep != 0.0)
      {
         // up for 10 steps, down for 10, ...
         const long k = f / zevery, ph = k % 20;
         const double z = z0 + zstep * (ph < 10 ? ph : 20 - ph);
         if (!ParseScopeSpec(text + " z=" + std::to_string(z), spec, err))
            return 2;
      }
      if (xstep != 0.0)
      {
         // the stage: still for xfrom frames, then x moves by xstep every xevery frames (one way)
         const long k = f < xfrom ? 0 : 1 + (f - xfrom) / xevery;
         if (!ParseScopeSpec(text + " x=" + std::to_string(x0 + xstep * k), spec, err))
            return 2;
      }
      const auto t0 = std::chrono::steady_clock::now();
      if (!(chunk > 1 ? live.Frames(spec, chunk, true, adu, info, err) : live.Frame(spec, true, adu, info, err)))
      {
         std::fprintf(stderr, "frame %ld: %s\n", f, err.c_str());
         return 1;
      }
      ms.push_back(1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / chunk);
      if (out)
         std::fwrite(adu.data(), sizeof(uint16_t), adu.size(), out);
      uint64_t h = 1469598103934665603ull;
      for (uint16_t v : adu)
         h = (h ^ v) * 1099511628211ull;
      double pfMs = 0;
      if (prefetchUm > 0 && paceMs > ms.back() + 2)
      {
         // the spare time of a paced live loop (the next frame's pose is this one's: the stage moves later)
         const auto tp = std::chrono::steady_clock::now();
         if (prefetchTiles)
            live.PrefetchTiles(spec, prefetchUm, paceMs - ms.back() - 2);
         else
            live.Prefetch(spec, prefetchUm, paceMs - ms.back() - 2);
         pfMs = 1000.0 * std::chrono::duration<double>(std::chrono::steady_clock::now() - tp).count();
      }
      std::printf(chunk > 1 ? "call  %3ld  %8.1f ms/frame (prefetch %5.1f ms)" : "frame %3ld  %8.1f ms  (prefetch %5.1f ms)", f,
                  ms.back(), pfMs);
      if (hash)
         std::printf("  %016llx", static_cast<unsigned long long>(h));
      std::printf("\n");
   }
   if (out)
      std::fclose(out);
   double s = 0;
   for (size_t i = 1; i < ms.size(); ++i)
      s += ms[i];
   const size_t half = ms.size() / 2;
   double s2 = 0;
   for (size_t i = half; i < ms.size(); ++i)
      s2 += ms[i];
   if (TimingPrinting())   // what the caches hold after the frames (ISC_MEMORY lines)
   {
      MemoryReport mem;
      ScopeMemoryReport(mem);
      mem.Log();
   }
   std::printf("mean frames 1..%zu: %.1f ms; second half: %.1f ms\n", ms.size() - 1,
               ms.size() > 1 ? s / (ms.size() - 1) : 0.0, ms.size() > half ? s2 / (ms.size() - half) : 0.0);
   return 0;
}
