// WASM exports of the scope movie (sim::RenderScopeMovie) for the viewer:
// the same render code as the inSiliScope camera and insiliscope_cli, in
// the viewer's module next to the core's C ABI.
#include "lightfield/BfpMaps.h"
#include "outputs/GroundTruth.h"
#include "scope/LiveScope.h"
#include "base/MemoryReport.h"
#include "base/Parallel.h"
#include "scope/ScopeMovie.h"
#include "base/Timing.h"
#include "imaging/PlaneConvolution.h"
#include "scope_panels.h"
#include "scope_setup.h"
#include "settings_file.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <memory>
#include <new>
#include <string>

#include "insiliscope/diagnostics.h"   // (SetWorldThreads: the core's thread count)

#if defined(__EMSCRIPTEN__)
#include <emscripten.h>
// A movie's per-frame progress to the page: Module.onMovieProgress(stage, frac,
// detailJson) when the worker set it (the viewer's movie button, issue 16).
EM_JS(void, isc_js_movie_progress, (const char* stage, double frac, const char* detail), {
   if (Module.onMovieProgress) Module.onMovieProgress(UTF8ToString(stage), frac, UTF8ToString(detail));
});
// A ground truth's file to the page as it is made (isc_scope_gt): Module.onGtFile(name, bytes) copies it out of the
// heap (a 4 M-dye dyes.csv is ~600 MB: packing every file into one buffer here took the heap past 4 GB); 0 when the
// page set none (then isc_scope_gt packs). Pointers above 2 GB are negative i32 in JS: >>> 0.
EM_JS(int, isc_js_gt_file, (const char* name, const char* data, double size), {
   if (!Module.onGtFile) return 0;
   const p = data >>> 0;
   Module.onGtFile(UTF8ToString(name >>> 0), HEAPU8.slice(p, p + size));
   return 1;
});
// A movie's frames to the page as they are made (isc_movie_stream on): Module.onMovieFrame(f, pixels) copies frame f
// out of the heap (a view: copied before the next frame); false stops the movie. A Record's frames no longer wait in
// the heap for the movie's end (2026-11-19: a Record was capped at 1 GB, and every frame in a 4 GB heap beside the
// engine's caches).
EM_JS(int, isc_js_movie_frame, (const uint16_t* px, double n, double f), {
   if (!Module.onMovieFrame) return 1;
   const p = (px >>> 0) / 2;
   return Module.onMovieFrame(f, HEAPU16.subarray(p, p + n)) ? 1 : 0;
});
// A movie in strips (isc_movie_strips): Module.onMovieRows(f, y0, rows, pixels) gets frame f's sensor rows y0 ..
// y0 + rows - 1 (a view, rows x width samples: copied before the next call), strip by strip; false stops.
EM_JS(int, isc_js_movie_rows, (const uint16_t* px, double n, double f, double y0, double rows), {
   if (!Module.onMovieRows) return 0;
   const p = (px >>> 0) / 2;
   return Module.onMovieRows(f, y0, rows, HEAPU16.subarray(p, p + n)) ? 1 : 0;
});
#else
// A native build (the remote server): the host's functions (module_hooks.h), when it set them.
#include "module_hooks.h"
static void isc_js_movie_progress(const char* stage, double frac, const char* detail)
{
   if (IscHooks().progress) IscHooks().progress(stage, frac, detail);
}
static int isc_js_gt_file(const char* name, const char* data, double size)
{
   return IscHooks().gtFile && IscHooks().gtFile(name, data, static_cast<size_t>(size)) ? 1 : 0;
}
static int isc_js_movie_frame(const uint16_t* px, double n, double f)
{
   return !IscHooks().movieFrame || IscHooks().movieFrame(px, static_cast<size_t>(n), static_cast<long>(f)) ? 1 : 0;
}
static int isc_js_movie_rows(const uint16_t* px, double n, double f, double y0, double rows)
{
   return !IscHooks().movieRows || IscHooks().movieRows(px, static_cast<size_t>(n), static_cast<long>(f),
                                                         static_cast<unsigned>(y0), static_cast<unsigned>(rows)) ? 1 : 0;
}
#endif

namespace {

// The progress callback of a movie, at most every 150 ms (and the last frame).
struct Progress
{
   std::chrono::steady_clock::time_point last = std::chrono::steady_clock::now() - std::chrono::seconds(1);
   sim::ScopeProgress fn = [this](const char* stage, double frac, const std::string& detail) {
      const auto now = std::chrono::steady_clock::now();
      if (frac < 1 && now - last < std::chrono::milliseconds(150)) return;
      last = now;
      isc_js_movie_progress(stage, frac, detail.c_str());
   };
};

// A fluorescence movie whose mean-field images come from the viewer's
// WebGPU (web/wf_gpu.js): begin, then per mean-field scene (select) its job
// (read by the viewer through the getters) and set_images (or cpu_images),
// movie, end.
struct WfSession
{
   sim::FluorescenceMovie movie;
   sim::ScopeSpec spec;
   int sel = 0;
   sim::PlaneGpuJob job;
   std::vector<std::vector<int32_t>> deps;
   std::vector<float> cpu;
};
std::map<int32_t, std::unique_ptr<WfSession>> g_wf;
int32_t g_wfNext = 1;

// A BrightField movie split across the viewer's workers (sim::BrightfieldMovie):
// the movie worker begins (phase screens out), helpers begin from the
// screens and compute some sources' images, the movie worker takes them
// all and renders the frames.
struct BfSession
{
   sim::BrightfieldMovie movie;
   sim::ScopeSpec spec;
   std::vector<float> img;
};
std::map<int32_t, std::unique_ptr<BfSession>> g_bf;
int32_t g_bfNext = 1;
BfSession* Bf(int32_t h)
{
   auto it = g_bf.find(h);
   return it == g_bf.end() ? nullptr : it->second.get();
}

WfSession* Wf(int32_t h)
{
   auto it = g_wf.find(h);
   return it == g_wf.end() ? nullptr : it->second.get();
}

int32_t Fail(char* errOut, int32_t errCap, const std::string& e)
{
   if (errOut && errCap > 0) {
      const size_t n = std::min(e.size(), static_cast<size_t>(errCap - 1));
      std::memcpy(errOut, e.data(), n);
      errOut[n] = 0;
   }
   return -1;
}

int32_t Bits(float f)
{
   int32_t b;
   std::memcpy(&b, &f, 4);
   return b;
}

} // namespace

extern "C" {

// Phase timing (engine/base/Timing.h) on or off: the WASM has no ISC_TIMING
// environment; lines go to stderr (the console in a browser, Node's stderr).
ISC_API void isc_timing(int32_t on) { sim::TimingForced() = on != 0; }

// isc_scope_movie and isc_wf_movie hand each frame to Module.onMovieFrame (isc_js_movie_frame) instead of writing out:
// called with out = 0 they render at once, at any length, and return 0 (-1 on a failure). The page sets it around one
// call.
static bool g_streamFrames = false;
ISC_API void isc_movie_stream(int32_t on) { g_streamFrames = on != 0; }
// A streamed isc_scope_movie in strips (2026-11-20, docs/dev/LARGE_RECORDS.md part B; ScopeMovie.h
// RenderScopeMovieStrips): 0 the whole movie (as before), -1 strips when the movie needs them (a side past 4096 px or
// the field past the memory budget: ScopeNeedsStrips; the height from ScopeStripRows), n > 0 strips of n rows. The
// rows go to Module.onMovieRows. The page sets it around one call.
static int32_t g_stripRows = 0;
ISC_API void isc_movie_strips(int32_t rows) { g_stripRows = rows; }

// The frames a movie in flight holds (ScopeMovie's batches, as the cli's).
static int StripFramesInFlight(long n) { return static_cast<int>(std::max(1L, std::min(n, 32L))); }

// How a movie of `spec` would render (the Record box's estimate): out[0..3] = the sensor's width and height (up to
// 16384 in strips), the strip height (= the height: the whole movie), the margin rows each strip renders on each side.
// rows as isc_movie_strips. 0, or -1 on a bad spec.
ISC_API int32_t isc_movie_plan(const char* spec, int32_t rows, int32_t* out)
{
   try {
      sim::ScopeSpec s;
      std::string err;
      if (!spec || !sim::ParseScopeSpec(spec, s, err)) return -1;
      unsigned w = 0, h = 0;
      long n = 0;
      sim::ScopeMovieDims(s, w, h, n);
      const int inFlight = StripFramesInFlight(n);
      unsigned strip = h;
      if (rows > 0 || (rows < 0 && sim::ScopeNeedsStrips(s, inFlight)))
      {
         sim::ScopeSpec sensor = s;
         sensor["window-rows"] = 1;
         sim::ScopeSensorDims(sensor, w, h);
         strip = rows > 0 ? std::min(static_cast<unsigned>(rows), h) : sim::ScopeStripRows(s, inFlight);
      }
      if (out) { out[0] = (int32_t)w; out[1] = (int32_t)h; out[2] = (int32_t)strip; out[3] = (int32_t)sim::ScopeStripMarginPx(s); }
      return 0;
   } catch (...) {
      return -1;
   }
}

// Named options, one per line: name \t default (%.17g) \t help \t part (ScopeOptionPart: instrument, settings, sample,
// measurement, host) \t the names its value may be given by, separated by '|' (empty: a number). Returns the length
// (without the terminating 0); writes at most cap bytes.
ISC_API int32_t isc_scope_options(char* out, int32_t cap)
{
   std::string s;
   for (const sim::ScopeOption& o : sim::ScopeMovieOptions())
   {
      char v[32];
      std::snprintf(v, sizeof v, "%.17g", o.value);
      std::string names;
      if (const std::vector<std::string>* list = sim::ScopeOptionNames(o.name))
         for (size_t i = 0; i < list->size(); ++i)
            names += (i ? "|" : "") + (*list)[i];
      s += std::string(o.name) + "\t" + v + "\t" + o.help + "\t" + sim::ScopeOptionPart(o.name) + "\t" + names + "\n";
   }
   // The text options (bfp-maps): a sixth field "text"; their default is a string.
   for (const sim::ScopeTextOption& o : sim::ScopeTextOptions())
      s += std::string(o.name) + "\t" + o.value + "\t" + o.help + "\t" + sim::ScopeOptionPart(o.name) + "\t\ttext\n";
   if (out && cap > 0) {
      const size_t n = std::min(s.size(), static_cast<size_t>(cap - 1));
      std::memcpy(out, s.data(), n);
      out[n] = 0;
   }
   return static_cast<int32_t>(s.size());
}

// A BFP map image file for img("name") in bfp-maps (BfpMaps.h): its bytes (a TIFF) under its name; n = 0 removes it.
// Returns 0.
ISC_API int32_t isc_bfp_map_file(const char* name, const uint8_t* data, int32_t n)
{
   sim::ScopeRegisterBfpImage(name ? name : "", data, n > 0 ? static_cast<size_t>(n) : 0);
   return 0;
}

// Renders the movie of `spec` ("k=v k=v ...", see ScopeMovie.h) into out
// (frames * height * width uint16, frame-major). info[0..5] = width, height,
// frames, blinks, WideField dyes, WideField t1/2 in ms (-1 = never bleaches).
// Returns the pixel count the movie needs; renders only if
// capPixels >= that. -1 on a bad spec or a failure (message in errOut).
ISC_API int32_t isc_scope_movie(const char* spec, uint16_t* out, int32_t capPixels, int32_t* info,
                                char* errOut, int32_t errCap)
{
   auto fail = [&](const std::string& e) {
      if (errOut && errCap > 0) {
         const size_t n = std::min(e.size(), static_cast<size_t>(errCap - 1));
         std::memcpy(errOut, e.data(), n);
         errOut[n] = 0;
      }
      return -1;
   };
   if (!spec) return fail("no spec");
   try {
      sim::ScopeSpec s;
      std::string err;
      if (!sim::ParseScopeSpec(spec, s, err)) return fail(err);
      unsigned w, h;
      long n;
      sim::ScopeMovieDims(s, w, h, n);
      const bool stream = g_streamFrames;
      unsigned stripRows = 0;
      if (stream && (g_stripRows > 0 || (g_stripRows < 0 && sim::ScopeNeedsStrips(s, StripFramesInFlight(n)))))
      {
         sim::ScopeSpec sensor = s;
         sensor["window-rows"] = 1;   // (the strips' sensor cap)
         sim::ScopeSensorDims(sensor, w, h);
         stripRows = g_stripRows > 0 ? std::min(static_cast<unsigned>(g_stripRows), h) : sim::ScopeStripRows(s, StripFramesInFlight(n));
      }
      else
      {
         // (a side past 4096 px is never cut to 4096 without a word: it renders in strips, which need isc_movie_strips)
         sim::ScopeSpec sensor = s;
         sensor["window-rows"] = 1;
         unsigned sw = 0, sh = 0;
         sim::ScopeSensorDims(sensor, sw, sh);
         if (sim::ScopeSpecGet(s, "window-rows") <= 0 && (sw > w || sh > h))
            return fail("a field past 4096 px renders in strips (the viewer: frames written to the disk storage)");
      }
      const double need = static_cast<double>(w) * h * n;
      if (need > 2.0e9 && !stream) return fail("movie too large");
      if (info) { info[0] = (int32_t)w; info[1] = (int32_t)h; info[2] = (int32_t)n; info[3] = info[4] = info[5] = 0; }
      if (!stream && (!out || capPixels < need)) return static_cast<int32_t>(need);
      sim::ScopeMovieInfo mi;
      Progress prog;
      const bool ok = stripRows
         ? sim::RenderScopeMovieStrips(s, stripRows, [&](long f, unsigned y0, unsigned rows, const uint16_t* px) {
              return isc_js_movie_rows(px, static_cast<double>(rows) * w, static_cast<double>(f), y0, rows) != 0;
           }, mi, err, &prog.fn)
         : sim::RenderScopeMovie(s, [&](long f, const std::vector<uint16_t>& adu) {
              if (stream) return isc_js_movie_frame(adu.data(), static_cast<double>(adu.size()), static_cast<double>(f)) != 0;
              std::memcpy(out + static_cast<size_t>(f) * w * h, adu.data(), adu.size() * 2);
              return true;
           }, mi, err, &prog.fn);
      if (!ok) return fail(err);
      if (info) {
         info[3] = static_cast<int32_t>(mi.blinks);
         info[4] = static_cast<int32_t>(mi.dyes);
         info[5] = std::isfinite(mi.halfTimeSec) ? static_cast<int32_t>(std::min(2.0e9, mi.halfTimeSec * 1000.0)) : -1;
      }
      return stream ? 0 : static_cast<int32_t>(need);
   } catch (const std::bad_alloc&) {
      return fail("out of memory");
   } catch (...) {
      return fail("exception");
   }
}

// The resolved setup of a movie of `spec` as JSON (probes::ViewerSetupJson: light path, excitation, labels, the
// built-in linkages), for the viewer's light-path plot, BFP readout and data layers. Returns the length (without the
// terminating 0); fills out when cap > that (the JSON is kept from the sizing call to the filling call). -1 on a bad
// spec or a failure (message in errOut).
ISC_API int32_t isc_scope_setup(const char* spec, char* out, int32_t cap, char* errOut, int32_t errCap)
{
   static std::string lastSpec, last;
   if (!spec) return Fail(errOut, errCap, "no spec");
   try {
      if (lastSpec != spec || last.empty()) {
         sim::ScopeSpec s;
         std::string err, json;
         if (!sim::ParseScopeSpec(spec, s, err) || !probes::ViewerSetupJson(s, json, err)) return Fail(errOut, errCap, err);
         lastSpec = spec;
         last = std::move(json);
      }
      const int32_t n = static_cast<int32_t>(last.size());
      if (out && cap > n) {
         std::memcpy(out, last.data(), last.size());
         out[n] = 0;
      }
      return n;
   } catch (...) {
      return Fail(errOut, errCap, "exception");
   }
}

// The Microscope view's panels (scope_panels.h): the list as JSON ([{id, title, slot}]). Returns the length (without
// the terminating 0); fills out when cap > that.
ISC_API int32_t isc_scope_panels(char* out, int32_t cap)
{
   static const std::string list = probes::ScopePanelsJson();
   const int32_t n = static_cast<int32_t>(list.size());
   if (out && cap > n) {
      std::memcpy(out, list.data(), list.size());
      out[n] = 0;
   }
   return n;
}

// One panel of `spec` (probes::MakePanel): its JSON header and its floats. sizes[0] = the header's length (without
// the terminating 0), sizes[1] = the float count; header is filled when hcap > sizes[0], out when fcap >= sizes[1]
// (the panel is kept from the sizing call to the filling call, and freed once both are delivered). 0, or -1 on a
// failure (message in errOut).
ISC_API int32_t isc_scope_panel(const char* spec, const char* id, const char* params, int32_t scale, char* header,
                                int32_t hcap, float* out, int32_t fcap, int32_t* sizes, char* errOut, int32_t errCap)
{
   static std::string lastKey;
   static probes::PanelContent last;
   static bool headerSent = false, floatsSent = false;
   if (!spec || !id) return Fail(errOut, errCap, "no spec");
   try {
      const std::string key = std::string(spec) + "|" + id + "|" + (params ? params : "") + "|" + std::to_string(scale);
      if (lastKey != key || last.header.empty()) {
         std::string err;
         lastKey.clear();
         if (!probes::MakePanel(spec, id, params ? params : "", scale, last, err)) return Fail(errOut, errCap, err);
         if (last.data.size() > 0x7fffffff) return Fail(errOut, errCap, "panel too large");
         lastKey = key;
         headerSent = floatsSent = false;
      }
      const int32_t hn = static_cast<int32_t>(last.header.size()), fn = static_cast<int32_t>(last.data.size());
      if (sizes) {
         sizes[0] = hn;
         sizes[1] = fn;
      }
      if (header && hcap > hn) {
         std::memcpy(header, last.header.data(), last.header.size());
         header[hn] = 0;
         headerSent = true;
      }
      if (out && fcap >= fn) {
         std::memcpy(out, last.data.data(), last.data.size() * sizeof(float));
         floatsSent = true;
      }
      if (headerSent && floatsSent) {   // delivered: free it
         last = probes::PanelContent();
         lastKey.clear();
      }
      return 0;
   } catch (...) {
      return Fail(errOut, errCap, "exception");
   }
}

// A fluorescence movie in steps (GPU mode: the mean-field scenes with
// power-of-two FFTs, images deferred). Returns a handle, or -1 (message in
// errOut).
ISC_API int32_t isc_wf_begin(const char* spec, char* errOut, int32_t errCap)
{
   try {
      std::unique_ptr<WfSession> w(new WfSession);
      std::string err;
      if (!spec || !sim::ParseScopeSpec(spec, w->spec, err)) return Fail(errOut, errCap, err.empty() ? "no spec" : err);
      {
         // (a side past 4096 px renders in strips, on the CPU: isc_scope_movie with isc_movie_strips; never cut here)
         sim::ScopeSpec sensor = w->spec;
         sensor["window-rows"] = 1;
         unsigned sw = 0, sh = 0, mw = 0, mh = 0;
         long n = 0;
         sim::ScopeSensorDims(sensor, sw, sh);
         sim::ScopeMovieDims(w->spec, mw, mh, n);
         if (sim::ScopeSpecGet(w->spec, "window-rows") <= 0 && (sw > mw || sh > mh))
            return Fail(errOut, errCap, "a field past 4096 px renders in strips (isc_scope_movie with isc_movie_strips)");
      }
      if (!w->movie.Begin(w->spec, true, err)) return Fail(errOut, errCap, err);
      const int32_t h = g_wfNext++;
      g_wf[h] = std::move(w);
      return h;
   } catch (...) {
      return Fail(errOut, errCap, "exception");
   }
}

// The movie's mean-field scenes (populations that start mean-field; 0: no
// GPU work), and the one the job/set_images calls below act on.
ISC_API int32_t isc_wf_scenes(int32_t h)
{
   WfSession* w = Wf(h);
   return w ? w->movie.MeanFieldScenes() : -1;
}

ISC_API int32_t isc_wf_select(int32_t h, int32_t i)
{
   WfSession* w = Wf(h);
   if (!w || i < 0 || i >= w->movie.MeanFieldScenes()) return -1;
   w->sel = i;
   return 0;
}

// The GPU job of the selected scene. info[0..13] = NX, NY, nx, ny, fovX0,
// fovY0, cw, ch, kernels, planes, channels, has persistent, dyes, geometry;
// frac[0..1] = sub-cell shift. 0, or -1 if it cannot run on the GPU.
ISC_API int32_t isc_wf_job(int32_t h, int32_t* info, double* frac)
{
   WfSession* w = Wf(h);
   if (!w || w->sel >= w->movie.MeanFieldScenes() || !w->movie.MeanFieldScene(w->sel).MakeGpuJob(w->job)) return -1;
   const sim::PlaneGpuJob& j = w->job;
   w->deps.clear();
   for (const auto& ch : j.channels) {
      std::vector<int32_t> d;
      for (const auto& e : ch) {
         d.push_back(static_cast<int32_t>(e.key & 0xffffffffu));
         d.push_back(static_cast<int32_t>(e.key >> 32));
         d.push_back(e.p0);
         d.push_back(e.p1);
         d.push_back(e.two ? 1 : 0);
         d.push_back(Bits(e.w0));
         d.push_back(Bits(e.w1));
      }
      w->deps.push_back(std::move(d));
   }
   if (info) {
      const int32_t v[14] = {(int32_t)j.NX, (int32_t)j.NY, (int32_t)j.nx, (int32_t)j.ny, (int32_t)j.fovX0,
                             (int32_t)j.fovY0, (int32_t)j.cw, (int32_t)j.ch, (int32_t)j.kernels.size(),
                             (int32_t)j.planes.size(), (int32_t)j.channels.size(), j.hasPersistent ? 1 : 0,
                             (int32_t)w->movie.MeanFieldScene(w->sel).Dyes(), (int32_t)j.geometry};
      std::memcpy(info, v, sizeof v);
   }
   if (frac) {
      frac[0] = j.fracX;
      frac[1] = j.fracY;
   }
   return 0;
}

// Kernel i's half spectrum ((NX/2+1) x NY complex, interleaved); *p = its plane.
ISC_API const float* isc_wf_kernel(int32_t h, int32_t i, int32_t* p)
{
   WfSession* w = Wf(h);
   if (!w || i < 0 || i >= (int32_t)w->job.kernels.size()) return nullptr;
   if (p) *p = w->job.kernels[i].p;
   return reinterpret_cast<const float*>(w->job.kernels[i].spec->data());
}

// Plane i's cells; meta[0..2] = count, key low, key high; *absSum = sum |values|.
ISC_API const uint32_t* isc_wf_plane(int32_t h, int32_t i, int32_t* meta, float* absSum)
{
   WfSession* w = Wf(h);
   if (!w || i < 0 || i >= (int32_t)w->job.planes.size()) return nullptr;
   const auto& p = w->job.planes[i];
   if (meta) {
      meta[0] = (int32_t)p.cells.size();
      meta[1] = static_cast<int32_t>(p.key & 0xffffffffu);
      meta[2] = static_cast<int32_t>(p.key >> 32);
   }
   if (absSum) *absSum = p.absSum;
   return p.cells.data();
}

ISC_API const float* isc_wf_plane_values(int32_t h, int32_t i)
{
   WfSession* w = Wf(h);
   if (!w || i < 0 || i >= (int32_t)w->job.planes.size()) return nullptr;
   return w->job.planes[i].values.data();
}

// Channel c's deps, 7 int32 each: key low, key high, p0, p1, two, w0 bits,
// w1 bits.
ISC_API const int32_t* isc_wf_channel(int32_t h, int32_t c, int32_t* nDeps)
{
   WfSession* w = Wf(h);
   if (!w || c < 0 || c >= (int32_t)w->deps.size()) return nullptr;
   if (nDeps) *nDeps = (int32_t)(w->deps[c].size() / 7);
   return w->deps[c].data();
}

// The images of every job channel of the selected scene, channels * cw * ch floats.
ISC_API int32_t isc_wf_set_images(int32_t h, const float* data)
{
   WfSession* w = Wf(h);
   if (!w || !data) return -1;
   const size_t n = static_cast<size_t>(w->job.cw) * w->job.ch;
   std::vector<std::vector<float>> imgs(w->job.channels.size());
   for (size_t c = 0; c < imgs.size(); c++) imgs[c].assign(data + c * n, data + (c + 1) * n);
   return w->movie.SetMeanFieldImages(w->sel, imgs) ? 0 : -1;
}

// Every scene's images that are still missing, on the CPU; the selected
// scene's copied to out if given (channels * cw * ch floats).
ISC_API int32_t isc_wf_cpu_images(int32_t h, float* out)
{
   WfSession* w = Wf(h);
   if (!w) return -1;
   w->movie.ComputeCpuImages();
   if (out && w->sel < w->movie.MeanFieldScenes()) {
      const sim::PlaneImages& im = w->movie.MeanFieldScene(w->sel).Images();
      const size_t n = static_cast<size_t>(im.cw) * im.ch;
      size_t c = 0;
      if (!im.persistent.empty()) std::memcpy(out + n * c++, im.persistent.data(), n * 4);
      for (const auto& b : im.bleach) std::memcpy(out + n * c++, b.data(), n * 4);
   }
   return 0;
}

// The frames, as isc_scope_movie.
ISC_API int32_t isc_wf_movie(int32_t h, uint16_t* out, int32_t capPixels, int32_t* info, char* errOut, int32_t errCap)
{
   WfSession* w = Wf(h);
   if (!w) return Fail(errOut, errCap, "no WideField session");
   try {
      unsigned W, H;
      long n;
      sim::ScopeMovieDims(w->spec, W, H, n);
      const double need = static_cast<double>(W) * H * n;
      const bool stream = g_streamFrames;
      if (info) { info[0] = (int32_t)W; info[1] = (int32_t)H; info[2] = (int32_t)n; info[3] = info[4] = info[5] = 0; }
      if (!stream && (!out || capPixels < need)) return static_cast<int32_t>(need);
      sim::ScopeMovieInfo mi;
      std::string err;
      Progress prog;
      const bool ok = w->movie.Render([&](long f, const std::vector<uint16_t>& adu) {
         if (stream) return isc_js_movie_frame(adu.data(), static_cast<double>(adu.size()), static_cast<double>(f)) != 0;
         std::memcpy(out + static_cast<size_t>(f) * W * H, adu.data(), adu.size() * 2);
         return true;
      }, mi, err, &prog.fn);
      if (!ok) return Fail(errOut, errCap, err);
      if (info) {
         info[3] = static_cast<int32_t>(mi.blinks);
         info[4] = static_cast<int32_t>(mi.dyes);
         info[5] = std::isfinite(mi.halfTimeSec) ? static_cast<int32_t>(std::min(2.0e9, mi.halfTimeSec * 1000.0)) : -1;
      }
      return stream ? 0 : static_cast<int32_t>(need);
   } catch (const std::bad_alloc&) {
      return Fail(errOut, errCap, "out of memory");
   } catch (...) {
      return Fail(errOut, errCap, "exception");
   }
}

// ---- BrightField in steps (the worker split) ----
// The movie worker: the shared world and scene for spec, the per-source
// propagation deferred (defer != 0). Returns a handle, or -1 (message in errOut).
ISC_API int32_t isc_bf_begin(const char* spec, int32_t defer, char* errOut, int32_t errCap)
{
   try {
      std::unique_ptr<BfSession> b(new BfSession);
      std::string err;
      if (!spec || !sim::ParseScopeSpec(spec, b->spec, err)) return Fail(errOut, errCap, err.empty() ? "no spec" : err);
      if (!b->movie.Begin(b->spec, defer != 0, err)) return Fail(errOut, errCap, err);
      const int32_t h = g_bfNext++;
      g_bf[h] = std::move(b);
      return h;
   } catch (...) {
      return Fail(errOut, errCap, "exception");
   }
}

// A helper: the same scene from the movie worker's phase screens (no world).
// phase: slices x gridNx x gridNy floats; atten: the same or null.
ISC_API int32_t isc_bf_begin_phase(const char* spec, int32_t slices, double zTopUm, double objectZUm, const float* phase,
                                   const float* atten, int32_t n, char* errOut, int32_t errCap)
{
   try {
      if (!phase || n <= 0) return Fail(errOut, errCap, "no phase screens");
      std::unique_ptr<BfSession> b(new BfSession);
      std::string err;
      if (!spec || !sim::ParseScopeSpec(spec, b->spec, err)) return Fail(errOut, errCap, err.empty() ? "no spec" : err);
      std::vector<float> ph(phase, phase + n), at;
      if (atten) at.assign(atten, atten + n);
      if (!b->movie.BeginFromPhase(b->spec, slices, zTopUm, objectZUm, ph, at, err)) return Fail(errOut, errCap, err);
      const int32_t h = g_bfNext++;
      g_bf[h] = std::move(b);
      return h;
   } catch (...) {
      return Fail(errOut, errCap, "exception");
   }
}

// info[0..8]: width, height, frames, sources, slices, gridNx, gridNy, atten (0/1),
// image already cached at the movie's focus (0/1: a repeat needs no helpers);
// geom[0..1]: zTopUm, objectZUm. The phase screens through isc_bf_phase /
// isc_bf_atten (pointers valid while the session lives; slices x gridNx x gridNy).
ISC_API int32_t isc_bf_info(int32_t h, int32_t* info, double* geom)
{
   BfSession* b = Bf(h);
   if (!b || !info || !geom) return -1;
   info[0] = (int32_t)b->movie.Width();
   info[1] = (int32_t)b->movie.Height();
   info[2] = (int32_t)b->movie.Frames();
   info[3] = b->movie.Sources();
   info[4] = b->movie.Slices();
   info[5] = (int32_t)b->movie.GridNx();
   info[6] = (int32_t)b->movie.GridNy();
   info[7] = b->movie.Atten().empty() ? 0 : 1;
   info[8] = b->movie.ImageCached() ? 1 : 0;
   geom[0] = b->movie.ZTopUm();
   geom[1] = b->movie.ObjectZUm();
   return 0;
}
ISC_API const float* isc_bf_phase(int32_t h)
{
   BfSession* b = Bf(h);
   return b && !b->movie.Phase().empty() ? b->movie.Phase().data() : nullptr;
}
ISC_API const float* isc_bf_atten(int32_t h)
{
   BfSession* b = Bf(h);
   return b && !b->movie.Atten().empty() ? b->movie.Atten().data() : nullptr;
}

// Source s's camera image (width x height floats) at the movie's focus.
ISC_API int32_t isc_bf_source_image(int32_t h, int32_t s, float* out)
{
   BfSession* b = Bf(h);
   if (!b || !out) return -1;
   try {
      std::string err;
      if (!b->movie.SourceImage(s, b->img, err)) return -1;
      std::memcpy(out, b->img.data(), b->img.size() * sizeof(float));
      return 0;
   } catch (...) {
      return -1;
   }
}

// All sources' images (sources x width x height floats, source-major): the
// movie's image is formed from them as the single-worker path forms it.
ISC_API int32_t isc_bf_set_sources(int32_t h, const float* slots)
{
   BfSession* b = Bf(h);
   if (!b || !slots) return -1;
   try {
      return b->movie.SetSourceImages(slots) ? 0 : -1;
   } catch (...) {
      return -1;
   }
}

// The frames, as isc_scope_movie (without images set, the scene computes them).
ISC_API int32_t isc_bf_movie(int32_t h, uint16_t* out, int32_t capPixels, int32_t* info, char* errOut, int32_t errCap)
{
   BfSession* b = Bf(h);
   if (!b) return Fail(errOut, errCap, "no such session");
   try {
      const unsigned w = b->movie.Width(), hh = b->movie.Height();
      const long n = b->movie.Frames();
      const double need = static_cast<double>(w) * hh * n;
      if (need > 2.0e9) return Fail(errOut, errCap, "movie too large");
      if (info) { info[0] = (int32_t)w; info[1] = (int32_t)hh; info[2] = (int32_t)n; info[3] = info[4] = info[5] = 0; }
      if (!out || capPixels < need) return static_cast<int32_t>(need);
      sim::ScopeMovieInfo mi;
      std::string err;
      const bool ok = b->movie.Render([&](long f, const std::vector<uint16_t>& adu) {
         std::memcpy(out + static_cast<size_t>(f) * w * hh, adu.data(), adu.size() * 2);
         return true;
      }, mi, err);
      if (!ok) return Fail(errOut, errCap, err);
      return static_cast<int32_t>(need);
   } catch (...) {
      return Fail(errOut, errCap, "exception");
   }
}

ISC_API void isc_bf_end(int32_t h) { g_bf.erase(h); }

// ---- live imaging (sim::LiveScope: the camera's live mode, the sample's history) ----
// One sample per module instance (the viewer's live worker). isc_live_frame renders the next frame of `spec` and
// returns its pixel count (-1: a failure, message in errOut); the frame is at isc_live_image() until the next call.
// info[0..16] = width, height, t (s), lit seconds at the FOV centre before the frame, lit (0/1), epi, trans, blinks,
// dyes, drift x, y, z (nm), render ms, the frame's index in the sample's frame sequence, the pattern's angle and phase
// indices and its period (0: no pattern). countLight 0: the frame's light does not go into the history.
// isc_live_frames: the next n frames at once (a recording, LiveScope::Frames), one after another at isc_live_image();
// returns n x the pixel count, info as above (the first frame's t and lit seconds, the last one's drift).
// isc_live_paths(): how the last frame's fluorescence was drawn (LiveFrameInfo::paths, a JSON array of strings).
// isc_live_profile(1): collect the engine's timing phases (Timing.h) per frame; isc_live_profile_json() = the last
// frame's (TimingProfileTake: {"seconds", "phases": {name: {count, totalMs, meanMs, maxMs}}}).
// The threads every engine and core call may use (the threaded module; 0: all, up to 8): the viewer leaves some cores
// to the computer and the page (2026-11-11). The plain module runs serially either way.
ISC_API void isc_set_threads(int32_t n)
{
#if ISC_PARALLEL_THREADS
   sim::ParallelThreadCap().store(n > 0 ? static_cast<unsigned>(n) : 0u);
#endif
   isc::SetWorldThreads(n > 0 ? n : 0);
}
static sim::LiveScope g_live;
static std::vector<uint16_t> g_liveImage;
static int32_t g_liveW = 0, g_liveH = 0;   // the last call's frame size (its last frame ends g_liveImage)
static std::vector<uint16_t> g_liveView;
static std::string g_liveViewJson = "{}";
static std::string g_livePaths = "[]", g_liveProfile = "{}";
ISC_API int32_t isc_live_frames(const char* spec, int32_t n, int32_t countLight, double* info, char* errOut,
                                int32_t errCap)
{
   std::string err;
   sim::ScopeSpec s;
   sim::LiveFrameInfo li;
   if (!sim::ParseScopeSpec(spec ? spec : "", s, err) || !g_live.Frames(s, n, countLight != 0, g_liveImage, li, err))
   {
      if (errOut && errCap > 0)
      {
         const size_t n = std::min(err.size(), static_cast<size_t>(errCap - 1));
         std::memcpy(errOut, err.data(), n);
         errOut[n] = 0;
      }
      return -1;
   }
   if (info)
   {
      const double v[17] = { static_cast<double>(li.width), static_cast<double>(li.height), li.tSec, li.litSec,
                             li.lit ? 1.0 : 0.0, li.epi ? 1.0 : 0.0, li.trans ? 1.0 : 0.0,
                             static_cast<double>(li.blinks), static_cast<double>(li.dyes), li.drift.x, li.drift.y,
                             li.drift.z, li.renderMs, static_cast<double>(li.frame),
                             static_cast<double>(li.patternAngle), static_cast<double>(li.patternPhase),
                             static_cast<double>(li.patternPeriod) };
      std::memcpy(info, v, sizeof v);
   }
   g_livePaths = li.paths;
   g_liveW = li.width;
   g_liveH = li.height;
   if (sim::TimingCollect().load())
      g_liveProfile = sim::TimingProfileTake();
   return static_cast<int32_t>(g_liveImage.size());
}
// The ground truth of the movie a settings file describes (a Record's file, settings_file.h RenderMovie: the cli's
// --settings f --gt-out), made by rendering it again with the sink on (GroundTruth.h; the frames are dropped). The
// files packed into one buffer, isc_scope_gt_data(): per file its name, a newline, its size in bytes (decimal), a
// newline, the bytes. The localization table's threshold minCore (photons in a blink's core, the 500 x 500 nm square
// around it: GroundTruth::kCoreBoxNm), the volumes' voxel (nm; 0: none), dyeCsv 0 leaves dyes.csv out (the volumes
// stay). Returns the buffer's size, or -1 with the error in isc_scope_gt_error().
// With Module.onGtFile set, each file goes there as it is made instead (nothing packed; returns their bytes in all).
// Progress: Module.onMovieProgress(stage, fraction, detail): "setup" 0 (the sample, the PSF, the light history: no
// fraction; most of a short movie's time), "ground truth" per frame (fraction of the frames, detail {"frame","frames"}),
// "files" 1 (the dyes' sites, the tables and stacks).
// In two steps (the viewer starts the first while its Save box is open): isc_scope_gt_run(settingsJson, runMin,
// dyeCsv) renders the movie with the sink on and keeps it (0, or -1 with the error); isc_scope_gt_files(minCore,
// volLateralNm, volAxialNm, dyeCsv, keep) writes its files, and lets it go unless keep (files for other options can
// follow; the viewer makes them as the run ends, for the options the box shows). The same files as
// isc_scope_gt(minCore, ...) when runMin <= minCore (rows are kept from runMin, the table cut at minCore) and the run's
// dyeCsv is the files' or 1 (the dyes' sites are found only for dyes.csv).
static std::string g_gt, g_gtErr;
static std::unique_ptr<sim::GroundTruth> g_gtRun;
// The photon arrivals' options (engine/outputs/PhotonArrivals.h ParsePhotonOptions: "on=1 format=npz sources=dyes ..."; an
// empty text: off) of the next isc_scope_gt_run (which photons) and isc_scope_gt_files (the file's format and
// columns). 0, or -1 with the error in isc_scope_gt_error().
static sim::PhotonOptions g_gtPhotons;
ISC_API int32_t isc_scope_gt_photons(const char* options)
{
   sim::PhotonOptions o;
   std::string err;
   if (!sim::ParsePhotonOptions(options ? options : "", o, err))
   {
      g_gtErr = err;
      return -1;
   }
   g_gtPhotons = o;
   return 0;
}
ISC_API int32_t isc_scope_gt_run(const char* settingsJson, double runMin, int32_t dyeCsv)
{
   g_gtRun.reset();
   g_gtErr.clear();
   try
   {
      settings::Loaded loaded;
      if (!settings::ReadText(settingsJson ? settingsJson : "", {}, loaded, g_gtErr))
         return -1;
      long total = 0;
      if (loaded.recordFrom >= 0)
         for (size_t i = static_cast<size_t>(loaded.recordFrom); i < loaded.history.size(); ++i)
            total += loaded.history[i].n;
      else
      {
         unsigned w, h;
         sim::ScopeMovieDims(loaded.spec, w, h, total);
      }
      std::unique_ptr<sim::GroundTruth> kept(new sim::GroundTruth);
      sim::GroundTruth& gt = *kept;
      gt.minCorePhotons = runMin;
      gt.writeDyeCsv = dyeCsv != 0;
      gt.framesUnused = true;   // (no camera noise, no lamp: the frames are dropped)
      gt.photons.opt = g_gtPhotons;
      settings::MovieRun run;
      bool filesSaid = false;
      isc_js_movie_progress("setup", 0, "");
      // A fresh sample that needs strips (a large field, isc_movie_strips' rule): rendered in strips, each strip's
      // ground truth (GroundTruth::Window).
      unsigned stripRows = 0, strips = 1;
      if (loaded.recordFrom < 0 && loaded.history.empty() && g_stripRows != 0 &&
          (g_stripRows > 0 || sim::ScopeNeedsStrips(loaded.spec, StripFramesInFlight(total))))
      {
         sim::ScopeSpec sensor = loaded.spec;
         sensor["window-rows"] = 1;
         unsigned w = 0, h = 0;
         sim::ScopeSensorDims(sensor, w, h);
         stripRows = g_stripRows > 0 ? std::min(static_cast<unsigned>(g_stripRows), h) : sim::ScopeStripRows(loaded.spec, StripFramesInFlight(total));
         strips = (h + stripRows - 1) / stripRows;
      }
      if (stripRows)
      {
         sim::GroundTruthScope scope(&gt);
         Progress pr;
         long calls = 0;
         sim::ScopeMovieInfo mi;
         const double all = static_cast<double>(std::max(1L, total)) * strips;
         if (!sim::RenderScopeMovieStrips(loaded.spec, stripRows, [&](long, unsigned, unsigned, const uint16_t*) {
                const double frac = std::min(1.0, ++calls / all);
                if (frac < 1)
                   pr.fn("ground truth", frac, "{\"frame\":" + std::to_string(static_cast<long>(frac * total)) +
                                                  ",\"frames\":" + std::to_string(total) + "}");
                else if (!filesSaid)
                {
                   isc_js_movie_progress("files", 1, "");
                   filesSaid = true;
                }
                return true;
             }, mi, g_gtErr))
            return -1;
      }
      else
      {
         sim::GroundTruthScope scope(&gt);
         Progress pr;
         if (!settings::RenderMovie(loaded, [&](long f, const std::vector<uint16_t>&, unsigned, unsigned) {
                const double frac = total > 0 ? std::min(1.0, static_cast<double>(f + 1) / total) : 1.0;
                if (frac < 1)
                   pr.fn("ground truth", frac, "{\"frame\":" + std::to_string(f + 1) + ",\"frames\":" + std::to_string(total) + "}");
                else if (!filesSaid)   // the last frame: the dyes' sites (Render's end) and the files come next
                {
                   isc_js_movie_progress("files", 1, "");
                   filesSaid = true;
                }
                return true;
             }, run, g_gtErr))
            return -1;
      }
      if (!filesSaid)
         isc_js_movie_progress("files", 1, "");
      g_gtRun = std::move(kept);
      return 0;
   }
   catch (const std::exception& e)
   {
      g_gtErr = e.what();
      return -1;
   }
}
ISC_API double isc_scope_gt_files(double minCore, double volLateralNm, double volAxialNm, int32_t dyeCsv, int32_t keep)
{
   g_gt.clear();
   g_gtErr.clear();
   if (!g_gtRun)
   {
      g_gtErr = "no ground truth rendered (isc_scope_gt_run)";
      return -1;
   }
   try
   {
      std::unique_ptr<sim::GroundTruth> kept;
      if (!keep)
         kept = std::move(g_gtRun);
      sim::GroundTruth& gt = keep ? *g_gtRun : *kept;
      gt.writeDyeCsv = dyeCsv != 0;
      // The photon list as now asked for: the run's photons (its sources, limit and cycle), this call's format and
      // columns; a run without the photons has none to write.
      if (g_gtPhotons.on && !(gt.photons.opt.on && gt.photons.opt.SameRun(g_gtPhotons)))
      {
         g_gtErr = "the ground truth's run holds no such photon list (isc_scope_gt_photons before isc_scope_gt_run)";
         return -1;
      }
      const sim::PhotonOptions ranWith = gt.photons.opt;
      if (g_gtPhotons.on)
         gt.photons.opt = g_gtPhotons;
      else
         gt.photons.opt.on = false;
      double delivered = 0;
      // (packed: a file that comes in parts -- a name again right after itself -- is one entry)
      std::string lastName, lastBytes;
      const auto pack = [&]() {
         if (lastName.empty())
            return;
         g_gt += lastName;
         g_gt += '\n';
         g_gt += std::to_string(lastBytes.size());
         g_gt += '\n';
         g_gt += lastBytes;
         std::string().swap(lastBytes);
         lastName.clear();
      };
      gt.Files([&](const std::string& name, std::string&& bytes) {
         if (isc_js_gt_file(name.c_str(), bytes.data(), static_cast<double>(bytes.size())))
         {
            delivered += static_cast<double>(bytes.size());
            std::string().swap(bytes);
            return;
         }
         if (name == lastName)
            lastBytes += bytes;
         else
         {
            pack();   // let it go before the next file is made
            lastName = name;
            lastBytes = std::move(bytes);
         }
         std::string().swap(bytes);
      }, minCore, volLateralNm, volAxialNm);
      pack();
      gt.photons.opt = ranWith;
      return g_gt.empty() ? delivered : static_cast<double>(g_gt.size());
   }
   catch (const std::exception& e)
   {
      g_gtErr = e.what();
      return -1;
   }
}
ISC_API double isc_scope_gt(const char* settingsJson, double minCore, double volLateralNm, double volAxialNm,
                            int32_t dyeCsv)
{
   g_gt.clear();
   if (isc_scope_gt_run(settingsJson, minCore, dyeCsv) < 0)
      return -1;
   return isc_scope_gt_files(minCore, volLateralNm, volAxialNm, dyeCsv, 0);
}
ISC_API const char* isc_scope_gt_data() { return g_gt.data(); }
ISC_API const char* isc_scope_gt_error() { return g_gtErr.c_str(); }
ISC_API void isc_scope_gt_free()
{
   std::string().swap(g_gt);
}

ISC_API int32_t isc_live_frame(const char* spec, int32_t countLight, double* info, char* errOut, int32_t errCap)
{
   return isc_live_frames(spec, 1, countLight, info, errOut, errCap);
}
ISC_API const uint16_t* isc_live_image() { return g_liveImage.data(); }
ISC_API const char* isc_live_paths() { return g_livePaths.c_str(); }
// (2026-11-25) The last live frame as the page shows it (web/live/live.js: the view's job.view), so a remote server
// sends what is seen, not a 2048 px frame of 8 MB: the part [x, x + span] x [y, y + span] (fractions of the frame's
// width and height) in means of b x b pixels, b = the most that keeps the part at least px pixels across (1: the
// pixels themselves). Returns the shown image's pixel count (-1: no frame), at isc_live_view_image();
// isc_live_view_json() = {"shown": {"w", "h", "x0", "y0", "bin"}} (x0, y0: its first pixel in the frame). The display
// range, the level bar and the saturation count are the page's, from the image it shows (the user's choice,
// 2026-11-26). The page's own module does the same for its frames (one display path).
ISC_API int32_t isc_live_view(double x, double y, double span, int32_t px)
{
   const size_t W = static_cast<size_t>(std::max(0, g_liveW)), H = static_cast<size_t>(std::max(0, g_liveH));
   if (!W || !H || g_liveImage.size() < W * H)
      return -1;
   const uint16_t* fr = g_liveImage.data() + (g_liveImage.size() - W * H);   // (the last frame of a chunk)
   if (!(span > 0) || span > 1)
      span = 1;
   x = std::min(std::max(std::isfinite(x) ? x : 0.0, 0.0), 1.0 - span);
   y = std::min(std::max(std::isfinite(y) ? y : 0.0, 0.0), 1.0 - span);
   size_t x0 = static_cast<size_t>(std::floor(x * W)), y0 = static_cast<size_t>(std::floor(y * H));
   const size_t x1 = std::min(W, static_cast<size_t>(std::ceil((x + span) * W))),
                y1 = std::min(H, static_cast<size_t>(std::ceil((y + span) * H)));
   const size_t cw = std::max<size_t>(1, x1 - std::min(x0, x1 - 1)), ch = std::max<size_t>(1, y1 - std::min(y0, y1 - 1));
   x0 = x1 - cw;
   y0 = y1 - ch;
   const size_t bin = px > 0 ? std::max<size_t>(1, std::min(cw, ch) / static_cast<size_t>(px)) : 1;
   const size_t w = std::max<size_t>(1, cw / bin), h = std::max<size_t>(1, ch / bin);
   g_liveView.resize(w * h);
   const uint32_t nb = static_cast<uint32_t>(bin * bin);
   for (size_t j = 0; j < h; j++)
      for (size_t i = 0; i < w; i++)
      {
         uint32_t sum = 0;
         for (size_t v = 0; v < bin; v++)
         {
            const uint16_t* row = fr + (y0 + j * bin + v) * W + x0 + i * bin;
            for (size_t u = 0; u < bin; u++)
               sum += row[u];
         }
         g_liveView[j * w + i] = static_cast<uint16_t>((sum + nb / 2) / nb);
      }
   g_liveViewJson = "{\"shown\":{\"w\":" + std::to_string(w) + ",\"h\":" + std::to_string(h) + ",\"x0\":" +
                    std::to_string(x0) + ",\"y0\":" + std::to_string(y0) + ",\"bin\":" + std::to_string(bin) + "}}";
   return static_cast<int32_t>(w * h);
}
ISC_API const uint16_t* isc_live_view_image() { return g_liveView.data(); }
ISC_API const char* isc_live_view_json() { return g_liveViewJson.c_str(); }
ISC_API void isc_live_reset() { g_live.Reset(); }
// The live loop's spare time (2026-11-13, web/live/live.js's job.prefetchMs): warm the core's caches around the spec's FOV (LiveScope::Prefetch). 1 when
// the whole margin is done, else 0.
ISC_API int32_t isc_live_prefetch(const char* spec, double marginUm, double budgetMs)
{
   std::string err;
   sim::ScopeSpec s;
   if (!sim::ParseScopeSpec(spec ? spec : "", s, err))
      return 0;
   return g_live.Prefetch(s, marginUm, budgetMs) ? 1 : 0;
}
// The dye cache's cap of the worlds made from now on (sim::SetDyeCacheDyes): the page sets it by the device's memory.
ISC_API void isc_dye_cache_dyes(double dyes) { sim::SetDyeCacheDyes(dyes); }
// The live loop's spare time (2026-11-29, web/live/live.js's live-prefetch job): the mean-field scenes' dye tiles within
// marginUm of the spec's FOV (LiveScope::PrefetchTiles). 1 when none is missing, else 0 (the budget ran out).
ISC_API int32_t isc_live_prefetch_tiles(const char* spec, double marginUm, double budgetMs)
{
   std::string err;
   sim::ScopeSpec s;
   if (!sim::ParseScopeSpec(spec ? spec : "", s, err))
      return 1;
   return g_live.PrefetchTiles(s, marginUm, budgetMs) ? 1 : 0;
}
// A saved session's light replayed (LiveScope::Advance: what isc_live_frames(spec, n, countLight) does to the sample,
// without rendering). 0, or -1 (message in errOut). isc_live_time(): the sample's time (s since the world was made).
ISC_API int32_t isc_live_advance(const char* spec, int32_t n, int32_t countLight, char* errOut, int32_t errCap)
{
   std::string err;
   sim::ScopeSpec s;
   if (!sim::ParseScopeSpec(spec ? spec : "", s, err) || !g_live.Advance(s, n, countLight != 0, err))
      return Fail(errOut, errCap, err);
   return 0;
}
ISC_API double isc_live_time() { return g_live.TimeSec(); }
ISC_API void isc_live_profile(int32_t on)
{
   sim::TimingCollect() = on != 0;
   sim::TimingProfileTake();   // starts afresh
   g_liveProfile = "{}";
}
ISC_API const char* isc_live_profile_json() { return g_liveProfile.c_str(); }

// What the engine's caches hold (MemoryReport.h: ScopeMemoryReport, the live sample's light history and image, the
// open WebGPU movie sessions) and the heap's size: {"heapMB", "totalMB", "owners": [[name, MB], ...]}, largest first.
ISC_API const char* isc_memory_json()
{
   static std::string json;
   sim::MemoryReport r;
   sim::ScopeMemoryReport(r);
   r.Add("light-history", static_cast<double>(g_live.History().Bytes()));
   r.Add("live.image", sim::VectorBytes(g_liveImage));
   double wf = 0.0;
   for (const auto& kv : g_wf)
   {
      for (const auto& p : kv.second->job.planes)
         wf += sim::VectorBytes(p.cells) + sim::VectorBytes(p.values);
      wf += sim::VectorBytes(kv.second->cpu);
   }
   r.Add("wf.gpu-jobs", wf);
#if defined(__EMSCRIPTEN__)
   const double heap = static_cast<double>(__builtin_wasm_memory_size(0)) * 65536.0;
#else
   const double heap = 0.0;
#endif
   json = r.Json(heap);
   return json.c_str();
}

ISC_API void isc_wf_end(int32_t h)
{
   g_wf.erase(h);
}

} // extern "C"
