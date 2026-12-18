// insiliscope_cli -- headless cell-field movies: window/seed -> dye blinks
// (core) -> frames (the engine, engine/, via
// sim::RenderScopeMovie, the same pipeline as the inSiliScope camera's
// precomputed CellField stack and the viewer's movie panel) -> 16-bit
// multi-page TIFF. PSF: the adapter's default GibsonLanniZernike (C++), or
// Gaussian with --psf-model Gaussian.
//
//   insiliscope_cli --out movie.tif [--seed 42] [--x 0 --y 0] [--frames 1000] ...
//   insiliscope_cli --help
// With drift (--drift-xy-nm-per-sqrt-sec / --drift-z-nm-per-sqrt-sec), the
// true per-frame drift goes to <out without .tif>.drift.csv. Diagnostic
// outputs (--setup-json, --photons-out, --psf-out, ...: scope_probes.h) are
// read-only views of the same movie for the docs' physics figures. --serve
// runs many commands in one process (one per stdin line).
#include "scope/LiveScope.h"
#include "scope/MemoryBudget.h"
#include "base/MemoryReport.h"
#include "lightfield/Excitation.h"
#include "outputs/GroundTruth.h"
#include "scope/Movie.h"
#include "scope_probes.h"
#include "settings_file.h"
#include "tiff_writer.h"
#include "insiliscope/version.h"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <new>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {

void Usage()
{
   std::printf("insiliscope_cli " ISC_VERSION "\n"
               "usage: insiliscope_cli --out file.tif [--option value ...]\n\n"
               "options (default):\n");
   for (const sim::ScopeOption& o : sim::ScopeMovieOptions())
      std::printf("  --%-20s %-8g %s\n", o.name, o.value, o.help);
   for (const sim::ScopeTextOption& o : sim::ScopeTextOptions())
      std::printf("  --%-20s %-8s %s\n", o.name, "\"\"", o.help);
   std::printf("  --spec <file>          options from a file (name=value per line; Micro-Manager's Renderer\n"
               "                         WriteScopeSpecTo writes one), later options override\n"
               "  --settings <f.isc.json>[:part,...]  the parts of a settings file (the viewer's Save settings:\n"
               "                         instrument, settings, sample, measurement; all but view by default), later\n"
               "                         files and options override; a measurement with a light history renders the\n"
               "                         live sample's next frames after that history (docs/dev/SAVE_SETTINGS.md)\n"
               "  --p.<name> <value>     any core world parameter (the prototype's names)\n"
               "  --zern.<j> <waves>     Zernike coefficient j (0-27), replacing the preset's\n"
               "  --mt-dye.<field> <v>   override a field of the microtubules' dye (fluorescent-pct, qy, ext-coeff,\n"
               "  --dye<N>.<field> <v>   on-sec, off-sec, ...: DyeFieldNames), or of dye slot N (1-3)\n"
               "\n"
               "geometry instead of a movie (same world, no rendering):\n"
               "  --geometry-json <file> write the cells around x, y as JSON (ScopeGeometryJson)\n"
               "  --geometry-um <um>     side of that square (160)\n"
               "  --geometry-detail 0|1  also cytoplasm meshes, microtubules and nuclear pores (0)\n"
               "\n"
               "diagnostic outputs (the docs' physics figures; read-only, no effect on the movie;\n"
               "without --out, only these are written):\n"
               "  --setup-json <file>    the resolved setup: camera, noise chain, light-path curves, labels and\n"
               "                         their states (spectra, rates, detected fraction), PSF request, BrightField\n"
               "  --presets-json <file>  the Quality and Drift preset tables (RenderPresets.h), Zernike presets\n"
               "  --photons-out <f.tif>  each frame's expected photons at the sensor, before the camera (float32)\n"
               "  --sources-out <f.tif>  the same per light source: a page per frame and source, named in its description\n"
               "  --history-before <k=v,...>  ... of a sample lit from clock 0 to start-sec with these options\n"
               "                         changed (lasers, filters, imager, dyes), the frames then under the spec's\n"
               "                         own (a rate history, as Micro-Manager's illumination history keeps it)\n"
               "  --psf-out <prefix>     the movie's PSF: .planes.tif, .cams.tif, .pupil.tif (wavefront), .json\n"
               "  --splat-out <f.tif>    one blink of 1 photon as a movie draws it (halo cut, interpolation)\n"
               "  --splat-at dx,dy,z     its offset from the centre pixel's centre (px) and height above focus (um)\n"
               "  --dyes-json <file>     dye sites, blink events and continuous windows in --dyes-rect\n"
               "  --dyes-rect x0,y0,x1,y1  world um (default: the FOV); --dyes-z zmin,zmax (um); --dyes-t t0,t1 (s)\n"
               "  --density-out <f.tif>  dye counts per z plane over the FOV (float32, as the mean field bins them)\n"
               "  --density-z zmin,zmax,nz  its planes (0,4,8); --density-up <n> cells per pixel (1)\n"
               "  --bf-screens-out <prefix>  the BrightField phase/attenuation screens per slice, .json\n"
               "  --nucleus-json <file>  the shaped nucleus surface of the cells within --geometry-um\n"
               "\n"
               "ground truth (with --out; docs/ground-truth.md):\n"
               "  --gt-out <dir>         write the ground truth to dir (see its README.txt)\n"
               "  --gt-min n             localizations: photons in the 500 nm square around a blink (300)\n"
               "  --gt-volume xy,z       density stacks' voxel in nm (10,10; 0 = none)\n"
               "  --gt-photons <opts>    also the single photon arrivals on the sensor (t, x, y; a dye one photon per\n"
               "                         excitation-and-decay cycle): 1 for the defaults, or key=value pairs in quotes:\n"
               "                         format=npy|npz|csv sources=dyes,beads,background,dark subpixel=1\n"
               "                         columns=source,id,wavelength max=<photons> antibunch=0\n"
               "                         bin-ms=<ms> an image stack of the photons per time bin and pixel (photon_bins.tif,\n"
               "                         one image per bin) instead of the list (the viewer's Save box offers 1 ms)\n"
               "\n"
               "  --progress 1           print '@@isc-frame <k>' as frame k (1, 2, ...) is written (a front end's\n"
               "                         progress bar; tools/isc_render.py)\n"
               "  --estimate 1           print what the movie would take and stop: its size, the TIFF's bytes, the\n"
               "                         memory estimate against this machine's budget, the free disk space\n"
               "                         (a line '@@isc-estimate key=value ...' for a front end, then the same in words)\n"
               "  --bigtiff 1            write a BigTIFF (64-bit offsets) even below 4 GB; a movie that will not fit\n"
               "                         in a classic TIFF's 4 GB is a BigTIFF by itself\n"
               "  --strip-rows n         render the movie in strips of n sensor rows (every frame of one strip, then\n"
               "                         the next; memory for a strip, not the field); 0 (default): in strips only\n"
               "                         when a side passes 4096 px (up to 16384) or the field passes the memory\n"
               "                         budget, the strip height from it; -1: never\n"
               "  --serve                one command per stdin line (its arguments separated by tabs), each\n"
               "                         answered as a separate run would be, then a line '@@isc-done <exit code>';\n"
               "                         the process keeps its world and PSF kernel between commands\n");
}

// "a,b,c" -> n numbers; false if fewer.
bool ParseList(const char* text, double* out, int n)
{
   std::stringstream ss(text);
   std::string item;
   int k = 0;
   while (k < n && std::getline(ss, item, ','))
      out[k++] = std::atof(item.c_str());
   return k == n;
}

int RunCli(int argc, char** argv)
{
   std::string out, geometryOut;
   double geometryUm = 160.0;
   bool geometryDetail = false;
   // Diagnostic outputs (scope_probes.h).
   std::string sourcesOut;
   std::string setupOut, presetsOut, photonsOut, psfOut, splatOut, dyesOut, densityOut, bfScreensOut, nucleusOut;
   double splatAt[3] = { 0, 0, 0 }, dyesRect[4] = { 0, 0, 0, 0 }, dyesZ[2] = { -1e9, 1e9 }, dyesT[2] = { 0, 1 };
   double densityZ[3] = { 0, 4, 8 }, densityUp = 1;
   bool haveDyesRect = false;
   std::string historyBefore, gtOut, gtPhotons;
   double gtMin = 300, gtVol[2] = { 10, 10 };
   bool progress = false;   // --progress 1: a line per frame written
   bool estimate = false;   // --estimate 1: the sizes, memory and disk, no movie
   bool bigTiff = false;    // --bigtiff 1: a BigTIFF below 4 GB too
   long stripRowsArg = 0;   // --strip-rows n: strips of n rows; 0 when needed; -1 never
   sim::ScopeSpec spec;
   settings::Loaded loaded;   // --settings: the files' light history
   for (int i = 1; i < argc; i++) {
      const std::string a = argv[i];
      if (a == "--help" || a == "-h") { Usage(); return 0; }
      if (a == "--version") { std::printf("insiliscope_cli %s\n", ISC_VERSION); return 0; }
      if (a == "--out" && i + 1 < argc) { out = argv[++i]; continue; }
      if (a == "--geometry-json" && i + 1 < argc) { geometryOut = argv[++i]; continue; }
      if (a == "--geometry-um" && i + 1 < argc) { geometryUm = std::atof(argv[++i]); continue; }
      if (a == "--geometry-detail" && i + 1 < argc) { geometryDetail = std::atof(argv[++i]) != 0; continue; }
      if (a == "--history-before" && i + 1 < argc) { historyBefore = argv[++i]; continue; }
      if (a == "--gt-out" && i + 1 < argc) { gtOut = argv[++i]; continue; }
      if (a == "--gt-photons" && i + 1 < argc) { gtPhotons = argv[++i]; continue; }
      if (a == "--progress" && i + 1 < argc) { progress = std::atof(argv[++i]) != 0; continue; }
      if (a == "--estimate" && i + 1 < argc) { estimate = std::atof(argv[++i]) != 0; continue; }
      if (a == "--bigtiff" && i + 1 < argc) { bigTiff = std::atof(argv[++i]) != 0; continue; }
      if (a == "--strip-rows" && i + 1 < argc) { stripRowsArg = std::atol(argv[++i]); continue; }
      if (a == "--gt-volume" && i + 1 < argc) {
         if (!ParseList(argv[++i], gtVol, 2)) { std::fprintf(stderr, "--gt-volume needs 2 comma-separated numbers\n"); return 2; }
         continue;
      }
      if (a == "--gt-min" && i + 1 < argc) {
         if (std::strchr(argv[i + 1], ',') || !ParseList(argv[++i], &gtMin, 1)) { std::fprintf(stderr, "--gt-min needs one number (photons in the core)\n"); return 2; }
         continue;
      }
      if (i + 1 < argc) {
         struct { const char* name; std::string* dst; } paths[] = {
            { "--setup-json", &setupOut }, { "--presets-json", &presetsOut }, { "--photons-out", &photonsOut }, { "--sources-out", &sourcesOut },
            { "--psf-out", &psfOut }, { "--splat-out", &splatOut }, { "--dyes-json", &dyesOut },
            { "--density-out", &densityOut }, { "--bf-screens-out", &bfScreensOut }, { "--nucleus-json", &nucleusOut } };
         bool took = false;
         for (auto& p : paths)
            if (a == p.name) { *p.dst = argv[++i]; took = true; break; }
         if (took) continue;
         struct { const char* name; double* dst; int n; bool* flag; } lists[] = {
            { "--splat-at", splatAt, 3, nullptr }, { "--dyes-rect", dyesRect, 4, &haveDyesRect },
            { "--dyes-z", dyesZ, 2, nullptr }, { "--dyes-t", dyesT, 2, nullptr }, { "--density-z", densityZ, 3, nullptr },
            { "--density-up", &densityUp, 1, nullptr } };
         for (auto& l : lists)
            if (a == l.name) {
               if (!ParseList(argv[++i], l.dst, l.n)) {
                  std::fprintf(stderr, "%s needs %d comma-separated numbers\n", l.name, l.n);
                  return 2;
               }
               if (l.flag) *l.flag = true;
               took = true;
               break;
            }
         if (took) continue;
      }
      if (a == "--sim-beams" && i + 1 < argc) {
         // The beam matrix as one argument (rows "ux uy spot tiltX tiltY amp phase pol ellip phaseStep nm" separated
         // by ';'): its values as beam.<j>.<column> keys.
         std::vector<std::vector<double>> rows;
         std::string perr;
         if (!sim::ParseBeamMatrix(argv[++i], rows, perr)) { std::fprintf(stderr, "--sim-beams: %s\n", perr.c_str()); return 1; }
         for (size_t r = 0; r < rows.size(); ++r)
            for (size_t c = 0; c < rows[r].size(); ++c)
               spec["beam." + std::to_string(r) + "." + sim::BeamColumnNames()[c]] = rows[r][c];
         continue;
      }
      if (a == "--sim-phase-matrix" && i + 1 < argc) {
         // The phase matrix as one argument (a row per state of the cycle, angle x phases + phase; in each the opposing
         // beam pairs' phase differences in degrees; rows separated by ';'): its values as sim-pair-phase.<s>.<k> keys
         // (rows or pairs beyond the program's are left out).
         std::vector<std::vector<double>> rows;
         std::string perr;
         if (!sim::ParsePhaseMatrix(argv[++i], rows, perr)) { std::fprintf(stderr, "--sim-phase-matrix: %s\n", perr.c_str()); return 1; }
         for (size_t r = 0; r < rows.size(); ++r)
            for (size_t c = 0; c < rows[r].size(); ++c)
               spec["sim-pair-phase." + std::to_string(r) + "." + std::to_string(c)] = rows[r][c];
         continue;
      }
      if (a == "--spec" && i + 1 < argc) {
         // A spec file (name=value per line, e.g. Micro-Manager's Renderer
         // WriteScopeSpecTo): its options at this point, later ones override.
         std::ifstream f(argv[++i], std::ios::binary);
         std::stringstream text;
         text << f.rdbuf();
         std::string s = text.str(), err;
         s.erase(std::remove(s.begin(), s.end(), '\r'), s.end());
         if (!f || !sim::ParseScopeSpec(s, spec, err)) {
            std::fprintf(stderr, "--spec %s: %s\n", argv[i], f ? err.c_str() : "cannot read");
            return 2;
         }
         continue;
      }
      if (a == "--settings" && i + 1 < argc) {
         // A settings file's parts at this point (settings_file.h), later ones override.
         std::string path, err;
         std::vector<std::string> parts;
         settings::ParseArg(argv[++i], path, parts);
         loaded.spec = spec;
         loaded.warnings.clear();
         if (!settings::Read(path, parts, loaded, err)) {
            std::fprintf(stderr, "--settings %s: %s\n", argv[i], err.c_str());
            return 2;
         }
         for (const std::string& w : loaded.warnings) std::fprintf(stderr, "--settings %s: %s\n", path.c_str(), w.c_str());
         spec = loaded.spec;
         continue;
      }
      double v = 0.0;
      if (a.compare(0, 2, "--") == 0 && i + 1 < argc && sim::IsScopeTextOption(a.substr(2))) {
         sim::ScopeSpecSetText(spec, a.substr(2), argv[++i]);   // a text option (--bfp-maps "<equations>")
         continue;
      }
      if (a.compare(0, 2, "--") != 0 || i + 1 >= argc || !sim::ScopeOptionValue(a.substr(2), argv[i + 1], v) ||
          !sim::ScopeSpecSet(spec, a.substr(2), v)) {
         std::fprintf(stderr, "unknown or incomplete option %s\n\n", a.c_str());
         Usage();
         return 2;
      }
      i++;
   }
   // --history-before: the past's spec, the movie's with those options changed.
   sim::ScopeSpec past = spec;
   {
      std::stringstream ss(historyBefore);
      std::string item;
      while (std::getline(ss, item, ',')) {
         const size_t eq = item.find('=');
         double v = 0.0;
         if (eq == std::string::npos || !sim::ScopeOptionValue(item.substr(0, eq), item.substr(eq + 1).c_str(), v) ||
             !sim::ScopeSpecSet(past, item.substr(0, eq), v)) {
            std::fprintf(stderr, "--history-before: bad option '%s'\n", item.c_str());
            return 2;
         }
      }
   }
   {
      // Diagnostic outputs first; without --out they are all that is written.
      std::string err;
      bool any = false, ok = true;
      auto run = [&](const std::string& path, const char* what, const std::function<bool()>& fn) {
         if (path.empty() || !ok) return;
         any = true;
         if (!fn()) { std::fprintf(stderr, "%s %s: %s\n", what, path.c_str(), err.c_str()); ok = false; return; }
         std::printf("%s: %s\n", path.c_str(), what);
      };
      run(setupOut, "setup", [&] { return probes::SetupJson(spec, setupOut, err); });
      run(presetsOut, "presets", [&] { return probes::PresetsJson(presetsOut, err); });
      run(psfOut, "PSF", [&] { return probes::Psf(spec, psfOut, err); });
      run(splatOut, "splat", [&] { return probes::Splat(spec, splatAt[0], splatAt[1], splatAt[2], splatOut, err); });
      run(dyesOut, "dyes", [&] {
         if (!haveDyesRect) {
            unsigned W, H;
            long n;
            sim::ScopeMovieDims(spec, W, H, n);
            const double um = sim::ScopeSpecGet(spec, "pixel-nm") / 1000.0, x = sim::ScopeSpecGet(spec, "x"),
                         y = sim::ScopeSpecGet(spec, "y");
            dyesRect[0] = x - W * um / 2; dyesRect[1] = y - H * um / 2; dyesRect[2] = x + W * um / 2; dyesRect[3] = y + H * um / 2;
         }
         return probes::DyesJson(spec, dyesRect, dyesZ[0], dyesZ[1], dyesT[0], dyesT[1], dyesOut, err);
      });
      run(densityOut, "dye density", [&] {
         return probes::Density(spec, static_cast<int>(densityZ[2]), densityZ[0], densityZ[1], static_cast<int>(densityUp),
                                densityOut, err);
      });
      run(bfScreensOut, "BrightField screens", [&] { return probes::BrightfieldScreens(spec, bfScreensOut, err); });
      run(nucleusOut, "nuclei", [&] { return probes::NucleusJson(spec, geometryUm, nucleusOut, err); });
      // (--photons-out, --sources-out or both: the frames are rendered once)
      const std::string& photonsOrSources = photonsOut.empty() ? sourcesOut : photonsOut;
      run(photonsOrSources, "photons", [&] {
         sim::ScopeMovieInfo pinfo;
         if (!probes::Photons(spec, photonsOut, pinfo, err, historyBefore.empty() ? nullptr : &past, sourcesOut)) return false;
         std::printf("%s: %ld frames %ux%u (setup %.4f s), total %.4f s\n", photonsOrSources.c_str(), pinfo.frames, pinfo.width,
                     pinfo.height, pinfo.querySec, pinfo.totalSec);
         return true;
      });
      if (!ok) return 1;
      if (any && out.empty() && geometryOut.empty()) return 0;
   }
   if (!geometryOut.empty()) {
      std::string json, err;
      if (!sim::ScopeGeometryJson(spec, geometryUm, geometryDetail, json, err)) {
         std::fprintf(stderr, "%s\n", err.c_str());
         return 1;
      }
      FILE* f = std::fopen(geometryOut.c_str(), "wb");
      const bool wrote = f && std::fwrite(json.data(), 1, json.size(), f) == json.size();
      if (f) std::fclose(f);
      if (!wrote) { std::fprintf(stderr, "cannot write %s\n", geometryOut.c_str()); return 1; }
      std::printf("%s: geometry of %g um around (%g, %g), %zu bytes\n", geometryOut.c_str(), geometryUm,
                  sim::ScopeSpecGet(spec, "x"), sim::ScopeSpecGet(spec, "y"), json.size());
      return 0;
   }
   if (sim::ScopeSpecGet(spec, "prepare") >= 1) {
      // The world and the PSF kernel only (warms the memo and, with
      // --disk-cache 2, the kernel file); no TIFF.
      sim::ScopeMovieInfo info;
      std::string err;
      if (!sim::RenderScopeMovie(spec, [](long, const std::vector<uint16_t>&) { return true; }, info, err)) {
         std::fprintf(stderr, "%s\n", err.c_str());
         return 1;
      }
      std::printf("prepared: world %.2f s, PSF kernel %.2f s (disk-cache %g)\n", info.querySec, info.totalSec - info.querySec,
                  sim::ScopeSpecGet(spec, "disk-cache"));
      return 0;
   }
   // What the movie will take (2026-11-19): its TIFF's bytes, the memory estimate (scope/Movie.h) against this
   // machine's budget (MemoryBudget.h), the free space where it goes.
   unsigned W = 0, H = 0;
   long frames = 0;
   sim::ScopeMovieDims(spec, W, H, frames);
   const long slots = std::max(32L, 4L * static_cast<long>(std::thread::hardware_concurrency()));
   const int inFlight = static_cast<int>(std::max(1L, std::min(frames, slots)));
   // A movie in strips (2026-11-20, scope/Movie.h RenderScopeMovieStrips): asked for, or a side past 4096 px or a field
   // past the memory budget; not a measurement with a light history (its frames are the live sample's).
   unsigned stripRows = 0;
   if (stripRowsArg >= 0 && loaded.history.empty() && sim::ScopeSpecGet(spec, "window-rows") <= 0 &&
       (stripRowsArg > 0 || sim::ScopeNeedsStrips(spec, inFlight)))
   {
      sim::ScopeSpec sensor = spec;
      sensor["window-rows"] = 1;   // (the strips' sensor cap)
      sim::ScopeSensorDims(sensor, W, H);
      stripRows = stripRowsArg > 0 ? static_cast<unsigned>(std::min<long>(stripRowsArg, H)) : sim::ScopeStripRows(spec, inFlight);
   }
   const unsigned strips = stripRows ? (H + stripRows - 1) / stripRows : 1;
   sim::ScopeSpec stripSpec = spec;   // the first strip's window (its memory)
   if (stripRows)
   {
      const unsigned m = sim::ScopeStripMarginPx(spec);
      stripSpec["window-y0"] = 0;
      stripSpec["window-rows"] = std::min(H, stripRows + 2 * m);
   }
   const uint64_t fileBytes = TiffWriter::Bytes(W, H, static_cast<uint64_t>(std::max(0L, frames)), 2, 1u << 16);
   std::error_code fsErr;
   const std::filesystem::path outDir =
      out.empty() ? std::filesystem::current_path(fsErr) : std::filesystem::absolute(std::filesystem::path(out), fsErr).parent_path();
   const std::filesystem::space_info disk = std::filesystem::space(outDir, fsErr);
   const double diskFree = fsErr ? -1.0 : static_cast<double>(disk.available);
   const bool willBeBig = bigTiff || fileBytes + (64ull << 20) >= TiffWriter::kClassicLimit;
   if (estimate) {
      sim::ScopeMemoryEstimate e;
      std::string eerr;
      const double mem = sim::EstimateScopeMemory(stripSpec, inFlight, e, eerr) ? e.Total() : -1.0;
      const double budget = sim::MemoryBudgetBytes(), ram = sim::PhysicalMemoryBytes();
      std::printf("@@isc-estimate width=%u height=%u frames=%ld file=%.0f bigtiff=%d memory=%.0f budget=%.0f ram=%.0f "
                  "disk-free=%.0f strip-rows=%u strips=%u\n", W, H, frames, static_cast<double>(fileBytes), willBeBig ? 1 : 0, mem,
                  budget, ram, diskFree, stripRows ? stripRows : H, strips);
      std::printf("%ux%u px x %ld frames: a %.2f GB TIFF%s\n", W, H, frames, fileBytes / 1e9,
                  willBeBig ? " (a BigTIFF: past a classic TIFF's 4 GB)" : "");
      if (mem >= 0)
         std::printf("memory: ~%.2f GB estimated (%.4g dyes in %.0f um2, %d frames in flight) of a %.1f GB budget (%.1f GB RAM)\n",
                     mem / 1e9, e.dyes, e.fieldUm2, inFlight, budget / 1e9, ram / 1e9);
      else
         std::printf("memory: no estimate (%s)\n", eerr.c_str());
      if (diskFree >= 0) std::printf("disk: %.2f GB free in %s\n", diskFree / 1e9, outDir.string().c_str());
      if (stripRows)
         std::printf("in %u strips of %u rows (the memory above is a strip's)\n", strips, stripRows);
      const std::string over = sim::ScopeMemoryRefusal(stripSpec, inFlight);
      if (!over.empty()) std::printf("warning: %s\n", over.c_str());
      if (diskFree >= 0 && diskFree < static_cast<double>(fileBytes)) std::printf("warning: not enough disk space for the TIFF\n");
      return 0;
   }
   if (out.empty()) { Usage(); return 2; }
   if (diskFree >= 0 && diskFree < static_cast<double>(fileBytes)) {
      std::fprintf(stderr, "not enough disk space for %s: the movie (%ux%u px x %ld frames) needs %.2f GB, %.2f GB are free in %s\n",
                   out.c_str(), W, H, frames, fileBytes / 1e9, diskFree / 1e9, outDir.string().c_str());
      return 1;
   }
   {
      // The memory estimate made before a render: printed with ISC_TIMING=1; a warning when it is over this machine's
      // budget (the cli renders anyway: the adapter refuses).
      const char* timing = std::getenv("ISC_TIMING");
      if (timing && *timing && *timing != '0')
      {
         sim::ScopeMemoryEstimate e;
         std::string eerr;
         if (sim::EstimateScopeMemory(stripSpec, inFlight, e, eerr))
            std::printf("ISC_MEMORY estimate %.1f MB: base %.1f, kernels %.1f, dyes %.1f (%.4g dyes in %.0f um2), "
                        "images %.1f (%d frames in flight), grids %.1f\n",
                        e.Total() / 1e6, e.baseBytes / 1e6, e.kernelBytes / 1e6, e.dyeBytes / 1e6, e.dyes, e.fieldUm2,
                        e.imageBytes / 1e6, inFlight, e.sceneBytes / 1e6);
      }
      const std::string over = sim::ScopeMemoryRefusal(stripSpec, inFlight);
      if (!over.empty())
         std::fprintf(stderr, "warning: %s\n", over.c_str());
      if (stripRows)
         std::printf("%s: %ux%u px in %u strips of %u rows\n", out.c_str(), W, H, strips, stripRows);
   }
   if (!gtOut.empty()) {
      std::filesystem::create_directories(std::filesystem::path(gtOut), fsErr);   // (an error shows when its files are written)
   }

   TiffWriter tif(out, fileBytes, bigTiff);
   if (!tif.ok()) { std::fprintf(stderr, "%s\n", tif.error().c_str()); return 1; }
   if (tif.big())
      std::printf("%s: a BigTIFF (%.2f GB expected; open it in Fiji with Bio-Formats, napari or tifffile: plain ImageJ cannot)\n", out.c_str(), fileBytes / 1e9);
   const auto writeFailed = [&]() {
      std::fprintf(stderr, "%s\n", tif.error().empty() ? ("cannot write " + out).c_str() : tif.error().c_str());
      std::error_code ec;
      const std::filesystem::space_info now = std::filesystem::space(outDir, ec);
      if (!ec) std::fprintf(stderr, "(%.2f GB free in %s now; the movie needs %.2f GB)\n", now.available / 1e9,
                            outDir.string().c_str(), fileBytes / 1e9);
      return 1;
   };
   const auto written = [&](long f) {
      if (!progress) return;
      std::printf("@@isc-frame %ld\n", f + 1);
      std::fflush(stdout);
   };
   // --gt-out: every movie below fills it (GroundTruth.h); written when the frames are.
   sim::GroundTruth gt;
   gt.minCorePhotons = gtMin;
   if (!gtPhotons.empty() && gtPhotons != "0") {
      std::string perr;
      if (!sim::ParsePhotonOptions(gtPhotons == "1" ? "on=1" : "on=1 " + gtPhotons, gt.photons.opt, perr)) {
         std::fprintf(stderr, "--gt-photons: %s\n", perr.c_str());
         return 2;
      }
      if (gtOut.empty()) { std::fprintf(stderr, "--gt-photons needs --gt-out <dir>\n"); return 2; }
   }
   sim::GroundTruthScope gtScope(gtOut.empty() ? nullptr : &gt);
   const auto writeGt = [&]() {
      if (gtOut.empty()) return true;
      const auto tg = std::chrono::steady_clock::now();
      bool ok = true;
      std::string lastName;
      gt.Files([&](const std::string& name, std::string&& bytes) {
         if (!ok) return;
         const std::string path = gtOut + "/" + name;
         FILE* f = std::fopen(path.c_str(), name == lastName ? "ab" : "wb");   // (a name again: its next part)
         lastName = name;
         const bool wrote = f && std::fwrite(bytes.data(), 1, bytes.size(), f) == bytes.size();
         if (f) std::fclose(f);
         if (!wrote) { std::fprintf(stderr, "cannot write %s (does the directory exist?)\n", path.c_str()); ok = false; }
      }, gtMin, gtVol[0], gtVol[1]);
      if (!ok) return false;
      std::printf("%s: ground truth, %zu frames, %zu emitter rows, %zu continuous dyes (%.3f s)\n", gtOut.c_str(), gt.frames.size(),
                  gt.emitters.size(), gt.Dyes().size(), std::chrono::duration<double>(std::chrono::steady_clock::now() - tg).count());
      if (gt.photons.opt.on && gt.photons.refused)
         std::fprintf(stderr, "warning: no photon list. %s", gt.photons.Readme().c_str());
      else if (gt.photons.opt.on)
         std::printf("%s/%s: %lld photons\n", gtOut.c_str(), gt.photons.FileName().c_str(), static_cast<long long>(gt.photons.Total()));
      return true;
   };
   if (!loaded.history.empty()) {
      // A measurement with a light history (--settings): the live sample after it (its light replayed, LiveScope),
      // then the movie's frames as the live session's next ones (= the viewer's Record "continue the live sample").
      // A Record's file (recordFrom): the light before the Record replayed, then its recorded runs rendered, each
      // one LiveScope::Frames call with its own spec, as the viewer rendered them.
      std::string err;
      loaded.spec = spec;   // (the options after the files on top)
      const auto t0 = std::chrono::steady_clock::now();
      settings::MovieRun run;
      bool writeOk = true;
      if (!settings::RenderMovie(loaded, [&](long f, const std::vector<uint16_t>& page, unsigned w, unsigned h) {
             writeOk = tif.Page(page, w, h, f == 0 ? run.description + " version=" ISC_VERSION : std::string());
             if (writeOk) written(f);
             return writeOk;
          }, run, err)) {
         if (!writeOk) return writeFailed();
         std::fprintf(stderr, "%s\n", err.c_str());
         return 1;
      }
      if (!tif.Close()) return writeFailed();
      std::printf("%s: %ld frames %ux%u of the live sample at t = %.3f s after %zu runs of light (replay %.3f s), total %.3f s\n",
                  out.c_str(), run.frames, run.width, run.height, run.tFirst, run.before, run.replaySec,
                  std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
      return writeGt() ? 0 : 1;
   }
   sim::ScopeMovieInfo info;
   std::string err;
   bool writeOk = true;
   long stripCalls = 0, shown = -1;
   const bool ok = stripRows
      ? sim::RenderScopeMovieStrips(spec, stripRows, [&](long f, unsigned y0, unsigned n, const uint16_t* px) {
           writeOk = y0 == 0 ? tif.PageRows(px, n, W, H, f == 0 ? info.description + " version=" ISC_VERSION : "")
                             : tif.Rows(static_cast<uint64_t>(f), y0, n, px);
           // the progress as frames: the share of all strips' frames written
           const long done = ++stripCalls / static_cast<long>(strips) - 1;
           if (writeOk && done > shown) { shown = done; written(done); }
           return writeOk;
        }, info, err)
      : sim::RenderScopeMovie(spec, [&](long f, const std::vector<uint16_t>& adu) {
           writeOk = tif.Page(adu, info.width, info.height, f == 0 ? info.description + " version=" ISC_VERSION : "");
           if (writeOk) written(f);
           return writeOk;
        }, info, err);
   if (!writeOk) return writeFailed();
   if (!ok) { std::fprintf(stderr, "%s\n", err.c_str()); return 1; }
   if (!tif.Close()) return writeFailed();
   if (!writeGt()) return 1;
   if (sim::TimingPrinting()) {
      // What the caches hold after the movie (ISC_MEMORY lines).
      sim::MemoryReport mem;
      sim::ScopeMemoryReport(mem);
      mem.Log();
   }
   if (!info.driftNm.empty()) {
      // The true sample drift per frame (ground truth for drift correction).
      const std::string csv = (out.size() > 4 && out.compare(out.size() - 4, 4, ".tif") == 0 ? out.substr(0, out.size() - 4) : out) +
                              ".drift.csv";
      FILE* f = std::fopen(csv.c_str(), "wb");
      if (!f) { std::fprintf(stderr, "cannot write %s\n", csv.c_str()); return 1; }
      std::fprintf(f, "frame,dx_nm,dy_nm,dz_nm\n");
      for (size_t k = 0; k + 2 < info.driftNm.size(); k += 3)
         std::fprintf(f, "%zu,%.6f,%.6f,%.6f\n", k / 3, info.driftNm[k], info.driftNm[k + 1], info.driftNm[k + 2]);
      std::fclose(f);
      std::printf("%s: sample drift per frame\n", csv.c_str());
   }
   if (!info.patternStates.empty()) {
      // The structured pattern per frame (the frame program's state: ground truth for a reconstruction), with each
      // beam's phase in turns.
      const std::string csv = (out.size() > 4 && out.compare(out.size() - 4, 4, ".tif") == 0 ? out.substr(0, out.size() - 4) : out) +
                              ".pattern.csv";
      FILE* f = std::fopen(csv.c_str(), "wb");
      if (!f) { std::fprintf(stderr, "cannot write %s\n", csv.c_str()); return 1; }
      const sim::BeamSet set = sim::ScopeBeamSet(spec);
      const sim::ExcitationSpec es = sim::ScopeExcitationSpec(spec);
      std::fprintf(f, "frame,angle,phase,rotation_deg");
      for (size_t j = 0; j < set.beams.size(); ++j) std::fprintf(f, ",beam%zu_phase_turns", j);
      std::fprintf(f, "\n");
      for (size_t k = 0; k + 2 < info.patternStates.size(); k += 3) {
         const long fr = static_cast<long>(k / 3);
         const sim::PatternState st = sim::PatternStateAt(set, static_cast<long long>(es.frame) + fr, es.seed, es.expSec);
         std::fprintf(f, "%ld,%d,%d,%.6f", fr, static_cast<int>(info.patternStates[k]),
                      static_cast<int>(info.patternStates[k + 1]), info.patternStates[k + 2]);
         for (double ph : st.phaseTurns) std::fprintf(f, ",%.9f", ph);
         std::fprintf(f, "\n");
      }
      std::fclose(f);
      std::printf("%s: the pattern's state per frame\n", csv.c_str());
   }
   bool epi = false, trans = false;
   sim::ScopeLights(spec, epi, trans);
   if (trans && !epi)
      std::printf("%s: %ld frames %ux%u, BrightField (setup %.4f s), total %.4f s\n", out.c_str(), info.frames,
                  info.width, info.height, info.querySec, info.totalSec);
   else
      std::printf("%s: %ld frames %ux%u, %zu blinks, %ld dyes in continuous populations (setup %.4f s), total %.4f s\n",
                  out.c_str(), info.frames, info.width, info.height, info.blinks, info.dyes, info.querySec, info.totalSec);
   return 0;
}

// RunCli with what it throws said in words: an allocation that fails is "out of memory" with this machine's RAM and
// what to change (2026-11-19; was an unhandled exception: the process gone without a word).
int RunCliGuarded(int argc, char** argv)
{
   try {
      return RunCli(argc, argv);
   } catch (const std::bad_alloc&) {
      std::fflush(stdout);
      std::fprintf(stderr, "out of memory: the render needed more than this machine could give (%.1f GB of RAM). A smaller "
                   "field of view, fewer labelled structures or a lower Quality needs less; --estimate 1 shows the estimate "
                   "before a render\n", sim::PhysicalMemoryBytes() / 1e9);
      return 3;
   } catch (const std::exception& e) {
      std::fflush(stdout);
      std::fprintf(stderr, "error: %s\n", e.what());
      return 4;
   }
}

// --serve: many runs in one process (the docs' figure builder sends its cli
// commands this way). Each stdin line is one command's arguments, separated by
// tabs; it runs exactly as a separate process would, except that the movie
// cache (world, scenes, PSF kernel memo) stays warm between commands.
int Serve()
{
   std::setvbuf(stdout, nullptr, _IONBF, 0); // the reader waits for the done line
   std::string line;
   while (std::getline(std::cin, line)) {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      if (line.empty()) continue;
      std::vector<std::string> args{ "insiliscope_cli" };
      std::stringstream ss(line);
      std::string a;
      while (std::getline(ss, a, '\t'))
         if (!a.empty()) args.push_back(a);
      std::vector<char*> argv;
      for (std::string& x : args) argv.push_back(&x[0]);
      argv.push_back(nullptr);
      const int code = RunCliGuarded(static_cast<int>(args.size()), argv.data());
      std::fflush(stderr);
      std::printf("@@isc-done %d\n", code);
   }
   return 0;
}

} // namespace

int main(int argc, char** argv)
{
   if (argc == 2 && std::string(argv[1]) == "--serve") return Serve();
   return RunCliGuarded(argc, argv);
}
