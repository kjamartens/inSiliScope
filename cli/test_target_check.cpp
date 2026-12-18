// Copyright (c) 2026 insiliscope contributors
// SPDX-License-Identifier: BSD-3-Clause
// ctest test_target: the test specimen (specimen 4, engine/structure/testtarget.h), through the core's C ABI.
//   - geometry: the flat field covers its square, the Ronchi rulings half their cells, the 100 um grid's lines at
//     their pitch, a line grating's 10 lines at its pitch, the gradation's two columns opposite;
//   - polarity: positive + negative chrome layer = the slide;
//   - the equivalent dyes: 1e4 per um^2 of chrome (isc_density3d_in_window's ISC_DENSITY_TT_CHROME bit);
//   - single-molecule sites only on chrome (none on the clear glass), at the lattice's density on the flat field;
//   - the engine: the flat field at 1 kW/cm^2 under each Slide-* preset at 1 / 1.1 of the camera's range above the
//     offset (it saturates at 1.1), clipped at 2; BrightField: the chrome dark (OD 3); DNA-PAINT on the chrome's sites
//     (its target labelled): blinks on the chrome, no light on the glass beside it (no imager background).
//
//   test_target_check                         exit code 0 = all checks passed
//   test_target_check --pgm <file> x0 y0 x1 y1 px [neg] [bf|fl]
//                                             writes the window's cover (world um, px um per pixel) as an 8-bit PGM
#include "insiliscope/insiliscope.h"
#include "scope/Movie.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

int g_failures = 0;

void Check(bool ok, const char* what)
{
   std::printf("%s  %s\n", ok ? "ok  " : "FAIL", what);
   if (!ok)
      g_failures++;
}

IscWorld* MakeWorld(bool negative)
{
   IscParams* p = isc_params_new();
   isc_params_set(p, "specimen", ISC_SPECIMEN_TESTTARGET);
   isc_params_set(p, "ttPolarity", negative ? 1 : 0);
   IscWorld* w = isc_world_new(7, p);
   isc_params_free(p);
   const double label[2] = { 1.0, 1.0 };
   isc_world_set_label(w, ISC_STRUCT_TT_SITES, label, 2);
   return w;
}

struct Place {
   double x = 0, y = 0;
};
Place At(const char* name)
{
   double xy[2] = { 0, 0 };
   if (isc_testtarget_place(name, xy) != 0)
      std::printf("FAIL  place %s unknown\n", name);
   return { xy[0], xy[1] };
}

// The BF cover on a row of n pixels from (x0, y) to (x1, y), dy tall.
std::vector<float> Row(IscWorld* w, double x0, double x1, double y, double dy, int n)
{
   std::vector<float> v((size_t)n, 0.0f);
   isc_testtarget_coverage(w, x0, y - dy / 2, x1, y + dy / 2, -INFINITY, INFINITY, n, 1, 1, ISC_TT_COVER_BF, v.data());
   return v;
}

// Rising edges of a row above 0.5.
int Edges(const std::vector<float>& v, std::vector<int>* at = nullptr)
{
   int n = 0;
   for (size_t i = 1; i < v.size(); i++)
      if (v[i - 1] < 0.5f && v[i] >= 0.5f) {
         n++;
         if (at)
            at->push_back((int)i);
      }
   return n;
}

int Pgm(int argc, char** argv)
{
   if (argc < 8)
      return 2;
   const char* file = argv[2];
   const double x0 = std::atof(argv[3]), y0 = std::atof(argv[4]), x1 = std::atof(argv[5]), y1 = std::atof(argv[6]);
   const double px = std::atof(argv[7]);
   const bool neg = argc > 8 && std::atoi(argv[8]) != 0;
   const bool fl = argc > 9 && std::strcmp(argv[9], "fl") == 0;
   IscWorld* w = MakeWorld(neg);
   const int nx = std::max(1, (int)std::lround((x1 - x0) / px)), ny = std::max(1, (int)std::lround((y1 - y0) / px));
   std::vector<float> v((size_t)nx * ny, 0.0f);
   const auto t0 = std::chrono::steady_clock::now();
   isc_testtarget_coverage(w, x0, y0, x1, y1, -INFINITY, INFINITY, nx, ny, 1, fl ? ISC_TT_COVER_FLUOR : ISC_TT_COVER_BF,
                           v.data());
   const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
   float mx = 0;
   for (float f : v)
      mx = std::max(mx, f);
   FILE* f = std::fopen(file, "wb");
   if (!f)
      return 3;
   std::fprintf(f, "P5\n%d %d\n255\n", nx, ny);
   for (float q : v) {
      // BF: transmitted (chrome dark); FL: the cover scaled to its largest.
      const double t = fl ? (mx > 0 ? q / mx : 0) : 1 - std::min(1.0f, q);
      std::fputc((int)std::lround(255 * std::min(1.0, std::max(0.0, t))), f);
   }
   std::fclose(f);
   std::printf("%d x %d px in %.1f ms (max %.4g)\n", nx, ny, ms, mx);
   isc_world_free(w);
   return 0;
}

// The photons at the sensor of the last Movie(..., true), frame by frame (beside its expected electrons).
std::vector<std::vector<float>> g_sensor;

// A movie of a spec: with wantPhotons its photon images (noise-free; onPhotons takes the frames' place), else its
// frames (ADU).
bool Movie(const std::string& text, std::vector<std::vector<float>>& photons, std::vector<std::vector<uint16_t>>& adu,
           bool wantPhotons = false)
{
   sim::ScopeSpec spec;
   std::string err;
   photons.clear();
   adu.clear();
   bool ok = sim::ParseScopeSpec(text, spec, err);
   sim::FluorescenceMovie fm;
   sim::FluorescenceFrameOptions opt;
   g_sensor.clear();
   opt.onPhotons = [&](long, const std::vector<float>& sensor, const std::vector<float>& ph) {   // (ph: the expected electrons)
      g_sensor.push_back(sensor);
      photons.push_back(ph);
      return true;
   };
   sim::ScopeMovieInfo info;
   if (ok)
   {
      if (!wantPhotons)
         ok = sim::RenderScopeMovie(spec, [&](long, const std::vector<uint16_t>& f) {
            adu.push_back(f);
            return true;
         }, info, err);
      else
         ok = fm.Begin(spec, false, err) && fm.Render([&](long, const std::vector<uint16_t>& f) {
            adu.push_back(f);
            return true;
         }, info, err, nullptr, &opt);
   }
   if (!ok)
      std::printf("  %s: %s\n", text.c_str(), err.c_str());
   return ok;
}

template <class T> double Mean(const std::vector<T>& v, int w, int x0, int x1)
{
   double s = 0;
   long n = 0;
   for (size_t i = 0; i < v.size(); ++i)
   {
      const int x = static_cast<int>(i % static_cast<size_t>(w));
      if (x >= x0 && x < x1)
      {
         s += v[i];
         ++n;
      }
   }
   return n ? s / n : 0;
}

void EngineChecks()
{
   char b[320];
   const Place flat = At("flat");
   char at[128];
   std::snprintf(at, sizeof at, " x=%.4f y=%.4f", flat.x, flat.y);
   const std::string base = std::string("specimen=TestTarget size=32 frames=1 z=0.05 illum-profile=Flat background-per-sec=0") + at;
   // Saturation per preset: at 1 kW/cm^2 the flat field at 1 / 1.1 of the range above the offset; at 2 clipped.
   const char* presets[4] = { "Slide-405", "Slide-488", "Slide-561", "Slide-640" };
   const int lines[4] = { 405, 488, 561, 640 };
   const std::vector<std::pair<std::string, double>> dens = sim::ScopeTestTargetDensities();
   std::string d;
   for (const auto& kv : dens)
   {
      std::snprintf(b, sizeof b, "%s%s %.4g", d.empty() ? "" : ", ", kv.first.c_str(), kv.second);
      d += b;
   }
   std::printf("      chrome densities (equivalent dyes per um^2): %s\n", d.c_str());
   for (int i = 0; i < 4; ++i)
   {
      std::vector<std::vector<float>> ph;
      std::vector<std::vector<uint16_t>> f1, f2;
      std::snprintf(b, sizeof b, " light-preset=%s laser-%d=", presets[i], lines[i]);
      const bool ok1 = Movie(base + b + "1", ph, f1), ok2 = Movie(base + b + "2", ph, f2);
      // The chrome's quantum efficiency under this preset: its expected electrons over its photons at the sensor. The
      // densities are solved so the photons at the sensor fill the range at 1.1 kW/cm^2 (2026-12-18): the electrons,
      // and so the frame, reach that x the QE.
      std::vector<std::vector<uint16_t>> none;
      const bool ok0 = Movie(base + b + "1", ph, none, true);
      const double qe = ok0 && !ph.empty() && !g_sensor.empty() && Mean(g_sensor[0], 32, 0, 32) > 0
         ? Mean(ph[0], 32, 0, 32) / Mean(g_sensor[0], 32, 0, 32) : 0.0;
      double full = 0;
      if (ok2 && !f2.empty())
         for (uint16_t v : f2[0])
            full = std::max(full, static_cast<double>(v));
      const double clipped = ok2 && !f2.empty() ? Mean(f2[0], 32, 0, 32) : 0;
      const double m1 = ok1 && !f1.empty() ? Mean(f1[0], 32, 0, 32) : 0;
      const double offset = 100;
      const double frac = (m1 - offset) / std::max(1.0, full - offset);
      std::snprintf(b, sizeof b, "%s at 1 kW/cm^2: %.0f ADU = %.3f of the range (QE %.3f / 1.1 = %.3f); at 2: %.0f of %.0f",
                    presets[i], m1, frac, qe, qe / 1.1, clipped, full);
      Check(ok0 && ok1 && ok2 && qe > 0.3 && qe <= 1 && std::fabs(frac - qe / 1.1) < 0.05 &&
            (2 * qe / 1.1 < 1.05 || clipped > full - 2), b);
   }
   // BrightField: the flat field (left half of a 64 px window over its right edge) dark, the glass bright.
   {
      std::snprintf(at, sizeof at, " x=%.4f y=%.4f", flat.x + 50, flat.y);
      std::vector<std::vector<float>> ph;
      std::vector<std::vector<uint16_t>> f;
      const bool ok = Movie(std::string("specimen=TestTarget size=64 frames=1 z=0.05 modality=BrightField") + at, ph, f);
      const double chrome = ok && !f.empty() ? Mean(f[0], 64, 4, 20) - 100 : 0;
      const double glass = ok && !f.empty() ? Mean(f[0], 64, 44, 60) - 100 : 0;
      std::snprintf(b, sizeof b, "BrightField: chrome %.1f ADU above the offset, glass %.1f (chrome / glass %.4f; OD 3: 0.001)",
                    chrome, glass, glass > 0 ? chrome / glass : 0.0);
      Check(ok && glass > 100 && chrome / glass < 0.01, b);
   }
   // DNA-PAINT on the sites over the flat field's edge: blinks on the chrome, the glass dark.
   {
      std::snprintf(at, sizeof at, " x=%.4f y=%.4f", flat.x + 50, flat.y);
      std::vector<std::vector<float>> ph;
      std::vector<std::vector<uint16_t>> f;
      const bool ok = Movie(std::string("specimen=TestTarget size=64 frames=20 z=0.05 background-per-sec=0 "
                                        "tt-dye=ATTO655 tt-mode=DNA-PAINT tt-imager-nm=1") + at, ph, f, true);
      double chromeMax = 0, glassSum = 0, chromeSum = 0;
      for (const std::vector<float>& im : ph)
         for (size_t i = 0; i < im.size(); ++i)
         {
            const int x = static_cast<int>(i % 64);
            if (x < 24)
            {
               chromeMax = std::max(chromeMax, static_cast<double>(im[i]));
               chromeSum += im[i];
            }
            else if (x >= 44)
               glassSum += im[i];
         }
      std::snprintf(b, sizeof b, "DNA-PAINT: chrome brightest pixel %.0f photons, %.3g photons on the chrome, %.3g on the glass (0)",
                    chromeMax, chromeSum, glassSum);
      Check(ok && ph.size() == 20 && chromeMax > 50 && glassSum < 2e-2 * chromeSum, b);
   }
}

} // namespace

int main(int argc, char** argv)
{
   if (argc > 1 && std::strcmp(argv[1], "--pgm") == 0)
      return Pgm(argc, argv);
   if (argc > 1 && std::strcmp(argv[1], "--places") == 0) {
      const char* names[] = { "slide", "usaf7", "testzone", "spheres", "gratings", "stairs", "gradation", "rings",
                              "flat", "points", "wedge", "nanostar", "grid100", "grid50", "grid10", "star", "circles",
                              "ronchi" };
      for (const char* n : names) {
         const Place p = At(n);
         std::printf("%s %.3f %.3f\n", n, p.x, p.y);
      }
      return 0;
   }
   const auto t0 = std::chrono::steady_clock::now();
   IscWorld* pos = MakeWorld(false);
   IscWorld* neg = MakeWorld(true);

   // Flat field: 100 x 100 um fully covered inside, nothing 5 um outside its edge.
   {
      const Place c = At("flat");
      std::vector<float> v(100, 0.0f);
      isc_testtarget_coverage(pos, c.x - 40, c.y - 40, c.x + 40, c.y + 40, -INFINITY, INFINITY, 10, 10, 1,
                              ISC_TT_COVER_BF, v.data());
      double lo = 1, hi = 0;
      for (float q : v) {
         lo = std::min(lo, (double)q);
         hi = std::max(hi, (double)q);
      }
      Check(lo > 0.9999 && hi < 1.0001, "flat field: the square fully chrome");
      const std::vector<float> r = Row(pos, c.x + 52, c.x + 60, c.y, 1, 8);
      double s = 0;
      for (float q : r)
         s += q;
      Check(s == 0, "flat field: clear glass beside it");
      // Equivalent dyes: 1e4 per um^2.
      std::vector<float> d(1, 0.0f);
      const int32_t n = isc_density3d_in_window(pos, c.x - 10, c.y - 10, c.x + 10, c.y + 10, -1, 1, 1, 1, 1,
                                                ISC_DENSITY_TT_CHROME, d.data());
      char b[160];
      std::snprintf(b, sizeof b, "flat field: %.0f equivalent dyes on 400 um^2 (expected 4e6), returned %d", d[0], n);
      Check(std::fabs(d[0] - 4e6) < 1, b);
      // Polarity: the negative's layer is clear there.
      std::vector<float> g(1, 0.0f);
      isc_testtarget_coverage(neg, c.x - 10, c.y - 10, c.x + 10, c.y + 10, -INFINITY, INFINITY, 1, 1, 1,
                              ISC_TT_COVER_BF, g.data());
      Check(g[0] < 1e-6, "negative: the flat field is clear");
   }
   // Positive + negative = 1 per pixel inside the slide (a window over USAF group 7 at 0.25 um pixels).
   {
      const Place c = At("usaf7");
      const int n = 200;
      std::vector<float> a((size_t)n * n, 0.0f), b((size_t)n * n, 0.0f);
      isc_testtarget_coverage(pos, c.x - 25, c.y - 25, c.x + 25, c.y + 25, -INFINITY, INFINITY, n, n, 1,
                              ISC_TT_COVER_BF, a.data());
      isc_testtarget_coverage(neg, c.x - 25, c.y - 25, c.x + 25, c.y + 25, -INFINITY, INFINITY, n, n, 1,
                              ISC_TT_COVER_BF, b.data());
      double worst = 0, chrome = 0;
      for (size_t i = 0; i < a.size(); i++) {
         worst = std::max(worst, std::fabs(a[i] + b[i] - 1.0));
         chrome += a[i];
      }
      char s[160];
      std::snprintf(s, sizeof s, "polarity: positive + negative = 1 per pixel (worst %.2g; chrome %.0f %%)", worst,
                    100 * chrome / a.size());
      Check(worst < 1e-4 && chrome > 0.05 * a.size(), s);
   }
   // Ronchi rulings: 30 lp/mm's cell half chrome; 33.3 um period.
   {
      const Place c = At("ronchi");   // the row's middle (the 7th cell, 90 lp/mm)
      const double x0 = c.x - 0.6 * 1000 - 6 * 1250;   // the first cell, 30 lp/mm
      std::vector<float> v(1, 0.0f);
      isc_testtarget_coverage(pos, x0, c.y - 500, x0 + 1200, c.y + 500, -INFINITY, INFINITY, 1, 1, 1, ISC_TT_COVER_BF,
                              v.data());
      char s[160];
      std::snprintf(s, sizeof s, "Ronchi 30 lp/mm: %.4f of the cell chrome (0.5)", v[0]);
      Check(std::fabs(v[0] - 0.5) < 0.01, s);
      std::vector<int> at;
      const int e = Edges(Row(pos, x0, x0 + 1200, c.y, 1, 12000), &at);
      std::snprintf(s, sizeof s, "Ronchi 30 lp/mm: %d bars (36), period %.2f um (33.33)", e + 1,
                    at.size() > 1 ? (at.back() - at.front()) * 0.1 / (at.size() - 1) : 0.0);
      Check(e + 1 == 36 && at.size() > 1 && std::fabs((at.back() - at.front()) * 0.1 / (at.size() - 1) - 33.333) < 0.2, s);
   }
   // The 100 um grid: 21 lines along a row through it, 100 um apart.
   {
      const Place c = At("grid100");
      std::vector<int> at;
      const int e = Edges(Row(pos, c.x - 1050, c.x + 1050, c.y + 50, 1, 4200), &at);
      char s[160];
      std::snprintf(s, sizeof s, "grid 100 um: %d lines (21), %.2f um apart", e,
                    at.size() > 1 ? (at.back() - at.front()) * 0.5 / (at.size() - 1) : 0.0);
      Check(e == 21 && std::fabs((at.back() - at.front()) * 0.5 / (at.size() - 1) - 100) < 0.5, s);
   }
   // Line gratings: the 100 nm column's 10 vertical lines, 5 nm wide, 100 nm apart (1 nm pixels).
   {
      const Place c = At("gratings");
      const double x = c.x - 128 + 16 * 8;   // pitch 100 nm
      const std::vector<float> r = Row(pos, x - 0.6, x + 0.6, c.y + 7, 0.5, 1200);
      std::vector<int> at;
      const int e = Edges(r, &at);
      double area = 0;
      for (float q : r)
         area += q * 0.001;
      char s[160];
      std::snprintf(s, sizeof s, "grating 100 nm: %d lines (10), %.1f nm apart, %.1f nm of chrome each (5)", e,
                    at.size() > 1 ? (at.back() - at.front()) * 1.0 / (at.size() - 1) : 0.0, area * 1000 / std::max(1, e));
      Check(e == 10 && std::fabs((at.back() - at.front()) * 1.0 / (at.size() - 1) - 100) < 1 &&
               std::fabs(area * 1000 / 10 - 5) < 0.05, s);
   }
   // Gradation: the left column brightens downwards, the right one darkens (BF cover = the level).
   {
      const Place c = At("gradation");
      std::vector<float> l(16, 0.0f), r(16, 0.0f);
      isc_testtarget_coverage(pos, c.x - 12, c.y - 16, c.x - 6, c.y + 16, -INFINITY, INFINITY, 1, 16, 1, ISC_TT_COVER_BF,
                              l.data());
      isc_testtarget_coverage(pos, c.x + 6, c.y - 16, c.x + 12, c.y + 16, -INFINITY, INFINITY, 1, 16, 1, ISC_TT_COVER_BF,
                              r.data());
      bool up = true, down = true;
      for (int k = 1; k < 16; k++) {
         up = up && l[k] > l[k - 1];
         down = down && r[k] < r[k - 1];
      }
      char s[160];
      std::snprintf(s, sizeof s, "gradation: left %.3f..%.3f rising, right %.3f..%.3f falling (ratio 16)", l[0], l[15],
                    r[0], r[15]);
      Check(up && down && std::fabs(l[15] / l[0] - 16) < 0.01 && std::fabs(r[0] / r[15] - 16) < 0.01, s);
   }
   // Spheres: the 10 um sphere's shell as equivalent dyes = 4 pi r^2 x 1e4.
   {
      const Place c = At("spheres");
      const double x = c.x - 135 + 30 * 9, y = c.y - 30;
      std::vector<float> d(1, 0.0f);
      isc_density3d_in_window(pos, x - 6, y - 6, x + 6, y + 6, -1, 12, 1, 1, 1, ISC_DENSITY_TT_CHROME, d.data());
      const double want = 4 * 3.141592653589793 * 25 * 1e4;
      char s[160];
      std::snprintf(s, sizeof s, "10 um sphere: %.4g equivalent dyes (4 pi r^2 x 1e4 = %.4g)", d[0], want);
      Check(std::fabs(d[0] / want - 1) < 0.01, s);
   }
   // Single-molecule sites: on the flat field at the lattice's density (20 nm: 2500 / um^2); none on clear glass.
   {
      const Place c = At("flat");
      std::vector<double> out((size_t)ISC_SITE_STRIDE * 200000);
      const int32_t n = isc_sites_in_window(pos, c.x - 5, c.y - 5, c.x + 5, c.y + 5, -1, 1, out.data(), 200000);
      char s[160];
      std::snprintf(s, sizeof s, "sites: %d on 100 um^2 of the flat field (2500 / um^2: 250000 of them)", n);
      Check(n > 0 && std::abs(n - 250000) < 2500, s);
      const int32_t m = isc_sites_in_window(pos, c.x + 55, c.y - 5, c.x + 65, c.y + 5, -1, 1, out.data(), 200000);
      std::snprintf(s, sizeof s, "sites: %d on the clear glass beside it (0)", m);
      Check(m == 0, s);
      const int32_t k = isc_sites_in_window(neg, c.x - 5, c.y - 5, c.x + 5, c.y + 5, -1, 1, out.data(), 200000);
      std::snprintf(s, sizeof s, "sites: %d on the negative's clear flat field (0)", k);
      Check(k == 0, s);
   }
   // Places: every named place is known and inside the slide.
   {
      const char* names[] = { "usaf7", "testzone", "spheres", "gratings", "stairs", "gradation", "rings", "flat",
                              "points", "wedge", "nanostar", "grid100", "grid50", "grid10", "star", "circles", "ronchi" };
      const Place s0 = At("slide");
      bool ok = true;
      for (const char* n : names) {
         const Place p = At(n);
         ok = ok && std::fabs(p.x - s0.x) < 9000 && std::fabs(p.y - s0.y) < 9000;
      }
      double xy[2];
      Check(ok && isc_testtarget_place("nowhere", xy) == -1, "places: every pattern named, inside the slide");
   }
   isc_world_free(pos);
   isc_world_free(neg);
   if (!(argc > 1 && std::strcmp(argv[1], "--core") == 0))
      EngineChecks();
   std::printf("%.2f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
   if (g_failures)
      std::printf("%d check(s) FAILED\n", g_failures);
   return g_failures ? 1 : 0;
}
