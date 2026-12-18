///////////////////////////////////////////////////////////////////////////////
// FILE:          cslm_check.cpp
// PROJECT:       insiliscope
//-----------------------------------------------------------------------------
// DESCRIPTION:   ctest `cslm`: confocal laser scanning excitation (ScanSpot.h;
//                spec/ALGORITHM.md "Confocal laser scanning (CSLM)
//                excitation").
//                  Spot:     a low-NA focus = the Airy disc (peak per power
//                            pi NA^2 / lambda^2, FWHM 0.5145 lambda / NA) and
//                            its paraxial axial FWHM; every plane one unit of
//                            power (a whole scan's interior = 1 at any z).
//                  Windows:  the runs a frame's exposure takes = the sweep cut
//                            into short time steps (line by line, flyback dark,
//                            across the scan's end); q frames of T / q add up
//                            to q x the mean; the periods; a band lights its
//                            lines and not the others.
//                  Excitation: the scan as the Excitation's light: At = the
//                            scan light's; MeanAt (the volume) = the analytic
//                            mean; the prepared plane = PlaneMean; a bead's
//                            ratio is the frame's over the mean.
//                  Movies:   the pinhole on a fluorescent slide's photon
//                            images: a thin layer passes most of its light,
//                            a thick one far less than its thickness (the
//                            sectioning); a wide pinhole = no pinhole; a band
//                            frame's unswept rows dark under the pinhole.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "lightfield/BfpField.h"
#include "lightfield/Excitation.h"
#include "lightfield/ScanSpot.h"
#include "scope/Movie.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace sim;

namespace {

int g_fail = 0;
constexpr double kPi = 3.14159265358979323846;

void Check(bool ok, const std::string& what)
{
   std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
   if (!ok)
      ++g_fail;
}

std::string F(const char* fmt, double a, double b = 0, double c = 0)
{
   char buf[256];
   std::snprintf(buf, sizeof buf, fmt, a, b, c);
   return buf;
}

std::shared_ptr<const BfpLight> Make(double na, double fill, double fieldUm, double pixelUm, double dwellUs, double flybackUs,
                                     double nm = 500)
{
   ScanLightParams p;
   p.lines = { nm };
   p.lambdaRefNm = nm;
   p.na = na;
   p.nS = 1.337;
   p.fieldUm = fieldUm;
   p.pixelUm = pixelUm;
   p.dwellSec = dwellUs * 1e-6;
   p.flybackSec = flybackUs * 1e-6;
   p.fill = fill;
   p.zSampleUm = 12;
   std::string err;
   static BfpLightMemo memo;   // (the check's own: a light asked for again is the one made)
   auto L = MakeScanLight(memo, p, err);
   if (!L)
      std::printf("MakeScanLight: %s\n", err.c_str());
   return L;
}

void Spot()
{
   // A low NA: the scalar Debye focus is the Airy disc to ~1 % (sqrt(cos) and the sine condition at 13 degrees).
   const double nm = 500, na = 0.3, lam = nm * 1e-3;
   FocusedSpot s;
   s.Make(nm, na, 1.337, 12);
   const double airyPeak = kPi * na * na / (lam * lam);
   Check(std::fabs(s.PeakPerUm2() / airyPeak - 1.0) < 0.02, F("low-NA peak %.5g per um^2 = Airy %.5g", s.PeakPerUm2(), airyPeak));
   const double fw = 0.5145 * lam / na;
   Check(std::fabs(s.FwhmLateralUm() / fw - 1.0) < 0.02, F("low-NA lateral FWHM %.4f um = Airy %.4f", s.FwhmLateralUm(), fw));
   // Paraxial axial: sinc^2(k z (1 - cos t) / 2), half at 1.3916.
   const double k = 2 * kPi * 1.337 / lam, ct = std::sqrt(1 - std::pow(na / 1.337, 2));
   const double fa = 4 * 1.3916 / (k * (1 - ct));
   Check(std::fabs(s.FwhmAxialUm() / fa - 1.0) < 0.04, F("low-NA axial FWHM %.3f um = paraxial %.3f", s.FwhmAxialUm(), fa));
}

void Windows()
{
   // A small raster: 30 lines of 100 nm, 1 us dwell, 5 us flyback: line 35 us, scan 1.05 ms.
   auto L = Make(1.2, 1.0, 3.0, 0.1, 1.0, 5.0);
   const ScanLight& S = *L->Scan();
   const ScanProgram& g = S.Program();
   Check(g.N == 30 && std::fabs(g.scanSec - 1.05e-3) < 1e-12, F("raster: %g lines, scan %.6g s", g.N, g.scanSec));
   Check(ScanPeriodFrames(g.scanSec / 3, g.scanSec) == 3 && ScanPeriodFrames(2 * g.scanSec, g.scanSec) == 1 &&
            ScanPeriodFrames(g.scanSec * 0.3712345, g.scanSec) == 0,
         "periods: T / 3 -> 3, 2 T -> 1, an irrational share -> none");
   const FocusedSpot& sp = S.Spot(0);
   // A frame of 0.37 T (starting at frame 5: across the scan's end at some frames) = its sweep in 0.05 us steps.
   for (long long frame : { 2LL, 5LL })
   {
      const double E = 0.37 * g.scanSec;
      std::vector<ScanRun> runs;
      double norm;
      S.FrameRuns(frame, E, runs, norm);
      std::vector<ScanRun> steps;
      const double dt = 0.25e-6, t0 = frame * E;
      for (double t = t0, te; t < t0 + E - 1e-15; t = te)
      {
         // Steps of dt, cut at every line's start and the window's end.
         te = std::min({ t + dt, (std::floor(t / g.lineSec + 1e-9) + 1.0) * g.lineSec, t0 + E });
         const double s = std::max(0.0, t - std::floor(t / g.scanSec + 1e-9) * g.scanSec);
         const int k = std::min(g.N - 1, static_cast<int>(s / g.lineSec + 1e-9));
         const double u = std::max(0.0, s - k * g.lineSec);
         const double u1 = std::min(u + (te - t), g.sweepSec);
         if (u >= g.sweepSec)
            continue;   // the flyback: dark
         ScanRun r;
         r.k1 = r.k2 = k;
         r.xs = g.x0 + u * g.v;
         r.xe = g.x0 + u1 * g.v;
         steps.push_back(r);
      }
      double worst = 0, peak = 0;
      for (double zr : { 0.0, 0.8 })
         for (double y = -1.8; y <= 1.8; y += 0.13)
            for (double x = -1.8; x <= 1.8; x += 0.17)
            {
               const double a = sp.Sum(g, runs, x, y, zr), b = sp.Sum(g, steps, x, y, zr);
               worst = std::max(worst, std::fabs(a - b));
               peak = std::max(peak, std::fabs(b));
            }
      Check(worst <= 1e-4 * peak, F("frame %g: runs = the sweep in 0.25 us steps (max |diff| %.3g of %.4g)",
                                    static_cast<double>(frame), worst, peak));
   }
   // q frames of T / q add up to q x the mean.
   {
      std::vector<ScanRun> mr;
      double mnorm;
      S.MeanRuns(mr, mnorm);
      double worst = 0;
      for (double y : { -1.0, -0.33, 0.21, 1.4 })
         for (double x : { -1.2, 0.0, 0.77, 1.49 })
         {
            double sum = 0;
            for (int f = 0; f < 4; ++f)
            {
               std::vector<ScanRun> runs;
               double norm;
               S.FrameRuns(f, g.scanSec / 4, runs, norm);
               sum += S.At(0, runs, norm, x, y, 0.3);
            }
            const double m = S.At(0, mr, mnorm, x, y, 0.3);
            worst = std::max(worst, std::fabs(sum - 4 * m) / std::max(1e-9, 4 * m));
         }
      Check(worst < 1e-5, F("four frames of T / 4 = 4 x the mean (worst %.2g)", worst));
   }
}

void Interior()
{
   // A wide field at a high NA (capped at the medium): a whole scan's interior is the setting at every height the
   // spot's light still falls within the field (|E|^2 weights the rays by sin t: at 1.25 um 99 % of it within 23 um;
   // at 3 um it reaches 55 um, past the field).
   auto L = Make(1.4, 1.0, 60.0, 0.1, 2.0, 10.0, 488);
   const ScanLight& S = *L->Scan();
   std::vector<ScanRun> runs;
   double norm;
   S.MeanRuns(runs, norm);
   double worst = 0;
   for (double zr : { 0.0, 0.25, 1.0, 1.25 })
      for (double x : { -3.0, 0.0, 2.17 })
         worst = std::max(worst, std::fabs(S.At(0, runs, norm, x, 0.43, zr) - 1.0));
   Check(worst < 3e-3, F("whole scan's interior = 1 at z 0..1.25 um (worst %.2g)", worst));
   // No step where the Debye integral gives way to its geometric limit (k |z| (1 - cos thx) = 40 rad): a 9.6 um field's
   // mean, whose centre drops smoothly as the spot spreads past it (cos^4 instead of cos^3 left a 10 % step there).
   {
      auto L2 = Make(1.4, 1.0, 9.6, 0.1, 2.0, 10.0, 488);
      const ScanLight& S2 = *L2->Scan();
      std::vector<ScanRun> r2;
      double n2;
      S2.MeanRuns(r2, n2);
      const double nS = S2.Params().nS, sx = std::min(1.4, 0.999 * nS) / nS;
      const double zs = 40.0 / (2.0 * 3.141592653589793 * nS / 0.488 * (1.0 - std::sqrt(1.0 - sx * sx)));
      const double a = S2.At(0, r2, n2, 0.0, 0.0, zs - 0.15), b = S2.At(0, r2, n2, 0.0, 0.0, zs + 0.15),
                   c = S2.At(0, r2, n2, 0.0, 0.0, zs + 0.45);
      // (falling across it at a like slope on each side: 0.3 um each)
      Check(a > b && b > c && (a - b) < 3.0 * (b - c) && (b - c) < 3.0 * (a - b),
            F("no step at the geometric limit (|z| -+0.15, +0.45 um): %.4f, %.4f, %.4f", a, b, c));
   }
   // A frame of whole scans (E = 2 T) = the mean.
   S.FrameRuns(7, 2 * S.Program().scanSec, runs, norm);
   Check(std::fabs(S.At(0, runs, norm, 0.4, -1.1, 0.5) - 1.0) < 3e-3, "a frame of two whole scans = the mean");
   std::printf("      spot NA %.3f: FWHM %.0f nm lateral, %.0f nm axial; peak %.4g x the field mean; %s\n",
               1.337 * 0.999, S.Spot(0).FwhmLateralUm() * 1e3, S.Spot(0).FwhmAxialUm() * 1e3, S.PeakPerSetting(0),
               L->Info().c_str());
}

void Band()
{
   // A frame of 10 lines' time starting at line 10: lit there, dark three spot widths away.
   auto L = Make(1.2, 1.0, 6.0, 0.1, 1.0, 5.0);
   const ScanLight& S = *L->Scan();
   const ScanProgram& g = S.Program();
   const double E = 10 * g.lineSec;
   // frame F starts at F E = 10 lines: frame 1.
   std::vector<ScanRun> runs;
   double norm;
   S.FrameRuns(1, E, runs, norm);
   const double lit = S.At(0, runs, norm, 0.0, g.LineY(15), 0.0);
   const double near = S.At(0, runs, norm, 0.0, g.LineY(30), 0.0);
   const double far = S.At(0, runs, norm, 0.0, g.LineY(55), 0.0);
   // Inside the band the light is up to T / E x the mean (1): less the spot's line-spread tails beyond the band's 1 um.
   const double full = g.scanSec / E;
   Check(lit < full && lit > 0.85 * full, F("band: lit at %.4g of T / E = %.4g", lit / full, full));
   Check(near < 0.02 * lit && far == 0.0, F("band: 1.5 um away %.3g of it (the tails), 4 um away %.3g", near / lit, far));
}

// The pinhole (2026-11-29): its pass P against the Airy disc's encircled energy, a wide one, the 1/z^2 sectioning, the
// sweep map, and the factored detection C(q) P(q - x) against the sweep summed spot position by spot position with the
// disk around each.
void Pinhole()
{
   {
      // Low NA (the scalar Debye spot = Airy to ~1 %): a disk of radius 0.61 lambda / NA (1 AU across) holds 83.8 %.
      const double nm = 500, na = 0.3, lam = nm * 1e-3;
      FocusedSpot s;
      s.Make(nm, na, 1.337, 12);
      std::vector<double> P;
      s.PinholePassProfile(0.61 * lam / na, 0.0, 0.01, 2, P);
      Check(std::fabs(P[0] - 0.838) < 0.012, F("1 AU in focus passes %.4f (Airy 0.838)", P[0]));
      s.PinholePassProfile(20.0, 2.0, 0.01, 2, P);
      Check(P[0] > 0.99, F("a 20 um pinhole passes %.4f of a plane 2 um out", P[0]));
   }
   {
      // High NA: z^2 P(0, z) tends to a constant (the confocal 1/z^2), also past the spot's last plane.
      FocusedSpot s;
      s.Make(600, 1.2, 1.337, 12);
      const double a = 0.5 * 1.22 * 0.6 / 1.2;
      std::vector<double> P4, P8, P20;
      s.PinholePassProfile(a, 4.0, 0.01, 2, P4);
      s.PinholePassProfile(a, 8.0, 0.01, 2, P8);
      s.PinholePassProfile(a, 20.0, 0.01, 2, P20);
      const double c4 = 16 * P4[0], c8 = 64 * P8[0], c20 = 400 * P20[0];
      Check(std::fabs(c8 / c4 - 1) < 0.15 && std::fabs(c20 / c8 - 1) < 0.05,
            F("z^2 P(0, z) at 4, 8, 20 um: %.4g, %.4g, %.4g", c4, c8, c20));
   }
   auto L = Make(1.2, 1.0, 6.0, 0.1, 1.0, 5.0, 561);
   const ScanLight& S = *L->Scan();
   const ScanProgram& g = S.Program();
   const double a = 0.5 * 1.22 * 0.6 / 1.2;
   std::vector<ScanRun> mean, band;
   double nMean, nBand;
   S.MeanRuns(mean, nMean);
   const double E = 10 * g.lineSec;
   S.FrameRuns(1, E, band, nBand);
   {
      double worst = 0;
      for (double y : { -1.0, 0.03, 0.51 })
         worst = std::max(worst, std::fabs(S.SweepAt(a, mean, nMean, 0.2, y) - 1.0));
      Check(worst < 0.02, F("sweep map: a whole scan's interior = 1 (worst %.3g)", worst));
      const double in = S.SweepAt(a, band, nBand, 0.0, g.LineY(15)), out = S.SweepAt(a, band, nBand, 0.0, g.LineY(30));
      Check(std::fabs(in / (g.scanSec / E) - 1) < 0.02 && out == 0.0,
            F("sweep map: in the band %.4g (T / E %.4g), out of it %.3g", in, g.scanSec / E, out));
      auto im = S.SweepImageOf(a, mean, nMean, -0.5, -0.5, 0.1, 11, 11);
      Check(std::fabs((*im)[60] - S.SweepAt(a, mean, nMean, 0.0, 0.0)) < 0.02, F("sweep image pixel %.4f", (*im)[60]));
   }
   // Factored against brute force: sum over the sweep, in steps of 5 nm, of the spot's light at the dye x the disk at q.
   const FocusedSpot& sp = S.Spot(0);
   auto brute = [&](const std::vector<ScanRun>& runs, double qx, double qy, double dxu, double dyu, double z) {
      const double d = 0.005;
      double s = 0.0;
      for (const ScanRun& r : runs)
         for (int k = r.k1; k <= r.k2; ++k)
         {
            const double ly = g.LineY(k);
            if (std::fabs(ly - qy) >= a)
               continue;
            const double w = std::sqrt(a * a - (ly - qy) * (ly - qy));
            const double lo = std::max(r.xs, qx - w), hi = std::min(r.xe, qx + w);
            for (double x = lo; x < hi; x += d)
            {
               const double e = std::min(hi, x + d);
               std::vector<ScanRun> seg(1);
               seg[0].k1 = seg[0].k2 = k;
               seg[0].xs = x;
               seg[0].xe = e;
               seg[0].w = r.w;
               s += sp.Sum(g, seg, dxu, dyu, z);
            }
         }
      return s;
   };
   auto factored = [&](const std::vector<ScanRun>& runs, double qx, double qy, double dxu, double dyu, double z) {
      std::vector<double> P;
      const double r = std::hypot(qx - dxu, qy - dyu), dr = 0.002;
      sp.PinholePassProfile(a, z, dr, static_cast<int>(r / dr) + 3, P);
      const int i = static_cast<int>(r / dr);
      const double t = r / dr - i;
      const double Pv = (1 - t) * P[static_cast<size_t>(i)] + t * P[static_cast<size_t>(i + 1)];
      // (the chords in the disk x the disk's mean light P / (pi a^2): the sweep map of norm 1 x P)
      return Pv * S.SweepAt(a, runs, 1.0, qx, qy);
   };
   double worst = 0, worstEdge = 0;
   struct Case { const std::vector<ScanRun>* runs; double qx, qy, dx, dy, z; bool edge; };
   const Case cases[] = { { &mean, 0.10, 0.02, 0.0, 0.0, 0.0, false },  { &mean, 0.4, 0.3, 0.0, 0.0, 1.5, false },
                          { &band, 0.0, g.LineY(15), 0.05, g.LineY(15), 0.0, false },
                          { &band, 0.0, g.LineY(19) + 0.02, 0.3, g.LineY(17), 2.0, true } };
   for (const Case& c : cases)
   {
      const double b = brute(*c.runs, c.qx, c.qy, c.dx, c.dy, c.z);
      const double f = factored(*c.runs, c.qx, c.qy, c.dx, c.dy, c.z);
      (c.edge ? worstEdge : worst) = std::max(c.edge ? worstEdge : worst, std::fabs(f / b - 1));
      std::printf("      pinhole case z %.1f: brute %.5g, factored %.5g\n", c.z, b, f);
   }
   Check(worst < 0.015, F("detection C(q) P(q - x) = the swept spot through the disk within %.3g", worst));
   // At a band's edge the disk is swept on one side only, where a defocused spot's light is not its disk mean.
   Check(worstEdge < 0.05, F("... at a band's edge, 2 um out of focus, within %.3g", worstEdge));
}

void InExcitation()
{
   auto L = Make(1.2, 1.0, 8.0, 0.1, 1.0, 5.0, 561);
   ExcitationSpec es;
   es.na = 1.2;
   es.nMed = 1.337;
   es.nImm = 1.518;
   es.pivotUm = 1.0;
   es.fovSpanUm = 8.0;
   es.maps = L;
   es.lineNm = { 561 };
   es.lambdaRefNm = 561;
   es.expSec = 0.37 * L->Scan()->Program().scanSec;
   es.frame = 3;
   Excitation ex(es);
   const ExcitationShares sh = { { 561, 1.0 } };
   Check(ex.Mapped() && ex.Scan() && ex.Varies() && ex.PerFrameStates(), "an aperiodic exposure: every frame its own light");
   std::vector<ScanRun> runs;
   double norm;
   L->Scan()->FrameRuns(3, es.expSec, runs, norm);
   const double a = ex.At(0.3, -0.7, 1.2, sh), b = L->Scan()->At(0, runs, norm, 0.3, -0.7, 0.2);
   Check(std::fabs(a - b) <= 1e-12 * std::max(1.0, b), F("At = the scan light's (%.6g, %.6g)", a, b));
   // The mean volume against the analytic mean.
   std::vector<ScanRun> mr;
   double mnorm;
   L->Scan()->MeanRuns(mr, mnorm);
   double worst = 0;
   for (double zr : { -0.6, 0.0, 0.13, 2.0 })
      for (double y : { -4.1, -3.95, 0.0, 3.3 })
         for (double x : { -4.05, -2.0, 0.17, 3.98 })
            worst = std::max(worst, std::fabs(ex.MeanAt(x, y, 1.0 + zr, sh) - L->Scan()->At(0, mr, mnorm, x, y, zr)));
   Check(worst < 0.02, F("MeanAt (the volume) = the analytic mean within %.3g (2 %% of the interior)", worst));
   // The prepared plane = PlaneMean point by point.
   Excitation::PlaneMeanPrep prep;
   ex.PreparePlaneMean(1.05, 1.15, 0.05, sh, prep);
   worst = 0;
   double top = 0;
   for (double y = -4.5; y <= 4.5; y += 0.37)
      for (double x = -4.5; x <= 4.5; x += 0.29)
      {
         const double pm = ex.PlaneMean(x, y, 1.05, 1.15, 0.05, sh);
         worst = std::max(worst, std::fabs(ex.PlaneMeanAt(x, y, prep) - pm));
         top = std::max(top, pm);
      }
   Check(worst < 0.01 * top, F("prepared plane = PlaneMean within %.3g of %.4g", worst, top));
   // Whole scans: the mean, no per-frame light.
   es.expSec = 2 * L->Scan()->Program().scanSec;
   Excitation ex2(es);
   Check(!ex2.Varies() && ex2.Period() == 1, "an exposure of whole scans: the mean, no stepping");
   es.expSec = L->Scan()->Program().scanSec / 5;
   Excitation ex5(es);
   Check(ex5.Varies() && ex5.Period() == 5 && !ex5.PerFrameStates(), "T / 5: five states");
   // A bead: the frame's light over the mean's.
   const double r = 0.05;
   const double ratio = ex.AtBall(0.1, 0.2, 1.0, r, sh) / ex.DcAtBall(0.1, 0.2, 1.0, r, sh);
   Check(std::isfinite(ratio) && ratio >= 0, F("bead ratio frame / mean = %.4g", ratio));
}

// A movie's photon images (no noise), the mean over its central half.
double CentreMean(const std::string& text, int frame = 0, int rowLo = -1, int rowHi = -1)
{
   ScopeSpec spec;
   std::string err;
   std::vector<std::vector<float>> out;
   bool ok = ParseScopeSpec(text, spec, err);
   FluorescenceMovie fm;
   FluorescenceFrameOptions opt;
   opt.onPhotons = [&](long, const std::vector<float>&, const std::vector<float>& ph) {   // (ph: the expected electrons)
      out.push_back(ph);
      return true;
   };
   ScopeMovieInfo info;
   ok = ok && fm.Begin(spec, false, err, nullptr) &&
        fm.Render([](long, const std::vector<uint16_t>&) { return true; }, info, err, nullptr, &opt);
   if (!ok || static_cast<int>(out.size()) <= frame)
   {
      std::printf("  %s: %s\n", text.c_str(), err.c_str());
      Check(false, "movie");
      return 0;
   }
   const int W = static_cast<int>(std::lround(std::sqrt(static_cast<double>(out[0].size()))));
   const int y0 = rowLo >= 0 ? rowLo : W / 4, y1 = rowHi >= 0 ? rowHi : 3 * W / 4;
   double s = 0;
   long n = 0;
   for (int y = y0; y < y1; ++y)
      for (int x = W / 4; x < 3 * W / 4; ++x, ++n)
         s += out[static_cast<size_t>(frame)][static_cast<size_t>(y) * W + x];
   return s / std::max(1L, n);
}

void Movies()
{
   // A 64 px field (6.4 um), 64 lines of 100 nm; dwell 12.2 us: one whole scan per 50 ms frame.
   const std::string base = "specimen=3 size=64 frames=1 light-preset=Slide-561 sim-type=CSLM cslm-flyback-us=0 "
                            "cslm-dwell-us=12.20703125 ";
   const std::string thin = base + "slide-thickness-um=0.2 z=0.1 ", thick = base + "slide-thickness-um=5 z=0.1 ";
   const double thinOpen = CentreMean(thin + "cslm-pinhole-au=0"), thickOpen = CentreMean(thick + "cslm-pinhole-au=0");
   const double thin1 = CentreMean(thin + "cslm-pinhole-au=1"), thick1 = CentreMean(thick + "cslm-pinhole-au=1");
   // (5 AU: a radius of ~1.3 um, within the central half's distance to the field's edge: the factoring holds; a
   // pinhole wider than the field does not, spec/ALGORITHM.md "CSLM pinhole")
   const double thinWide = CentreMean(thin + "cslm-pinhole-au=5");
   std::printf("  slide: open thin %.1f thick %.1f; 1 AU thin %.1f thick %.1f; 5 AU thin %.1f\n", thinOpen, thickOpen,
               thin1, thick1, thinWide);
   // (open, the thick layer's far heights get less of the scan's light in the field: the cone spreads past it)
   Check(thickOpen / thinOpen > 5 && thickOpen / thinOpen < 25, F("open: thick / thin %.2f, at most 25", thickOpen / thinOpen));
   Check(thin1 / thinOpen > 0.3 && thin1 / thinOpen < 0.95, F("1 AU: a thin layer at the focus passes %.3f", thin1 / thinOpen));
   Check(thick1 / thin1 < 0.4 * thickOpen / thinOpen,
         F("1 AU sections: thick / thin %.2f (open %.2f)", thick1 / thin1, thickOpen / thinOpen));
   Check(thinWide / thinOpen > 0.9 && thinWide / thinOpen <= 1.01, F("5 AU: a thin layer passes nearly all, %.4f", thinWide / thinOpen));
   // A 75 ms scan: frame 0 sweeps lines 0 .. 42; rows 52.. are dark under the pinhole, lit (out of focus) without.
   const std::string band = "specimen=3 size=64 frames=1 light-preset=Slide-561 sim-type=CSLM cslm-flyback-us=0 "
                            "cslm-dwell-us=18.310546875 slide-thickness-um=5 z=0.1 ";
   const double darkOpen = CentreMean(band + "cslm-pinhole-au=0", 0, 52, 64);
   const double dark1 = CentreMean(band + "cslm-pinhole-au=1", 0, 52, 64);
   const double lit1 = CentreMean(band + "cslm-pinhole-au=1", 0, 8, 32);
   std::printf("  band: unswept rows open %.2f, 1 AU %.4f (swept %.1f)\n", darkOpen, dark1, lit1);
   Check(darkOpen > 0 && dark1 < 1e-3 * lit1, "1 AU: the unswept rows dark");
}

// A frame's photons (0 sums: the movie failed).
std::vector<float> Frame(const std::string& text)
{
   ScopeSpec spec;
   std::string err;
   std::vector<float> out;
   bool ok = ParseScopeSpec(text, spec, err);
   FluorescenceMovie fm;
   FluorescenceFrameOptions opt;
   opt.onPhotons = [&](long, const std::vector<float>&, const std::vector<float>& ph) {   // (ph: the expected electrons)
      if (out.empty())
         out = ph;
      return true;
   };
   ScopeMovieInfo info;
   ok = ok && fm.Begin(spec, false, err, nullptr) &&
        fm.Render([](long, const std::vector<uint16_t>&) { return true; }, info, err, nullptr, &opt);
   if (!ok || out.empty())
   {
      std::printf("  %s: %s\n", text.c_str(), err.c_str());
      Check(false, "movie");
   }
   return out;
}

void Rescan()
{
   // Beads on the coverslip in focus, a whole scan per frame, the same 50 nm pixel in the sample: re-scanned at M = 2
   // (the camera's pixel 100 nm / 2) a bead's image is the product of the excitation and emission PSFs, ~sqrt 2
   // narrower, with its light kept. Sharpness sum I^2 / (sum I)^2 ~ 1 / width^2: ~2 x.
   const std::string base = "specimen=2 fid-type=1 fid-density=1 fid-diameter-nm=20 fid-diameter-cv-pct=0 fid-height=0 "
                            "fid-aggregation-pct=0 z=0 light-preset=Beads-561 sim-type=CSLM cslm-flyback-us=0 "
                            "cslm-fov-um=6.4 size=128 pixel-nm=50 frames=1 cslm-dwell-us=12.20703125 ";
   const std::vector<float> a = Frame(base + "cslm-rescan=1"), b = Frame(base + "cslm-rescan=2");
   if (a.empty() || b.empty())
      return;
   auto stats = [](const std::vector<float>& v, double& sum, double& sharp) {
      double s2 = 0;
      sum = 0;
      for (float x : v)
      {
         sum += x;
         s2 += static_cast<double>(x) * x;
      }
      sharp = sum > 0 ? s2 / (sum * sum) : 0;
   };
   double sa, ha, sb, hb;
   stats(a, sa, ha);
   stats(b, sb, hb);
   std::printf("  re-scan: M 1 sum %.1f sharpness %.4g; M 2 sum %.1f sharpness %.4g (x %.3f)\n", sa, ha, sb, hb, hb / ha);
   Check(std::fabs(sb / sa - 1) < 0.03, F("M 2 keeps the light (%.4f of M 1)", sb / sa));
   Check(hb / ha > 1.5 && hb / ha < 2.6, F("M 2 sharper: sum I^2 / (sum I)^2 x %.3f (~2: sqrt 2 narrower)", hb / ha));
}

} // namespace

int main()
{
   const auto t0 = std::chrono::steady_clock::now();
   Spot();
   Windows();
   Interior();
   Band();
   Pinhole();
   InExcitation();
   Movies();
   Rescan();
   const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   std::printf("cslm: %s (%d failure%s), %.2f s\n", g_fail ? "FAILED" : "ok", g_fail, g_fail == 1 ? "" : "s", sec);
   return g_fail ? 1 : 0;
}
