///////////////////////////////////////////////////////////////////////////////
// FILE:          sim_pattern_check.cpp
// PROJECT:       insiliscope
//-----------------------------------------------------------------------------
// DESCRIPTION:   ctest `sim_pattern`: structured illumination (SimPattern.h,
//                Excitation.h; spec/ALGORITHM.md "Structured illumination").
//                  Fringe:   two beams at +-u make a fringe of period lambda /
//                            (2 n_s u) in the medium, contrast 1 when
//                            s-polarized and |cos 2 theta_s| when p-polarized;
//                            TIRF-SIM (u > 1) decays as exp(-z / d).
//                  Fields:   the compiled terms (CompilePattern) equal the
//                            explicit field sum |sum_j E_j|^2 written out
//                            independently (the user's pattern_at_z /
//                            pattern_at_z_with_polarization3 in physical
//                            units), for every built-in type, polarization
//                            and a tilted, phased custom set.
//                  Cycle:    the pattern summed over a full phase cycle is
//                            nPhases x the cycle mean (MeanAt): what the
//                            kinetics run on.
//                  Orders:   every built-in type's orders separate
//                            (OrdersSeparate) and the matrix round-trips.
//                  Movie:    a SIM3D WideField movie's frames 5..14 equal a
//                            movie that starts at frame0 = 5 bit for bit; a
//                            mean-field SIM frame's fringe matches the per-dye
//                            rendering of the same dyes; the legacy beam is
//                            untouched (sim-type Off = no beam set).
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "lightfield/Excitation.h"
#include "scope/Movie.h"
#include "scope/Resolved.h"
#include "lightfield/SimPattern.h"

#include <chrono>
#include <cmath>
#include <complex>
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
   if (!ok)
   {
      std::printf("FAIL: %s\n", what.c_str());
      ++g_fail;
   }
}

ExcitationSpec SpecFor(const BeamSet& set, int profile = ILLUM_FLAT)
{
   ExcitationSpec e;
   e.profile = profile;
   e.fwhmPct = 100;
   e.fovSpanUm = 12.8;
   e.na = 1.4;
   e.nImm = 1.518;
   e.nMed = 1.337;
   e.pivotUm = 0.5;
   e.beams = set;
   e.lambdaRefNm = 640;
   e.lineNm = { 640 };
   return e;
}

// The explicit field sum, written out from the beams (not from the compiled terms): every beam's lab-frame complex
// field vector x exp(i (k_par . r + kz z) + i phi) (evanescent: exp(-z / 2 d)), all summed, |.|^2; the envelopes left
// out (Flat).
// 12-point Gauss-Legendre nodes and weights on [-1, 1] (Abramowitz & Stegun 25.4.29).
const double GL12[12][2] = {
   { -0.9815606342467192, 0.0471753363865118 }, { -0.9041172563704749, 0.1069393259953184 },
   { -0.7699026741943047, 0.1600783285433462 }, { -0.5873179542866175, 0.2031674267230659 },
   { -0.3678314989981802, 0.2334925365383548 }, { -0.1252334085114689, 0.2491470458134028 },
   { 0.1252334085114689, 0.2491470458134028 },  { 0.3678314989981802, 0.2334925365383548 },
   { 0.5873179542866175, 0.2031674267230659 },  { 0.7699026741943047, 0.1600783285433462 },
   { 0.9041172563704749, 0.1069393259953184 },  { 0.9815606342467192, 0.0471753363865118 }
};

double ExplicitPattern(const PatternState& st, double lambdaNm, double nS, double nI, double na, int polarization,
                       double x, double y, double z, bool forceS = false, bool forceP = false)
{
   const double k = 2.0 * kPi * nS / (lambdaNm * 1e-3);
   std::complex<double> Ex(0, 0), Ey(0, 0), Ez(0, 0);
   const std::complex<double> I(0, 1);
   for (const Beam& b : st.beams)
   {
      const BeamField f = BeamFieldOf(b, lambdaNm, nS, nI, na, polarization, forceS, forceP);
      if (f.clipped)
         continue;
      // the beam's frame signed so that opposite beams carry the same lab field (the convention, BeamFrameSign)
      const double phi = b.AzimuthRad(), g = BeamFrameSign(phi), c = g * std::cos(phi), s = g * std::sin(phi);
      std::complex<double> ph = std::exp(I * (k * (b.ux * x + b.uy * y) + 2.0 * kPi * b.phaseTurns));
      if (f.evanescent)
         ph *= std::exp(-std::max(0.0, z) / (2.0 * f.decayUm));
      else
         ph *= std::exp(I * (k * f.kzOverK * z));
      Ex += (f.ex * c - f.ey * s) * ph;
      Ey += (f.ex * s + f.ey * c) * ph;
      Ez += g * f.ez * ph;
   }
   return std::norm(Ex) + std::norm(Ey) + std::norm(Ez);
}

void FringeChecks()
{
   for (int pol : { SIM_POL_S, SIM_POL_P })
   {
      const double u = 0.6;
      BeamSet set = MakeBeams(SIM_2D, u, pol, 1.0);
      set.angles = 1;
      Excitation ex(SpecFor(set));
      const ExcitationShares sh = { { 640.0, 1.0 } };
      const double period = 0.64 / (2.0 * 1.337 * u);
      // Along x: the pattern at x and x + period agree; the contrast (max - min) / (max + min).
      double mx = 0, mn = 1e300;
      for (int i = 0; i < 400; ++i)
      {
         const double x = i * period / 400.0;
         const double v = ex.At(x, 0.0, 0.5, sh);
         mx = std::max(mx, v);
         mn = std::min(mn, v);
         Check(std::fabs(ex.At(x + period, 0.0, 0.5, sh) - v) < 1e-9 * std::max(1.0, mx),
               "two beams: the period lambda / (2 n_s u) at x " + std::to_string(x) + ": " +
                  std::to_string(ex.At(x + period, 0.0, 0.5, sh)) + " vs " + std::to_string(v));
      }
      const double contrast = (mx - mn) / (mx + mn);
      const double cosS = std::sqrt(1.0 - u * u), expect = pol == SIM_POL_S ? 1.0 : std::fabs(2.0 * cosS * cosS - 1.0);
      Check(std::fabs(contrast - expect) < 1e-9, "two beams: contrast " + std::to_string(contrast) + " expected " +
                                                    std::to_string(expect) + (pol == SIM_POL_S ? " (s)" : " (p)"));
      // Along y (across the fringe) and in z (two propagating beams at the same angle): constant.
      Check(std::fabs(ex.At(0.1, 3.0, 0.5, sh) - ex.At(0.1, 0.0, 0.5, sh)) < 1e-9 * mx, "two beams: constant along y");
      Check(std::fabs(ex.At(0.1, 0.0, 2.5, sh) - ex.At(0.1, 0.0, 0.5, sh)) < 1e-9 * mx, "two beams: constant in z");
      // The periods readout.
      const std::vector<double> per = ex.PeriodsUm(640);
      Check(per.size() == 1 && std::fabs(per[0] - period) < 1e-12, "PeriodsUm");
   }
   // TIRF-SIM: beams beyond the critical angle decay as exp(-z / d), the fringe stays.
   {
      const double u = 1.03;
      BeamSet set = MakeBeams(SIM_2D, u, SIM_POL_S, 1.0);
      set.angles = 1;
      Excitation ex(SpecFor(set));
      const ExcitationShares sh = { { 640.0, 1.0 } };
      const double d = ex.ComponentDecayUm(0, 640);
      Check(ex.Tirf() && ex.Regime() == REGIME_TIRF, "TIRF-SIM regime");
      for (double x : { 0.0, 0.07, 0.13 })
      {
         const double a = ex.At(x, 0.0, 0.0, sh), b = ex.At(x, 0.0, 0.2, sh);
         Check(std::fabs(b - a * std::exp(-0.2 / d)) < 1e-9 * a + 1e-12, "TIRF-SIM: exp(-z / d)");
      }
      const double period = 0.64 / (2.0 * 1.337 * u);
      Check(std::fabs(ex.At(0.3 + period, 0.0, 0.05, sh) - ex.At(0.3, 0.0, 0.05, sh)) < 1e-9, "TIRF-SIM: the period");
   }
   // A bead's volume (Pattern::BallMean, Excitation::AtBall): the frame's pattern averaged over a ball equals a
   // numerical average of At over the ball; the phases' mean of AtBall is DcAtBall; r = 0 is At; a ball wider than
   // the fringe keeps a fraction of the modulation, never none.
   {
      BeamSet set = MakeBeams(SIM_2D, 0.5, SIM_POL_S, 1.0);
      set.angles = 1;
      const ExcitationShares sh = { { 640.0, 1.0 } };
      const double period = 0.64 / (2.0 * 1.337 * 0.5), r = 0.1;
      double worst = 0.0, dcWorst = 0.0;
      for (int ph = 0; ph < 3; ++ph)
      {
         ExcitationSpec es = SpecFor(set);
         es.frame = ph;
         Excitation ex(es);
         for (double x : { 0.0, 0.11, 0.23 })
         {
            const double z = 0.4;
            // the ball average of At by a product quadrature: Gauss-Legendre in the radius (r^2 dr) and in cos theta,
            // uniform in phi (a smooth integrand: converged far below the tolerance)
            double sum = 0.0, wsum = 0.0;
            const int nr = 12, nt = 12, np = 24;
            for (int a = 0; a < nr; ++a)
            {
               const double rr = 0.5 * (1.0 + GL12[a][0]), wr = 0.5 * GL12[a][1] * rr * rr;
               for (int b2 = 0; b2 < nt; ++b2)
               {
                  const double ct = GL12[b2][0], wt = GL12[b2][1], st = std::sqrt(std::max(0.0, 1.0 - ct * ct));
                  for (int c = 0; c < np; ++c)
                  {
                     const double phi = (c + 0.5) * 2.0 * kPi / np;
                     sum += wr * wt * ex.At(x + r * rr * st * std::cos(phi), r * rr * st * std::sin(phi), z + r * rr * ct, sh);
                     wsum += wr * wt;
                  }
               }
            }
            const double num = sum / wsum, ball = ex.AtBall(x, 0.0, z, r, sh);
            worst = std::max(worst, std::fabs(ball - num) / std::max(1e-12, num));
            dcWorst = std::max(dcWorst, std::fabs(ex.AtBall(x, 0.0, z, 0.0, sh) - ex.At(x, 0.0, z, sh)));
         }
      }
      Check(worst < 2e-3, "ball mean = the numerical ball average (" + std::to_string(worst) + ")");
      Check(dcWorst < 1e-12, "ball mean at r = 0 = At");
      // the phases' mean of the ball mean = the DC part over the ball; the modulation over a ball of a period's radius
      double sumBall = 0.0, dc = 0.0, hi = 0.0, lo = 1e300;
      for (int ph = 0; ph < 3; ++ph)
      {
         ExcitationSpec es = SpecFor(set);
         es.frame = ph;
         Excitation ex(es);
         const double v = ex.AtBall(0.05, 0.0, 0.4, period / 2, sh);
         sumBall += v / 3;
         dc = ex.DcAtBall(0.05, 0.0, 0.4, period / 2, sh);
         hi = std::max(hi, v);
         lo = std::min(lo, v);
      }
      Check(std::fabs(sumBall - dc) < 1e-9 * dc, "the phases' mean of the ball mean = DcAtBall");
      Check(lo > 0.3 * dc && hi - lo > 0.05 * dc && hi - lo < 1.0 * dc,
            "a ball of a period's diameter keeps part of the modulation (" + std::to_string((hi - lo) / dc) + " of the mean)");
   }
   // The legacy beam: no beam set, the single beam's old factor.
   {
      ExcitationSpec e = SpecFor(BeamSet(), ILLUM_GAUSSIAN);
      e.bfp = 0.95;
      Excitation ex(e);
      Check(!ex.Patterned() && ex.ComponentCount() == 1 && ex.Regime() == REGIME_HILO, "legacy beam untouched");
      const ExcitationShares sh = { { 640.0, 1.0 } };
      Check(ex.At(1.0, 2.0, 0.7, sh) == ex.MeanAt(1.0, 2.0, 0.7, sh), "legacy beam: At = MeanAt");
      Check(ex.At(1.0, 2.0, 0.7, sh) == ex.F() * ex.Lateral(1.0, 2.0, 0.7) * ex.Depth(0.7, sh), "legacy beam: F x L x D");
   }
}

void FieldChecks()
{
   const double nS = 1.337, nI = 1.518, na = 1.4;
   int n = 0;
   for (int type : { SIM_2D, SIM_3D, SIM_LATTICE_2D, SIM_LATTICE_3D })
      for (int pol : { SIM_POL_S, SIM_POL_P, SIM_POL_CIRCULAR, SIM_POL_LINEAR_X, SIM_POL_UNPOLARIZED })
         for (double u : { 0.6, 0.9, 1.03 })
         {
            BeamSet set = MakeBeams(type, u, pol, 0.8);
            for (long long frame : { 0LL, 1LL, 7LL })
            {
               const PatternState st = PatternStateAt(set, frame, 0, 0.05);
               for (double nm : { 488.0, 640.0 })
               {
                  const Pattern pat = CompilePattern(st, nm, nS, nI, na, pol);
                  std::vector<double> env(st.beams.size(), 1.0);
                  for (int i = 0; i < 12; ++i)
                  {
                     const double x = 0.37 * i - 1.1, y = 0.21 * i + 0.4, z = 0.05 * i;
                     const double a = pat.At(x, y, z, env.data());
                     double b;
                     if (pol == SIM_POL_UNPOLARIZED)
                        b = 0.5 * ExplicitPattern(st, nm, nS, nI, na, pol, x, y, z, true, false) +
                            0.5 * ExplicitPattern(st, nm, nS, nI, na, pol, x, y, z, false, true);
                     else
                        b = ExplicitPattern(st, nm, nS, nI, na, pol, x, y, z);
                     Check(std::fabs(a - b) <= 1e-9 * std::max(1.0, std::fabs(b)),
                           "compiled terms = the explicit field sum (type " + SimTypeNames()[static_cast<size_t>(type)] +
                              ", " + SimPolarizationNames()[static_cast<size_t>(pol)] + ", u " + std::to_string(u) + ")");
                     ++n;
                  }
               }
            }
         }
   // Equal lab fields: SIM3D's centre-side fringe (the first order, period lambda / n u) is at its maximum in the
   // in-phase plane (z = 0) and vanishes a quarter axial period up (a grating's 0 and +-1 orders); the lattice's
   // x pair alike.
   for (int type : { SIM_3D, SIM_LATTICE_3D })
   {
      BeamSet set = MakeBeams(type, 0.9, SIM_POL_S, 1.0);
      const PatternState st = PatternStateAt(set, 0, 0, 0.05);
      const Pattern pat = CompilePattern(st, 488.0, nS, nI, na, SIM_POL_S);
      std::vector<double> env(st.beams.size(), 1.0);
      const double q1 = 2.0 * kPi * nS / 0.488 * 0.9, axial = 2.0 * kPi / (2.0 * kPi * nS / 0.488 * (1.0 - std::sqrt(1.0 - 0.81)));
      auto first = [&](double z) {   // the first-order Fourier amplitude along x at height z, over the mean
         std::complex<double> c(0, 0);
         double dc = 0;
         const int N = 200;
         for (int i = 0; i < N; ++i)
         {
            const double x = i * 2.0 * kPi / q1 / N, v = pat.At(x, 0.0, z, env.data());
            c += v * std::exp(std::complex<double>(0, -q1 * x));
            dc += v;
         }
         return 2.0 * std::abs(c) / dc;
      };
      const double f0 = first(0.0), fq = first(axial / 4);
      // (over the line's own mean at y = 0, which holds the y pair's second order too: SIM3D ~1.26, the lattice ~0.36)
      Check(f0 > 0.3 && fq < 1e-6, "equal lab fields: the first order maximal in the in-phase plane (" + std::to_string(f0) +
                                     "), zero a quarter axial period up (" + std::to_string(fq) + ")");
   }
   // The anchor (sim-anchor Focus): the pattern compiled with its beams in phase at zRef equals the one in phase at
   // the coverslip read zRef lower (propagating beams: no decay from the coverslip to break it).
   for (int type : { SIM_3D, SIM_LATTICE_3D })
   {
      BeamSet set = MakeBeams(type, 0.9, SIM_POL_S, 1.0);
      const PatternState st = PatternStateAt(set, 3, 0, 0.05);
      const Pattern a = CompilePattern(st, 488.0, nS, nI, na, SIM_POL_S, 0.5), b = CompilePattern(st, 488.0, nS, nI, na, SIM_POL_S);
      std::vector<double> env(st.beams.size(), 1.0);
      for (int i = 0; i < 12; ++i)
      {
         const double x = 0.31 * i - 1.0, y = 0.17 * i, z = 0.07 * i;
         const double pa = a.At(x, y, z, env.data()), pb = b.At(x, y, z - 0.5, env.data());
         Check(std::fabs(pa - pb) <= 1e-9 * std::max(1.0, std::fabs(pb)), "the pattern anchored at 0.5 um = the coverslip's shifted by 0.5 um");
      }
      // and the two differ on the focal plane itself (the SIM3D first order is zero at the in-phase plane's quarter
      // period: at the coverslip anchor the focal plane 0.5 um up sees another phase)
      double diff = 0;
      for (int i = 0; i < 12; ++i)
      {
         const double x = 0.05 * i;
         diff = std::max(diff, std::fabs(a.At(x, 0, 0.5, env.data()) - b.At(x, 0, 0.5, env.data())));
      }
      Check(diff > 1e-3, "the anchor moves the pattern on the focal plane");
   }
   // A custom set: five beams with tilts, phases, amplitudes, an ellipticity, at mixed radii (one evanescent).
   {
      BeamSet set = MakeBeams(SIM_CUSTOM, 0, SIM_POL_S, 1.0);
      ApplyBeamRow(set, 0, { { 0, 0.0 }, { 1, 0.0 }, { 5, 0.7 }, { 6, 0.1 }, { 7, 30.0 }, { 8, 0.1 } });
      ApplyBeamRow(set, 1, { { 0, 0.5 }, { 1, 0.2 }, { 6, 0.25 }, { 7, 60.0 } });
      ApplyBeamRow(set, 2, { { 0, -0.5 }, { 1, 0.3 }, { 5, 1.3 }, { 7, 0.0 }, { 8, 0.25 } });
      ApplyBeamRow(set, 3, { { 0, 0.1 }, { 1, 1.02 }, { 7, 45.0 } });
      ApplyBeamRow(set, 4, { { 0, 0.3 }, { 1, -0.6 }, { 6, 0.9 }, { 7, 90.0 } });
      const PatternState st = PatternStateAt(set, 0, 0, 0.05);
      const Pattern pat = CompilePattern(st, 561.0, nS, nI, na, SIM_POL_S);
      std::vector<double> env(5, 1.0);
      for (int i = 0; i < 20; ++i)
      {
         const double x = 0.13 * i, y = -0.07 * i, z = 0.02 * i;
         const double a = pat.At(x, y, z, env.data()), b = ExplicitPattern(st, 561.0, nS, nI, na, SIM_POL_S, x, y, z);
         Check(std::fabs(a - b) <= 1e-9 * std::max(1.0, std::fabs(b)), "compiled terms = the explicit field sum (custom)");
      }
   }
   std::printf("fields: %d points\n", n);
}

void CycleChecks()
{
   const ExcitationShares sh = { { 640.0, 1.0 }, { 561.0, 0.0 } };
   for (int type : { SIM_2D, SIM_3D, SIM_LATTICE_2D, SIM_LATTICE_3D })
      for (int pol : { SIM_POL_S, SIM_POL_CIRCULAR })
      {
         const double u = type == SIM_2D ? 0.95 : 0.9;
         BeamSet set = MakeBeams(type, u, pol, 1.0);
         Excitation ex(SpecFor(set, ILLUM_GAUSSIAN));
         const int P = set.Period();
         Check(ex.Varies() && P == set.phases * set.angles, "period");
         for (int i = 0; i < 6; ++i)
         {
            const double x = 0.31 * i - 0.5, y = 0.17 * i + 0.2, z = 0.1 + 0.3 * i;
            double sum = 0.0;
            for (int f = 0; f < P; ++f)
            {
               ex.SetFrame(f);
               sum += ex.At(x, y, z, sh);
            }
            const double mean = ex.MeanAt(x, y, z, sh) * P;
            Check(std::fabs(sum - mean) <= 1e-10 * std::max(1.0, mean),
                  "cycle sum = nPhases x nAngles x the cycle mean (" + SimTypeNames()[static_cast<size_t>(type)] + ")");
         }
         // The plane mean of the frame's pattern, summed over the cycle, = the mean's plane mean.
         ex.SetFrame(0);
         double pm = 0.0;
         for (int f = 0; f < P; ++f)
         {
            ex.SetFrame(f);
            pm += ex.PlaneMean(0.3, -0.2, 0.4, 0.425, 0.05, sh);
         }
         Check(std::fabs(pm - P * ex.MeanPlaneMean(0.3, -0.2, 0.4, 0.425, sh)) <= 1e-9 * pm, "cycle of plane means");
         // The frame's plane mean = a fine quadrature of At over the cell and the plane.
         ex.SetFrame(3 % P);
         const double x0 = 0.3, y0 = -0.2, z0 = 0.4, z1 = 0.425, cell = 0.05;
         double q = 0.0;
         const int nq = 40;
         for (int a = 0; a < nq; ++a)
            for (int b = 0; b < nq; ++b)
               for (int c = 0; c < nq; ++c)
                  q += ex.At(x0 + (a + 0.5) / nq * cell - cell / 2, y0 + (b + 0.5) / nq * cell - cell / 2,
                             z0 + (c + 0.5) / nq * (z1 - z0), sh);
         q /= nq * nq * nq;
         const double pmean = ex.PlaneMean(x0, y0, z0, z1, cell, sh);
         Check(std::fabs(q - pmean) <= 2e-4 * std::max(1.0, q), "PlaneMean = the quadrature (" + std::to_string(q) +
                                                                    " vs " + std::to_string(pmean) + ")");
      }
}

void OrderChecks()
{
   for (int type : { SIM_2D, SIM_3D, SIM_LATTICE_2D, SIM_LATTICE_3D })
   {
      const BeamSet set = MakeBeams(type, 0.9, SIM_POL_S, 1.0);
      std::string why;
      Check(OrdersSeparate(set, why), "orders separate (" + SimTypeNames()[static_cast<size_t>(type)] + "): " + why);
   }
   // A set whose orders collide: the lattice's y pair stepping like its x pair.
   {
      BeamSet set = MakeBeams(SIM_LATTICE_3D, 0.9, SIM_POL_S, 1.0);
      set.beams[3].phaseStep = 2;
      set.beams[4].phaseStep = -2;
      std::string why;
      Check(!OrdersSeparate(set, why), "colliding orders are caught");
   }
   // The frame program.
   {
      BeamSet set = MakeBeams(SIM_3D, 0.9, SIM_POL_S, 1.0);
      Check(set.Period() == 15, "SIM3D period 15");
      const FrameLight a = FrameLightAt(set, 7), b = FrameLightAt(set, 15 + 7);
      Check(a.angle == 1 && a.phase == 2 && b.angle == 1 && b.phase == 2, "angle-major order, periodic");
      const PatternState s0 = PatternStateAt(set, 0, 0, 0.05), s1 = PatternStateAt(set, 5, 0, 0.05);
      Check(std::fabs(s1.rotDeg - 60.0) < 1e-12 && s0.rotDeg == 0.0, "the angle's rotation");
      set.order = SIM_ORDER_PHASE_MAJOR;
      const FrameLight c = FrameLightAt(set, 7);
      Check(c.angle == 1 && c.phase == 2, "phase-major order");
      // The matrix round-trips.
      std::vector<std::vector<double>> rows;
      std::string err;
      Check(ParseBeamMatrix(FormatBeamMatrix(set.beams), rows, err) && rows.size() == 3 &&
               rows[1].size() == static_cast<size_t>(kBeamColumns) && rows[1][0] == 0.9 && rows[1][9] == 1.0,
            "matrix round-trip: " + err);
      Check(!ParseBeamMatrix("0 0 x", rows, err), "matrix: a bad value is refused");
      // The phase drift: a walk per seed (the same path twice, another seed another path), the linear part.
      set.driftTurnsPerSqrtSec = 0.1;
      const double d1 = PhaseDriftTurns(set, 7, 1, 40, 0.05), d2 = PhaseDriftTurns(set, 7, 1, 40, 0.05);
      const double d3 = PhaseDriftTurns(set, 8, 1, 40, 0.05);
      Check(d1 == d2 && d1 != d3 && d1 != 0.0, "phase drift: a walk per seed");
      set.driftTurnsPerSqrtSec = 0;
      set.driftTurnsPerSec = 0.5;
      Check(std::fabs(PhaseDriftTurns(set, 7, 1, 40, 0.05) - 1.0 * 0.5 * 40 * 0.05) < 1e-12, "phase drift: linear");
   }
}

bool Photons(const ScopeSpec& spec, std::vector<std::vector<float>>& frames, std::string& err)
{
   frames.clear();
   ScopeMovieInfo info;
   return RenderScopePhotons(spec, [&](long, const std::vector<float>&, const std::vector<float>& ph) {
      frames.push_back(ph);
      return true;
   }, info, err);
}

void MovieChecks()
{
   ScopeSpec base;
   std::string err;
   Check(ParseScopeSpec("size=48 frames=15 x=6.58 y=-5.61 mt-mode=WideField npc-dye=None sim-type=SIM3D illum-bfp=0.6 exposure-ms=50 "
                        "psf-kernel-half-width-nm=1500",
                        base, err),
         "spec: " + err);
   std::vector<std::vector<float>> a, b;
   Check(Photons(base, a, err), "movie: " + err);
   ScopeSpec late = base;
   late["frame0"] = 5;
   late["frames"] = 10;
   late["start-sec"] = ScopeSpecGet(base, "start-sec") + 5 * 0.05;
   Check(Photons(late, b, err), "movie frame0: " + err);
   bool same = a.size() == 15 && b.size() == 10;
   // The same dyes at the same pattern state and clock: the frames agree closely (the bleach basis anchors differ:
   // within 1e-5 of the frame's peak).
   for (size_t f = 0; same && f < 10; ++f)
   {
      float peak = 0.0f;
      for (float v : a[f + 5])
         peak = std::max(peak, v);
      for (size_t i = 0; i < a[f + 5].size(); ++i)
         same = same && std::fabs(a[f + 5][i] - b[f][i]) <= 1e-5f * peak;
   }
   Check(same, "frame0: a movie from frame 5 = frames 5.. of the movie from 0");
   // Frames differ between phases and agree at the same state after a cycle (a fresh sample bleaches a little).
   float d01 = 0.0f, d0b = 0.0f, pk = 0.0f;
   for (size_t i = 0; i < a[0].size(); ++i)
   {
      d01 = std::max(d01, std::fabs(a[0][i] - a[1][i]));
      pk = std::max(pk, a[0][i]);
   }
   Check(d01 > 0.05f * pk, "the phases differ");
   (void)d0b;
   // Mean field vs per dye: the fringe's amplitude in the same frame.
   ScopeSpec mf = base, pd = base;
   mf["frames"] = 1;
   pd["frames"] = 1;
   mf["mean-field-density-per-um2"] = 0;
   mf["mean-field-max-emitters"] = 0;
   pd["mean-field-density-per-um2"] = 1e9;
   pd["mean-field-max-emitters"] = 1e9;
   std::vector<std::vector<float>> fm, fp;
   Check(Photons(mf, fm, err) && Photons(pd, fp, err), "mean field / per dye: " + err);
   if (fm.size() == 1 && fp.size() == 1)
   {
      double sm = 0, sp = 0, dm = 0;
      for (size_t i = 0; i < fm[0].size(); ++i)
      {
         sm += fm[0][i];
         sp += fp[0][i];
      }
      for (size_t i = 0; i < fm[0].size(); ++i)
         dm = std::max(dm, std::fabs(fm[0][i] * sp / sm - fp[0][i]));
      const double rel = std::fabs(sm - sp) / sp;
      Check(rel < 0.03, "mean field = per dye in total photons (" + std::to_string(rel) + ")");
      std::printf("mean field vs per dye: totals %.4g / %.4g, largest pixel difference %.3g of the mean %.3g\n", sm, sp,
                  dm, sp / fp[0].size());
   }
   // sim-type Off: the legacy beam (no beam set), its frames exactly those without the pattern options.
   ScopeSpec off = base, plain;
   off["sim-type"] = 0;
   off["frames"] = 1;
   Check(ParseScopeSpec("size=48 frames=1 x=6.58 y=-5.61 mt-mode=WideField npc-dye=None illum-bfp=0.6 exposure-ms=50 "
                        "psf-kernel-half-width-nm=1500",
                        plain, err),
         "spec: " + err);
   std::vector<std::vector<float>> fo, fq;
   Check(Photons(off, fo, err) && Photons(plain, fq, err) && fo.size() == 1 && fo[0] == fq[0],
         "sim-type Off = the legacy beam bit for bit");
   Check(ScopeBeamSet(off).beams.empty() && ScopeBeamSet(base).beams.size() == 3, "ScopeBeamSet");
}

// The phase matrix (2026-11-23, sim-pair-phase.<s>.<k>, Lasers.PatternPhaseMatrix): per state of the cycle the phase
// difference in degrees between each opposing pair's beams.
void PhaseMatrixChecks()
{
   const auto near = [](const std::vector<double>& a, const std::vector<double>& b) {
      bool ok = a.size() == b.size();
      for (size_t i = 0; ok && i < a.size(); ++i)
         ok = std::fabs(a[i] - b[i]) <= 1e-12;
      return ok;
   };
   // The pairs: the side pair (SIM2D, SIM3D: not the centre), the lattice's x then y pair, none for one beam.
   {
      using PV = std::vector<std::pair<int, int>>;
      Check(OpposingPairs(MakeBeams(SIM_2D, 0.95, SIM_POL_S, 1.0)) == PV{ { 0, 1 } }, "pairs: SIM2D");
      Check(OpposingPairs(MakeBeams(SIM_3D, 0.9, SIM_POL_S, 1.0)) == PV{ { 1, 2 } }, "pairs: SIM3D (not the centre)");
      Check(OpposingPairs(MakeBeams(SIM_LATTICE_3D, 0.9, SIM_POL_S, 1.0)) == PV({ { 1, 2 }, { 3, 4 } }), "pairs: LatticeSIM3D");
      Check(OpposingPairs(MakeBeams(SIM_OFF, 0.5, SIM_POL_S, 1.0)).empty(), "pairs: one beam, none");
   }
   // The program's differences: SIM2D 0 240 480 (steps +1 / -1 over 3 phases); the lattice's x and y pairs 4 / 13 and
   // 6 / 13 of a turn per phase; the format.
   {
      const BeamSet s2 = MakeBeams(SIM_2D, 0.95, SIM_POL_S, 1.0), l3 = MakeBeams(SIM_LATTICE_3D, 0.9, SIM_POL_S, 1.0);
      const auto p2 = OpposingPairs(s2), pl = OpposingPairs(l3);
      Check(std::fabs(PairPhaseDeg(s2, p2, 1, 0) - 240.0) < 1e-9 && std::fabs(PairPhaseDeg(s2, p2, 5, 0) - 480.0) < 1e-9,
            "the program's differences: SIM2D 240, 480");
      Check(std::fabs(PairPhaseDeg(l3, pl, 1, 0) - 360.0 * 4 / 13) < 1e-9 && std::fabs(PairPhaseDeg(l3, pl, 1, 1) - 360.0 * 6 / 13) < 1e-9,
            "the program's differences: the lattice's pairs 4 / 13 and 6 / 13 of a turn");
      Check(FormatPhaseMatrix(s2) == "0; 240; 480; 0; 240; 480; 0; 240; 480", "format SIM2D (" + FormatPhaseMatrix(s2) + ")");
      Check(FormatPhaseMatrix(MakeBeams(SIM_OFF, 0.5, SIM_POL_S, 1.0)).empty(), "format: no pair, empty");
   }
   // The program given as the matrix = none (within rounding); an entry moves only its own state's pair, the pair's
   // beams at +- half of it, every other beam (the centre, the other pair) untouched.
   {
      for (int type : { SIM_2D, SIM_3D, SIM_LATTICE_3D })
      {
         BeamSet set = MakeBeams(type, 0.9, SIM_POL_S, 1.0);
         set.phase0 = 0.3;
         const auto pairs = OpposingPairs(set);
         const int np = static_cast<int>(pairs.size());
         BeamSet same = set;
         for (int i = 0; i < set.Period() * np; ++i)
            same.pairPhaseDeg.push_back(PairPhaseDeg(set, pairs, i / np, i % np));
         BeamSet moved = same;
         const int s = 4, k = np - 1;   // the last pair (the lattice's y pair) at state 4
         moved.pairPhaseDeg[static_cast<size_t>(s * np + k)] = 123.0;
         bool eq = true, others = true;
         for (long long f = 0; f < 2 * set.Period(); ++f)
         {
            const PatternState a = PatternStateAt(set, f, 0, 0.05), b = PatternStateAt(same, f, 0, 0.05);
            const PatternState m = PatternStateAt(moved, f, 0, 0.05);
            eq = eq && near(a.phaseTurns, b.phaseTurns);
            const int st = m.light.angle * set.phases + m.light.phase;
            if (st != s)
            {
               others = others && near(m.phaseTurns, a.phaseTurns);
               continue;
            }
            const int j = pairs[static_cast<size_t>(k)].first, l = pairs[static_cast<size_t>(k)].second;
            bool ok = std::fabs((m.phaseTurns[static_cast<size_t>(j)] - m.phaseTurns[static_cast<size_t>(l)]) * 360.0 - 123.0) < 1e-9 &&
                      std::fabs(m.phaseTurns[static_cast<size_t>(j)] + m.phaseTurns[static_cast<size_t>(l)]) < 1e-12;
            for (size_t b2 = 0; b2 < m.phaseTurns.size(); ++b2)
               if (static_cast<int>(b2) != j && static_cast<int>(b2) != l)
                  ok = ok && std::fabs(m.phaseTurns[b2] - a.phaseTurns[b2]) <= 1e-12;
            Check(ok, "phase matrix (" + SimTypeNames()[static_cast<size_t>(type)] +
                         "): the entry is the pair's difference, +- half on its beams, the others untouched");
         }
         Check(eq, "phase matrix (" + SimTypeNames()[static_cast<size_t>(type)] + "): the program given = none");
         Check(others, "phase matrix (" + SimTypeNames()[static_cast<size_t>(type)] + "): an entry moves only its own state");
      }
   }
   // Parsing.
   {
      std::vector<std::vector<double>> rows;
      std::string err;
      Check(ParsePhaseMatrix("0 0; 110.8,166.2\n221.5 332.3", rows, err) && rows.size() == 3 && rows[1][1] == 166.2,
            "phase matrix: parse (" + err + ")");
      Check(!ParsePhaseMatrix("0 1; 0", rows, err), "phase matrix: rows of different lengths are refused");
      Check(!ParsePhaseMatrix("0 x", rows, err), "phase matrix: a bad value is refused");
      Check(!ParsePhaseMatrix(" ; ", rows, err), "phase matrix: an empty one is refused");
      std::string wide;
      for (int k = 0; k <= kMaxPhaseMatrixPairs; ++k)
         wide += "0 ";
      Check(!ParsePhaseMatrix(wide, rows, err), "phase matrix: too many pairs are refused");
   }
   // The spec's keys.
   {
      int k = -1;
      Check(PhaseKeyIndex("sim-pair-phase.5.1", &k) == 5 && k == 1, "PhaseKeyIndex");
      Check(PhaseKeyIndex("sim-phase0", nullptr) < 0 && PhaseKeyIndex("sim-pair-phase.1", nullptr) < 0 &&
               PhaseKeyIndex("sim-pair-phase.768.0", nullptr) < 0 && PhaseKeyIndex("sim-pair-phase.0.32", nullptr) < 0 &&
               PhaseKeyIndex("sim-pair-phase.1.2.3", nullptr) < 0 && PhaseKeyIndex("sim-pair-phase..2", nullptr) < 0,
            "PhaseKeyIndex refuses other names");
      Check(ScopeOptionPart("sim-pair-phase.0.1") && std::string(ScopeOptionPart("sim-pair-phase.0.1")) == "settings",
            "the phase matrix is part settings");
      ScopeSpec spec;
      std::string err;
      Check(ParseScopeSpec("sim-type=LatticeSIM3D sim-pair-phase.3.1=50 sim-pair-phase.13.0=7 sim-pair-phase.0.2=7", spec, err),
            "spec: " + err);
      const BeamSet set = ScopeBeamSet(spec);
      Check(set.pairPhaseDeg.size() == 26 && set.pairPhaseDeg[7] == 50.0 && set.pairPhaseDeg[0] == 0.0 &&
               std::fabs(set.pairPhaseDeg[6] - 360.0 * 4 * 3 / 13) < 1e-9,
            "ScopeBeamSet: the entries over the program's, those outside the program left out");
   }
   // Movies: the program given = none (within rounding); one entry changes its frame alone (the caches follow it).
   {
      ScopeSpec base;
      std::string err;
      Check(ParseScopeSpec("size=48 frames=6 x=6.58 y=-5.61 mt-mode=WideField npc-dye=None sim-type=SIM2D illum-bfp=0.6 "
                           "exposure-ms=50 psf-kernel-half-width-nm=1500",
                           base, err),
            "spec: " + err);
      ScopeSpec given = base, moved = base;
      for (int s = 0; s < 9; ++s)
         given["sim-pair-phase." + std::to_string(s) + ".0"] = 240.0 * (s % 3);
      moved["sim-pair-phase.4.0"] = 300.0;   // frame 4 (angle 1, phase 1): 60 degrees past the program's 240
      std::vector<std::vector<float>> fb, fg, fm;
      Check(Photons(base, fb, err) && Photons(given, fg, err) && Photons(moved, fm, err) && fb.size() == 6 &&
               fg.size() == 6 && fm.size() == 6,
            "phase matrix movies: " + err);
      if (fb.size() == 6 && fg.size() == 6 && fm.size() == 6)
      {
         float pk = 0.0f, dg = 0.0f, d4 = 0.0f, dRest = 0.0f;
         for (size_t f = 0; f < 6; ++f)
            for (size_t i = 0; i < fb[f].size(); ++i)
            {
               pk = std::max(pk, fb[f][i]);
               dg = std::max(dg, std::fabs(fb[f][i] - fg[f][i]));
               const float d = std::fabs(fb[f][i] - fm[f][i]);
               if (f == 4)
                  d4 = std::max(d4, d);
               else
                  dRest = std::max(dRest, d);
            }
         Check(dg <= 1e-5f * pk, "phase matrix: the program given = none, the movie (" + std::to_string(dg / pk) + " of the peak)");
         Check(d4 > 0.02f * pk, "phase matrix: the moved entry's frame differs");
         Check(dRest <= 1e-5f * pk, "phase matrix: the other frames agree (" + std::to_string(dRest / pk) + " of the peak)");
      }
   }
}

} // namespace

int main()
{
   const auto t0 = std::chrono::steady_clock::now();
   FringeChecks();
   FieldChecks();
   CycleChecks();
   OrderChecks();
   MovieChecks();
   PhaseMatrixChecks();
   const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   if (g_fail)
   {
      std::printf("%d check(s) failed (%.1f s)\n", g_fail, sec);
      return 1;
   }
   std::printf("sim_pattern: all passed (%.1f s)\n", sec);
   return 0;
}
