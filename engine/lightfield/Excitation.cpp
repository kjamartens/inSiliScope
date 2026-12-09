///////////////////////////////////////////////////////////////////////////////
// FILE:          Excitation.cpp
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   See Excitation.h; the same arithmetic as excitation.js, in its
//                operand order, for the legacy single beam (component 0: every
//                method loops over the components and a one-component loop is
//                that arithmetic bit for bit). Several beams: SimPattern.h.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "lightfield/Excitation.h"
#include "base/Parallel.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>

namespace sim {

namespace {
constexpr double kUGap = 1e-3;
constexpr double kFlatTopEdge = 0.15;   // the logistic edge width, x the disc radius (LegacyField.cpp)
constexpr double kPi = 3.14159265358979323846;
constexpr double kFwhmOverSigma = 2.3548;
} // namespace

const std::vector<std::string>& IlluminationProfileNames()
{
   static const std::vector<std::string> v = { "Flat", "Gaussian", "FlatTop" };
   return v;
}

const std::vector<std::string>& IlluminationRegimeNames()
{
   static const std::vector<std::string> v = { "Epi", "HILO", "TIRF", "Clipped" };
   return v;
}

void Excitation::Make(const ExcitationSpec& s)
{
   spec_ = s;
   comps_.clear();
   envs_.clear();
   patterns_.clear();
   state_ = PatternState();
   mapped_ = s.maps != nullptr || !s.mapsError.empty();
   mapState_ = 0;
   patterned_ = mapped_ || !s.beams.beams.empty();
   if (mapped_)
      MakeMapped(s);
   else if (patterned_)
      MakePatterned(s);
   else
      MakeLegacy(s);
}

void Excitation::MakeLegacy(const ExcitationSpec& s)
{
   profile_ = s.profile;
   fwhmUm_ = std::max(1e-6, (s.fwhmPct / 100.0) * s.fovSpanUm);
   const double nI = s.nImm, nS = s.nMed;
   nS_ = nS;
   nI_ = nI;
   na_ = s.na;
   zp_ = s.pivotUm;
   double u = std::max(0.0, s.bfp);
   uMax_ = s.na / nS;
   clipped_ = u > uMax_;
   if (std::fabs(u - 1.0) < kUGap)
      u = u < 1.0 ? 1.0 - kUGap : 1.0 + kUGap;
   u_ = u;
   tirf_ = !clipped_ && u > 1.0;
   regime_ = clipped_ ? REGIME_CLIPPED : (tirf_ ? REGIME_TIRF : (u > 0.0 ? REGIME_HILO : REGIME_EPI));
   const double sinI = u * nS / nI;
   cosI_ = std::sqrt(std::max(0.0, 1.0 - sinI * sinI));
   const double n = nS / nI;
   F_ = 0.0;
   tanS_ = 0.0;
   if (!clipped_)
   {
      if (tirf_)
      {
         const double c2 = cosI_ * cosI_, s2 = sinI * sinI;
         const double Is = 4.0 * c2 / (1.0 - n * n);
         const double Ip = 4.0 * c2 * (2.0 * s2 - n * n) / (n * n * n * n * c2 + s2 - n * n);
         const double t0 = 2.0 * nI / (nI + nS);
         F_ = (Is + Ip) / 2.0 / (t0 * t0);
      }
      else
      {
         const double sinS = u, cosS = std::sqrt(1.0 - sinS * sinS);
         tanS_ = sinS / cosS;
         const double ts = 2.0 * nI * cosI_ / (nI * cosI_ + nS * cosS), tp = 2.0 * nI * cosI_ / (nS * cosI_ + nI * cosS);
         const double t0 = 2.0 * nI / (nI + nS);
         F_ = (ts * ts + tp * tp) / 2.0 / (t0 * t0);
      }
   }
   sig_ = fwhmUm_ / 2.3548;
   r0_ = fwhmUm_ / 2.0;
   edge_ = std::max(1e-6, kFlatTopEdge * r0_);
   flatTop0_ = 1.0 / (1.0 + std::exp(-r0_ / edge_));
   reachUm_ = profile_ == ILLUM_FLAT ? std::numeric_limits<double>::infinity()
                                     : (profile_ == ILLUM_GAUSSIAN ? sig_ * 7.5 : r0_ + 28.0 * edge_);
   uniform_ = profile_ == ILLUM_FLAT && u == 0.0;
   tilted_ = !tirf_ && tanS_ != 0.0;
   Component c;
   c.u = u_;
   c.cosI = cosI_;
   c.tanS = tanS_;
   c.F = F_;
   c.sx = tirf_ ? 0.0 : tanS_;
   c.sy = 0.0;
   c.reachUm = reachUm_;
   c.tirf = tirf_;
   c.clipped = clipped_;
   c.flat = profile_ == ILLUM_FLAT;
   c.curvature = profile_ == ILLUM_FLAT ? 0.0
                 : profile_ == ILLUM_GAUSSIAN ? 1.0 / (sig_ * sig_)
                                              : 1.0 / (6.0 * std::sqrt(3.0)) / (edge_ * edge_) / flatTop0_;
   comps_.push_back(c);
   Envelope e;
   e.fwhmUm = fwhmUm_;
   e.sig = sig_;
   e.r0 = r0_;
   e.edge = edge_;
   e.flatTop0 = flatTop0_;
   envs_.push_back(e);
}

double Excitation::SpotRadiusUm(double fwhmUm) const
{
   // A Gaussian envelope of FWHM f has 1/e^2 radius w_s = f / sqrt(2 ln 2); its spot in the pupil w_b = lambda f_obj /
   // (pi w_s).
   const double ws = std::max(1e-9, fwhmUm) / std::sqrt(2.0 * std::log(2.0));
   return spec_.lambdaRefNm * 1e-3 * spec_.fObjUm / (kPi * ws);
}

double Excitation::EnvelopeFwhmUm(double spotUm, double lambdaNm) const
{
   const double ws = lambdaNm * 1e-3 * spec_.fObjUm / (kPi * std::max(1e-9, spotUm));
   return ws * std::sqrt(2.0 * std::log(2.0));
}

void Excitation::MakePatterned(const ExcitationSpec& s)
{
   profile_ = s.profile;
   fwhmUm_ = std::max(1e-6, (s.fwhmPct / 100.0) * s.fovSpanUm);
   nS_ = s.nMed;
   nI_ = s.nImm;
   na_ = s.na;
   zp_ = s.pivotUm;
   uMax_ = s.na / nS_;
   sig_ = fwhmUm_ / 2.3548;
   r0_ = fwhmUm_ / 2.0;
   edge_ = std::max(1e-6, kFlatTopEdge * r0_);
   flatTop0_ = 1.0 / (1.0 + std::exp(-r0_ / edge_));
   uniform_ = false;
   // The cycle's components: every angle's beams, each at 1 / angles.
   const BeamSet& set = s.beams;
   const int A = std::max(1, set.angles);
   auto comp = [&](const Beam& b, int beam, double weight, Component& c, Envelope& e) {
      const BeamField f = BeamFieldOf(b, s.lambdaRefNm, nS_, nI_, na_, set.polarization);
      c.u = f.u;
      c.cosI = f.cosI;
      c.tanS = f.tanS;
      c.F = weight * f.Intensity();
      c.azimuth = b.AzimuthRad();
      c.sx = f.evanescent ? 0.0 : f.tanS * std::cos(c.azimuth);
      c.sy = f.evanescent ? 0.0 : f.tanS * std::sin(c.azimuth);
      c.ox = s.fObjUm * std::tan(b.tiltXDeg * kPi / 180.0);
      c.oy = s.fObjUm * std::tan(b.tiltYDeg * kPi / 180.0);
      c.tirf = f.evanescent;
      c.clipped = f.clipped;
      c.flat = profile_ == ILLUM_FLAT;
      c.beam = beam;
      const double fw = b.spotUm > 0 ? std::max(1e-6, EnvelopeFwhmUm(b.spotUm, s.lambdaRefNm)) : fwhmUm_;
      e.fwhmUm = fw;
      e.sig = fw / kFwhmOverSigma;
      e.r0 = fw / 2.0;
      e.edge = std::max(1e-6, kFlatTopEdge * e.r0);
      e.flatTop0 = 1.0 / (1.0 + std::exp(-e.r0 / e.edge));
      c.reachUm = c.flat ? std::numeric_limits<double>::infinity()
                         : (profile_ == ILLUM_GAUSSIAN ? e.sig * 7.5 : e.r0 + 28.0 * e.edge);
      c.curvature = c.flat ? 0.0
                    : profile_ == ILLUM_GAUSSIAN ? 1.0 / (e.sig * e.sig)
                                                 : 1.0 / (6.0 * std::sqrt(3.0)) / (e.edge * e.edge) / e.flatTop0;
   };
   for (int a = 0; a < A; ++a)
   {
      BeamSet one = set;
      one.angles = A;
      one.phases = 1;
      one.driftTurnsPerSqrtSec = 0;
      one.driftTurnsPerSec = 0;
      // The angle's rotation alone (frame a of a one-phase program of A angles).
      const PatternState st = PatternStateAt(one, a, 0, 0.0);
      for (size_t j = 0; j < st.beams.size(); ++j)
      {
         Component c;
         Envelope e;
         comp(st.beams[j], static_cast<int>(j), 1.0 / A, c, e);
         comps_.push_back(c);
         envs_.push_back(e);
      }
   }
   // The outermost beam's regime and the readouts.
   int outer = -1;
   double uo = -1.0;
   bool allClipped = true;
   F_ = 0.0;
   for (size_t j = 0; j < comps_.size(); ++j)
   {
      allClipped = allClipped && comps_[j].clipped;
      if (!comps_[j].clipped)
         F_ += comps_[j].F;
      if (comps_[j].u > uo)
      {
         uo = comps_[j].u;
         outer = static_cast<int>(j);
      }
   }
   clipped_ = allClipped;
   const Component& o = comps_[static_cast<size_t>(std::max(0, outer))];
   u_ = o.u;
   cosI_ = o.cosI;
   tanS_ = o.tanS;
   tirf_ = o.tirf && !o.clipped;
   regime_ = o.clipped ? REGIME_CLIPPED : (tirf_ ? REGIME_TIRF : (u_ > 0.0 ? REGIME_HILO : REGIME_EPI));
   reachUm_ = o.reachUm;
   tilted_ = false;
   for (const Component& c : comps_)
      tilted_ = tilted_ || (!c.tirf && !c.clipped && c.tanS != 0.0);
   SetFrame(s.frame);
}

// BFP light maps (BfpField.h): the light is the maps' volumes; the components are the cycle mean's planes (at most
// kMapHistoryPlanes per part, evenly), each with its tent in z, for the light history.
namespace {
constexpr int kMapHistoryPlanes = 24;
constexpr double kMapTirfShare = 0.95;   // the evanescent share of the pupil's power the maps' regime calls TIRF
} // namespace

void Excitation::MakeMapped(const ExcitationSpec& s)
{
   profile_ = s.profile;
   fwhmUm_ = std::max(1e-6, (s.fwhmPct / 100.0) * s.fovSpanUm);
   nS_ = s.nMed;
   nI_ = s.nImm;
   na_ = s.na;
   zp_ = s.pivotUm;
   uMax_ = s.na / nS_;
   sig_ = fwhmUm_ / 2.3548;
   r0_ = fwhmUm_ / 2.0;
   edge_ = std::max(1e-6, kFlatTopEdge * r0_);
   flatTop0_ = 1.0 / (1.0 + std::exp(-r0_ / edge_));
   uniform_ = false;
   const BfpLight* L = s.maps.get();
   bool any = false;
   if (L)
      for (int l = 0; l < L->LineCount(); ++l)
         any = any || !L->Mean(l).parts.empty();
   clipped_ = !any;
   u_ = L ? L->UOuter() : 0.0;
   // TIRF when nearly all the light is evanescent (a spot just past the critical angle leaves a little of its tail
   // below it: that light is still made, propagating, but the regime is the bulk's).
   tirf_ = L && L->Evanescent() && L->EvanescentShare() >= kMapTirfShare;
   tanS_ = L ? L->TanS() : 0.0;
   const double sinI = std::min(1.0, u_ * nS_ / nI_);
   cosI_ = std::sqrt(std::max(0.0, 1.0 - sinI * sinI));
   regime_ = clipped_ ? REGIME_CLIPPED : (tirf_ ? REGIME_TIRF : (u_ > 1e-3 ? REGIME_HILO : REGIME_EPI));
   tilted_ = L && L->Propagating() && tanS_ > 0.0;
   reachUm_ = L ? (L->ReachUm() > 0.0 ? std::min(L->ReachUm(), L->HalfWindowUm() * std::sqrt(2.0)) : L->HalfWindowUm() * std::sqrt(2.0)) : 0.0;
   if (L)
      for (int l = 0; l < L->LineCount(); ++l)
      {
         const BfpLightField& M = L->Mean(l);
         for (size_t k = 0; k < M.parts.size(); ++k)
         {
            const BfpVolume& V = M.parts[k];
            const int nz = V.Nz();
            std::vector<int> pick;
            const int stride = std::max(1, (nz + kMapHistoryPlanes - 1) / kMapHistoryPlanes);
            for (int i = 0; i < nz; i += stride)
               pick.push_back(i);
            if (!pick.empty() && pick.back() != nz - 1)
               pick.push_back(nz - 1);
            for (size_t q = 0; q < pick.size(); ++q)
            {
               Component c;
               c.F = 1.0;
               c.cosI = 1.0;
               c.u = u_;
               c.sx = V.sx;
               c.sy = V.sy;
               c.tanS = std::hypot(V.sx, V.sy);
               c.reachUm = reachUm_;
               c.curvature = L->Curvature();
               c.depthTable = true;
               c.mapLine = l;
               c.mapPart = static_cast<int>(k);
               c.mapPlane = pick[q];
               c.zMid = V.ZAbs(pick[q], zp_);
               c.openBottom = q == 0 && V.extendBottom;
               c.openTop = q + 1 == pick.size() && V.extendTop;
               c.zLo = q > 0 ? V.ZAbs(pick[q - 1], zp_) : c.zMid;
               c.zHi = q + 1 < pick.size() ? V.ZAbs(pick[q + 1], zp_) : c.zMid;
               // A plane whose tent lies below the coverslip carries nothing the sample sees.
               if (!c.openTop && c.zHi <= 0.0 && q + 1 < pick.size())
                  continue;
               comps_.push_back(c);
               envs_.push_back(Envelope());
            }
         }
      }
   if (comps_.empty())
   {
      Component c;
      c.clipped = true;
      comps_.push_back(c);
      envs_.push_back(Envelope());
   }
   F_ = 0.0;
   if (L && !clipped_)
   {
      for (int l = 0; l < L->LineCount(); ++l)
         F_ += L->Mean(l).At(0.0, 0.0, zp_, zp_);
      F_ /= L->LineCount();
   }
   scanPeriod_ = Scan() ? ScanPeriodFrames(s.expSec, Scan()->Program().scanSec) : 1;
   SetFrame(s.frame);
}

int Excitation::Period() const
{
   if (mapped_)
   {
      if (Scan())
         return std::max(1, scanPeriod_);
      return spec_.maps ? std::max(1, spec_.maps->Period()) : 1;
   }
   return patterned_ ? std::max(1, spec_.beams.Period()) : 1;
}

double Excitation::MapShare(int line, const ExcitationShares& shares) const
{
   const BfpLight* L = spec_.maps.get();
   double s = 0.0;
   if (L)
      for (const ExcitationLine& l : shares)
         if (L->LineOf(l.nm) == line)
            s += l.share;
   return s;
}

double Excitation::MapAt(double x, double y, double z, const ExcitationShares& shares, bool mean) const
{
   const BfpLight* L = spec_.maps.get();
   if (!L || clipped_ || L->IsSlim())
      return 0.0;
   double s = 0.0;
   const ScanLight* S = mean ? nullptr : L->Scan();
   for (const ExcitationLine& l : shares)
   {
      if (!(l.share != 0.0))
         continue;
      const int li = L->LineOf(l.nm);
      // CSLM: the frame's sweeps, exactly (ScanSpot.h); the mean is the volume.
      if (S)
         s += l.share * S->At(li, scanRuns_, scanNorm_, x, y, z - zp_);
      else
         s += l.share * (mean ? L->Mean(li) : L->State(li, mapState_)).At(x, y, z, zp_);
   }
   return s;
}

double Excitation::MapPlaneMean(double x, double y, double z0, double z1, const ExcitationShares& shares, bool mean) const
{
   const double a = std::max(0.0, z0), b = std::max(a, z1);
   if (!(b - a > 1e-9))
      return MapAt(x, y, a, shares, mean);
   // 4-point Gauss-Legendre over the plane (the volume is piecewise linear in z between its planes).
   static const double gx[4] = { -0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526 };
   static const double gw[4] = { 0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538 };
   double v = 0.0;
   for (int k = 0; k < 4; ++k)
      v += gw[k] * MapAt(x, y, 0.5 * (a + b) + 0.5 * (b - a) * gx[k], shares, mean);
   return 0.5 * v;
}

void Excitation::SetFrame(long long frame)
{
   if (mapped_)
   {
      spec_.frame = frame;
      const int n = Period();
      mapState_ = n > 1 ? static_cast<int>(((frame % n) + n) % n) : 0;
      if (const ScanLight* S = Scan())
         S->FrameRuns(frame, spec_.expSec, scanRuns_, scanNorm_);
      return;
   }
   if (!patterned_)
      return;
   spec_.frame = frame;
   state_ = PatternStateAt(spec_.beams, frame, spec_.seed, spec_.expSec);
   Compile();
}

void Excitation::Compile()
{
   patterns_.clear();
   std::vector<double> lines = spec_.lineNm;
   if (lines.empty())
      lines.push_back(spec_.lambdaRefNm);
   const double zRef = spec_.anchorFocus ? spec_.pivotUm : 0.0;
   for (double nm : lines)
      patterns_.push_back({ nm, CompilePattern(state_, nm, nS_, nI_, na_, spec_.beams.polarization, zRef) });
}

const Pattern* Excitation::PatternOf(double nm) const
{
   if (mapped_)
      return nullptr;
   for (const auto& p : patterns_)
      if (p.first == nm)
         return &p.second;
   // The nearest compiled line (a custom line the spec did not list).
   const Pattern* best = nullptr;
   double dBest = std::numeric_limits<double>::infinity();
   for (const auto& p : patterns_)
      if (std::fabs(p.first - nm) < dBest)
      {
         dBest = std::fabs(p.first - nm);
         best = &p.second;
      }
   return best;
}

std::vector<double> Excitation::PeriodsUm(double nm) const
{
   const Pattern* p = PatternOf(nm);
   return p ? p->PeriodsUm() : std::vector<double>();
}

double Excitation::EnvelopeAt(const Envelope& e, double xp, double y) const
{
   if (profile_ == ILLUM_FLAT)
      return 1.0;
   const double r2 = xp * xp + y * y;
   if (profile_ == ILLUM_GAUSSIAN)
      return std::exp(-r2 / (2.0 * e.sig * e.sig));
   return 1.0 / (1.0 + std::exp((std::sqrt(r2) - e.r0) / e.edge)) / e.flatTop0;
}

double Excitation::ProfileAt(double xp, double y) const
{
   return EnvelopeAt(envs_[0], xp, y);
}

double Excitation::ComponentDecayUm(int j, double nm) const
{
   const Component& c = comps_[static_cast<size_t>(j)];
   if (c.depthTable)
      return 0.0;
   return 1e-3 * nm / (4.0 * kPi * nS_ * std::sqrt(c.u * c.u - 1.0));
}

double Excitation::ComponentDepthTopUm(int j) const
{
   const Component& c = comps_[static_cast<size_t>(j)];
   if (!c.depthTable)
      return -1.0;
   return c.openTop ? c.zMid : c.zHi;
}

double Excitation::DecayUm(double nm) const
{
   if (mapped_)
      return spec_.maps ? spec_.maps->DecayPerNm() * nm : 0.0;
   return 1e-3 * nm / (4.0 * kPi * nS_ * std::sqrt(u_ * u_ - 1.0));
}

double Excitation::ReachUm(double frac) const
{
   if (mapped_)
      return reachUm_;
   double r = 0.0;
   for (size_t j = 0; j < comps_.size(); ++j)
   {
      const Component& c = comps_[j];
      const Envelope& e = envs_[j];
      double rj;
      if (c.flat)
         rj = std::numeric_limits<double>::infinity();
      else if (profile_ == ILLUM_GAUSSIAN)
         rj = e.sig * std::sqrt(-2.0 * std::log(frac));
      else
         rj = e.r0 + e.edge * std::log(1.0 / (frac * e.flatTop0) - 1.0);
      r = std::max(r, rj + std::hypot(c.ox, c.oy));
   }
   return r;
}

double Excitation::MaxCurvature() const
{
   if (mapped_)
      return spec_.maps ? spec_.maps->Curvature() : 0.0;
   double k = 0.0;
   for (const Component& c : comps_)
      k = std::max(k, c.curvature);
   return k;
}

std::shared_ptr<const Excitation> Excitation::Slimmed() const
{
   if (!mapped_ || !spec_.maps || spec_.maps->IsSlim())
      return nullptr;
   auto e = std::make_shared<Excitation>(*this);
   e->spec_.maps = spec_.maps->Slim();
   return e;
}

double Excitation::ComponentLateral(int j, double x, double y, double z) const
{
   const Component& c = comps_[static_cast<size_t>(j)];
   if (c.depthTable)
   {
      // The cycle mean's plane, sheared along the light's mean direction from its height (none in a slim copy).
      const auto& parts = spec_.maps->Mean(c.mapLine).parts;
      if (static_cast<size_t>(c.mapPart) >= parts.size())
         return 0.0;
      const BfpVolume& V = parts[static_cast<size_t>(c.mapPart)];
      const double d = z - c.zMid;
      const double v = V.Plane(c.mapPlane, x - d * c.sx, y - d * c.sy);
      return v > 0.0 ? v : 0.0;
   }
   const Envelope& e = envs_[static_cast<size_t>(j)];
   if (c.azimuth == 0.0 && c.ox == 0.0 && c.oy == 0.0)
      return EnvelopeAt(e, (x - (c.tirf ? 0.0 : z - zp_) * c.tanS) * c.cosI, y);
   const double dx = x - c.ox, dy = y - c.oy;
   const double ca = std::cos(c.azimuth), sa = std::sin(c.azimuth);
   const double xr = dx * ca + dy * sa, yr = -dx * sa + dy * ca;
   return EnvelopeAt(e, (xr - (c.tirf ? 0.0 : z - zp_) * c.tanS) * c.cosI, yr);
}

double Excitation::Lateral(double x, double y, double z) const
{
   return ComponentLateral(0, x, y, z);
}

namespace {
// A map plane's tent at z (1 at its height, 0 at its neighbours'; an open end stays 1 beyond it).
double Tent(const Excitation::Component& c, double z)
{
   if (z <= c.zMid)
   {
      if (c.openBottom || !(c.zMid > c.zLo))
         return c.openBottom ? 1.0 : (z == c.zMid ? 1.0 : 0.0);
      return z <= c.zLo ? 0.0 : (z - c.zLo) / (c.zMid - c.zLo);
   }
   if (c.openTop || !(c.zHi > c.zMid))
      return c.openTop ? 1.0 : 0.0;
   return z >= c.zHi ? 0.0 : (c.zHi - z) / (c.zHi - c.zMid);
}
// Its integral over [a, b] (piecewise linear: the trapezoids between its breakpoints).
double TentIntegral(const Excitation::Component& c, double a, double b)
{
   if (!(b > a))
      return 0.0;
   double pts[5] = { a, c.zLo, c.zMid, c.zHi, b };
   std::sort(pts + 1, pts + 4);
   double s = 0.0, prev = a;
   for (int k = 1; k < 5; ++k)
   {
      const double q = std::min(b, std::max(a, pts[k]));
      if (q > prev)
      {
         s += 0.5 * (Tent(c, prev) + Tent(c, q)) * (q - prev);
         prev = q;
      }
   }
   if (b > prev)
      s += 0.5 * (Tent(c, prev) + Tent(c, b)) * (b - prev);
   return s;
}
} // namespace

double Excitation::ComponentDepth(int j, double z, const ExcitationShares& shares) const
{
   const Component& c = comps_[static_cast<size_t>(j)];
   if (c.depthTable)
      return Tent(c, z) * MapShare(c.mapLine, shares);
   if (!c.tirf)
      return 1.0;
   double s = 0.0;
   for (const ExcitationLine& l : shares)
      s += l.share * std::exp(-std::max(0.0, z) / ComponentDecayUm(j, l.nm));
   return s;
}

double Excitation::Depth(double z, const ExcitationShares& shares) const
{
   return ComponentDepth(0, z, shares);
}

double Excitation::ComponentDepthMean(int j, double z0, double z1, const ExcitationShares& shares) const
{
   const Component& c = comps_[static_cast<size_t>(j)];
   if (c.depthTable)
   {
      const double a = z0, b = std::max(z0, z1);
      return (b > a ? TentIntegral(c, a, b) / (b - a) : Tent(c, a)) * MapShare(c.mapLine, shares);
   }
   if (!c.tirf)
      return 1.0;
   const double a = std::max(0.0, z0), b = std::max(a, z1);
   if (!(b > a))
      return ComponentDepth(j, a, shares);
   double s = 0.0;
   for (const ExcitationLine& l : shares)
   {
      const double d = ComponentDecayUm(j, l.nm);
      s += l.share * d * (std::exp(-a / d) - std::exp(-b / d));
   }
   return s / (b - a);
}

double Excitation::DepthMean(double z0, double z1, const ExcitationShares& shares) const
{
   return ComponentDepthMean(0, z0, z1, shares);
}

double Excitation::MeanAt(double x, double y, double z, const ExcitationShares& shares) const
{
   if (mapped_)
      return MapAt(x, y, z, shares, true);
   if (clipped_)
      return 0.0;
   double s = 0.0;
   for (size_t j = 0; j < comps_.size(); ++j)
   {
      const Component& c = comps_[j];
      if (c.clipped)
         continue;
      s += c.F * ComponentLateral(static_cast<int>(j), x, y, z) * ComponentDepth(static_cast<int>(j), z, shares);
   }
   return s;
}

double Excitation::MeanPlaneMean(double x, double y, double z0, double z1, const ExcitationShares& shares) const
{
   if (mapped_)
      return MapPlaneMean(x, y, z0, z1, shares, true);
   if (clipped_)
      return 0.0;
   const double zc = std::max(0.0, (z0 + z1) / 2);
   double s = 0.0;
   for (size_t j = 0; j < comps_.size(); ++j)
   {
      const Component& c = comps_[j];
      if (c.clipped)
         continue;
      s += c.F * ComponentLateral(static_cast<int>(j), x, y, zc) * ComponentDepthMean(static_cast<int>(j), z0, z1, shares);
   }
   return s;
}

void Excitation::FrameEnvelopes(double x, double y, double z, std::vector<double>& env) const
{
   // The frame's envelopes: the state's beam j is the cycle component (angle index x N + j) rotated to the frame's
   // angle; its envelope is that component's with the frame's azimuth. The components of angle `light.angle` are
   // exactly the frame's beams (the same rotation), so use them.
   const size_t N = state_.beams.size();
   const size_t base = static_cast<size_t>(state_.light.angle) * N;
   env.resize(N);
   for (size_t j = 0; j < N; ++j)
   {
      const size_t cj = base + j < comps_.size() ? base + j : j;
      env[j] = comps_[cj].clipped ? 0.0 : ComponentLateral(static_cast<int>(cj), x, y, z);
   }
}

double Excitation::At(double x, double y, double z, const ExcitationShares& shares) const
{
   if (mapped_)
      return MapAt(x, y, z, shares, false);
   if (!patterned_)
      return clipped_ ? 0.0 : F_ * Lateral(x, y, z) * Depth(z, shares);
   if (clipped_)
      return 0.0;
   // (kept per thread, 2026-11-30: a vector made and freed per call had the threaded viewer module's threads
   // wait on the allocator's lock -- a SIM frame's background map took ~80 ms instead of a few)
   thread_local std::vector<double> env;
   FrameEnvelopes(x, y, z, env);
   double s = 0.0;
   for (const ExcitationLine& l : shares)
   {
      const Pattern* p = PatternOf(l.nm);
      if (!p)
         continue;
      s += l.share * p->At(x, y, z, env.data());
   }
   return s;
}

double Excitation::AtBall(double x, double y, double z, double rUm, const ExcitationShares& shares) const
{
   if (mapped_)
   {
      // The ball's mean by the six axis points at r sqrt(3 / 5) (exact for quadratics); the centre for no radius.
      if (!(rUm > 0))
         return MapAt(x, y, z, shares, false);
      const double a = rUm * std::sqrt(0.6);
      return (MapAt(x + a, y, z, shares, false) + MapAt(x - a, y, z, shares, false) + MapAt(x, y + a, z, shares, false) +
              MapAt(x, y - a, z, shares, false) + MapAt(x, y, z + a, shares, false) + MapAt(x, y, z - a, shares, false)) /
             6.0;
   }
   if (!patterned_ || !(rUm > 0))
      return At(x, y, z, shares);
   if (clipped_)
      return 0.0;
   thread_local std::vector<double> env;
   FrameEnvelopes(x, y, z, env);
   double s = 0.0;
   for (const ExcitationLine& l : shares)
      if (const Pattern* p = PatternOf(l.nm))
         s += l.share * p->BallMean(x, y, z, rUm, env.data());
   return s;
}

double Excitation::DcAtBall(double x, double y, double z, double rUm, const ExcitationShares& shares) const
{
   // CSLM: the scan's mean over the ball (a bead's light is its mean x the frame's over the mean: the frame's).
   if (mapped_ && Scan())
   {
      if (!(rUm > 0))
         return MapAt(x, y, z, shares, true);
      const double a = rUm * std::sqrt(0.6);
      return (MapAt(x + a, y, z, shares, true) + MapAt(x - a, y, z, shares, true) + MapAt(x, y + a, z, shares, true) +
              MapAt(x, y - a, z, shares, true) + MapAt(x, y, z + a, shares, true) + MapAt(x, y, z - a, shares, true)) /
             6.0;
   }
   // Maps: no separate incoherent part (the frame's light is the volume): the same as AtBall, the ratio 1.
   if (mapped_)
      return AtBall(x, y, z, rUm, shares);
   if (!patterned_)
      return At(x, y, z, shares);
   if (clipped_)
      return 0.0;
   thread_local std::vector<double> env;
   FrameEnvelopes(x, y, z, env);
   double s = 0.0;
   for (const ExcitationLine& l : shares)
      if (const Pattern* p = PatternOf(l.nm))
         s += l.share * p->DcBallMean(z, rUm, env.data());
   return s;
}

namespace {
// The mean of exp(-z / d) cos(theta + kz z) over [a, b] (d 0: no decay); b <= a: the value at a.
double DampedCosMean(double d, double kz, double theta, double a, double b)
{
   const double sr = d > 0 ? -1.0 / d : 0.0;
   if (!(b > a))
      return std::exp(sr * a) * std::cos(theta + kz * a);
   const std::complex<double> s(sr, kz), I(0.0, 1.0);
   std::complex<double> integral;
   if (std::abs(s) < 1e-12)
      integral = b - a;
   else
      integral = (std::exp(s * b) - std::exp(s * a)) / s;
   return std::real(std::exp(I * theta) * integral) / (b - a);
}
double Sinc(double x)
{
   return std::fabs(x) < 1e-9 ? 1.0 : std::sin(x) / x;
}
} // namespace

double Excitation::PlaneMean(double x, double y, double z0, double z1, double cellUm,
                             const ExcitationShares& shares) const
{
   // Maps: the plane's mean over z (the cell's lateral extent is below the volume's grid: left out).
   if (mapped_)
      return MapPlaneMean(x, y, z0, z1, shares, false);
   if (!patterned_)
   {
      if (clipped_)
         return 0.0;
      return F_ * Lateral(x, y, std::max(0.0, (z0 + z1) / 2)) * DepthMean(z0, z1, shares);
   }
   if (clipped_)
      return 0.0;
   const double a = std::max(0.0, z0), b = std::max(a, z1), zc = std::max(0.0, (z0 + z1) / 2);
   const size_t N = state_.beams.size();
   const size_t base = static_cast<size_t>(state_.light.angle) * N;
   std::vector<double> env(N);
   for (size_t j = 0; j < N; ++j)
   {
      const size_t cj = base + j < comps_.size() ? base + j : j;
      env[j] = comps_[cj].clipped ? 0.0 : ComponentLateral(static_cast<int>(cj), x, y, zc);
   }
   double s = 0.0;
   for (const ExcitationLine& l : shares)
   {
      const Pattern* p = PatternOf(l.nm);
      if (!p)
         continue;
      double v = 0.0;
      for (const PatternTerm& t : p->terms)
      {
         double e = t.j == t.l ? env[static_cast<size_t>(t.j)]
                               : std::sqrt(env[static_cast<size_t>(t.j)] * env[static_cast<size_t>(t.l)]);
         if (!(e > 0))
            continue;
         if (t.j == t.l)
            e *= t.decayUm > 0 ? DampedCosMean(t.decayUm, 0.0, 0.0, a, b) : 1.0;
         else
         {
            e *= DampedCosMean(t.decayUm, t.kz, t.qx * x + t.qy * y + t.phase, a, b);
            if (cellUm > 0)
               e *= Sinc(t.qx * cellUm / 2) * Sinc(t.qy * cellUm / 2);
         }
         v += t.amp * e;
      }
      s += l.share * v;
   }
   return s;
}

// CSLM: the frame's light averaged over the plane [z0, z1] on one grid over the field and the spot's reach there: the
// spot's tables' planes weighted by the exact integral of their linear interpolation in |z| over the plane, each plane's
// rows made at once (ScanSpot.h FocusedSpot::PlaneRow).
void Excitation::PrepareScanPlane(double z0, double z1, const ExcitationShares& shares, PlaneMeanPrep& p) const
{
   const BfpLight* L = spec_.maps.get();
   const ScanLight* S = L->Scan();
   p.mapped = true;
   p.tn = 0;
   p.tslice.clear();
   const double a = std::max(0.0, z0) - zp_, b = std::max(std::max(0.0, z0), z1) - zp_;
   struct Use { int line; int j; double w; };
   std::vector<Use> uses;
   for (const ExcitationLine& l : shares)
   {
      if (!(l.share != 0.0))
         continue;
      const int li = L->LineOf(l.nm);
      const FocusedSpot& sp = S->Spot(li);
      std::vector<double> w(static_cast<size_t>(sp.PlaneCount()), 0.0);
      if (!(b - a > 1e-9))
      {
         int j0, j1;
         double t;
         sp.Bracket(a, j0, j1, t);
         w[static_cast<size_t>(j0)] += 1.0 - t;
         w[static_cast<size_t>(j1)] += t;
      }
      else
      {
         // Pieces between a, b, 0 and the planes' +-z: on each the interpolation is linear in z (its mean the midpoint's).
         std::vector<double> cuts = { a, b };
         if (a < 0.0 && b > 0.0)
            cuts.push_back(0.0);
         for (int j = 0; j < sp.PlaneCount(); ++j)
            for (double zz : { sp.PlaneZ(j), -sp.PlaneZ(j) })
               if (zz > a && zz < b)
                  cuts.push_back(zz);
         std::sort(cuts.begin(), cuts.end());
         for (size_t c = 0; c + 1 < cuts.size(); ++c)
         {
            const double len = cuts[c + 1] - cuts[c];
            if (!(len > 0.0))
               continue;
            int j0, j1;
            double t;
            sp.Bracket(0.5 * (cuts[c] + cuts[c + 1]), j0, j1, t);
            w[static_cast<size_t>(j0)] += len * (1.0 - t) / (b - a);
            w[static_cast<size_t>(j1)] += len * t / (b - a);
         }
      }
      for (int j = 0; j < sp.PlaneCount(); ++j)
         if (w[static_cast<size_t>(j)] > 0.0)
            uses.push_back({ li, j, l.share * w[static_cast<size_t>(j)] });
   }
   // Each used plane's light on its own grid (FFT, memoised per frame window: the next dye plane shares its planes),
   // then their weighted sum on the finest of those grids over the widest.
   // (PlaneMeanAt reads each at the cell, weighted: resampling them onto one grid per dye plane cost ~0.1 s a plane.)
   p.scanUses.clear();
   for (const Use& u : uses)
      p.scanUses.emplace_back(S->PlaneImageOf(u.line, u.j, scanRuns_, scanNorm_), u.w);
   if (p.scanUses.empty())
   {
      p.sn = 2;
      p.sdx = 1.0;
      p.sx0 = 0.0;
      p.slice.assign(4, 0.0f);
   }
}

void Excitation::PreparePlaneMean(double z0, double z1, double cellUm, const ExcitationShares& shares,
                                  PlaneMeanPrep& p) const
{
   // Each value as PlaneMean / ComponentLateral / DampedCosMean make it (the same expressions): PlaneMeanAt then
   // repeats only what depends on the cell.
   p.ok = patterned_ && !clipped_;
   p.comps.clear();
   p.lines.clear();
   p.mapped = false;
   p.slice.clear();
   p.scanUses.clear();
   if (!p.ok)
      return;
   if (mapped_ && Scan() && !spec_.maps->IsSlim())
   {
      PrepareScanPlane(z0, z1, shares, p);
      return;
   }
   if (mapped_)
   {
      // The plane's mean on the finest of the lines' grids over the window; PlaneMeanAt reads it bicubically.
      p.mapped = true;
      const BfpLight* L = spec_.maps.get();
      double dx = 1e9, half = 0.0, tdx = 1e9, thalf = 0.0;
      for (int l = 0; l < L->LineCount(); ++l)
         for (const BfpVolume& V : L->Mean(l).parts)
         {
            dx = std::min(dx, V.dx);
            half = std::max(half, -V.x0);
            if (V.tn > 0)
            {
               tdx = std::min(tdx, V.tdx);
               thalf = std::max(thalf, -V.tx0);
            }
         }
      p.tn = 0;
      p.tslice.clear();
      if (tdx < dx && thalf > 0.0)
      {
         p.tn = 2 * static_cast<int>(std::ceil(thalf / tdx)) + 1;
         p.tdx = tdx;
         p.tx0 = -(p.tn - 1) / 2 * tdx;
         p.tslice.assign(static_cast<size_t>(p.tn) * p.tn, 0.0f);
         ParallelFor(static_cast<unsigned>(p.tn), [&](unsigned j) {
            for (int i = 0; i < p.tn; ++i)
               p.tslice[static_cast<size_t>(j) * p.tn + i] =
                  static_cast<float>(MapPlaneMean(p.tx0 + i * tdx, p.tx0 + j * tdx, z0, z1, shares, false));
         });
      }
      if (!(dx < 1e9))
      {
         p.ok = false;
         return;
      }
      p.sn = 2 * static_cast<int>(std::ceil(half / dx)) + 1;
      p.sdx = dx;
      p.sx0 = -(p.sn - 1) / 2 * dx;
      p.slice.assign(static_cast<size_t>(p.sn) * p.sn, 0.0f);
      ParallelFor(static_cast<unsigned>(p.sn), [&](unsigned j) {
         for (int i = 0; i < p.sn; ++i)
            p.slice[static_cast<size_t>(j) * p.sn + i] =
               static_cast<float>(MapPlaneMean(p.sx0 + i * dx, p.sx0 + j * dx, z0, z1, shares, false));
      });
      return;
   }
   const double a = std::max(0.0, z0), b = std::max(a, z1), zc = std::max(0.0, (z0 + z1) / 2);
   p.flat = !(b > a);
   p.ba = b - a;
   const size_t N = state_.beams.size();
   const size_t base = static_cast<size_t>(state_.light.angle) * N;
   p.comps.resize(N);
   p.env.assign(N, 0.0);
   for (size_t j = 0; j < N; ++j)
   {
      const size_t cj = base + j < comps_.size() ? base + j : j;
      const Component& c = comps_[cj];
      PlaneMeanPrep::Comp& q = p.comps[j];
      q.clipped = c.clipped;
      q.env = &envs_[cj];
      q.plain = c.azimuth == 0.0 && c.ox == 0.0 && c.oy == 0.0;
      q.ox = c.ox;
      q.oy = c.oy;
      q.ca = std::cos(c.azimuth);
      q.sa = std::sin(c.azimuth);
      q.shift = (c.tirf ? 0.0 : zc - zp_) * c.tanS;
      q.cosI = c.cosI;
   }
   for (const ExcitationLine& l : shares)
   {
      const Pattern* pat = PatternOf(l.nm);
      if (!pat)
         continue;
      PlaneMeanPrep::Line line;
      line.share = l.share;
      for (const PatternTerm& t : pat->terms)
      {
         PlaneMeanPrep::Term q;
         q.j = static_cast<size_t>(t.j);
         q.l = static_cast<size_t>(t.l);
         q.same = t.j == t.l;
         q.amp = t.amp;
         if (q.same)
            q.dc = t.decayUm > 0 ? DampedCosMean(t.decayUm, 0.0, 0.0, a, b) : 1.0;
         else
         {
            q.qx = t.qx;
            q.qy = t.qy;
            q.phase = t.phase;
            const double sr = t.decayUm > 0 ? -1.0 / t.decayUm : 0.0;
            if (p.flat)
            {
               q.ea = std::exp(sr * a);
               q.kza = t.kz * a;
            }
            else
            {
               const std::complex<double> s(sr, t.kz);
               if (std::abs(s) < 1e-12)
                  q.integral = b - a;
               else
                  q.integral = (std::exp(s * b) - std::exp(s * a)) / s;
            }
            q.sinc = cellUm > 0;
            if (q.sinc)
               q.sincs = Sinc(t.qx * cellUm / 2) * Sinc(t.qy * cellUm / 2);
         }
         line.terms.push_back(q);
      }
      p.lines.push_back(std::move(line));
   }
}

double Excitation::PlaneMeanAt(double x, double y, const PlaneMeanPrep& p) const
{
   if (!p.scanUses.empty())
   {
      double v = 0.0;
      for (const auto& u : p.scanUses)
      {
         const ScanPlaneImage& im = *u.first;
         v += u.second * BfpBicubic(im.v.data(), im.n, im.n, im.x0, im.x0, im.dx, x, y);
      }
      return v > 0.0 ? v : 0.0;
   }
   if (p.mapped)
   {
      const bool inTile = p.tn > 0 && x >= p.tx0 + p.tdx && y >= p.tx0 + p.tdx && x <= p.tx0 + (p.tn - 2) * p.tdx &&
                          y <= p.tx0 + (p.tn - 2) * p.tdx;
      const double v = inTile ? BfpBicubic(p.tslice.data(), p.tn, p.tn, p.tx0, p.tx0, p.tdx, x, y)
                              : BfpBicubic(p.slice.data(), p.sn, p.sn, p.sx0, p.sx0, p.sdx, x, y);
      return v > 0.0 ? v : 0.0;
   }
   const size_t N = p.comps.size();
   double* env = p.env.data();
   for (size_t j = 0; j < N; ++j)
   {
      const PlaneMeanPrep::Comp& c = p.comps[j];
      const Envelope& e = *static_cast<const Envelope*>(c.env);
      if (c.clipped)
         env[j] = 0.0;
      else if (c.plain)
         env[j] = EnvelopeAt(e, (x - c.shift) * c.cosI, y);
      else
      {
         const double dx = x - c.ox, dy = y - c.oy;
         const double xr = dx * c.ca + dy * c.sa, yr = -dx * c.sa + dy * c.ca;
         env[j] = EnvelopeAt(e, (xr - c.shift) * c.cosI, yr);
      }
   }
   const std::complex<double> I(0.0, 1.0);
   double s = 0.0;
   for (const PlaneMeanPrep::Line& l : p.lines)
   {
      double v = 0.0;
      for (const PlaneMeanPrep::Term& t : l.terms)
      {
         double e = t.same ? env[t.j] : std::sqrt(env[t.j] * env[t.l]);
         if (!(e > 0))
            continue;
         if (t.same)
            e *= t.dc;
         else
         {
            const double theta = t.qx * x + t.qy * y + t.phase;
            e *= p.flat ? t.ea * std::cos(theta + t.kza) : std::real(std::exp(I * theta) * t.integral) / p.ba;
            if (t.sinc)
               e *= t.sincs;
         }
         v += t.amp * e;
      }
      s += l.share * v;
   }
   return s;
}

double Excitation::Column(double x, double y, double H, const ExcitationShares& shares) const
{
   if (clipped_ || !(H > 0.0))
      return 0.0;
   if (mapped_)
   {
      // The cycle mean's column: finely where the light is computed (and the evanescent decays are), coarser above.
      const double zTop = std::min(H, std::max(0.0, zp_ + spec_.maps->Params().zSampleUm));
      double s = 0.0;
      const int n1 = 256, n2 = 64;
      for (int i = 0; i < n1; ++i)
      {
         const double z = (i + 0.5) * zTop / n1;
         s += MapAt(x, y, z, shares, true) * zTop / n1;
      }
      if (H > zTop)
         for (int i = 0; i < n2; ++i)
         {
            const double z = zTop + (i + 0.5) * (H - zTop) / n2;
            s += MapAt(x, y, z, shares, true) * (H - zTop) / n2;
         }
      return s;
   }
   double total = 0.0;
   for (size_t j = 0; j < comps_.size(); ++j)
   {
      const Component& c = comps_[j];
      if (c.clipped)
         continue;
      const int ji = static_cast<int>(j);
      if (c.tirf)
      {
         double s = 0.0;
         for (const ExcitationLine& l : shares)
         {
            const double d = ComponentDecayUm(ji, l.nm);
            s += l.share * d * (1.0 - std::exp(-H / d));
         }
         total += c.F * ComponentLateral(ji, x, y, 0.0) * s;
         continue;
      }
      if (c.tanS == 0.0 || c.flat)
      {
         total += c.F * ComponentLateral(ji, x, y, 0.0) * H;
         continue;
      }
      // The sheet crosses the column where its footprint reaches: along the beam's azimuth.
      const double r = c.reachUm / c.cosI;
      const double ca = std::cos(c.azimuth), sa = std::sin(c.azimuth);
      const double xr = (x - c.ox) * ca + (y - c.oy) * sa;
      const double za = std::max(0.0, zp_ + (xr - r) / c.tanS), zb = std::min(H, zp_ + (xr + r) / c.tanS);
      if (!(zb > za))
         continue;
      const int n = 256;
      const double dz = (zb - za) / n;
      double s = 0.0;
      for (int i = 0; i < n; i++)
         s += ComponentLateral(ji, x, y, za + (i + 0.5) * dz);
      total += c.F * s * dz;
   }
   return total;
}

double Excitation::DepthNm(double lambdaNm) const
{
   if (mapped_)
      return tirf_ ? DecayUm(lambdaNm) * 1000.0 : -1.0;
   return tirf_ ? DecayUm(lambdaNm) * 1000.0
                : (!clipped_ && tanS_ > 0.0 && profile_ != ILLUM_FLAT ? fwhmUm_ / (tanS_ * cosI_) * 1000.0 : -1.0);
}

} // namespace sim
