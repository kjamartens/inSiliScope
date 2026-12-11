// scope_setup -- see scope_setup.h. LICENSE: BSD-3-Clause (see LICENSE at the repository root)
#include "scope_setup.h"

#include "scope/ScopeResolved.h"

#include "lightfield/Excitation.h"

#include "insiliscope/insiliscope.h"

namespace probes {

void SpectrumKey(Json& j, const char* key, const sim::Spectrum& v)
{
   j.Key(key);
   j.Array(v.data(), v.size());
}

void StateJson(Json& j, const sim::StateData& sd, const sim::StatePhysics& st, const sim::LightPath& lp)
{
   j.Open('{');
   j.KBool("emits", st.emits);
   if (st.emits)
   {
      j.KNum("excitation_per_s", st.excitationPerSec);
      j.KNum("emission_per_s", st.emissionPerSec);
      j.KNum("detected_fraction", st.detectedFraction);
      j.KNum("lambda_nm", st.lambdaNm);
      j.KNum("kernel_lambda_nm", sim::KernelWavelengthNm(st.lambdaNm));
      j.KNum("detected_per_s", st.detectedPerSec);
      j.KNum("ext_coeff", sd.extCoeff);
      j.KNum("qy", sd.qy);
      j.KStr("color", st.color ? st.color : "");
      sim::Spectrum ex, em;
      std::string e;
      if (sim::StateSpectra(sd, ex, em, e))
      {
         // The detected spectrum: emission x dichroic x emission filter x QE
         // (Spectra.h Detect's integrand; detected_fraction = its sum / em's).
         sim::Spectrum det(em.size());
         for (size_t i = 0; i < em.size(); ++i)
            det[i] = em[i] * lp.dichroicT[i] * lp.emissionT[i] * lp.qe[i];
         SpectrumKey(j, "ex", ex);
         SpectrumKey(j, "em", em);
         SpectrumKey(j, "detected", det);
      }
   }
   j.Close('}');
}

namespace {

// A dye state as the library has it: whether it is there and dark, and its spectra (a parametric state's shapes, else
// the spectra its keys name; either can be missing).
void DyeStateJson(Json& j, const sim::StateData& sd)
{
   j.Open('{');
   j.KBool("present", sd.present);
   j.KBool("is_dark", sd.isDark);
   if (sd.parametric)
   {
      SpectrumKey(j, "ex", sim::ParametricExcitation(sd.exPeakNm, sd.exWidthNm));
      SpectrumKey(j, "em", sim::ParametricEmission(sd.emPeakNm, sd.emWidthNm));
   }
   else
   {
      if (const sim::Spectrum* ex = sd.ex ? sim::SpectrumByKey(sd.ex) : nullptr)
         SpectrumKey(j, "ex", *ex);
      if (const sim::Spectrum* em = sd.em ? sim::SpectrumByKey(sd.em) : nullptr)
         SpectrumKey(j, "em", *em);
   }
   j.Close('}');
}

// A state's photophysics for the readout, or null (dark, absent).
void PhysicsJson(Json& j, const sim::StatePhysics& st)
{
   if (!st.emits)
   {
      j.Null();
      return;
   }
   j.Open('{');
   j.KNum("detected_fraction", st.detectedFraction);
   j.KNum("lambda_nm", st.lambdaNm);
   j.KNum("detected_per_s", st.detectedPerSec);
   j.Close('}');
}

} // namespace

void ExcitationBeamsJson(Json& j, const sim::Excitation& ex, int simType)
{
   const sim::ExcitationSpec& es = ex.Spec();
   const sim::BeamSet& set = es.beams;
   const bool patterned = ex.Patterned();
   // The BFP light maps: their equations (the type's own when bfp-maps is empty), what was made, or why not.
   if (ex.Mapped())
   {
      const sim::BfpLight* L = ex.Maps();
      j.Key("maps");
      j.Open('{');
      j.KStr("equations", L ? L->Params().text : std::string());
      j.KStr("error", es.mapsError);
      j.KStr("info", L ? L->Info() : std::string());
      j.KStr("sampling_note", L ? L->SamplingNote() : std::string());
      j.KNum("slots", L ? L->Slots() : 0);
      j.KNum("period", L ? L->Period() : 1);
      j.KBool("evanescent", L && L->Evanescent());
      j.KNum("evanescent_share", L ? L->EvanescentShare() : 0.0);
      j.KBool("propagating", L && L->Propagating());
      j.KBool("focus_dependent", L && L->PivotDependent());
      j.KNum("compute_sec", L ? L->ComputeSec() : 0.0);
      j.KNum("bytes", L ? static_cast<double>(L->Bytes()) : 0.0);
      j.Close('}');
      // CSLM: the raster, its times, the spot (the first lit line's) and how the exposure meets the scan.
      if (const sim::ScanLight* S = L ? L->Scan() : nullptr)
      {
         const sim::ScanProgram& g = S->Program();
         j.Key("scan");
         j.Open('{');
         j.KNum("field_um", g.N * g.p);
         j.KNum("lines", g.N);
         j.KNum("pixel_nm", g.p * 1000.0);
         j.KNum("dwell_us", g.tau * 1e6);
         j.KNum("flyback_us", g.fb * 1e6);
         j.KNum("line_ms", g.lineSec * 1e3);
         j.KNum("scan_sec", g.scanSec);
         j.KNum("scans_per_frame", es.expSec / g.scanSec);
         j.KNum("period_frames", sim::ScanPeriodFrames(es.expSec, g.scanSec));
         j.KNum("na_ex", std::min(S->Params().fill * S->Params().na, 0.999 * S->Params().nS));
         j.KNum("line_nm", S->Spot(0).Nm());
         j.KNum("fwhm_lateral_nm", S->Spot(0).FwhmLateralUm() * 1000.0);
         j.KNum("fwhm_axial_nm", S->Spot(0).FwhmAxialUm() * 1000.0);
         j.KNum("peak_per_setting", S->PeakPerSetting(0));
         j.Close('}');
      }
   }
   // The beams: a set's (the frame's state: rotated, phased), or the legacy beam as one row.
   std::vector<sim::Beam> beams = patterned ? ex.State().beams : std::vector<sim::Beam>();
   if (!patterned)
   {
      sim::Beam b;
      b.ux = es.bfp;
      b.polDeg = sim::kUnpolarizedDeg;   // unpolarized: the mean of s and p
      beams.push_back(b);
   }
   j.Key("beams");
   j.Open('[');
   for (size_t k = 0; k < beams.size(); ++k)
   {
      const sim::Beam& b = beams[k];
      j.Open('{');
      j.KNum("ux", b.ux);
      j.KNum("uy", b.uy);
      j.KNum("spot_um", b.spotUm > 0 ? b.spotUm : ex.SpotRadiusUm(es.fwhmPct / 100.0 * es.fovSpanUm));
      j.KBool("spot_from_fwhm", !(b.spotUm > 0));
      j.KNum("tilt_x_deg", b.tiltXDeg);
      j.KNum("tilt_y_deg", b.tiltYDeg);
      j.KNum("amp", b.amp);
      j.KNum("phase_turns", b.phaseTurns);
      j.KNum("pol_deg", b.polDeg);
      j.KNum("ellip_turns", b.ellipTurns);
      j.KNum("phase_step", b.phaseStep);
      j.KNum("nm", b.nm);
      const sim::BeamField f = sim::BeamFieldOf(b, es.lambdaRefNm, es.nMed, es.nImm, es.na, set.polarization);
      j.KNum("u", f.u);
      j.KStr("regime", sim::IlluminationRegimeNames()[f.clipped ? sim::REGIME_CLIPPED
                                                        : f.evanescent ? sim::REGIME_TIRF
                                                        : f.u > 0 ? sim::REGIME_HILO : sim::REGIME_EPI]);
      j.KNum("field_factor", patterned ? f.Intensity() : ex.F());
      j.KNum("angle_deg", f.evanescent ? 90.0 : std::asin(std::min(1.0, f.u)) * 180.0 / 3.14159265358979323846);
      j.Key("depth_nm");
      j.Open('{');
      for (int nm : sim::LaserLines())
      {
         double d = -1.0;
         if (f.evanescent)
            d = 1e-3 * nm / (4.0 * 3.14159265358979323846 * es.nMed * std::sqrt(f.u * f.u - 1.0)) * 1000.0;
         j.KNum(std::to_string(nm).c_str(), d);
      }
      j.Close('}');
      j.Close('}');
   }
   j.Close(']');
   j.Key("pattern");
   j.Open('{');
   j.KStr("type", sim::SimTypeNames()[static_cast<size_t>(simType >= 0 ? simType : patterned ? set.type : 0)]);
   j.KStr("polarization", sim::SimPolarizationNames()[static_cast<size_t>(set.polarization)]);
   j.KNum("phases", patterned ? set.phases : 1);
   j.KNum("angles", patterned ? set.angles : 1);
   j.KStr("order", sim::SimOrderNames()[static_cast<size_t>(set.order)]);
   j.KNum("period", patterned ? set.Period() : 1);
   // The phase matrix in use: per state of the cycle (angle x phases + phase), each opposing pair's phase difference
   // in degrees (the program's where none is given); the pairs as beam indices.
   const std::vector<std::pair<int, int>> pairs = patterned ? sim::OpposingPairs(set) : std::vector<std::pair<int, int>>();
   j.Key("phase_pairs");
   j.Open('[');
   for (const auto& pr : pairs)
   {
      const int ab[2] = { pr.first, pr.second };
      j.Array(ab, 2);
   }
   j.Close(']');
   j.Key("phase_matrix");
   j.Open('[');
   for (int s = 0; !pairs.empty() && s < std::max(1, set.Period()); ++s)
   {
      std::vector<double> row;
      for (size_t k = 0; k < pairs.size(); ++k)
         row.push_back(sim::PairPhaseDeg(set, pairs, s, static_cast<int>(k)));
      j.Array(row.data(), row.size());
   }
   j.Close(']');
   j.KBool("phase_matrix_given", patterned && !set.pairPhaseDeg.empty());
   j.KNum("frame0", static_cast<double>(es.frame));
   j.KNum("angle", patterned ? ex.State().light.angle : 0);
   j.KNum("phase", patterned ? ex.State().light.phase : 0);
   j.KNum("rotation_deg", patterned ? ex.State().rotDeg : 0.0);
   j.KBool("varies", ex.Varies());
   j.KNum("f_obj_um", es.fObjUm);
   j.KNum("pupil_radius_um", es.fObjUm * es.na);
   j.KNum("lambda_ref_nm", es.lambdaRefNm);
   j.KNum("spot_radius_um", ex.SpotRadiusUm(es.fwhmPct / 100.0 * es.fovSpanUm));
   j.Key("period_nm");
   j.Open('{');
   for (int nm : sim::LaserLines())
   {
      std::vector<double> per = ex.PeriodsUm(nm);
      for (double& v : per)
         v *= 1000.0;
      j.Key(std::to_string(nm).c_str());
      j.Array(per.data(), per.size());
   }
   j.Close('}');
   j.Close('}');
}

bool ViewerSetupJson(const sim::ScopeSpec& spec, std::string& out, std::string& err)
{
   sim::ScopeResolved R;
   if (!sim::ScopeResolve(spec, R, err))
      return false;
   const sim::LightPath& lp = R.lp;
   Json j;
   j.digits = 17;
   j.exactInf = true;
   j.Open('{');

   j.Key("light_path");
   j.Open('{');
   j.Key("lasers");
   j.Open('[');
   for (const sim::LaserLine& l : lp.lasers)
   {
      j.Open('{');
      j.KNum("nm", l.nm);
      j.KNum("kw_per_cm2", l.kWPerCm2);
      j.Close('}');
   }
   j.Close(']');
   j.KStr("excitation_filter", lp.excitationFilterName);
   j.KStr("dichroic", lp.dichroicName);
   j.KStr("emission_filter", lp.emissionFilterName);
   j.KStr("qe_name", lp.qeName);
   SpectrumKey(j, "excitation_T", lp.excitationT);
   SpectrumKey(j, "dichroic_T", lp.dichroicT);
   SpectrumKey(j, "emission_T", lp.emissionT);
   SpectrumKey(j, "qe", lp.qe);
   j.Close('}');

   sim::Excitation ex;
   std::vector<sim::ExcitationLine> sh;
   std::string ee;
   if (sim::ScopeExcitation(spec, ex, sh, ee))
   {
      j.Key("excitation");
      j.Open('{');
      j.KStr("regime", sim::IlluminationRegimeNames()[static_cast<size_t>(ex.Regime())]);
      j.KNum("u", ex.U());
      j.KNum("u_max", ex.UMax());
      j.KNum("field_factor", ex.F());
      j.Key("depth_nm");
      j.Open('{');
      for (int nm : sim::LaserLines())
         j.KNum(std::to_string(nm).c_str(), ex.DepthNm(nm));
      j.Close('}');
      ExcitationBeamsJson(j, ex, static_cast<int>(sim::ScopeSpecGet(spec, "sim-type")));
      // CSLM: the confocal pinhole, Airy units (0: none; its size per label: labels[].pinhole_um)
      j.KNum("pinhole_au", sim::ScopePinholeRadiusUm(spec, 600) > 0 ? sim::ScopeSpecGet(spec, "cslm-pinhole-au") : 0.0);
      j.KNum("rescan", sim::ScopeRescan(spec));
      j.Close('}');
   }

   std::vector<double> zern;
   if (sim::ScopeZernike(spec, zern, ee))
   {
      j.Key("zernike");   // the pupil's coefficients, OSA 0-27, waves: the preset's with any zern.<j>
      j.Array(zern.data(), zern.size());
   }

   const double pixelUm = R.p.pixelSizeNm / 1000.0;
   j.Key("labels");
   j.Open('[');
   for (size_t s = 0; s < R.labels.size(); ++s)
   {
      const sim::LabelPhysics& L = R.labels[s];
      const sim::ModeData& md = L.eff.dye.modes[L.mode];
      j.Open('{');
      j.KNum("structure", static_cast<double>(s));
      j.KBool("off", L.off);
      j.KStr("mode", sim::DyeModeNames()[static_cast<size_t>(L.mode)]);
      // an off target has no dye (its library default is still in eff)
      j.KStr("dye_id", !L.off && L.eff.dye.id ? L.eff.dye.id : "");
      j.KStr("dye_name", !L.off && L.eff.dye.name ? L.eff.dye.name : "");
      j.KBool("generic", md.present && md.generic);
      // CSLM: the pinhole's radius in the sample at the main state's detected light, um (0: none)
      j.KNum("pinhole_um", L.main.emits ? sim::ScopePinholeRadiusUm(spec, L.main.lambdaNm) : 0.0);
      j.Key("label_vector");
      j.Array(L.label.data(), L.label.size());
      j.KNum("on_s_now", L.onSecNow);
      j.KNum("initial_on_s", L.initialOnSec);
      j.KNum("excitation_scale", L.excitationScale);
      j.KNum("k_act_per_s", L.kActPerSec);
      j.KNum("imager_background_per_px_per_s", L.ImagerBackgroundPerPxPerSec(pixelUm));
      j.Key("main");
      PhysicsJson(j, L.main);
      j.Key("pre");
      PhysicsJson(j, L.pre);
      j.Key("dye_main");
      DyeStateJson(j, L.eff.dye.main);
      j.Key("dye_pre");
      DyeStateJson(j, L.eff.dye.pre);
      j.Close('}');
   }
   j.Close(']');

   j.Key("legacy_linkage");
   j.Open('{');
   for (int t = 0; t < sim::TargetCount(); ++t)
   {
      double nm[4];
      if (sim::LegacyLinkageNm(sim::TargetAt(t).id, nm))
      {
         j.Key(sim::TargetAt(t).id);
         j.Array(nm, 4);
      }
   }
   j.Close('}');

   j.Close('}');
   out = std::move(j.s);
   return true;
}

// The BFP light maps' images (IllumPreview::maps): the intensity summed over the frame state's slots, the other maps in
// use at its first slot, on the pupil image's grid (u from -uSpan to uSpan, row 0 at the bottom).
static void MapsPreview(const sim::Excitation& ex, const sim::ExcitationShares& shares, int n, IllumPreview& out)
{
   const sim::BfpLight* L = ex.Maps();
   if (!L)
      return;
   // CSLM: the filled pupil (a uniform disc of radius NA_ex / n_s), the scan's numbers as the caption.
   if (const sim::ScanLight* S = L->Scan())
   {
      out.scan = true;
      out.bfp.assign(static_cast<size_t>(n) * n, 0.0f);
      const double r = L->UOuter();
      for (int j = 0; j < n; ++j)
         for (int i = 0; i < n; ++i)
         {
            const double u = (i + 0.5) / n * 2 * out.uSpan - out.uSpan, v = (j + 0.5) / n * 2 * out.uSpan - out.uSpan;
            out.bfp[static_cast<size_t>(j) * n + i] = u * u + v * v <= r * r ? 1.0f : 0.0f;
         }
      const sim::ScanProgram& g = S->Program();
      const double E = ex.Spec().expSec;
      const int q = sim::ScanPeriodFrames(E, g.scanSec);
      char b[200];
      std::snprintf(b, sizeof b, "%d lines over %.1f um, scan %.4g s = %.3g per frame (%s)", g.N, g.N * g.p, g.scanSec,
                    E / g.scanSec,
                    q == 1 ? "whole scans: every frame the same" : q > 1 ? (std::to_string(q) + " frames repeat").c_str()
                                                                         : "every frame its own part of the scan");
      out.mapsCaption = b;
      return;
   }
   const sim::BfpLightParams& prm = L->Params();
   const int S = std::max(1, L->Slots()), C = prm.cycleFrames, st = ex.MapState();
   double nm = prm.lambdaRefNm, best = -1;
   for (const sim::ExcitationLine& l : shares)
      if (l.share > best)
      {
         best = l.share;
         nm = l.nm;
      }
   const double umax = prm.na / prm.nS;
   // The rasters at the pupil square's own grid (nr per side over [-umax, umax], row 0 = +uy), then onto the image's.
   const int nr = std::max(16, static_cast<int>(std::lround(n / 1.1)));
   auto onto = [&](const std::vector<float>& r, std::vector<float>& dst) {
      dst.assign(static_cast<size_t>(n) * n, 0.0f);
      for (int j = 0; j < n; ++j)
         for (int i = 0; i < n; ++i)
         {
            const double u = (i + 0.5) / n * 2 * out.uSpan - out.uSpan, v = (j + 0.5) / n * 2 * out.uSpan - out.uSpan;
            const int ri = static_cast<int>(std::floor((u + umax) / (2 * umax) * nr)),
                      rj = static_cast<int>(std::floor((umax - v) / (2 * umax) * nr));
            if (ri >= 0 && rj >= 0 && ri < nr && rj < nr)
               dst[static_cast<size_t>(j) * n + i] = r[static_cast<size_t>(rj) * nr + ri];
         }
   };
   std::vector<int> slots;
   for (int s = 0; s < S; ++s)
   {
      const int sst = C >= 1 && S > 1 ? static_cast<int>(static_cast<long long>(s) * C / S) : 0;
      if (sst % std::max(1, L->Period()) == st)
         slots.push_back(s);
   }
   std::vector<float> sumI;
   std::vector<std::vector<float>> first;
   std::string err;
   if (!sim::BfpLight::RasterSum(sim::ScopeBfpImages(), prm, nr, slots, nm, sumI, first, err))
      return;
   const int nSlots = static_cast<int>(slots.size());
   if (nSlots > 0)
      for (float& v : sumI)
         v /= static_cast<float>(nSlots);
   onto(sumI, out.bfp);
   // The other maps where they are not their defaults on the lit part (the scan maps are functions of t: in the caption).
   const std::vector<std::string>& names = sim::BfpMapNames();
   for (int k = sim::BM_PHASE; k <= sim::BM_DUTY && !first.empty(); ++k)
   {
      const double def = sim::BfpMapDefault(k);
      float lo = 1e30f, hi = -1e30f;
      bool used = false;
      for (size_t q = 0; q < sumI.size(); ++q)
         if (first[sim::BM_I][q] > 0)
         {
            const float v = first[static_cast<size_t>(k)][q];
            if (std::isnan(v))
               continue;
            lo = std::min(lo, v);
            hi = std::max(hi, v);
            used = used || std::fabs(v - def) > 1e-9;
         }
      if (!used)
         continue;
      std::vector<float> img;
      std::vector<float> r = first[static_cast<size_t>(k)];
      for (size_t q = 0; q < r.size(); ++q)
         if (!(first[sim::BM_I][q] > 0) || std::isnan(r[q]))
            r[q] = lo;
      onto(r, img);
      out.mapNames.push_back(names[static_cast<size_t>(k)]);
      out.mapImages.push_back(std::move(img));
      out.mapRanges.push_back({ lo, hi });
   }
   char b[160];
   std::snprintf(b, sizeof b, "%d time slot%s per exposure%s; %.2f s to make, %.1f MB", nSlots, nSlots == 1 ? "" : "s",
                 L->Period() > 1 ? (", state " + std::to_string(st) + " of " + std::to_string(L->Period())).c_str() : "",
                 L->ComputeSec(), L->Bytes() / 1048576.0);
   out.mapsCaption = b;
   if (!L->SamplingNote().empty())
      out.mapsCaption += "; " + L->SamplingNote();
}

bool IllumPreviewOf(const sim::ScopeSpec& spec, long long frame, double zUm, int n, int nz, IllumPreview& out,
                    std::string& err, const IllumWindow& xyWin, const IllumWindow& xzWin, int nxz)
{
   out = IllumPreview();
   n = std::max(8, std::min(2048, n));
   nz = std::max(8, std::min(2048, nz));
   nxz = nxz > 0 ? std::max(8, std::min(2048, nxz)) : n;
   sim::ScopeResolved R;
   if (!sim::ScopeResolve(spec, R, err))
      return false;
   sim::Excitation ex;
   std::vector<sim::ExcitationLine> sh;
   if (!sim::ScopeExcitation(spec, ex, sh, err))
      return false;
   const sim::ExcitationShares shares = sh.empty() ? sim::ExcitationShares{ { 640.0, 1.0 } } : sh;
   if (ex.Patterned())
      ex.SetFrame(frame);
   const sim::ExcitationSpec& es = ex.Spec();
   out.n = n;
   out.nz = nz;
   out.nxz = nxz;
   out.patterned = ex.Patterned();
   out.frame = frame;
   out.period = ex.Patterned() ? ex.Period() : 1;
   out.maps = ex.Mapped();
   out.mapsError = es.mapsError;
   out.angle = ex.Patterned() ? ex.State().light.angle : 0;
   out.phase = ex.Patterned() ? ex.State().light.phase : 0;
   out.uMax = ex.UMax();
   out.uSpan = 1.1 * ex.UMax();
   out.xySpanUm = 1.5 * R.W * R.p.pixelSizeNm / 1000.0;
   out.zMaxUm = 8.0;
   // The beams: a set's state (rotated, phased), or the legacy beam as one (none under the maps: their own image).
   std::vector<sim::Beam> beams = ex.Patterned() ? ex.State().beams : std::vector<sim::Beam>();
   if (!ex.Patterned())
   {
      sim::Beam b;
      b.ux = es.bfp;
      b.polDeg = sim::kUnpolarizedDeg;
      beams.push_back(b);
   }
   // A spot's size in u units: its radius in the pupil over the critical radius f n_s (the legacy width's spot when
   // the beam has none).
   const double fObjUm = es.beams.beams.empty()
                            ? std::max(1.0, sim::ScopeSpecGet(spec, "tube-length-mm")) * 1000.0 /
                                 std::max(1.0, sim::ScopeSpecGet(spec, "magnification"))
                            : es.fObjUm;
   sim::ExcitationSpec geo = es;
   geo.fObjUm = fObjUm;
   const sim::Excitation pair(geo);
   const double spotLegacy = pair.SpotRadiusUm(es.fwhmPct / 100.0 * es.fovSpanUm);
   std::vector<double> spotU(beams.size());
   for (size_t k = 0; k < beams.size(); ++k)
   {
      const sim::Beam& b = beams[k];
      const double w = b.spotUm > 0 ? b.spotUm : spotLegacy;
      spotU[k] = w / (fObjUm * es.nMed);
      const sim::BeamField f = sim::BeamFieldOf(b, es.lambdaRefNm, es.nMed, es.nImm, es.na, es.beams.polarization);
      const double v[IllumPreview::kBeamStride] = { b.ux, b.uy, spotU[k], b.amp, b.phaseTurns, b.polDeg, f.u,
                                                    f.evanescent ? 1.0 : 0.0, b.ellipTurns };
      out.beams.insert(out.beams.end(), v, v + IllumPreview::kBeamStride);
   }
   // The pupil seen from above: each beam's spot, a Gaussian of its 1/e^2 radius (intensity), x its amplitude squared.
   out.bfp.assign(static_cast<size_t>(n) * n, 0.0f);
   for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i)
      {
         const double u = (i + 0.5) / n * 2 * out.uSpan - out.uSpan, v = (j + 0.5) / n * 2 * out.uSpan - out.uSpan;
         double a = 0.0;
         for (size_t k = 0; k < beams.size(); ++k)
         {
            const double r2 = (u - beams[k].ux) * (u - beams[k].ux) + (v - beams[k].uy) * (v - beams[k].uy);
            const double w2 = std::max(1e-6, spotU[k] * spotU[k]);
            a += beams[k].amp * beams[k].amp * std::exp(-2.0 * r2 / w2);
         }
         out.bfp[static_cast<size_t>(j) * n + i] = static_cast<float>(a);
      }
   if (out.maps)
      MapsPreview(ex, shares, n, out);
   // The pattern on the plane at the section's height (seen from below; the focus unless one is asked for) and
   // through the axis (from the side), the excitation factor.
   out.xy.assign(static_cast<size_t>(n) * n, 0.0f);
   const double zf = zUm < 0 ? es.pivotUm : zUm;
   out.zUm = zf;
   out.focusUm = es.pivotUm;
   // A window (rows x cols pixels, row 0 at the bottom; heightUm the whole image's height) of at(x, v): x in um, v the
   // fraction of the whole height measured from the bottom. See IllumWindow for the sampling.
   const bool fringes = ex.Patterned() && beams.size() > 1;
   double minNm = 1e9;
   for (const sim::ExcitationLine& l : shares)
      minNm = std::min(minNm, l.nm);
   const double periodMinUm = minNm / 1000.0 / (2.0 * std::max(0.1, es.na));   // the finest fringe the pupil passes
   auto windowed = [&](const IllumWindow& w, int cols, int rows, double heightUm, std::vector<float>& dst, const auto& at) {
      const double vBottom = 1.0 - w.y0 - w.span;   // the window's bottom edge
      if (w.sigmaPx > 0 && fringes)
      {
         // samples per pixel along x and along the height, the margins the Gaussian reaches beyond the window
         auto perPx = [&](double pxUm) { return std::max(1, std::min(8, static_cast<int>(std::ceil(3.0 * pxUm / periodMinUm)))); };
         const int sx = perPx(w.span * out.xySpanUm / cols), sy = perPx(w.span * heightUm / rows);
         const int mx = static_cast<int>(std::ceil(3.0 * w.sigmaPx * sx)), my = static_cast<int>(std::ceil(3.0 * w.sigmaPx * sy));
         const int W = cols * sx + 2 * mx, H = rows * sy + 2 * my;
         std::vector<double> fine(static_cast<size_t>(W) * H);
         for (int b = 0; b < H; ++b)
         {
            const double v = vBottom + w.span * (b - my + 0.5) / (rows * sy);
            for (int a = 0; a < W; ++a)
            {
               const double fx = w.x0 + w.span * (a - mx + 0.5) / (cols * sx);
               fine[static_cast<size_t>(b) * W + a] = at(fx * out.xySpanUm - out.xySpanUm / 2, v);
            }
         }
         // the Gaussian (normalized weights) about a pixel's centre in fine samples, along x then along the height
         auto smooth = [&](const double* src, int stride, int count, double centre, double sigma) {
            const int lo = std::max(0, static_cast<int>(std::floor(centre - 3 * sigma))),
                      hi = std::min(count - 1, static_cast<int>(std::ceil(centre + 3 * sigma)));
            double sum = 0, wsum = 0;
            for (int t = lo; t <= hi; ++t)
            {
               const double d = (t - centre) / sigma, wt = std::exp(-0.5 * d * d);
               sum += wt * src[static_cast<size_t>(t) * stride];
               wsum += wt;
            }
            return wsum > 0 ? sum / wsum : 0.0;
         };
         std::vector<double> across(static_cast<size_t>(H) * cols);
         for (int b = 0; b < H; ++b)
            for (int i = 0; i < cols; ++i)
               across[static_cast<size_t>(b) * cols + i] =
                  smooth(fine.data() + static_cast<size_t>(b) * W, 1, W, mx + (i + 0.5) * sx - 0.5, w.sigmaPx * sx);
         for (int j = 0; j < rows; ++j)
            for (int i = 0; i < cols; ++i)
               dst[static_cast<size_t>(j) * cols + i] =
                  static_cast<float>(smooth(across.data() + i, cols, H, my + (j + 0.5) * sy - 0.5, w.sigmaPx * sy));
         return;
      }
      const int ss = std::max(1, w.ss);
      for (int j = 0; j < rows; ++j)
         for (int i = 0; i < cols; ++i)
         {
            double sum = 0.0;
            for (int b = 0; b < ss; ++b)
               for (int a = 0; a < ss; ++a)
               {
                  const double fx = w.x0 + w.span * (i + (a + 0.5) / ss) / cols;
                  sum += at(fx * out.xySpanUm - out.xySpanUm / 2, vBottom + w.span * (j + (b + 0.5) / ss) / rows);
               }
            dst[static_cast<size_t>(j) * cols + i] = static_cast<float>(sum / (ss * ss));
         }
   };
   if (xyWin.Whole())
      for (int j = 0; j < n; ++j)
         for (int i = 0; i < n; ++i)
         {
            const double x = (i + 0.5) / n * out.xySpanUm - out.xySpanUm / 2, y = (j + 0.5) / n * out.xySpanUm - out.xySpanUm / 2;
            out.xy[static_cast<size_t>(j) * n + i] = static_cast<float>(ex.At(x, y, zf, shares));
         }
   else
      windowed(xyWin, n, n, out.xySpanUm, out.xy, [&](double x, double v) {
         return ex.At(x, v * out.xySpanUm - out.xySpanUm / 2, zf, shares);
      });
   out.xz.assign(static_cast<size_t>(nz) * nxz, 0.0f);
   if (xzWin.Whole())
      for (int k = 0; k < nz; ++k)
         for (int i = 0; i < nxz; ++i)
         {
            const double x = (i + 0.5) / nxz * out.xySpanUm - out.xySpanUm / 2, z = (k + 0.5) / nz * out.zMaxUm;
            out.xz[static_cast<size_t>(k) * nxz + i] = static_cast<float>(ex.At(x, 0.0, z, shares));
         }
   else
      windowed(xzWin, nxz, nz, out.zMaxUm, out.xz, [&](double x, double v) { return ex.At(x, 0.0, v * out.zMaxUm, shares); });
   return true;
}

} // namespace probes
