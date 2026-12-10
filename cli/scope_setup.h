// scope_setup -- the resolved setup of a movie as JSON, shared by insiliscope_cli's --setup-json (scope_probes) and
// the viewer's module (isc_scope_setup: the light-path plot, the BFP readout, the data layers' labels).
// LICENSE: BSD-3-Clause (see LICENSE at the repository root)
#pragma once

#include "photons/LabelPhysics.h"
#include "scope/ScopeMovie.h"
#include "catalog/Spectra.h"

#include <cmath>
#include <cstdio>
#include <string>

namespace probes {

// A small JSON writer (numbers %.<digits>g; NaN and infinities as null, or with exactInf infinities as +-1e999,
// which JSON.parse reads as Infinity).
struct Json
{
   std::string s;
   bool first = true;
   int digits = 9;
   bool exactInf = false;
   void Sep()
   {
      if (!first)
         s += ',';
      first = false;
   }
   void Key(const char* k)
   {
      Sep();
      s += '"';
      s += k;
      s += "\":";
      first = true;
   }
   void Num(double v)
   {
      Sep();
      if (!std::isfinite(v))
      {
         s += exactInf && std::isinf(v) ? (v > 0 ? "1e999" : "-1e999") : "null";
         return;
      }
      char b[40];
      std::snprintf(b, sizeof b, "%.*g", digits, v);
      s += b;
   }
   void Str(const std::string& v)
   {
      Sep();
      s += '"';
      for (char c : v)
      {
         if (c == '"' || c == '\\')
            s += '\\';
         if (c == '\n')
            s += "\\n";   // (text with lines: the BFP maps' equations)
         else if (c == '\t')
            s += "\\t";
         else if (static_cast<unsigned char>(c) >= 0x20)
            s += c;
      }
      s += '"';
   }
   void Bool(bool v)
   {
      Sep();
      s += v ? "true" : "false";
   }
   void Null()
   {
      Sep();
      s += "null";
   }
   void Open(char c)
   {
      Sep();
      s += c;
      first = true;
   }
   void Close(char c)
   {
      s += c;
      first = false;
   }
   template <class T> void Array(const T* v, size_t n)
   {
      Open('[');
      for (size_t i = 0; i < n; ++i)
         Num(static_cast<double>(v[i]));
      Close(']');
   }
   void KNum(const char* k, double v) { Key(k); Num(v); }
   void KStr(const char* k, const std::string& v) { Key(k); Str(v); }
   void KBool(const char* k, bool v) { Key(k); Bool(v); }
};

void SpectrumKey(Json& j, const char* key, const sim::Spectrum& v);
// The excitation's beams and pattern (SimPattern.h; a beam set, else the one legacy beam): "beams" [{ux, uy, spot_um,
// tilt_x_deg, tilt_y_deg, amp, phase_turns, pol_deg, ellip_turns, phase_step, nm, u, regime, field_factor, depth_nm
// per line}] and "pattern" {type, polarization, phases, angles, order, period, phase_pairs (the opposing pairs' beam
// indices), phase_matrix (per state of the cycle the pairs' phase differences, degrees), phase_matrix_given, frame0, angle, phase, rotation_deg,
// varies, period_nm per line (the lateral fringe periods, largest first), spot_radius_um (the legacy width's)}.
void ExcitationBeamsJson(Json& j, const sim::Excitation& ex, int simType = -1);   // simType: the spec's (the maps' types)
// A state's photophysics under the light path, and its spectra (ex, em, detected) when it emits.
void StateJson(Json& j, const sim::StateData& sd, const sim::StatePhysics& st, const sim::LightPath& lp);

// What the viewer draws of a movie's setup (exact numbers: %.17g, infinities kept, NaN null):
//   light_path: lasers [{nm, kw_per_cm2}] (after the excitation filter), the filters', dichroic's and QE curve's names
//     and curves on the spectra grid (300..900 nm, 1 nm);
//   excitation: regime, u, u_max, field_factor, depth_nm per laser line ({"405": ..}; ScopeExcitation);
//   labels (one per structure): off, mode, dye_id, dye_name (empty when off), generic (no data for the dye in its mode), label_vector
//     (isc_world_set_label), on_s_now, initial_on_s, excitation_scale, k_act_per_s, imager_background_per_px_per_s (at
//     the spec's pixel size), main / pre (the photophysics, null when dark or absent), dye_main / dye_pre (the dye's
//     states: present, is_dark, ex, em: the spectra when it has them);
//   legacy_linkage: per target id the built-in linkage numbers (LegacyLinkageNm: binder, flex, linker min, max).
bool ViewerSetupJson(const sim::ScopeSpec& spec, std::string& out, std::string& err);

// The illumination as pictures (the viewer's Preview illumination, the docs' interactive figure): the light entering
// the objective's back focal plane seen from above (bfp: the pupil over u in [-uSpan, uSpan], each beam's spot a
// Gaussian of its size at its position, intensities summed), the pattern it makes in the sample seen from below (xy:
// the excitation factor on the plane at height zUm (< 0: the focus) over [-xySpanUm/2, xySpanUm/2] squared, 1.5 x the FOV) and from the side
// (xz: x over the same span, z from 0 to zMaxUm above the coverslip), all for the pattern state of `frame` (the
// frame program; the legacy single beam: its one state). Images n x n (bfp, xy) and nz rows of n (xz), row 0 the
// smallest y / z. beams: per beam ux, uy, spotU (the spot's 1/e^2 radius in u units), amp, phase (turns), pol (deg),
// u, evanescent (0/1). The excitation factor of the first emitting label's main state (none: 640 nm).
struct IllumPreview
{
   int n = 0, nz = 0, nxz = 0;   // the x-y (and pupil) side, the x-z image's rows and columns
   double xySpanUm = 0, zMaxUm = 0, uSpan = 0, uMax = 0, uCrit = 1;
   double zUm = 0;   // the x-y section's height above the coverslip (the focus when asked for < 0)
   double focusUm = 0;   // the focal plane's height above the coverslip (the Z position)
   long long frame = 0;
   int angle = 0, phase = 0, period = 1;
   bool patterned = false;
   std::vector<float> bfp, xy, xz;
   std::vector<double> beams;
   static constexpr int kBeamStride = 9;
   // BFP light maps (sim-type LightSheet, RingTIRF, Maps): bfp is their intensity over the frame's exposure (its time
   // slots summed); the other maps in use (non-default where lit) at the frame state's first slot, each n x n as bfp.
   bool maps = false;
   std::string mapsCaption, mapsError;
   // CSLM (maps too): bfp is the filled pupil; mapsCaption the scan's numbers.
   bool scan = false;
   std::vector<std::string> mapNames;
   std::vector<std::vector<float>> mapImages;
   std::vector<std::pair<float, float>> mapRanges;
};
// A part of the x-y or x-z image (a zoomed view): its top-left corner (x0, y0) and side (span) as fractions of the
// whole image as shown (x from the left, y from the top: the largest y, or z, first). Sampling: ss x ss samples
// averaged per pixel, or with sigmaPx > 0 under a pattern of several beams anti-aliased: sampled finely enough for the
// finest fringe (3 samples per lambda / 2 NA, at most 8 per pixel), smoothed by a Gaussian of sigmaPx pixels and taken
// at the pixel centres, so stripes finer than the pixels turn grey instead of into moire (a box average leaves ~10 %
// beats). The default is the whole image, one sample per pixel.
struct IllumWindow
{
   double x0 = 0, y0 = 0, span = 1;
   int ss = 1;
   double sigmaPx = 0;
   bool Whole() const { return x0 == 0 && y0 == 0 && span == 1 && ss == 1 && sigmaPx == 0; }
};
// n: the x-y image's (and the pupil's) side, nz and nxz the x-z image's rows and columns (0: n).
bool IllumPreviewOf(const sim::ScopeSpec& spec, long long frame, double zUm, int n, int nz, IllumPreview& out,
                    std::string& err, const IllumWindow& xyWin = IllumWindow(), const IllumWindow& xzWin = IllumWindow(),
                    int nxz = 0);

} // namespace probes
