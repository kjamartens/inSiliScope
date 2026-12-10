///////////////////////////////////////////////////////////////////////////////
// FILE:          BrightfieldRender.cpp
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   See BrightfieldRender.h and spec/BRIGHTFIELD.md. The scene owns
//                its three parts (2026-12-10): the sample's index screens
//                (sample/IndexVolume), the propagation per condenser source
//                (fieldprop/Multislice, lightfield/Condenser) and the image
//                (imaging/TransmittedImage); it joins the orchestrator in phase 5.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "scope/BrightfieldRender.h"

#include "sample/Sample.h"
#include "lightfield/Condenser.h"
#include "base/Timing.h"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace sim {

namespace {

const double kPi = 3.14159265358979323846;

double Ms(std::chrono::steady_clock::time_point t0)
{
   return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

} // namespace

BrightfieldQuality BrightfieldQualityLevel(int level)
{
   static const BrightfieldQuality kLevels[5] = {
      // Upscale 1: the grid is fine enough at pitch <= lambda / (4 n), which
      // UpscaleFor enforces (a finer grid did not change the image).
      {6, 1, 1, 0.0, 3.0},     // 1: thin object, few sources
      {12, 1, 1, 0.5, 3.0},    // 2
      {24, 1, 2, 0.5, 3.0},    // 3: default
      {48, 1, 2, 0.25, 4.0},   // 4
      {96, 1, 4, 0.125, 6.0},  // 5: reference level for checks; not exposed (cli/viewer/MM clamp to 4)
   };
   return kLevels[std::max(1, std::min(5, level)) - 1];
}

BrightfieldQuality BrightfieldSpec::Resolved() const
{
   BrightfieldQuality q = BrightfieldQualityLevel(quality);
   if (sources > 0)
      q.sources = sources;
   if (upscale > 0)
      q.upscale = upscale;
   if (sub > 0)
      q.sub = sub;
   if (sliceUm >= 0.0)
      q.sliceUm = sliceUm;
   if (marginUm > 0.0)
      q.marginUm = marginUm;
   if (condenserNa <= 0.0)
      q.sources = 1;
   return q;
}

static bool SameSpec(const BrightfieldSpec& a, const BrightfieldSpec& b)
{
   const BrightfieldQuality qa = a.Resolved(), qb = b.Resolved();
   return a.originXUm == b.originXUm && a.originYUm == b.originYUm && a.width == b.width && a.height == b.height &&
          a.pixelUm == b.pixelUm && qa.sources == qb.sources && qa.upscale == qb.upscale && qa.sub == qb.sub &&
          qa.sliceUm == qb.sliceUm && qa.marginUm == qb.marginUm && a.wavelengthNm == b.wavelengthNm &&
          a.na == b.na && a.condenserNa == b.condenserNa && a.zernike == b.zernike && a.nMedium == b.nMedium &&
          a.nCytoplasm == b.nCytoplasm && a.nNucleus == b.nNucleus && a.nMicrotubule == b.nMicrotubule &&
          a.absorptionPerUm == b.absorptionPerUm;
}

unsigned BrightfieldScene::UpscaleFor(const BrightfieldSpec& spec)
{
   const BrightfieldQuality q = spec.Resolved();
   const double maxPitch = spec.wavelengthNm * 1e-3 / (4.0 * std::max(1.0, spec.nMedium));
   const unsigned need = static_cast<unsigned>(std::ceil(spec.pixelUm / maxPitch - 1e-9));
   return std::min(8u, std::max({1u, static_cast<unsigned>(std::max(1, q.upscale)), need}));
}

void BrightfieldScene::GridFor(const BrightfieldSpec& spec, unsigned& nx, unsigned& ny, unsigned& marginCells)
{
   const BrightfieldQuality q = spec.Resolved();
   const unsigned up = UpscaleFor(spec);
   const double pitch = spec.pixelUm / up;
   marginCells = static_cast<unsigned>(std::ceil(q.marginUm / pitch));
   nx = RealFft2d::FastSize(spec.width * up + 2 * marginCells, 2);
   ny = RealFft2d::FastSize(spec.height * up + 2 * marginCells, 2);
}

bool BrightfieldScene::Begin(const BrightfieldSpec& spec, std::string& err)
{
   valid_ = false;
   haveImage_ = false;
   if (spec.width == 0 || spec.height == 0 || !(spec.pixelUm > 0) || !(spec.wavelengthNm > 0) || !(spec.na > 0) ||
       !(spec.nMedium > 0))
   {
      err = "BrightField: bad FOV, wavelength, NA or medium index.";
      return false;
   }
   spec_ = spec;
   up_ = UpscaleFor(spec);
   pitch_ = spec.pixelUm / up_;
   GridFor(spec, nx_, ny_, margin_);
   k0_ = 2.0 * kPi / (spec.wavelengthNm * 1e-3);
   return true;
}

bool BrightfieldScene::Update(SampleSource& src, const BrightfieldSpec& spec, uint64_t worldVersion,
                              bool deferSources, std::string& err)
{
   if (valid_ && srcId_ == &src && worldVersion_ == worldVersion && SameSpec(spec_, spec))
      return true;
   const auto t0 = std::chrono::steady_clock::now();
   if (!Begin(spec, err))
      return false;
   const BrightfieldQuality q = spec.Resolved();
   const double gx0 = spec.originXUm - margin_ * pitch_, gy0 = spec.originYUm - margin_ * pitch_;
   const double gx1 = gx0 + nx_ * pitch_, gy1 = gy0 + ny_ * pitch_;
   IndexVolumeSpec vs;
   vs.x0Um = gx0;
   vs.y0Um = gy0;
   vs.x1Um = gx1;
   vs.y1Um = gy1;
   vs.nx = nx_;
   vs.ny = ny_;
   vs.taperCells = margin_ / 2;
   vs.k0 = k0_;
   vs.sliceUm = q.sliceUm;
   vs.sub = q.sub;
   vs.nMedium = spec.nMedium;
   vs.nCytoplasm = spec.nCytoplasm;
   vs.nNucleus = spec.nNucleus;
   vs.nMicrotubule = spec.nMicrotubule;
   vs.absorptionPerUm = spec.absorptionPerUm;
   if (!BuildIndexVolume(src, vs, vol_, err))
      return false;
   Finish(deferSources);
   srcId_ = &src;
   worldVersion_ = worldVersion;
   setupMs_ = Ms(t0);
   TimingLog("bf.scene", setupMs_ / 1000.0);
   return true;
}

bool BrightfieldScene::UpdateFromPhase(const BrightfieldSpec& spec, int slices, double zTopUm, double objectZUm,
                                       const std::vector<float>& phase, const std::vector<float>& atten,
                                       bool deferSources, std::string& err)
{
   const auto t0 = std::chrono::steady_clock::now();
   if (!Begin(spec, err))
      return false;
   if (slices < 1 || !(zTopUm > 0) || phase.size() != static_cast<size_t>(nx_) * ny_ * slices ||
       (!atten.empty() && atten.size() != phase.size()))
   {
      err = "BrightField: bad phase slices.";
      return false;
   }
   vol_.slices = slices;
   vol_.dzUm = zTopUm / slices;
   vol_.objectZUm = objectZUm;
   vol_.phase = phase;
   vol_.atten = atten;
   Finish(deferSources);
   srcId_ = nullptr;
   setupMs_ = Ms(t0);
   return true;
}

// The grid's FFTs, band and kz, the detection pupil, the condenser's sources, and the thin spectrum or the exit
// spectra (deferred: empty slots, filled by Image / SourceImageAt).
void BrightfieldScene::Finish(bool deferSources)
{
   const BrightfieldQuality q = spec_.Resolved();
   ms_.Setup(nx_, ny_, pitch_, k0_, spec_.nMedium);
   img_.Setup(ms_, k0_, spec_.na, spec_.zernike, spec_.width, spec_.height, up_, margin_);
   ms_.SetObject(vol_, CondenserSources(q.sources, spec_.condenserNa, k0_, ms_.LxUm(), ms_.LyUm()), deferSources);
   valid_ = true;
   ++version_;
}

bool BrightfieldScene::FineSpectrum(double focusUm, std::vector<cfloat>& spec, std::string& err)
{
   if (!valid_)
   {
      err = "BrightField: scene not set up.";
      return false;
   }
   if (fineFft_.Nx() != nx_ || fineFft_.Ny() != ny_)
      fineFft_ = RealFft2d(nx_, ny_);
   ms_.EnsureExitFields(vol_);
   img_.FineSpectrum(ms_, vol_, vol_.objectZUm - focusUm, fineFft_, spec);
   return true;
}

bool BrightfieldScene::Image(double focusUm, std::vector<float>& out, std::string& err)
{
   if (!valid_)
   {
      err = "BrightField: scene not set up.";
      return false;
   }
   if (haveImage_ && imageFocus_ == focusUm)
   {
      out = image_;
      return true;
   }
   const auto t0 = std::chrono::steady_clock::now();
   ms_.EnsureExitFields(vol_);
   ComputeImage(focusUm, image_);
   haveImage_ = true;
   imageFocus_ = focusUm;
   imageMs_ = Ms(t0);
   TimingLog("bf.image", imageMs_ / 1000.0);
   out = image_;
   return true;
}

bool BrightfieldScene::Matches(const SampleSource& src, const BrightfieldSpec& spec, uint64_t worldVersion) const
{
   return valid_ && srcId_ == &src && worldVersion_ == worldVersion && SameSpec(spec_, spec);
}

// From the lowest screen (ObjectZUm above the coverslip: its slice's
// mid-plane, or the thin screen's height) to the focal plane, travelling
// down: distance ObjectZUm - focus.
bool BrightfieldScene::ComputeImage(double focusUm, std::vector<float>& out, const std::function<bool()>& cancel,
                                    ParallelPool* pool) const
{
   if (!valid_)
      return false;
   return img_.ComputeImage(ms_, vol_, vol_.objectZUm - focusUm, out, cancel, pool);
}

bool BrightfieldScene::SourceImageAt(double focusUm, int s, std::vector<float>& out, std::string& err)
{
   if (!valid_)
   {
      err = "BrightField: scene not set up.";
      return false;
   }
   if (s < 0 || s >= ms_.Sources())
   {
      err = "BrightField: no such source.";
      return false;
   }
   ms_.EnsureExitField(vol_, s);
   std::vector<cfloat> defocus, u, work;
   img_.Defocus(ms_, vol_.objectZUm - focusUm, defocus);
   out.assign(static_cast<size_t>(spec_.width) * spec_.height, 0.0f);
   img_.SourceImage(ms_, vol_, s, defocus, u, work, out.data());
   return true;
}

bool BrightfieldScene::SetImageFromSources(double focusUm, const float* slots)
{
   if (!valid_ || !slots)
      return false;
   const size_t P = static_cast<size_t>(spec_.width) * spec_.height;
   const size_t S = static_cast<size_t>(ms_.Sources());
   image_.assign(P, 0.0f);
   for (size_t s = 0; s < S; ++s)
      for (size_t i = 0; i < P; ++i)
         image_[i] += slots[s * P + i];
   const float inv = 1.0f / static_cast<float>(S);
   for (float& v : image_)
      v *= inv;
   haveImage_ = true;
   imageFocus_ = focusUm;
   return true;
}

} // namespace sim
