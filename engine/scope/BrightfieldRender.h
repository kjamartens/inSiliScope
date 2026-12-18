///////////////////////////////////////////////////////////////////////////////
// FILE:          BrightfieldRender.h
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   The BrightField modality: transmitted-light images of the
//                CellField world (spec/BRIGHTFIELD.md). Scalar wave optics,
//                partially coherent Koehler illumination by Abbe source-
//                point integration, the specimen by multislice (beam)
//                propagation through refractive-index slices built from the
//                core's optical volume (isc_optical_volume_in_window:
//                cytoplasm, nucleus, microtubules -- only what the world
//                simulates). One slice is the thin-object (projection)
//                model. The light runs down (-z) through the cells to the
//                coverslip; each source's exit field spectrum is cached, so
//                a focus change is a pupil + defocus multiply and one inverse
//                FFT per source.
//
//                Determinism: every source's image is a pure function of its
//                index, binned to camera pixels in its own slot and summed in
//                source order, so nothing depends on the thread count.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#pragma once

#include "motion/Drift.h"
#include "base/Fft2d.h"
#include "imaging/ZernikeModes.h"
#include "sample/IndexVolume.h"
#include "fieldprop/ExitFields.h"
#include "fieldprop/Multislice.h"
#include "imaging/TransmittedImage.h"

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace sim {

class SampleSource;
class ParallelPool;

// The speed/precision trade-off as one number: level 1 (fastest) .. 4 (most
// precise) are exposed; 3 is the default. Level 5 exists as a reference for
// checks (cli/viewer/MM clamp to 4). A spec field left at 0 takes the level's value.
struct BrightfieldQuality
{
   int sources = 0;      // condenser source points
   int upscale = 0;      // grid cells per camera pixel
   int sub = 0;          // geometry samples per grid cell side
   double sliceUm = 0.0; // multislice step; 0 = one thin slice
   double marginUm = 0.0;
};
BrightfieldQuality BrightfieldQualityLevel(int level);

struct BrightfieldSpec
{
   // FOV: world um of the top-left corner, camera pixels, pixel size.
   double originXUm = 0.0, originYUm = 0.0;
   unsigned width = 0, height = 0;
   double pixelUm = 0.1;
   // Speed/precision (BrightfieldQualityLevel); 0 fields follow `quality`.
   int quality = 3;
   int sources = 0, upscale = 0, sub = 0;
   double sliceUm = -1.0; // < 0: from quality; 0: thin (one slice)
   double marginUm = 0.0; // 0: from quality
   // Optics.
   double wavelengthNm = 550.0;
   double na = 1.4;           // objective (detection) NA
   double condenserNa = 0.55; // illumination NA (0 = coherent, on axis)
   ZernikeCoefficients zernike = {}; // detection pupil aberrations, waves
   // Specimen: refractive indices and absorption (1/um of cell material, on
   // intensity).
   double nMedium = 1.337, nCytoplasm = 1.35, nNucleus = 1.35, nMicrotubule = 1.48;
   double absorptionPerUm = 0.0;

   // The values after the quality level fills the 0 fields.
   BrightfieldQuality Resolved() const;
};

class BrightfieldScene
{
public:
   // Builds the slices and the per-source exit fields for spec (world
   // `worldVersion` of src). A repeat with the same spec and version is free.
   bool Update(SampleSource& src, const BrightfieldSpec& spec, uint64_t worldVersion, std::string& err)
   {
      return Update(src, spec, worldVersion, false, err);
   }
   // deferSources: the per-source propagation (the exit fields) is left to
   // Image / SourceImageAt, which compute it on demand (the viewer's worker
   // split, spec/PORT.md 15: another scene gets the phase screens through
   // UpdateFromPhase and computes some of the sources).
   bool Update(SampleSource& src, const BrightfieldSpec& spec, uint64_t worldVersion, bool deferSources,
               std::string& err);
   // The same scene from given phase slices instead of the world (the checks,
   // and the worker split): phase[k * GridNx * GridNy + i] = k0 dz dn of slice
   // k (k = 0 lowest), dz = zTopUm / slices; atten the amplitude factor per
   // element (empty: 1); objectZUm the height of the lowest screen (Update's
   // ObjectZUm: the phase-weighted mean for a thin screen); grid size as
   // Update would choose (GridFor).
   bool UpdateFromPhase(const BrightfieldSpec& spec, int slices, double zTopUm, const std::vector<float>& phase,
                        std::string& err)
   {
      return UpdateFromPhase(spec, slices, zTopUm, 0.5 * zTopUm / std::max(1, slices), phase, std::vector<float>(),
                             false, err);
   }
   bool UpdateFromPhase(const BrightfieldSpec& spec, int slices, double zTopUm, double objectZUm,
                        const std::vector<float>& phase, const std::vector<float>& atten, bool deferSources,
                        std::string& err);
   // The scene's screens, for another scene's UpdateFromPhase.
   const std::vector<float>& Phase() const { return vol_.phase; }
   const std::vector<float>& Atten() const { return vol_.atten; }
   double ZTopUm() const { return vol_.ZTopUm(); }
   // One source's transmitted intensity per camera pixel at focusUm (its
   // exit field computed on demand); SetImageFromSources forms the image of
   // all sources (Sources() x width x height floats, source-major) exactly
   // as Image() does (the same sum in source order), and caches it for
   // Image(focusUm).
   bool SourceImageAt(double focusUm, int s, std::vector<float>& out, std::string& err);
   bool SetImageFromSources(double focusUm, const float* slots);
   bool HasImage(double focusUm) const { return valid_ && haveImage_ && imageFocus_ == focusUm; }
   static void GridFor(const BrightfieldSpec& spec, unsigned& nx, unsigned& ny, unsigned& marginCells);
   // Grid cells per camera pixel: the quality's upscale, raised until the
   // pitch is <= lambda / (4 n_medium) (the propagating field and the
   // intensity are then sampled without aliasing).
   static unsigned UpscaleFor(const BrightfieldSpec& spec);

   // Transmitted intensity per camera pixel (1 = the empty field) with the
   // focal plane at focusUm (um above the coverslip). Cached per focus.
   bool Image(double focusUm, std::vector<float>& out, std::string& err);
   // Update would return at once: the scene is this spec's and world's.
   bool Matches(const SampleSource& src, const BrightfieldSpec& spec, uint64_t worldVersion) const;
   // Image(focusUm)'s pixels without touching the scene, so several threads
   // may call it at once while nobody updates the scene (BrightfieldLive's
   // focus prefetch). cancel() is asked before each source, on any thread
   // (true: the image is dropped, false returned).
   // pool: the threads to use (nullptr: the shared ParallelFor pool).
   bool ComputeImage(double focusUm, std::vector<float>& out, const std::function<bool()>& cancel = nullptr,
                     ParallelPool* pool = nullptr) const;
   // The transmitted intensity on the whole grid (margins included; mean of
   // the sources, summed in source order), as its spectrum (FineFft()'s
   // layout): periodic and band-limited (pitch <= lambda / 4n), so a drifting
   // sample's frame is this spectrum shifted (TransmittedDriftFrames).
   bool FineSpectrum(double focusUm, std::vector<cfloat>& spec, std::string& err);
   const RealFft2d& FineFft() const { return fineFft_; }
   unsigned Upscale() const { return up_; }
   unsigned MarginCells() const { return margin_; }
   double PitchUm() const { return pitch_; }
   // Changes whenever the scene is rebuilt.
   uint64_t Version() const { return version_; }

   const BrightfieldSpec& Spec() const { return spec_; }
   bool Valid() const { return valid_; }
   unsigned GridNx() const { return nx_; }
   unsigned GridNy() const { return ny_; }
   int Slices() const { return vol_.slices; }
   double ObjectZUm() const { return vol_.objectZUm; }
   int Sources() const { return ms_.Sources(); }
   double SetupMs() const { return setupMs_; }
   double LastImageMs() const { return imageMs_; }

private:
   bool Begin(const BrightfieldSpec& spec, std::string& err);
   void Finish(bool deferSources);

   BrightfieldSpec spec_;
   uint64_t worldVersion_ = 0;
   const void* srcId_ = nullptr;
   bool valid_ = false;
   unsigned nx_ = 0, ny_ = 0, up_ = 1, margin_ = 0;
   double pitch_ = 0.1, k0_ = 0.0;
   // The three parts (2026-12-10): the sample's screens (sample/IndexVolume.h), the propagation through them per
   // condenser source (fieldprop/Multislice.h) and the image at the camera (imaging/TransmittedImage.h).
   IndexVolume vol_;
   Multislice ms_;
   // What the image formation reads of them (fieldprop/ExitFields.h).
   fieldprop::ExitFields Exit() const { return fieldprop::ExitFields(ms_, vol_); }
   TransmittedImage img_;
   bool haveImage_ = false;
   double imageFocus_ = 0.0;
   std::vector<float> image_;
   double setupMs_ = 0.0, imageMs_ = 0.0;
   RealFft2d fineFft_;
   uint64_t version_ = 0;
};

} // namespace sim
