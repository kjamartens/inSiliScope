// SPDX-License-Identifier: BSD-3-Clause
// The light field's stage interface: a movie's excitation in the field of view's frame, its pattern state per frame, the mean-field scenes' plane factor and the CSLM scan's sweep maps.
// (2026-12-11, the engine as libraries, phase 5c: was FluorescenceMovie::Impl's ExciteAt / ExciteFor / StateOf /
// PatternStates / PinSweep and ExcitePlaneFactor in scope/Movie.cpp, the arithmetic unchanged. The calls made per dye,
// blink or cell are inline here on purpose.)
#pragma once

#include "lightfield/BfpField.h"
#include "lightfield/Excitation.h"
#include "lightfield/PlaneLightFactor.h"
#include "lightfield/ScanSpot.h"

#include <algorithm>
#include <map>
#include <memory>
#include <vector>

namespace sim {

// The mean-field scenes' plane factor of a shaped excitation (JS widefield.js
// planeFactor): the factor a at the cell centre = min(F, F x the footprint at
// the plane centre (at least 0: a plane below the coverslip, dyes of a label
// offset, at z = 0's) x the plane's mean depth factor); the weights carry the
// clocks (photons per dye at a factor of 1).
struct ExcitePlaneFactor : PlaneLightFactor
{
   Excitation ex;
   ExcitationShares shares;
   double offX = 0, offY = 0;   // the beam's axis from the scene's (AnchorMeanField), um
   double pitchUm = 0;          // a beam set: the pattern's exact mean over the cell (0: at the cell's centre)
   bool cycleMean = false;      // a beam set: the cycle's mean light (Population::meanLight), not the state's
   float At(long, double z0, double z1, double x, double y) const override
   {
      if (ex.Clipped())
         return 0.0f;
      x += offX;
      y += offY;
      if (ex.Patterned())
         return static_cast<float>(cycleMean ? ex.MeanPlaneMean(x, y, z0, z1, shares)
                                             : ex.PlaneMean(x, y, z0, z1, pitchUm, shares));
      const double dm = ex.DepthMean(z0, z1, shares), zc = std::max(0.0, (z0 + z1) / 2);
      return static_cast<float>(std::min(ex.F(), ex.F() * ex.Lateral(x, y, zc) * dm));
   }
   // A state's pattern: the plane's parts once (Excitation::PreparePlaneMean; = At bit for bit). LatticeSIM3D's
   // cells took 2/3 of a live WideField frame (2026-11-11).
   void AtCells(long k, double z0, double z1, const double* x, const double* y, size_t n, float* out) const override
   {
      if (ex.Clipped() || !ex.Patterned() || cycleMean)
      {
         PlaneLightFactor::AtCells(k, z0, z1, x, y, n, out);
         return;
      }
      Excitation::PlaneMeanPrep prep;
      ex.PreparePlaneMean(z0, z1, pitchUm, shares, prep);
      for (size_t i = 0; i < n; ++i)
         out[i] = static_cast<float>(ex.PlaneMeanAt(x[i] + offX, y[i] + offY, prep));
   }
};

namespace lightfield {

class LightField
{
public:
   // The beam's axis in the FOV's frame (um from the first pixel's centre; a window: the sensor's centre row in the
   // window's frame).
   void SetAxis(double axisXUm, double axisYUm)
   {
      axisX_ = axisXUm;
      axisY_ = axisYUm;
   }
   // The CSLM pinhole: the scan's light (kept for the sweep maps and the pinhole kernels; the excitation given to Make
   // is then the setting's uniform light) and the sweep map's radius, um.
   void SetScan(std::shared_ptr<const BfpLight> scan) { scan_ = std::move(scan); }
   void SetSpotRadiusUm(double um) { spotUm_ = um; }
   // The excitation (copied), the height of the FOV frame's z = 0 in its frame, the movie's first frame index and
   // frame count, and whether every frame is its own state (a phase drift, a scan that never repeats). Every state
   // the frames take is made here: afterwards Of() only reads for them (frames render on threads).
   void Make(const Excitation& base, double zRefUm, long long frame0, long frames, bool driftsPhase)
   {
      base_ = base;
      zRefUm_ = zRefUm;
      frame0_ = frame0;
      frames_ = frames;
      varies_ = base_.Varies();
      driftsPhase_ = driftsPhase;
      period_ = base_.Period();
      states_.clear();
      if (varies_)
         for (long st : States())
            Of(st);
   }
   const Excitation& Base() const { return base_; }
   double AxisX() const { return axisX_; }
   double AxisY() const { return axisY_; }
   const std::shared_ptr<const BfpLight>& Scan() const { return scan_; }
   // A structured pattern stepping with the frame (Excitation::Varies): each frame's state (the program's index, or
   // every frame its own under a phase drift), its Excitation (memoized per state) and the factor at a site in it.
   bool Varies() const { return varies_; }
   bool DriftsPhase() const { return driftsPhase_; }
   long Period() const { return period_; }
   long StateOf(long f) const
   {
      if (!varies_)
         return 0;
      const long long fr = frame0_ + f;
      return driftsPhase_ ? f : static_cast<long>(((fr % period_) + period_) % period_);
   }
   // The pattern states the movie's frames take (distinct, in order of first use).
   std::vector<long> States() const
   {
      std::vector<long> v;
      for (long f = 0; f < frames_; ++f)
      {
         const long st = StateOf(f);
         if (std::find(v.begin(), v.end(), st) == v.end())
            v.push_back(st);
      }
      if (v.empty())
         v.push_back(0);
      return v;
   }
   const Excitation& Of(long state)
   {
      if (!varies_)
         return base_;
      auto it = states_.find(state);
      if (it != states_.end())
         return *it->second;
      auto ex = std::make_shared<Excitation>(base_);
      ex->SetFrame(driftsPhase_ ? frame0_ + state : static_cast<long long>(state));
      states_[state] = ex;
      return *ex;
   }
   // The factor of a dye state at (xUm, yUm, zNm) in the FOV frame: the excitation's, the frame's state's, the
   // cycle mean's.
   double At(const ExcitationShares& sh, double xUm, double yUm, double zNm) const
   {
      return base_.At(xUm - axisX_, yUm - axisY_, zNm / 1000.0 + zRefUm_, sh);
   }
   double AtFrame(long f, const ExcitationShares& sh, double xUm, double yUm, double zNm)
   {
      return Of(StateOf(f)).At(xUm - axisX_, yUm - axisY_, zNm / 1000.0 + zRefUm_, sh);
   }
   double MeanAt(const ExcitationShares& sh, double xUm, double yUm, double zNm) const
   {
      return base_.MeanAt(xUm - axisX_, yUm - axisY_, zNm / 1000.0 + zRefUm_, sh);
   }
   // The frame's sweep map on the camera pixels (ScanLight::SweepImageOf: 1 inside a whole scan, its share in a band).
   std::shared_ptr<const std::vector<float>> Spot(long f, double expSec, double pixelUm, unsigned W, unsigned H) const
   {
      std::vector<ScanRun> runs;
      double norm = 0;
      const ScanLight& sc = *scan_->Scan();
      sc.FrameRuns(frame0_ + f, expSec, runs, norm);
      const double um = pixelUm;
      return sc.SweepImageOf(spotUm_, runs, norm, -axisX_, -axisY_, um, static_cast<int>(W), static_cast<int>(H));
   }

private:
   Excitation base_;
   double axisX_ = 0, axisY_ = 0, zRefUm_ = 0;
   long long frame0_ = 0;
   long frames_ = 0;
   bool varies_ = false, driftsPhase_ = false;
   long period_ = 1;
   std::map<long, std::shared_ptr<const Excitation>> states_;
   std::shared_ptr<const BfpLight> scan_;
   double spotUm_ = 0;
};

} // namespace lightfield
} // namespace sim
