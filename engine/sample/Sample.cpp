///////////////////////////////////////////////////////////////////////////////
// FILE:          Sample.cpp
// PROJECT:       demoCam_SMLM_MM
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   The mounted sample (Sample.h): its world behind the C ABI and
//                the structure queries (dyes, beads, densities, the index volume,
//                the test specimen). The photophysics queries: SampleKinetics.cpp.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "sample/Sample.h"

#include <atomic>

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace sim {

namespace {
// The dye cache's cap (dyes; the core keeps the blocks a query uses beyond it): ~16M natively (16 bytes a dye record
// since 2026-11-27, 256 MB; with the blinks and clocks of a blink mode up to ~40 bytes a dye), the whole
// z column of a 12.8 um FOV plus margin at 100% labelling is ~9M, so focusing through the cell and moving about a FOV
// in xy come back from the cache, not regenerated. In the browser (where the movie world lives across movies) a 4M
// soft cap: a 256 px WideField movie uses ~4M dyes, which the cap never evicts while they are in use.
#if defined(__EMSCRIPTEN__)
// (12 M since 2026-11-29, the user's choice; 4 M before, from when the heap's cap was 2 GB and a dye record 32 bytes:
// less than one 256 px WideField field with its margin, ~6 M. 192 MB of records; the viewer's page sets its own by
// the device, SetDyeCacheDyes: 24 M on a desktop, 4 M on a phone.)
constexpr double kDyeCacheDyes = 12e6;
#else
constexpr double kDyeCacheDyes = 16e6;
#endif
// The cap in use: the platform's unless a host set its own (SetDyeCacheDyes).
std::atomic<double>& DyeCacheCap()
{
   static std::atomic<double> cap{ kDyeCacheDyes };
   return cap;
}
} // namespace

void SetDyeCacheDyes(double dyes)
{
   DyeCacheCap().store(std::min(64e6, std::max(1e6, dyes)));
}

double DyeCacheDyes()
{
   return DyeCacheCap().load();
}

int SampleSource::AllStructures() { return (1 << ISC_STRUCT_COUNT) - 1; }

SampleSource::~SampleSource()
{
   isc_world_free(world_);
}

bool SampleSource::Configure(const SampleSettings& s, std::string& err)
{
   if (isc_abi_version() != ISC_ABI_VERSION)
   {
      err = "insiliscope core ABI mismatch";
      return false;
   }
   if (!world_ || !settings_.SameWorld(s))
   {
      IscParams* p = isc_params_new();
      if (!p)
      {
         err = "out of memory";
         return false;
      }
      for (const auto& kv : s.params)
      {
         if (isc_params_set(p, kv.first.c_str(), kv.second) != 0)
         {
            isc_params_free(p);
            err = "unknown cell-field parameter " + kv.first;
            return false;
         }
      }
      IscWorld* w = isc_world_new(s.seed, p);
      double heights[2] = { -1, -1 };
      bool origami = false;
      for (const auto& kv : s.params)
         origami = origami || (kv.first == "specimen" && static_cast<int>(kv.second) == ISC_SPECIMEN_NANORULERS);
      if (origami)
         isc_origami_heights(p, heights);
      origamiTopUm_ = origami ? heights[1] : -1;
      testTarget_ = false;
      for (const auto& kv : s.params)
         testTarget_ = testTarget_ || (kv.first == "specimen" && static_cast<int>(kv.second) == ISC_SPECIMEN_TESTTARGET);
      isc_params_free(p);
      if (!w)
      {
         err = "could not create the cell-field world";
         return false;
      }
      isc_world_set_dye_cache(w, DyeCacheDyes());
      isc_world_set_dye_cache_hard(w, dyeHardCap_);
      isc_world_free(world_);
      world_ = w;
      settings_ = s;
      settings_.labels.assign(1, std::vector<double>{ -1.0 }); // force the labels below
      cacheDirApplied_ = false;
   }
   if (!settings_.SameLabels(s))
   {
      if (s.labels.size() > static_cast<size_t>(ISC_STRUCT_COUNT))
      {
         err = "more labels than structures";
         return false;
      }
      for (int st = 0; st < ISC_STRUCT_COUNT; ++st)
      {
         const std::vector<double> none;
         const std::vector<double>& v = static_cast<size_t>(st) < s.labels.size() ? s.labels[static_cast<size_t>(st)] : none;
         const int r = isc_world_set_label(world_, st, v.empty() ? nullptr : v.data(), static_cast<int32_t>(v.size()));
         if (r == -2)
         {
            err = "SPT motion and off-target binding are not implemented yet";
            return false;
         }
         if (r != 0)
         {
            err = "invalid dye label (density and fraction 0..1, rates >= 0, ON time > 0, a pre state only for PALM)";
            return false;
         }
      }
      settings_.labels = s.labels;
   }
   if (!cacheDirApplied_ || settings_.cacheDir != s.cacheDir)
   {
      // The packed-block store (a cache only); an unusable directory means
      // no store, not an error.
      isc_world_set_cache_dir(world_, s.cacheDir.c_str());
      settings_.cacheDir = s.cacheDir;
      cacheDirApplied_ = true;
   }
   return true;
}

void SampleSource::SetDyeHardCap(double dyes)
{
   dyeHardCap_ = dyes;
   if (world_)
      isc_world_set_dye_cache_hard(world_, dyes);
}

void SampleSource::TrimDyeCache(double xUm, double yUm)
{
   if (!world_)
      return;
   // The core evicts down to its cap at the end of a dye query, all but that query's blocks: a cap of 0 and a query
   // of a point, then the cap again.
   float one = 0;
   isc_world_set_dye_cache(world_, 0);
   Density3d(xUm, yUm, xUm + 1e-3, yUm + 1e-3, -1e9, 1e9, 1, 1, 1, AllStructures(), &one);
   isc_world_set_dye_cache(world_, DyeCacheDyes());
}

bool SampleSource::DyeDetails(double x0, double y0, double x1, double y1, double zMin, double zMax,
                              const std::vector<double>& ids, std::vector<double>& out)
{
   if (!world_)
      return false;
   int32_t cap = static_cast<int32_t>(out.size() / ISC_DYE_DETAIL_STRIDE);
   for (;;)
   {
      const int32_t n = isc_dye_details_in_window(world_, x0, y0, x1, y1, zMin, zMax, ids.empty() ? nullptr : ids.data(),
                                                  static_cast<int32_t>(ids.size()), out.empty() ? nullptr : out.data(), cap);
      if (n < 0)
         return false;
      if (n <= cap)
      {
         out.resize(static_cast<size_t>(n) * ISC_DYE_DETAIL_STRIDE);
         return true;
      }
      cap = n + n / 4;
      out.resize(static_cast<size_t>(cap) * ISC_DYE_DETAIL_STRIDE);
   }
}

bool SampleSource::Sites(double x0, double y0, double x1, double y1, double zMin, double zMax,
                         std::vector<double>& out)
{
   if (!world_)
      return false;
   // (The room the vector has, not what the last call left in it: a caller that asks strip after strip into one
   // vector had every strip larger than the one before queried twice, once to learn its size.)
   out.resize(out.capacity() - out.capacity() % ISC_SITE_STRIDE);
   int32_t cap = static_cast<int32_t>(out.size() / ISC_SITE_STRIDE);
   for (;;)
   {
      const int32_t n = isc_sites_in_window(world_, x0, y0, x1, y1, zMin, zMax, out.empty() ? nullptr : out.data(), cap);
      if (n < 0)
         return false;
      if (n <= cap)
      {
         out.resize(static_cast<size_t>(n) * ISC_SITE_STRIDE);
         return true;
      }
      cap = n + n / 4;
      out.resize(static_cast<size_t>(cap) * ISC_SITE_STRIDE);
   }
}

bool SampleSource::Fiducials(double x0, double y0, double x1, double y1, std::vector<double>& out)
{
   if (!world_)
      return false;
   int32_t cap = static_cast<int32_t>(out.size() / ISC_FIDUCIAL_STRIDE);
   for (;;)
   {
      const int32_t n = isc_fiducials_in_window(world_, x0, y0, x1, y1, out.empty() ? nullptr : out.data(), cap);
      if (n < 0)
         return false;
      if (n <= cap)
      {
         out.resize(static_cast<size_t>(n) * ISC_FIDUCIAL_STRIDE);
         return true;
      }
      cap = n + n / 4;
      out.resize(static_cast<size_t>(cap) * ISC_FIDUCIAL_STRIDE);
   }
}

long SampleSource::Density3d(double x0, double y0, double x1, double y1, double zMin, double zMax, int nx,
                                int ny, int nz, int structureMask, float* out)
{
   if (!world_)
      return -1;
   return isc_density3d_in_window(world_, x0, y0, x1, y1, zMin, zMax, nx, ny, nz, structureMask, out);
}

long SampleSource::OpticalVolume(double x0, double y0, double x1, double y1, double zMin, double zMax, int nx,
                                    int ny, int nz, int sub, float* out)
{
   if (!world_)
      return -1;
   return isc_optical_volume_in_window(world_, x0, y0, x1, y1, zMin, zMax, nx, ny, nz, sub, out);
}

double SampleSource::TestTargetCover(double x0, double y0, double x1, double y1, double zMin, double zMax, int nx,
                                     int ny, int nz, int mode, float* out)
{
   if (!world_ || !testTarget_)
      return 0.0;
   return isc_testtarget_coverage(world_, x0, y0, x1, y1, zMin, zMax, nx, ny, nz, mode, out);
}

double SampleSource::TestTargetTopUm(double x0, double y0, double x1, double y1)
{
   if (!world_ || !testTarget_)
      return 0.0;
   // The highest chrome over the rect, on 0.25 um planes up to 48 um (the ring matrix reaches 41 um).
   constexpr int kNz = 192;
   constexpr double kTop = 48.0;
   std::vector<float> v(static_cast<size_t>(kNz), 0.0f);
   if (isc_testtarget_coverage(world_, x0, y0, x1, y1, 0.0, kTop, 1, 1, kNz, ISC_TT_COVER_BF, v.data()) < 0)
      return 0.0;
   for (int k = kNz - 1; k >= 0; --k)
      if (v[static_cast<size_t>(k)] > 0.0f)
         return (k + 1) * kTop / kNz;
   return 0.0;
}

double SampleSource::MaxCellHeight(double x0, double y0, double x1, double y1)
{
   if (!world_)
      return -1;
   if (origamiTopUm_ >= 0)
   {
      const int32_t n = isc_origami_in_window(world_, x0, y0, x1, y1, nullptr, 0);
      return n < 0 ? -1 : n > 0 ? origamiTopUm_ : 0.0;
   }
   constexpr int kStride = ISC_CELL_STRIDE; // height at 6
   int32_t cap = 64;
   for (;;)
   {
      buf_.resize(static_cast<size_t>(cap) * kStride);
      const int32_t n = isc_cells_in_window(world_, x0, y0, x1, y1, buf_.data(), cap);
      if (n < 0)
         return -1;
      if (n > cap)
      {
         cap = n;
         continue;
      }
      double h = 0;
      for (int32_t i = 0; i < n; ++i)
         h = std::max(h, buf_[static_cast<size_t>(i) * kStride + 6]);
      return h;
   }
}

} // namespace sim
