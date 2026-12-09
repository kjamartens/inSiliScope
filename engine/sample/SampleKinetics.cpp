// SPDX-License-Identifier: BSD-3-Clause
// The mounted sample's photophysics queries (sample/Sample.h): the labels' kinetics vectors, the blinks and the
// continuous windows of a window in time, the kinetics history and the clock map, the prefetch. (Was in
// SampleSource.cpp; a file of its own since 2026-12-09.)
#include "sample/Sample.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace sim {

int SampleSettings::LabelMode(int s) const
{
   if (s < 0 || static_cast<size_t>(s) >= labels.size() || labels[static_cast<size_t>(s)].size() <= ISC_LABEL_MODE)
      return ISC_MODE_DNA_PAINT;
   return static_cast<int>(labels[static_cast<size_t>(s)][ISC_LABEL_MODE]);
}

std::vector<double> MakeLabelVector(int mode, double density, double fluorescentFraction, double activationRatePerSec,
                                    double onSec, double offSec, double bleachProb, double photonCV,
                                    double initialOnSec, bool preState)
{
   std::vector<double> v(ISC_LABEL_COUNT, 0.0);
   v[ISC_LABEL_DENSITY] = density;
   v[ISC_LABEL_FLUORESCENT_FRACTION] = fluorescentFraction;
   v[ISC_LABEL_MODE] = mode;
   v[ISC_LABEL_ACTIVATION_RATE] = activationRatePerSec;
   v[ISC_LABEL_ON_SEC] = onSec;
   v[ISC_LABEL_OFF_SEC] = offSec;
   v[ISC_LABEL_BLEACH_PROB] = bleachProb;
   v[ISC_LABEL_PHOTON_CV] = photonCV;
   v[ISC_LABEL_INITIAL_ON_SEC] = initialOnSec;
   v[ISC_LABEL_PRE_STATE] = preState ? 1.0 : 0.0;
   v[ISC_LABEL_ORIENT_MODE] = ISC_ORIENT_FREE;
   v[ISC_LABEL_ORIENT_POLAR_DEG] = 90;
   for (int i = ISC_LABEL_BINDER_NM; i <= ISC_LABEL_LINKER_MAX_NM; ++i)
      v[static_cast<size_t>(i)] = std::numeric_limits<double>::quiet_NaN();   // the structure's built-in linkage
   return v;
}

int SampleSource::PersistentMask() const
{
   int m = 0;
   for (int s = 0; s < ISC_STRUCT_COUNT; ++s)
      if (settings_.LabelMode(s) == ISC_MODE_DNA_PAINT)
         m |= 1 << s;
   return m;
}

namespace {
// The rows of a cap/total query (stride ISC_EVENT_STRIDE) as BlinkEvents in q's frame.
template <class Query>
bool EventRows(const SampleQuery& q, std::vector<double>& buf, Query query, std::vector<BlinkEvent>& out,
               SampleSource::QueryTiming* timing = nullptr)
{
   const auto tCore = std::chrono::steady_clock::now();
   int calls = 0;
   // The core's cap/total convention: grow and ask again (the second call is
   // served from its caches).
   int32_t cap = static_cast<int32_t>(buf.size() / ISC_EVENT_STRIDE);
   int32_t n;
   for (;;)
   {
      n = query(buf.empty() ? nullptr : buf.data(), cap);
      ++calls;
      if (n < 0)
         return false;
      if (n <= cap)
         break;
      cap = n + n / 4;
      buf.resize(static_cast<size_t>(cap) * ISC_EVENT_STRIDE);
   }
   const auto tRows = std::chrono::steady_clock::now();
   out.reserve(out.size() + static_cast<size_t>(n));
   for (int32_t i = 0; i < n; ++i)
   {
      BlinkEvent b;
      SampleSource::MapRow(q, &buf[static_cast<size_t>(i) * ISC_EVENT_STRIDE], b);
      out.push_back(b);
   }
   if (timing)
   {
      timing->coreSec = std::chrono::duration<double>(tRows - tCore).count();
      timing->rowsSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tRows).count();
      timing->calls = calls;
      timing->events = n;
   }
   return true;
}
} // namespace

void SampleSource::MapRow(const SampleQuery& q, const double* e, BlinkEvent& b)
{
   b.xUm = e[0] - q.originXUm;
   b.yUm = e[1] - q.originYUm;
   b.zNm = (e[2] - q.zRefUm) * 1000.0;
   b.tStart = q.frameIndex + (e[3] - q.tSec) / q.frameSec;
   b.tEnd = q.frameIndex + (e[4] - q.tSec) / q.frameSec;
   b.brightness = e[5];
   b.id = static_cast<uint32_t>(e[6]);
   b.structure = static_cast<int>(e[7]);
   b.state = static_cast<int>(e[8]);
   b.aux = e[9];
}

bool SampleSource::ContinuousRows(double x0, double y0, double x1, double y1, double zMin, double zMax, double tMin,
                                  std::vector<double>& rows)
{
   if (!world_)
      return false;
   int32_t cap = static_cast<int32_t>(rows.size() / ISC_EVENT_STRIDE);
   for (;;)
   {
      const int32_t n = isc_continuous_in_window(world_, x0, y0, x1, y1, zMin, zMax, tMin,
                                                 rows.empty() ? nullptr : rows.data(), cap);
      if (n < 0)
         return false;
      if (n <= cap)
      {
         rows.resize(static_cast<size_t>(n) * ISC_EVENT_STRIDE);
         return true;
      }
      cap = n + n / 4;
      rows.resize(static_cast<size_t>(cap) * ISC_EVENT_STRIDE);
   }
}

bool SampleSource::Events(const SampleQuery& q, std::vector<BlinkEvent>& out)
{
   if (!world_ || !(q.frameSec > 0))
      return false;
   const double inf = std::numeric_limits<double>::infinity();
   const double zMin = q.zHalfRangeUm > 0 ? q.zCullCentreUm - q.zHalfRangeUm : -inf;
   const double zMax = q.zHalfRangeUm > 0 ? q.zCullCentreUm + q.zHalfRangeUm : inf;
   const double t1 = q.tSec + q.spanSec;
   return EventRows(q, buf_, [&](double* b, int32_t cap) {
      return isc_events_in_window(world_, q.x0Um, q.y0Um, q.x1Um, q.y1Um, zMin, zMax, q.tSec, t1, b, cap);
   }, out, &lastQuery_);
}

bool SampleSource::Continuous(const SampleQuery& q, std::vector<BlinkEvent>& out)
{
   if (!world_ || !(q.frameSec > 0))
      return false;
   const double inf = std::numeric_limits<double>::infinity();
   const double zMin = q.zHalfRangeUm > 0 ? q.zCullCentreUm - q.zHalfRangeUm : -inf;
   const double zMax = q.zHalfRangeUm > 0 ? q.zCullCentreUm + q.zHalfRangeUm : inf;
   return EventRows(q, buf_, [&](double* b, int32_t cap) {
      return isc_continuous_in_window(world_, q.x0Um, q.y0Um, q.x1Um, q.y1Um, zMin, zMax, q.tSec, b, cap);
   }, out);
}

bool SampleSource::SetKineticsHistory(const double* rows, int nSeg)
{
   if (!world_)
      return nSeg == 0;
   return isc_world_set_kinetics_history(world_, nSeg > 0 ? rows : nullptr, static_cast<int32_t>(std::max(0, nSeg))) == 0;
}

bool SampleSource::SetClockMap(const std::vector<double>* buffer)
{
   const bool none = !buffer || buffer->empty();
   if (!world_)
      return none;
   return isc_world_set_clock_map(world_, none ? nullptr : buffer->data(),
                                  none ? 0 : static_cast<int32_t>(buffer->size())) == 0;
}

bool SampleSource::EventsInMap(const SampleQuery& q, std::vector<BlinkEvent>& out)
{
   if (!world_ || !(q.frameSec > 0))
      return false;
   const double inf = std::numeric_limits<double>::infinity();
   const double zMin = q.zHalfRangeUm > 0 ? q.zCullCentreUm - q.zHalfRangeUm : -inf;
   const double zMax = q.zHalfRangeUm > 0 ? q.zCullCentreUm + q.zHalfRangeUm : inf;
   const double t1 = q.tSec + q.spanSec;
   return EventRows(q, buf_, [&](double* b, int32_t cap) {
      return isc_events_in_map(world_, q.x0Um, q.y0Um, q.x1Um, q.y1Um, zMin, zMax, q.tSec, t1, b, cap);
   }, out, &lastQuery_);
}

bool SampleSource::ContinuousInMap(const SampleQuery& q, std::vector<BlinkEvent>& out, std::vector<double>* clockRate,
                                   int32_t structMask)
{
   if (!world_ || !(q.frameSec > 0))
      return false;
   const double inf = std::numeric_limits<double>::infinity();
   const double zMin = q.zHalfRangeUm > 0 ? q.zCullCentreUm - q.zHalfRangeUm : -inf;
   const double zMax = q.zHalfRangeUm > 0 ? q.zCullCentreUm + q.zHalfRangeUm : inf;
   int32_t cap = static_cast<int32_t>(buf_.size() / ISC_MAP_WINDOW_STRIDE);
   int32_t n;
   for (;;)
   {
      n = isc_continuous_in_map_masked(world_, q.x0Um, q.y0Um, q.x1Um, q.y1Um, zMin, zMax, q.tSec, structMask,
                                       buf_.empty() ? nullptr : buf_.data(), cap);
      if (n < 0)
         return false;
      if (n <= cap)
         break;
      cap = n + n / 4;
      buf_.resize(static_cast<size_t>(cap) * ISC_MAP_WINDOW_STRIDE);
   }
   out.reserve(out.size() + static_cast<size_t>(n));
   if (clockRate)
      clockRate->reserve(clockRate->size() + 2 * static_cast<size_t>(n));
   for (int32_t i = 0; i < n; ++i)
   {
      const double* row = &buf_[static_cast<size_t>(i) * ISC_MAP_WINDOW_STRIDE];
      BlinkEvent b;
      MapRow(q, row, b);
      out.push_back(b);
      if (clockRate)
      {
         clockRate->push_back(row[ISC_EVENT_STRIDE]);
         clockRate->push_back(row[ISC_EVENT_STRIDE + 1]);
      }
   }
   return true;
}

bool SampleSource::Prefetch(const SampleQuery& q, double marginUm, double budgetMs, bool inMap)
{
   if (!world_ || !(budgetMs > 0))
      return false;
   using Clock = std::chrono::steady_clock;
   const Clock::time_point end = Clock::now() + std::chrono::microseconds(static_cast<long long>(budgetMs * 1000));
   const double inf = std::numeric_limits<double>::infinity();
   // The window's whole z column first (a focus move), then growing xy rings.
   for (double m : {0.0, marginUm / 3.0, marginUm})
   {
      const double left = std::chrono::duration<double, std::milli>(end - Clock::now()).count();
      if (left <= 0)
         return false;
      const int32_t done =
         inMap ? isc_world_prefetch_map(world_, q.x0Um - m, q.y0Um - m, q.x1Um + m, q.y1Um + m, -inf, inf, q.tSec,
                                        q.tSec + q.spanSec, left)
               : isc_world_prefetch(world_, q.x0Um - m, q.y0Um - m, q.x1Um + m, q.y1Um + m, -inf, inf, q.tSec,
                                    q.tSec + q.spanSec, left);
      if (done != 1)
         return false;
   }
   return true;
}

} // namespace sim
