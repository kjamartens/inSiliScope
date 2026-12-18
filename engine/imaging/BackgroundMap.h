// SPDX-License-Identifier: BSD-3-Clause
// The shaped background maps: the flat background under the beam and the free imagers' collected light per pixel, made
// at foci on a grid, kept in a small cache (a worker thread makes the neighbours ahead), blended between the two foci
// around the focus asked; and the last finished maps.
// (Was in scope/Movie.cpp; a file of image formation since 2026-12-10.)
#pragma once

#include "base/MemoryReport.h"
#include "base/Timing.h"
#include "lightfield/Excitation.h"
#include "lightfield/LightKey.h"

#include <condition_variable>
#include <cstddef>
#include <deque>
#include <list>
#include <memory>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

namespace sim {

// The focus grid's step (um): the maps are made at its foci and blended between the two around a focus.
constexpr double kBackgroundFocusStepUm = 0.25;

// One grid focus's background map, in two parts (photons per pixel per frame): lat = the flat background x the beam's
// footprint on the coverslip, im = the free imagers' collected columns.
struct BgSlice
{
   std::vector<double> lat, im;
};
// What a slice is made from (the focus is the grid's: pivotUm = k x kBackgroundFocusStepUm).
struct BgJob
{
   std::vector<double> key;   // everything but the focus, and then k
   ExcitationSpec es;
   unsigned W = 0, H = 0;
   unsigned rowY0 = 0, sensorH = 0;   // a window's first row and the sensor's rows (0: no window); ImagerMap's grid
   double um = 0, axisX = 0, axisY = 0, H0 = 0, expSec = 0, backgroundPhotons = 0;
   std::vector<ImagerSource> sources;
   double nodesPerScale = 3;   // Excitation::ImagerMap's grid (the background's; the slide's finer)
};

BgSlice MakeBgSlice(const BgJob& j);

// The grid's slices, most recently used last, at most kSlices and kBytes; the slices in the making (the prefetch
// worker's or another movie's) are waited for, not made twice.
class BgMapCache
{
public:
   ~BgMapCache() { Shutdown(); }
   double Bytes()
   {
      std::lock_guard<std::mutex> lk(m_);
      double b = 0.0;
      for (const auto& e : slices_)
         b += VectorBytes(e.second->lat) + VectorBytes(e.second->im);
      return b;
   }

   std::shared_ptr<const BgSlice> Slice(const BgJob& j)
   {
      std::unique_lock<std::mutex> lk(m_);
      for (;;)
      {
         for (auto it = slices_.begin(); it != slices_.end(); ++it)
            if (it->first == j.key)
            {
               auto s = it->second;
               slices_.splice(slices_.end(), slices_, it);
               return s;
            }
         if (!InFlight(j.key))
            break;
         cv_.wait(lk);
      }
      // Not queued for the worker any more: this thread makes it.
      for (auto it = queue_.begin(); it != queue_.end(); ++it)
         if (it->key == j.key)
         {
            queue_.erase(it);
            break;
         }
      making_.push_back(j.key);
      lk.unlock();
      const auto t = TimingClock::now();
      auto s = std::make_shared<const BgSlice>(MakeBgSlice(j));
      TimingLog("fl.bg-map", TimingSince(t));
      lk.lock();
      Done(j.key, s);
      return s;
   }

   // Queue slices for the worker (the ones not made, queued or in the making); the queue keeps the latest few.
   void Prefetch(std::vector<BgJob> jobs)
   {
      {
         std::lock_guard<std::mutex> lk(m_);
         wanted_ = jobs;   // (MakeWanted: a host without the worker makes them in its spare time)
      }
#ifndef __EMSCRIPTEN__
      std::lock_guard<std::mutex> lk(m_);
      if (!prefetch_ || stop_)
         return;
      for (BgJob& j : jobs)
      {
         bool have = InFlight(j.key);
         for (const auto& e : slices_)
            have = have || e.first == j.key;
         for (const BgJob& q : queue_)
            have = have || q.key == j.key;
         if (!have)
            queue_.push_back(std::move(j));
      }
      while (queue_.size() > kQueue)
         queue_.pop_front();
      if (!worker_.joinable() && !queue_.empty())
         worker_ = std::thread([this] { Work(); });
      cv_.notify_all();
#else
      (void)jobs;
#endif
   }

   // The slices asked for last (the focus grid's neighbours of the last frame's) that are not made yet, made here
   // while budgetMs lasts (one is started when most of the last one's time is left): the viewer's spare time between
   // frames, where no worker thread makes them (2026-11-29: a DNA-PAINT focus scrub made a map at every 0.25 um
   // crossing, in the frame). True when none is missing.
   bool MakeWanted(double budgetMs)
   {
      const auto t0 = TimingClock::now();
      for (;;)
      {
         BgJob j;
         bool found = false;
         {
            std::lock_guard<std::mutex> lk(m_);
            for (const BgJob& w : wanted_)
            {
               bool have = InFlight(w.key);
               for (const auto& e : slices_)
                  have = have || e.first == w.key;
               if (!have)
               {
                  j = w;
                  found = true;
                  break;
               }
            }
         }
         if (!found)
            return true;
         const double left = budgetMs - 1000.0 * TimingSince(t0);
         if (!(left > 0) || left < 0.6 * lastMakeMs_)
         {
            lastMakeMs_ *= 0.7;
            return false;
         }
         const auto t = TimingClock::now();
         Slice(j);
         lastMakeMs_ = 1000.0 * TimingSince(t);
         TimingLog("fl.bg-map-ahead", TimingSince(t));
      }
   }

   void SetPrefetch(bool on)
   {
      {
         std::lock_guard<std::mutex> lk(m_);
         prefetch_ = on;
         if (on)
            stop_ = false;
         else
            queue_.clear();
      }
      cv_.notify_all();
   }

   void Shutdown()
   {
      {
         std::lock_guard<std::mutex> lk(m_);
         stop_ = true;
         prefetch_ = false;
         queue_.clear();
      }
      cv_.notify_all();
#ifndef __EMSCRIPTEN__
      if (worker_.joinable())
         worker_.join();
#endif
   }

private:
   static constexpr size_t kSlices = 12, kQueue = 4;
   static constexpr size_t kBytes = 192u << 20;

   bool InFlight(const std::vector<double>& key) const
   {
      for (const auto& k : making_)
         if (k == key)
            return true;
      return false;
   }
   // (under m_)
   void Done(const std::vector<double>& key, const std::shared_ptr<const BgSlice>& s)
   {
      for (auto it = making_.begin(); it != making_.end(); ++it)
         if (*it == key)
         {
            making_.erase(it);
            break;
         }
      slices_.emplace_back(key, s);
      size_t bytes = 0;
      for (const auto& e : slices_)
         bytes += (e.second->lat.size() + e.second->im.size()) * sizeof(double);
      while (slices_.size() > 1 && (slices_.size() > kSlices || bytes > kBytes))
      {
         bytes -= (slices_.front().second->lat.size() + slices_.front().second->im.size()) * sizeof(double);
         slices_.pop_front();
      }
      cv_.notify_all();
   }
#ifndef __EMSCRIPTEN__
   void Work()
   {
      std::unique_lock<std::mutex> lk(m_);
      for (;;)
      {
         cv_.wait(lk, [&] { return stop_ || !queue_.empty(); });
         if (stop_)
            return;
         BgJob j = std::move(queue_.back());   // the latest request first
         queue_.pop_back();
         making_.push_back(j.key);
         lk.unlock();
         const auto t = TimingClock::now();
         auto s = std::make_shared<const BgSlice>(MakeBgSlice(j));
         TimingLog("fl.bg-map-prefetch", TimingSince(t));
         lk.lock();
         Done(j.key, s);
      }
   }
#endif

   std::mutex m_;
   std::condition_variable cv_;
   std::list<std::pair<std::vector<double>, std::shared_ptr<const BgSlice>>> slices_;
   std::vector<std::vector<double>> making_;
   std::deque<BgJob> queue_;
   std::vector<BgJob> wanted_;
   double lastMakeMs_ = 0;
#ifndef __EMSCRIPTEN__
   std::thread worker_;   // the prefetch (the WASM viewer has no threads)
#endif
   bool prefetch_ = false, stop_ = false;
};

// The background map of job at its focus (job.es.pivotUm): the grid's foci around it (kBackgroundFocusStepUm apart; on a
// grid focus: that one alone), blended linearly, the neighbours prefetched. A focus move reuses the grid's maps (and the
// prefetched neighbours) instead of making a new map (~0.2 s at 256 px). The blend is exact on the grid; in between it is
// the linear interpolation of smooth maps (the defocused imager; HILO's sheet moving tan theta_s um per um of focus).
// The last finished background maps (Begin: the blend of two slices as floats, the imager's part and its mean), by
// the job's key + focus: the two used last.
struct BgDoneMemo
{
   struct Entry
   {
      std::vector<double> key;
      std::vector<float> map, im;
      double mean = 0;
   };
   std::mutex mu;
   std::deque<Entry> done;
   bool Take(const std::vector<double>& key, std::vector<float>& map, std::vector<float>& im, double& mean)
   {
      std::lock_guard<std::mutex> lock(mu);
      for (const Entry& e : done)
         if (e.key == key && e.map.size() == map.size())
         {
            map = e.map;
            if (!e.im.empty())
               im = e.im;
            mean = e.mean;
            return true;
         }
      return false;
   }
   void Put(std::vector<double> key, const std::vector<float>& map, const std::vector<float>& im, double mean)
   {
      std::lock_guard<std::mutex> lock(mu);
      done.push_front({ std::move(key), map, im, mean });
      while (done.size() > 2)
         done.pop_back();
   }
   size_t Bytes()
   {
      std::lock_guard<std::mutex> lock(mu);
      size_t b = 0;
      for (const Entry& e : done)
         b += (e.map.capacity() + e.im.capacity()) * sizeof(float);
      return b;
   }
};

void BlendedBgSlice(BgMapCache& cache, const BgJob& job, std::vector<double>& im, std::vector<double>& lat);

namespace imaging {

// A background job's key, from the job itself (2026-12-16: was written out in FluorescenceMovie::Begin): the beam, the
// axis, the field, the layer and the rates, the beam set (AppendBeamKey and the light key's program and beams: its
// entries from 11 to the last but one), the sources, and a window's rows.
inline void SetBgJobKey(BgJob& job, const std::vector<double>& lightKey, bool window)
{
   const ExcitationSpec& es = job.es;
   job.key = { static_cast<double>(es.profile), es.fwhmPct, es.fovSpanUm, es.bfp, es.na, es.nImm, es.nMed,
               job.axisX, job.axisY, static_cast<double>(job.W), static_cast<double>(job.H), job.um, job.H0, job.expSec,
               job.backgroundPhotons };
   AppendBeamKey(job.key, es);
   for (size_t i = 11; i + 1 < lightKey.size(); ++i)   // a beam set's program and beams (none: nothing)
      job.key.push_back(lightKey[i]);
   for (const ImagerSource& src : job.sources)
   {
      job.key.push_back(src.rate);
      for (const ExcitationLine& l : src.shares)
      {
         job.key.push_back(l.nm);
         job.key.push_back(l.share);
      }
   }
   if (window)   // (a window's slice: the sensor's grid, its rows)
   {
      job.key.push_back(-1.0);
      job.key.push_back(job.rowY0);
      job.key.push_back(job.sensorH);
   }
}

// A job's background per pixel at its focus (the grid's slices blended, BlendedBgSlice): bgMap = the flat part on
// the coverslip + the free imager's; bgIm the imager's alone when kept (a pattern stepping with the frame). Returns
// the imager part's mean.
inline double BackgroundPerPixel(BgMapCache& cache, const BgJob& job, bool keepImager, std::vector<float>& bgMap,
                                 std::vector<float>& bgIm)
{
   std::vector<double> im, lat;
   BlendedBgSlice(cache, job, im, lat);
   const size_t n = static_cast<size_t>(job.W) * job.H;
   double sum = 0.0;
   for (size_t k = 0; k < n; ++k)
   {
      sum += im[k];
      bgMap[k] = static_cast<float>(lat[k] + im[k]);
      if (keepImager)
         bgIm[k] = static_cast<float>(im[k]);
   }
   return sum / (job.W * job.H);
}

} // namespace imaging

} // namespace sim
