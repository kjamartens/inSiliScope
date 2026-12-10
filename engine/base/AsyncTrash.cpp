// SPDX-License-Identifier: BSD-3-Clause
// The background free thread (AsyncTrash.h).

#include "base/AsyncTrash.h"

#include <deque>
#include <mutex>
#if !defined(__EMSCRIPTEN__)
#include <condition_variable>
#include <thread>
#endif
#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace sim {

void BackgroundPriority()
{
#if defined(_WIN32)
   SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_BELOW_NORMAL);
#endif
}

struct AsyncTrash::Impl
{
   void Put(std::shared_ptr<void> v)
   {
#if !defined(__EMSCRIPTEN__)
      std::lock_guard<std::mutex> g(m_);
      if (!stop_)
      {
         if (!thread_.joinable())
            thread_ = std::thread([this] {
               BackgroundPriority();
               Run();
            });
         q_.push_back(std::move(v));
         cv_.notify_one();
         return;
      }
#endif
      v.reset();
   }
   void Enable()
   {
#if !defined(__EMSCRIPTEN__)
      std::lock_guard<std::mutex> g(m_);
      stop_ = false;
#endif
   }
   void Stop()
   {
#if !defined(__EMSCRIPTEN__)
      {
         std::lock_guard<std::mutex> g(m_);
         stop_ = true;
      }
      cv_.notify_all();
      if (thread_.joinable())
         thread_.join();
#endif
   }

#if !defined(__EMSCRIPTEN__)
   void Run()
   {
      std::unique_lock<std::mutex> g(m_);
      for (;;)
      {
         cv_.wait(g, [&] { return stop_ || !q_.empty(); });
         if (q_.empty())
            return;   // (stopped, and nothing left)
         std::shared_ptr<void> v = std::move(q_.front());
         q_.pop_front();
         g.unlock();
         v.reset();
         g.lock();
      }
   }
   std::mutex m_;
   std::condition_variable cv_;
   std::deque<std::shared_ptr<void>> q_;
   std::thread thread_;
   bool stop_ = true;   // (until a live scene enables it)
#endif
};

AsyncTrash::AsyncTrash() : impl_(new Impl) {}
AsyncTrash::~AsyncTrash() { delete impl_; }
AsyncTrash& AsyncTrash::Get()
{
   static AsyncTrash* t = new AsyncTrash;   // (never destroyed: its thread is joined by the shutdown)
   return *t;
}
void AsyncTrash::Put(std::shared_ptr<void> v) { impl_->Put(std::move(v)); }
void AsyncTrash::Enable() { impl_->Enable(); }
void AsyncTrash::Stop() { impl_->Stop(); }

} // namespace sim
