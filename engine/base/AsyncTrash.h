// SPDX-License-Identifier: BSD-3-Clause
// Frees large objects on a background thread of its own, below the live threads' priority.

#pragma once

#include <memory>

namespace sim {

// The calling thread below the live ones (a basis made ahead, the trash). Windows; elsewhere nothing.
void BackgroundPriority();

// Frees on a thread of its own what the live scenes drop: a basis' plane spectra (releasing them took the live
// thread 0.23 s, 2026-10-29: 1480 of ~1.6 MB) and a basis made ahead once taken (its copy of the scene, 40-50 ms).
// Stop() joins the thread, and Put frees on the caller from then on (a static destructor at unload must start no
// thread) until Enable(). Serial in WASM (Put frees at once).
class AsyncTrash
{
public:
   AsyncTrash();
   ~AsyncTrash();
   AsyncTrash(const AsyncTrash&) = delete;
   AsyncTrash& operator=(const AsyncTrash&) = delete;
   void Put(std::shared_ptr<void> v);
   void Enable();
   void Stop();

private:
   struct Impl;
   Impl* impl_;
};

} // namespace sim
