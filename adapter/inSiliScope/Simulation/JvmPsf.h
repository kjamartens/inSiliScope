// SPDX-License-Identifier: BSD-3-Clause
// The JVM backend of the PSF kernels (JvmPsf.cpp): one kernel stack of a RichardsWolf / GibsonLanni request, computed by
// PSFGenerator in the embedded JVM. Windows only.
#pragma once

#include "imaging/PsfTypes.h"

#include <functional>
#include <string>

namespace sim {

#ifdef _WIN32
bool ComputePsfKernelCacheJvm(const PsfGeneratorRequest& req, PsfKernelCache& outCache, std::string& outError,
                              const std::function<void(const std::string&)>& logCallback);
#endif

} // namespace sim
