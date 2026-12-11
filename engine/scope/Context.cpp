// SPDX-License-Identifier: BSD-3-Clause
// scope::Context made and ended, and the process's default one.
#include "scope/Context.h"
#include "scope/ContextState.h"

namespace sim {
namespace scope {

Context::Context() : state_(new ContextState) {}
Context::~Context() = default;

void Context::Shutdown()
{
   state_->bgMaps.Shutdown();
#if !defined(__EMSCRIPTEN__)
   state_->dyeIndexAhead.Shutdown();
#endif
   state_->background->Shutdown();
}

Context& DefaultContext()
{
   static Context c;
   return c;
}

} // namespace scope
} // namespace sim
