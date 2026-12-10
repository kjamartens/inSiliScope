// SPDX-License-Identifier: BSD-3-Clause
// The movie cache's one instance of the process and its world's configuration.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/Cache.h"

namespace sim {

MovieCache& SharedMovieCache()
{
   static MovieCache c;
   return c;
}

// Configures the shared source; bumps the versions when the world (and for
// dyeVersion the labels) change.
bool ConfigureShared(MovieCache& c, const SampleSettings& cf, std::string& err)
{
   if (!c.haveWorld || !c.world.SameWorld(cf))
      ++c.version;
   if (!c.haveWorld || !c.world.SameWorld(cf) || !c.world.SameLabels(cf))
      ++c.dyeVersion;
   c.world = cf;
   c.haveWorld = true;
   if (!c.source.Configure(cf, err))
   {
      c.haveWorld = false;
      return false;
   }
   return true;
}

} // namespace sim
