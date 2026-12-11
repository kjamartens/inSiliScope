// SPDX-License-Identifier: BSD-3-Clause
// The engine's state that outlives a movie, as one object (scope::Context): the caches, worker threads and switches
// the movies of one host share. A process has one default context, which today's entry points use.
// (2026-12-11, engine libraries phase 5b; before, each cache was a process-wide object of its own.)
#pragma once

#include <memory>

namespace sim {
namespace scope {

struct ContextState;   // scope/ContextState.h: for the orchestrator's own files

class Context
{
public:
   Context();
   ~Context();
   Context(const Context&) = delete;
   Context& operator=(const Context&) = delete;
   ContextState& State() { return *state_; }

private:
   std::unique_ptr<ContextState> state_;
};

// The process's context: made at its first use, ended with the process.
Context& DefaultContext();

} // namespace scope
} // namespace sim
