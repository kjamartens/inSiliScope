# engine/scope: the orchestrator: the frame parameters, the memory budget and render presets (the movie follows in phase 5).
isc_engine_library(scope
  SOURCES
    MemoryBudget.cpp
  DEPS base motion imaging detector
)
