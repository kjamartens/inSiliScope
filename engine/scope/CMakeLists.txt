# engine/scope: the orchestrator: a spec and its options, the setup, the movie, live imaging, strips, the memory estimate and budget, the render presets.
isc_engine_library(scope
  SOURCES
    BrightfieldLive.cpp
    BrightfieldMovie.cpp
    BrightfieldRender.cpp
    Cache.cpp
    Context.cpp
    GeometryJson.cpp
    LightHistoryBuild.cpp
    LiveScope.cpp
    MemoryBudget.cpp
    MemoryEstimate.cpp
    MovieImager.cpp
    Options.cpp
    Prefetch.cpp
    ScopeMovie.cpp
    Setup.cpp
    SpecCamera.cpp
    SpecLabels.cpp
    SpecLight.cpp
    SpecPsf.cpp
    SpecTestTarget.cpp
    Strips.cpp
  DEPS base motion imaging detector catalog lightfield structure photophysics world_abi sample photons fieldprop gpu outputs
)
