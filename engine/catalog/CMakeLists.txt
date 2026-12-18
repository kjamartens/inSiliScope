# engine/catalog: shared data: spectra, and the generated catalog of dyes, filters, light presets, cameras, specimens and beads.
isc_engine_library(catalog
  SOURCES
    Catalog.cpp
    SlideDyes.cpp
    Spectra.cpp
  DEPS base
)
