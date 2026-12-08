# engine/structure: 2 structure: the world model's geometry (cells, microtubules, pores, lamina, nanorulers, the test
# specimen, beads), its dyes and the block walk; and what the sample hands the renderers (BlinkEvent.h).
isc_engine_library(structure
  WORLD_SOURCES
    beads.cpp
    blockstore.cpp
    cell_cytoplasm.cpp
    cell_lamina.cpp
    cell_microtubules.cpp
    cell_outline.cpp
    cell_packing.cpp
    cell_pores.cpp
    clockmap.cpp
    dyes.cpp
    origami.cpp
    params.cpp
    testtarget.cpp
    world.cpp
  DEPS base
)
