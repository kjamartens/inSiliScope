# engine/photophysics: 3 photophysics: when the dyes emit -- each label's rates, the blink schedules, the kinetics history and the clock map, over the structure's dye blocks; a place's past light.
isc_engine_library(photophysics
  SOURCES
    BleachBasis.cpp
    BlinkExpectation.cpp
    LightPast.cpp
    WidefieldBleach.cpp
  WORLD_SOURCES
    clockmap.cpp
    kinetics.cpp
    schedules.cpp
  DEPS base structure catalog
)
