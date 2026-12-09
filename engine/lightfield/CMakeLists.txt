# engine/lightfield: 1 the light field: the excitation (beams, patterns, BFP light maps, the scanned spot), the lamp and legacy fields.
isc_engine_library(lightfield
  SOURCES
    BfpExpr.cpp
    BfpField.cpp
    BfpMaps.cpp
    Excitation.cpp
    Illumination.cpp
    LegacyField.cpp
    ScanSpot.cpp
    SimPattern.cpp
  DEPS base
)
