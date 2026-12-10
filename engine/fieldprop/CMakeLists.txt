# engine/fieldprop: component 4b: the transmitted light propagated through the sample's index volume (multislice), an exit field per condenser source.
isc_engine_library(fieldprop
  SOURCES
    Multislice.cpp
  DEPS base lightfield sample
)
