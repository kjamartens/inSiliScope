# The engine's libraries from Python or C

inSiliScope's engine is a chain of libraries (the [code map](code-map.md)). Four of them can be used on their own,
without the microscope around them: each has a small C interface and builds as a shared library that Python (ctypes),
MATLAB (`loadlibrary`) or a C program can load.

| Shared library | What it gives | Header | Example |
|---|---|---|---|
| `insiliscope_lightfield` | the excitation in the sample: an epi, HILO or TIRF beam, a SIM pattern; at points or as a section | `engine/lightfield/include/insiliscope/lightfield.h` | `examples/python/excitation_section.py` |
| `insiliscope_world` | the sample: cells, microtubules, pores, nanorulers; where the dyes are and when they blink, from a dose of light | `engine/world_abi/include/insiliscope/insiliscope.h` | `examples/python/dye_sites.py`, `blink_events.py` |
| `insiliscope_imaging` | the point spread function as a z stack (Gibson-Lanni with Zernike aberrations, optional double helix) | `engine/imaging/include/insiliscope/imaging.h` | `examples/python/psf_stack.py` |
| `insiliscope_detector` | a camera: a frame in ADU from the photons at its sensor (sCMOS or EMCCD) | `engine/detector/include/insiliscope/detector.h` | `examples/python/noisy_frame.py` |

The whole microscope (a movie from settings) is not one of these: use `insiliscope_cli`, the viewer or Micro-Manager.

## Build

The libraries are CMake targets of the main build (not part of a release yet):

```
cmake -S . -B build/native -DCMAKE_BUILD_TYPE=Release
cmake --build build/native --target insiliscope_lightfield insiliscope_world insiliscope_imaging insiliscope_detector
```

On Windows (`cmake --preset msvc`) they are `build/msvc/engine/<folder>/Release/insiliscope_<name>.dll`, on Linux
`build/native/engine/<folder>/libinsiliscope_<name>.so`. Each stands alone: it needs no other inSiliScope file.
They are BSD-3-Clause; none contains the GPL PSFGenerator models.

## How the interfaces work

All four follow one style, described at the top of each header:

- An opaque handle (`isc_lightfield_new` ... `isc_lightfield_free`).
- Settings by name and number: `isc_lightfield_set(light, "bfp", 1.03)`. The names and the engine's defaults are
  listed in the header. An unknown name or a value out of range returns -1, and `..._error` gives the reason.
- Results into buffers the caller owns; where the size is not known beforehand, a first call returns it.
- Units: um in the sample (z above the coverslip), nm for wavelengths and pixels, seconds.
- Every answer is a function of the settings (and the seed): the same call gives the same numbers.

## Examples

Each example is a short script that takes the library's path, prints what it finds and checks it:

```
python examples/python/excitation_section.py build/msvc/engine/lightfield/Release/insiliscope_lightfield.dll
```

- **`excitation_section.py`**: an epi beam; a TIRF beam and its decay depth; a 2D SIM pattern, whose fringe period
  it measures from an x-y section.
- **`dye_sites.py`**: the dyes of a nanoruler sample in a window; the same window gives the same dyes, a part of it
  the same dyes as the whole; the rulers' spots are 80 nm apart.
- **`blink_events.py`**: dSTORM blinks from a dose of light. Half the light gives the same blinks at twice the
  times; light on part of the field leaves the dyes in the dark frozen.
- **`psf_stack.py`**: an unaberrated stack (each plane sums to 1; 243 nm wide at focus for 660 nm and NA 1.4) and
  one with astigmatism.
- **`noisy_frame.py`**: a flat field's mean and variance on an sCMOS, the detector alone on photons that already
  arrived, a light with its own quantum efficiency, an EMCCD's excess noise.

They need Python 3 with NumPy. With both present they also run as tests: `ctest -R example_`.
