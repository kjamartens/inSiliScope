# Ground truth

After a **● Record**, **Save** can add the recording's settings and its ground truth (what made the frames) to the
movie, in one `.zip`. The command line writes the same files:

```bash
insiliscope_cli --settings settings.isc.json --out movie.tif --gt-out gt
```

The ground truth is computed on save, by rendering the recording again from its settings file; this starts as soon
as the Save box opens, or with the Record when your last Save included the ground truth (and the dye list as you
chose it then), so the Save box has it sooner. All photons are expected values, without noise.

## The files

| File | When | What |
|---|---|---|
| `movie.tif` | always | the frames, 16-bit (pixel size and frame interval in the header) |
| `settings.isc.json` | Settings file | reproduces the movie ([settings files](try-viewer.md)) |
| `gt/frames.csv` | Ground truth | one row per frame |
| `gt/localizations.csv` | blinking labels | blinks (and beads) with ≥ 300 photons in their core, per frame |
| `gt/fiducials.csv` | beads, no blinking label | the beads, per frame |
| `gt/dyes.csv` | Dye list (WideField) | one row per dye |
| `gt/gt_volume_<target>.tif` | continuous dyes | detected photons per voxel |
| `gt/voxelize.html` | Dye list | makes a stack at any voxel size from `dyes.csv` |
| `gt/photons.npy` (`.npz`, `.csv`) | Photon arrivals | every detected photon: time and pixel ([below](#photon-arrivals)); `photon_bins.*` instead when counted per time bin |
| `open_in_napari.py` | always | opens the recording in napari ([below](#open-it-in-napari)) |

Dye and blink positions lie on a 0.1 nm lattice (the simulation keeps each dye's position to 0.1 nm, at most 0.05 nm
per axis from where its structure puts it).

### frames.csv

| Column | Meaning |
|---|---|
| `frame` | index from 0 |
| `t_start_s`, `exposure_s` | the sample's time at the frame's start; the exposure |
| `stage_x_um`, `stage_y_um` | the field of view's centre |
| `focus_um`, `focus_world_um` | the focus as set; the focal plane above the coverslip, drift included |
| `drift_x_nm`, `drift_y_nm`, `drift_z_nm` | the sample's drift |
| `pattern_angle`, `pattern_phase` | structured illumination only |

### localizations.csv

One row per blink per frame (in frame order; a large field rendered in strips of rows lists a frame's blinks strip by
strip, so their order within a frame differs from a field rendered whole, the rows are the same). A blink is listed
when at least 300 of its photons (the Save box sets the threshold, the
cli `--gt-min`) land in the 500 × 500 nm square around it, its **core**. Counting the core rather than all photons keeps
out-of-focus blinks that spread their light too thin to see. The core is computed from the finely sampled PSF, so it
does not depend on the pixel size.

<!-- fig:gt-core -->

| Column | Meaning |
|---|---|
| `frame`, `t_s` | frame and its start time |
| `kind` | `emitter`, or `fiducial` for a bead |
| `id`, `target`, `dye`, `mode`, `state` | the dye (ids are stable across frames) and its label |
| `x [nm]`, `y [nm]` | position on the camera, from the image's top-left corner, drift included |
| `z [nm]` | height above the focal plane |
| `x/y/z_world_um` | position in the sample (z above the coverslip), without drift |
| `site_x/y/z_world_um` | the binding site; dye minus site is the linkage error |
| `on_fraction` | part of the frame the blink was on |
| `photons_detected` | photons collected |
| `intensity [photon]` | of those, the ones on the camera |
| `photons_emitted` | photons emitted |
| `offset [photon]` | other light per pixel under the blink (PSF-weighted): background, imager, continuous dyes; not other blinks (below) |
| `bg_centre_photons` | that light in the centre pixel |
| `core_photons` | photons in the 500 nm core (the threshold's number) |
| `wavelength_nm`, `excitation` | emission wavelength; excitation factor at the dye |
| `regime` | `splat`, `binned` (high density) or `bead` |
| `bead_diameter_nm` | beads only |
| `orient_polar_deg`, `orient_azimuth_deg` | the dye's dipole, if its label fixes one (not yet used by the PSF) |

Blinks that Quality left out of the image (under 100 photons at Fast, 50 at Realistic) are not listed either.

!!! note "The offset leaves out other blinks"
    `offset` and `bg_centre_photons` are the frame's light before any blink is drawn: background, imager and the
    continuous dyes. The other blinks of the same frame are not in them, not even an out-of-focus blink whose
    spread-out light lies under this one. So where blinks are dense, the movie has more light under a blink than
    `offset` says.

### dyes.csv and the density stacks

Continuous dyes (WideField, dSTORM's initial ON state, PALM's pre-state) glow throughout instead of blinking, so they
get no localization table.

- `dyes.csv` (WideField only, optional: 100-600 MB at 128 px): every dye's position, binding site, on/off times
  (`t_on_s`, `t_off_s`), current rate and photons over the recording.
- `gt_volume_<target>.tif`: the detected photons per voxel, 8-bit (photons = value × `insiliscope.scale`, Fiji's
  calibration). Voxels are 10 nm, or coarser to stay under 1 GB in all; the README says when. All targets share one
  grid, so the stacks overlay. Fiji reads the voxel size and world origin; open with **File › Import › TIFF Virtual
  Stack** to see each slice's z.

### voxelize.html

A stack from a table at any voxel size: ☰ › Tools › **Voxelize ground truth**
([online](https://kjamartens.github.io/inSiliScope/voxelize.html)), or `gt/voxelize.html` in a zip with the dye
list (works offline). Drop the zip or a table on it, then choose the positions (dyes or binding sites), the value
(detected or emitted photons, or a count), the targets (a channel each or one stack), voxel size, bit depth and file
type. It uses the same code as the density stacks.

## Photon arrivals

**Photon arrivals** (Save box at Advanced and Expert, under Ground truth; cli `--gt-photons`) adds a list of single
photons on the sensor: one row per detected photon, in time order. It is for detectors that time-stamp photons
(SPAD arrays, time-tagging cameras) and for methods that use the photon statistics.

```bash
insiliscope_cli --settings settings.isc.json --out movie.tif --gt-out gt --gt-photons "sources=dyes,beads columns=source,id,wavelength"
```

```python
import numpy
p = numpy.load("gt/photons.npy")        # or photons.npz: the same names
p["t"], p["x"], p["y"]                   # seconds, pixel column, pixel row
```

| Column | Meaning |
|---|---|
| `t` | the sample's time in seconds, as `frames.csv`'s `t_start_s` (a frame lasts its exposure; there is no gap between frames) |
| `x`, `y` | the pixel the photon lands in; (0, 0) is the image's top-left pixel |
| `x_sub`, `y_sub` | *sub-pixel position*: the landing point in pixels (an integer is a pixel's centre) |
| `source` | *source and emitter*: 0 dye, 1 bead, 2 background (flat background, free DNA-PAINT imager, fluorescent slide), 3 dark count (the `.csv` writes the names) |
| `id` | *source and emitter*: the dye's `id` as in `localizations.csv` and `dyes.csv`; 0 for light with no single emitter |
| `wavelength_nm` | *wavelength*: drawn from the source's detected spectrum (emission × dichroic × emission filter × camera QE); 0 for a dark count |

What the list is:

- **A random draw of its own.** The movie's frames show the expected light plus the camera's noise; the list draws
  photons from the same expected light: the same blinks with the same on and off times, the same dyes, drift and
  illumination pattern. It is not the movie's shot noise, so binning the list per frame and pixel gives an image like
  the movie's, not the movie's pixel values. The movie is the same with and without the list.
- **A dye emits one photon at a time.** Each dye runs through cycles of excitation (at its excitation rate *k* in the
  light it sees) and decay (its fluorescence lifetime τ, the dye field **Fluorescence lifetime**); a cycle ends in a
  detected photon with probability *p* (quantum yield × collection × light path × camera QE). So a dye's photons
  are antibunched: no two arrive closer than a cycle allows. Its mean detected rate is *p k* / (1 + *k* τ): the
  frames' rate at low power, levelling off at *p* / τ at high power. The README gives how many photons this takes
  off the frames' expected values (0.2 % at the DNA-PAINT defaults).
- **Everything else is Poisson**: beads (many dyes each), the background, the free imager, the slide and the dark
  counts arrive at random times within the frame, uniformly over their pixel.
- **Positions.** A dye's photon lands at a point drawn from its PSF at the dye's defocus in that frame (the finely
  sampled PSF, not the pixel grid), around the dye's drifted position. Photons that miss the sensor are left out.
  Every blink is in, also those the localization table and the image leave out for being dim.
- **Blinking labels at very high density** (frames drawn as a mean field, off by default) and the light of beads
  have no emitter id.

The list gets large. A photon takes 12 bytes in the `.npy` (29 with every column), about 30 in the `.csv`. The free
DNA-PAINT imager alone gives hundreds of photons per pixel per frame at the defaults, far more than the blinks:
leave **background** out unless you need it. Past the limit of 50 million photons (20 million in the browser; cli
`max=`) no list is written, the rest of the ground truth is, and the README says how many photons each source asked
for.

| Option (cli `--gt-photons "..."`) | Default | Meaning |
|---|---|---|
| `format=npy`, `npz`, `csv` | `npy` | a NumPy structured array; a NumPy archive with an array per column (lightly compressed); a table |
| `sources=dyes,beads,background,dark` | `dyes,beads,background` | the light that goes in |
| `subpixel=1` | 0 | the `x_sub`, `y_sub` columns |
| `columns=source,id,wavelength` | none | the optional columns |
| `max=<photons>` | 5e7 | the limit (with `bin-ms`: on rows, not photons) |
| `antibunch=0` | 1 | 0: dyes are Poisson sources at the frames' rate (no cycle, no saturation) |
| `bin-ms=<ms>` | 0 | more than 0: [counts per time bin](#photons-in-time-bins) instead of the list, with no limit on photons (the Save box offers 1 ms) |

### Photons in time bins

For a detector that counts photons per time bin (a SPAD array read out at 1 kHz, say) the list of single photons is
more than you need. **Count per time bin** in the Save box (cli `bin-ms=<ms>`, 1 ms in the box) writes the number of
photons in each time bin and pixel instead, in `gt/photon_bins.npy` (`.npz`, `.csv`):

```bash
insiliscope_cli --settings settings.isc.json --out movie.tif --gt-out gt --gt-photons "sources=dyes,beads bin-ms=1"
```

```python
import numpy
b = numpy.load("gt/photon_bins.npy")    # or photon_bins.npz: the same names
b["bin"], b["t"], b["x"], b["y"], b["n"]  # bin number, its start (s), pixel column, pixel row, photons counted
```

| Column | Meaning |
|---|---|
| `bin` | the bin's number: bin *k* covers the sample's time [*k* × size, (*k* + 1) × size), so bin 0 starts at time 0, not at the recording's first frame |
| `t` | the bin's start in seconds (`bin` × size) |
| `x`, `y` | the pixel, as in the list |
| `n` | the photons counted in that bin and pixel |
| `source` | *source and emitter* (a row for each source in a bin and pixel): as in the list; the other optional columns do not apply |

Only bins and pixels with at least one photon have a row, in time order (then row, column): the rest are zero. A dense
stack follows from it, for example `stack = numpy.zeros((nbins, H, W), "u4")` then
`stack[b["bin"] - b["bin"].min(), b["y"], b["x"]] = b["n"]`; mind the size, 1 ms bins of a minute of a 256 × 256 field
are 4 × 10⁹ numbers. The same seed gives the same photons whatever the bin size, so a coarser bin is the sum of finer
ones. A bin may cross a frame's edge (frames lie end to end). The bin size has no effect on the movie.

**No limit on photons.** The photons are counted as each frame makes them and then let go, so what is held is the
rows. `max` is then the limit on rows (default 50 million, 20 million in the browser; a row is 24 bytes while held),
not on photons: a recording of billions of photons is fine as long as the bins and pixels with a photon stay under it.
Past it no file is written and the README says so. Light that fills every pixel (the background, the free DNA-PAINT
imager) makes a row per pixel and bin: use larger bins or leave it out.

Not in the list: the transmitted lamp's light, pulsed excitation (the lasers are continuous, so there is no
micro-time relative to a pulse), afterpulsing, dead time and crosstalk of a real photon-counting sensor.

A multi-D Record's Save has the same two boxes: its ground truth lists the frames in the order taken (`index.csv`'s
*frame taken* says which position, z and channel each is).

## Open it in napari

Install `pip install "napari[all]" tifffile`, then **drop `open_in_napari.py` on napari's window**: it opens the
folder it lies in, or the newest recording zip beside it. Or:

```bash
python open_in_napari.py insiliscope_live_128x128x10.zip
```

Everything is placed in world µm:

- **movie**: the frames at the stage position, auto-contrasted.
- **gt_volume_…**: the density stacks; the z slider steps through them (the height is shown in the corner).
- **localizations …**: a layer per label at its frame; "…, all frames" (hidden) shows them all at once in 3D. Size
  (nm), symbol and colour apply to the whole layer when no point is selected.
- **beads**: `fiducials.csv`, per frame.

A recording without density stacks has no z axis. A voxelize `.tif` opens too, a layer per channel.
