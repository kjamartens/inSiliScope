# Test specimen

The **test specimen** is an 18 × 18 mm chrome-on-glass test target. It is modelled on the Thorlabs
[R1L1S1P](https://www.thorlabs.com/item/R1L1S1P) combined resolution and distortion target, and it can be switched to
the negative (R1L1S1N). A **test zone** of sub-micron chrome targets sits next to the classic patterns. Use it to check
magnification, distortion, resolution, the PSF in 3D, the focus and the linearity of the camera, all on one sample.

Every pattern carries a small chrome label, set in the same stroke font: the slide's title, the name of each pattern and
the number on each item.

Mount it with the viewer's **Specimen** select (**Test specimen**), Micro-Manager's `SampleHolder` (`TestTarget`) or the
CLI's `--specimen TestTarget` (4). It has two settings:

| Setting | Default | What it does |
|---|---|---|
| Polarity (`tt-polarity`, `Polarity`) | Positive | **Positive**: chrome patterns on clear glass (R1L1S1P). **Negative**: the chrome layer inverted, clear patterns in a chrome field (R1L1S1N). The test zone's 3D items stay chrome in both. |
| Site spacing (`tt-site-spacing-nm`, `SiteSpacingNm`) | 20 nm | The distance between the single-molecule sites on the chrome (see below). |

## The layout

The slide's world coordinates are in µm, with (0, 0) at the centre of USAF group 7.

- **Test zone**: a framed column on the left, nine framed blocks, each with its name below it. Every item in it is chrome:
  it is dark in BrightField and it fluoresces. Each block holds five copies of its targets side by side, 0.62 mm apart,
  each in a frame of its own; within a frame the targets repeat in a grid (spheres in 5 rows, gratings in 7, stairs in
  9, intensity steps and nano stars 9 × 9, ring matrices, flat fields and wedges 3 × 3, point grids 3 in a row). The
  grid's middle copy carries the labels; the spheres' sizes and the gratings' pitches are written in every row. The
  block's place (`isc_testtarget_place`) is the middle frame's middle copy.
  1. **Hollow spheres**, 10, 20, 50, 100, 200 and 500 nm, and 1, 2, 5 and 10 µm across. Each is a 5 nm thin shell,
     resting on the glass, three copies of each size, with its size written below.
  2. **Line gratings** with a pitch of 10, 20, 30, 40, 50, 60, 70, 80, 100, 120, 150, 200, 250, 300, 400, 600 and
     1000 nm. Each pitch has 10 horizontal lines above 10 vertical lines. The lines are 5 nm wide and 10 µm long, with
     the pitch written below each pair.
  3. **Crossing stairs**, after the Argo-SIM v2. These are two rows of 11 hollow tubes, 0.3 µm wide and 1.6 µm long.
     One row climbs while the other descends, in steps of 1, 0.5, 0.25 or 0.125 µm, with four pillars around each set.
  4. **Intensity steps**, the Argo-SIM's 2 × 16 gradation. Each bar is 15 × 0.7 µm at a level of 1/16 to 16/16, and
     the two columns run in opposite directions. In fluorescence the level scales the dye density; in BrightField it
     scales the chrome's cover.
  5. **Ring matrix**, the Argo-SIM's 3D matrix of rings. It has 9 × 9 × 9 rings, 1 µm across and 5 µm apart, from 1 to
     41 µm above the glass.
  6. **Flat field**, a 100 × 100 µm chrome square.
  7. **Point grid**, 20 nm chrome dots on a 2 µm grid over 100 × 100 µm.
  8. **Wedge**, a plane over 100 × 100 µm that rises from the glass to 10 µm.
  9. **Nano sector star**, 36 bars out to a radius of 5 µm.
- **Grids** of 100, 50 and 10 µm pitch.
- **USAF 1951** groups 2 to 9, with the group and element numbers. Groups 8 and 9 sit to the right of group 7, their
  tops level with it; group 9 element 6 has bars 0.28 µm wide.
- **Sector star**: 36 bars, a 10 µm centre circle and circles at radii of 50 to 500 µm.
- **Concentric circles** at radii of 0.1 to 1 mm, numbered.
- **Ronchi rulings** of 30 to 150 lp/mm in 13 cells, each 1.2 × 2 mm.

Where Thorlabs and Argolight give no size, the size is an *estimate* taken from their images.

<!-- fig:tt-layout -->

## BrightField

The chrome is opaque. Its amplitude transmission is 10^-1.5, that is OD 3 in intensity (*estimate*). It is placed in
the slices of the BrightField model at the height where it is. A 3D item, such as a sphere, a stair or a ring, is dark
where its wall crosses each slice. The model samples at most 24 slices over the tallest chrome in view.

## Fluorescence

The chrome fluoresces in every channel. Each of TetraSpeck's four components (as in the slide's **Mix**) sits on its
surface as equivalent dyes. Their densities are solved once so that the photons a large in-focus chrome area sends to the sensor equal the
camera's full scale at **1.1 kW/cm²** under each of the four slide light presets (`Slide-405`, `Slide-488`,
`Slide-561` and `Slide-640`), with that preset's filters, the default camera's gain and offset, a 50 ms exposure and
100 nm pixels. The camera detects those photons with its quantum efficiency at the preset's colours (83 %, 93 %,
96 % and 91 % for the default camera), so at 1 kW/cm² such an area is at 75 %, 84 %, 87 % and 82 % of the camera's
range and it saturates at 1.3, 1.2, 1.15 and 1.2 kW/cm² (since 2026-12-18; before, the densities included the QE
and every preset saturated at 1.1 kW/cm²). With another exposure, pixel size or camera it saturates at another
power.

The chrome neither blinks nor bleaches. Its image is computed as a WideField label's is, by the mean-field model:
every height through the PSF at its own defocus, under the shape of the excitation. Under a structured pattern that
steps from frame to frame (SIM), each frame takes its pattern state's light: one image per state.

## Single molecules

Label the specimen's one target, **Chrome** (`tt-dye`, Micro-Manager `TestTarget.Chrome_Label`), and the chrome
carries single-molecule sites instead of its ensemble fluorescence. The sites are spaced `tt-site-spacing-nm` apart on
the chrome. Lines thinner than that spacing get sites along their centre line, and the 3D items get sites on their
surfaces. The sites blink in the label's mode.

In DNA-PAINT the free imager gives **no background**, by the user's choice of perfect conditions. The default imager
concentration is 0.1 nM (*estimate*), which keeps a large chrome area sparse.

## Limits

- Under the CSLM pinhole the chrome's image is made with the PSF alone, not the pinhole's kernel.

- The chrome ignores sample drift.
- Positions of the patterns on the real target that are not listed by Thorlabs are taken from the product photo.
- Lines much thinner than the model's grid (the gratings' 5 nm lines; about 100 nm in BrightField, 50 nm in
  fluorescence) are sampled by their area in each grid cell. A pitch that is not a whole number of cells then shows a
  false moiré (BrightField at 250 nm pitch: about 5 lines for 10). Pitches of 400 nm and up are whole numbers of cells
  at the default 100 nm pixel.
