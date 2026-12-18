# Dyes and light path

Since issue 16 every structure carries a **label**: a dye of the library in one of four modes, imaged through a light
path of lasers, a dichroic, an emission filter and the camera's QE curve. What a dye emits, at which wavelength (and so
with which PSF), and how fast it switches all follow from the dye's data and the light path; nothing is a free
"photons per second" number any more. Only the microtubules carry a label today. The switching models themselves are on
[Photophysics](photophysics.md).

## The dye library

`data/dyes/library.json` holds the dyes and fluorescent proteins: AF647, AF532, Cy5, ATTO 655, ATTO 542, mEos3.2,
Dendra2, PAmCherry2, mEGFP, mScarlet, DAPI, Hoechst 33342 and a `Custom` dye with Gaussian spectra. Spectra, extinction
coefficients and quantum yields come from FPbase [[lambert2019](../references.md#lambert2019)] (CC BY-SA 4.0); per-mode
kinetics come from the literature named in each entry (dSTORM from [[dempsey2011](../references.md#dempsey2011)],
DNA-PAINT from [[jungmann2010](../references.md#jungmann2010), [schnitzbauer2017](../references.md#schnitzbauer2017)],
PALM photoactivation efficiencies from [[durisic2014](../references.md#durisic2014)], primed conversion from
[[dempsey2015](../references.md#dempsey2015), [turkowyd2017](../references.md#turkowyd2017)]). Values without a
measurement behind them are marked *estimate* in the data. [References](../references.md) lists every source.

A dye has a default mode and a block per mode it supports. The **fluorescent fraction** (e.g. the share of a PALM
protein that ever photoactivates) thins the labelled sites with its own address-based draw, nested in the labelled set.

Three **dye slots** (`dye1..3.source`, MM `Fluorophores.Dye{1,2,3}_Source`) hold edited copies of library dyes; a structure
can use a slot (`mt-dye=Dye1`). Any dye field can be overridden per structure (`mt-dye.on-sec=0.03`) or per slot
(`dye1.qy=0.5`). Micro-Manager shows the slots as `Fluorophores.Dye<N>_*` (Expert), loaded from the library when their
source changes and editable after; a structure there takes a slot (`CellField.Microtubules_Label = Dye1`) instead of
per-structure overrides.

## Label modes

| Mode | Emitters | Rendered as |
|---|---|---|
| dSTORM | an initial ON phase (all dyes on, Exp(`initial-on-sec`)), then blinks until bleached | blinks; the initial ON as a continuous population |
| PALM | optional pre-converted state (e.g. mEos3.2 green) until activation, then blinks | blinks; the pre state as a continuous population |
| DNA-PAINT | persistent binding sites: imager binds at \(k_{on} c\), never bleaches (\(k_{on}\) and the bound time are the target's: [photophysics](photophysics.md#dna-paint)) | blinks, plus the free imager's background |
| WideField | every dye emits from \(t=0\) and bleaches by its photon budget | a continuous population |

Changing the mode sets the labelled share of the binding sites to the mode's suggestion (DNA-PAINT 70 %, dSTORM 3 %,
PALM 25 %, WideField 70 %; *estimates* of typical densities), as the viewer does.

The four modes on one field:

<!-- fig:light-modes -->

## Excitation, emission and detection

For each dye state (main, or a PALM pre state) and the light path:

\[ k_{exc} = \sum_{\text{lasers}} \sigma(\lambda)\; \Phi(\lambda)\;\bigl(1 - T_{D}(\lambda)\bigr), \qquad
   \sigma(\lambda) = \frac{\ln 10\;10^{3}\,\varepsilon\,E(\lambda)}{N_A} \]

with \(\varepsilon\) the extinction coefficient, \(E\) the normalised excitation spectrum, \(\Phi\) the laser's photon
flux (from its intensity in kW/cm\(^2\)) and \(T_D\) the dichroic's transmission (a long-pass reflects the laser onto
the sample). \(\sigma\) is the Beer-Lambert cross-section: \(10^{-\varepsilon c l} = e^{-\sigma n l}\) with
\(n = 10^{-3} c N_A\) molecules per cm\(^3\) for \(c\) in mol/L. The emission rate is \(k_{em} = \mathrm{QY}\,k_{exc}\).
The detected fraction of the emission spectrum \(S\) is

\[ F = \frac{\sum S\,T_D\,T_F\,\mathrm{QE}}{\sum S}, \]

through the dichroic, the emission filter \(T_F\) and the camera's QE curve. It is the product of two parts: the
fraction that reaches the sensor, \(F_s = \sum S\,T_D\,T_F / \sum S\), and the dye's quantum efficiency on this
camera, \(q = F / F_s\) (the QE curve weighted by the light that arrives). The photons per second at the sensor
while emitting are \(k_{em}\,\eta\,F_s\) and the detected electrons \(k_{em}\,\eta\,F\), with the objective's collection efficiency
\(\eta = \tfrac12\bigl(1 - \sqrt{1 - (\mathrm{NA}/n)^2}\bigr)\), the share of isotropic emission inside the objective's
cone (\(\sin\theta = \mathrm{NA}/n\)). The PSF of each state is computed at the detected-spectrum-weighted wavelength,
rounded to 2 nm (one kernel per distinct wavelength). MM shows the microtubules' main state as read-only properties: `Fluorophores.Microtubules_DetectedPct` (\(100F\), *without* \(\eta\)),
`EffectiveEmissionNm` and `PhotonsPerSecOn` (\(k_{em}\eta F\)).

The four typical labels through their light presets, as a movie resolves them:

<!-- fig:light-spectra -->

Image formation hands the camera photons at the sensor; the camera detects each source's with that source's \(q\)
(a binomial draw per pixel, [Camera](camera.md#noise-chain); until 2026-12-18 the QE was folded into the light and
the noise chain ran at QE 1: the same frames in the mean). The flat `background-per-sec` is detected with the QE at
the filter's centre, BrightField's lamp with the curve's QE at its wavelength.

**Activation and switching rates** follow the lasers too: dSTORM switches on at \(1/\tau_{off} + a_{405} I_{405}\), and
its ON, spontaneous-dark and initial-ON times scale as \(k_{exc,ref}/k_{exc}\), so the photons per blink and the duty
cycle stay as measured at Dempsey et al.'s intensities (488 nm 1.2, 561 nm 2.2, 647 nm 0.8 kW/cm\(^2\))
[[dempsey2011](../references.md#dempsey2011)] (\(a_{405}\) set from the 405 nm sensitivity grades of its Table 2). PALM
activates at the spontaneous rate plus \(a_{405} I_{405}\) plus, for primed conversion, a term in the product of the
470-510 nm and 690-780 nm intensities [[dempsey2015](../references.md#dempsey2015),
[turkowyd2017](../references.md#turkowyd2017)] (the PALM rate coefficients are *estimates*). DNA-PAINT blinks at
\(k_{on} c\) [[jungmann2010](../references.md#jungmann2010)] (\(k_{on}\) of the order of \(10^6\) /M/s, an *estimate*),
with \(c\) the imager concentration (`mt-imager-nm`, MM `CellField.Microtubules_ImagerNanoMol`).

**Fluorescence lifetime and single photons.** The frames use the rates above: a dye's light grows in proportion to the
laser power, without limit. The ground truth's [photon arrivals](../ground-truth.md#photon-arrivals) look at one dye
at a time and so at its cycle: after an excitation the dye stays excited for its fluorescence lifetime \(\tau\) on
average (exponential) before it can be excited again, and it emits at most one photon per cycle. With \(p = \eta F_s\,
\mathrm{QY}\) the chance that a cycle ends in a photon at the sensor, the gap between two such photons is the sum of
\(n\) cycles, \(n\) geometric with mean \(1/p\), each an exponential wait for the excitation (mean \(1/k_{exc}\)) plus
an exponential decay (mean \(\tau\)). The rate at the sensor is then

\[ \frac{p\,k_{exc}}{1 + k_{exc}\,\tau}, \]

the frames' rate at low power and \(p/\tau\) at saturation, and no two photons of one dye arrive closer than a cycle
allows (antibunching). At the default DNA-PAINT light \(k_{exc}\tau \approx 0.002\). Lifetimes are FPbase's where it
has them [[lambert2019](../references.md#lambert2019)] (Alexa Fluor 647 1.0 ns, ATTO 655 1.8 ns, mScarlet 3.9 ns);
Cy5 (1.0 ns), Cy3B (2.8 ns) and mEGFP (2.6 ns) are *estimates* and every other dye takes 2.5 ns (*estimate*); the dye
field **Fluorescence lifetime** sets it. Triplet and other short dark states are not modelled.

## Light-path presets

`data/dyes/light_path.json` defines the lasers (405, 488, 561, 640, 730 nm and a custom line), dichroics, emission
filters and presets: `dSTORM-640/561/488` (Dempsey's conditions [[dempsey2011](../references.md#dempsey2011)]),
`PAINT-640/561/488`, `PALM-561`, `PALM-primed`, `WF-405/488/561/640`, and the samples' own: `Beads-561` (the bead
sample) and `Slide-405/488/561/640` (the [fluorescent slide](../samples/slide.md): a line at 0.02 kW/cm² with the WF
preset's filters). Intensities without a source are *estimates*.
Every dye mode names its preset. `light-preset=auto` (the default, cli/viewer; MM `Lasers.Preset` `Auto`) combines
the presets of the labelled targets of the mounted sample: each laser at its largest power among them, the dichroic and
filter where they all agree, else a multi-band set (Chroma ZT405/488/561/640rpc dichroic and ZET405/488/561/640m
emission filter, FPbase curves [[lambert2019](../references.md#lambert2019)]), so one image shows every target with
its real cross-talk. A dye or mode change re-applies it (viewer, MM). With one labelled target that is its own preset,
e.g. `PAINT-640` (640 nm at 1 kW/cm\(^2\), an *estimate*; LP650, 676/37) for the microtubules' ATTO 655 DNA-PAINT
label alone. The default cell field labels two targets: the microtubules (ATTO 655, `PAINT-640`) and the nuclear
pores (Cy3B, `PAINT-561`), so 561 and 640 nm through the multi-band set. Camera presets
(`cameras.json`: Kinetix22, iXon Ultra 897, ...) set the noise values and the QE curve.

## Excitation (laser clean-up) filters

An excitation filter sits between the lasers and the dichroic (`ex-filter`, MM `ExcitationFilter` wheel or the
`FilterCube`). Each laser line's intensity is multiplied by the filter's transmission at that line, so a 640 nm
clean-up blocks the 561 nm line, as on a real scope. The library has `None` (the default, and every preset's),
ideal laser-line band passes of +/- 5 nm (`BP405-10`, `BP488-10`, `BP561-10`, `BP640-10`), an ideal quad (`Quad`),
measured curves from FPbase [[lambert2019](../references.md#lambert2019)] of Chroma ZET405/20x, ZET488/10x,
ZET561/10x, ZET642/20x and the quad ZET405/488/561/640xv2, and Semrock FF01-405/10, FF01-488/10, FF01-561/14 and
FF01-640/14, and a `Custom` band pass (`ex-lo-nm`, `ex-hi-nm`). Semrock's MaxDiode/MaxLine clean-ups (LD01-405/10,
LL02-561, ...) have no FPbase curve; the FF01 band passes stand in for them.

## Which light: the shutters

The lasers (epi) and the transmitted lamp each have a shutter: `light-epi` and `light-trans` (1 open, 0 closed;
`-1`, the default, follows `modality`: Fluorescence opens the lasers, BrightField the lamp). In Micro-Manager they
are the `Lasers` and `TransmittedLamp` shutter devices. Lasers alone give the fluorescence image, the lamp alone the
BrightField image. **Both open** add up on one camera: the fluorescence photons plus the lamp's photons times the
camera's QE at the lamp wavelength, then one noise chain (so the lamp's shot noise sits on the fluorescence, as it
would on a real scope). **None open** gives dark frames: offset, read noise and dark current only.

<!-- fig:light-shutters -->

## Illumination geometry

One number moves the laser spot across the objective's back focal plane (`illum-bfp`, MM `Lasers.BfpPosition`, the
shipped configs' `Illumination` group: Epi / HILO / TIRF): 0 is the centre (**epi**: the beam goes straight up), 1 the
critical angle, between them **HILO** (a highly inclined sheet, [[tokunaga2008](../references.md#tokunaga2008)]) and
above it **TIRF** (an evanescent layer over the coverslip,
[[axelrod1981](../references.md#axelrod1981)], [[axelrod2001](../references.md#axelrod2001)]), up to the pupil edge
NA / n of the medium (1.047 for the 1.40 objective in water, n = `bf-n-medium`, MM `SampleHolder.MediumIndex`, 1.337);
beyond it no light reaches the sample (MM `Lasers.IlluminationRegime` reads `Clipped`). The position is linear in the
BFP radius, so 0.5 is half-way to the critical angle.

The beam's cross-section is `illum-profile` (Flat, Gaussian, the default, or FlatTop: a disc with a soft edge) with
`illum-fwhm` (% of the FOV's longer side -- its width when square --, default 100: the default Gaussian gives the middle of each edge half the centre's
light and the corners a quarter). Each dye is excited by the laser power times a factor at its place:

- epi: the profile, the same at every height;
- HILO: the profile tilted into a sheet through the focal plane, about W / (tan θ<sub>s</sub> cos θ<sub>i</sub>)
  thick on the axis (W the beam's FWHM; at 0.95 about 0.6 W: 15 µm for the default beam over a 25.6 µm field, so
  narrow the beam, `illum-fwhm`, for a thin sheet; MM `Lasers.IlluminationDepthNm`), dyes above or below it unlit;
- TIRF: the profile at the coverslip times \(e^{-z/d}\), \(d = \lambda / (4\pi n \sqrt{u^2-1})\) (about 150 nm
  at 1.03 and 640 nm), with the interface's field enhancement (up to ~4x near the critical angle).

The factor changes the photons, and through the local light the kinetics: dSTORM switching, PALM activation and
bleaching run at the local excitation, each dye at the dose its own place and height has had
([Illumination history](photophysics.md#illumination-history-micro-manager-adapter); a cli or viewer movie's past is
`start-sec` at its own light), so a TIRF field bleaches its bottom layer and leaves the dyes higher up fresh.
The DNA-PAINT light presets set HILO (0.95), the nanorulers TIRF (1.03), the other presets epi (all *estimates*); with
several labelled targets (`light-preset` auto) the position their presets agree on, else epi.
Supercritical-angle emission and the beam's angular spread in the BFP are not modelled. The physics in full:
`spec/ALGORITHM.md`, "Excitation geometry".

The excitation factor a movie applies, in a section through the axis and on the axis:

<!-- fig:light-geometry -->

What it does to a frame, with the free DNA-PAINT imager's background:

<!-- fig:light-geometry-images -->

## Structured illumination (SIM)

The light can also be several coherent **beams**, each a spot in the objective's back focal plane, interfering in the
sample to a fringe pattern that steps with the frame (`sim-type`, MM `Lasers.Pattern`; the physics in full:
`spec/ALGORITHM.md`, "Structured illumination"):

| type | beams | frames per cycle | after |
|---|---|---|---|
| `SIM2D` | two at ±r | 3 phases × 3 orientations (60° apart) | [[gustafsson2000](../references.md#gustafsson2000)] |
| `SIM3D` | two at ±r and the centre | 5 phases × 3 orientations | [[gustafsson2008](../references.md#gustafsson2008)] |
| `LatticeSIM2D` | ±x and ±y | 9 phases, one orientation | a four-beam lattice |
| `LatticeSIM3D` | ±x, ±y and the centre | 13 phases (the x and y pairs stepping 2 : 3) | the five-beam lattice of Zeiss's Lattice SIM |
| `Custom` | the beam matrix alone | `sim-phases` × `sim-angles` | |

<figure markdown="span" class="isc-fig">
<iframe src="../../../illumination.html" title="Illumination preview" loading="lazy" style="width:100%;height:470px;border:0"></iframe>
<figcaption markdown="span">The light entering the objective's back focal plane and the pattern it makes, from the viewer's engine (the same panels as the viewer's Microscope view: **Back focal plane (BFP)** and **Illumination profile**): pick a pattern type, the BFP position, the polarization and the beam width, step through the frame program and move the section's height. From above: the pupil, each beam's spot ringed with its polarization (a bar for linear, a circular arrow for circular; evanescent beams in blue); from below: the excitation on a plane at the chosen height (the focus to start); from the side: an x-z section through the axis, the section's height dashed.</figcaption>
</figure>

The beams sit at radius r = `illum-bfp` in the pupil: the BFP slider is the beams' radius, so past 1 the beams are
evanescent and the pattern is **TIRF-SIM** [[kner2009](../references.md#kner2009)]; a type pick sets it to the type's
default (2D 0.95, 3D and the lattices 0.9; *estimates*). Two beams at ±u make a fringe of period λ / (2 n u) in the
medium (180 nm at u = 0.95 and 640 nm): near the resolution limit, so the raw frames show little of the fringe itself
and mostly its moiré with the sample, which is what a reconstruction uses. Every beam's field is the single beam's
physics above at the beam's own angle (the Fresnel amplitudes below the critical angle, Axelrod's evanescent field
components with their phases above it [[axelrod1984](../references.md#axelrod1984)]), the pattern their coherent sum
squared [[frohn2001](../references.md#frohn2001)]; the polarization (`sim-polarization`, Advanced) is S for every
type unless changed (each beam linearly polarized across its plane of incidence, a beam and its opposite with the
same field direction as one grating's +1 and -1 orders have: full fringe contrast, and the centre-beam fringes of
`SIM3D` at their maximum in the in-phase plane; for the lattice
the x and y pairs then do not interfere, and `LatticeSIM3D`'s centre beam is linear diagonal under S and P,
interfering with both pairs alike and in phase, so both first-order fringes peak in the focal plane together; a
circular centre beam, set through the matrix, would put them a quarter axial period apart), or P, Circular, LinearX or Unpolarized. The beams are in phase at the focal plane (`sim-anchor`
Focus, Advanced): the grating or SLM that makes them is conjugate to it, so the pattern's axial structure moves with the
focus and the sample moves through it, whether the stage or the objective moves; `Coverslip` fixes the fringes to the
sample instead (an illumination path that does not move with the focus). The evanescent decay of a TIRF beam is from
the coverslip either way.

<!-- fig:sim-patterns -->

Each beam is a **spot** in the pupil: a Gaussian spot of radius w<sub>b</sub> is exactly a Gaussian beam of 1/e²
radius λ f / (π w<sub>b</sub>) in the sample (f the objective's focal length, `tube-length-mm` / `magnification`), so
a spot size sets the envelope's width (and `illum-fwhm` is the same knob the other way round: the readouts give the
equivalent spot radius), and a bundle entering the pupil at an angle lands its envelope off-axis by f tan(tilt). The
Expert beam matrix (MM `Lasers.Beams`, cli `--sim-beams`) holds every beam of the illumination path in every mode, one
row per beam, `ux uy spot tiltX tiltY amp phase pol ellip phaseStep nm`: position in u units, the spot's radius in µm
(0: from `illum-fwhm`), the entry tilt in degrees (two axes), the field amplitude, the phase in turns, the polarization
angle in degrees (0 s, 90 p) and the ellipticity phase in turns (0.25 circular), the phase step per phase index in
1/`sim-phases` turns, and the laser line the beam carries (0: every line). A row over the type's beam j replaces the
columns given; a row beyond them adds a beam; `Custom` is the matrix alone. For example the 2D SIM pair at 0.95 is
`0.95 0 0 0 0 1 0 0 0 1 0; -0.95 0 0 0 0 1 0 0 0 -1 0`, and a lattice whose centre beam the fibre bundle delivers 0.5°
off is its five rows with `tiltX 0.5` in the first.

<!-- fig:sim-spot -->

**The frame program.** Frame f of the sample's frame sequence takes the phase index f mod nPhases and the orientation
index f / nPhases (every phase of an orientation, then the next; `sim-order` PhaseMajor swaps them); the orientation
rotates every beam by 180° / `sim-angles`, the phase adds phaseStep × phase / nPhases turns to each beam. A cli stack
starts at frame 0 and writes the state per frame to `<out>.pattern.csv`; the viewer's live sample counts its frames
(every frame, dark ones too; a fresh sample starts at 0). A phase drift (Expert) makes each beam's phase walk per frame
(`sim-phase-drift-turns-per-sqrt-sec`) or slide (`sim-phase-drift-turns-per-sec`). The Expert **phase matrix** (MM
`Lasers.PatternPhaseMatrix`, the viewer's Phase matrix, cli `--sim-phase-matrix`) gives the phases as the **phase
difference between opposing beams**, in degrees: one row per frame of the cycle (orientation a's phase p at row
a × phases + p), one column per pair of opposing beams (2D and 3D SIM: the side pair; the lattices: the x pair, then
the y pair). An entry is the first beam's phase minus its opposite's, which moves that pair's fringe by the same (a
centre beam's fringes with the pair by half); the pair's beams take ± half of it. It shows the program: `0; 240; 480`
per orientation for `SIM2D` (the fringe steps 2/3 of a period), `0 0; 110.77 166.15; 221.54 332.31; …` for
`LatticeSIM3D` (the x and y pairs stepping 2 : 3 over 13 phases). Typed values make uneven or per-orientation phases,
such as a calibrated SLM's or a step error (`0; 240; 470; 0; 240; 480; 0; 240; 480`: the first orientation's third
step 10° short), and must keep the program's rows and pairs; another number of phases or orientations, a Pattern pick
or an empty box goes back to the program. The kinetics keep the cycle mean below: the frames' true mean under uneven
phases keeps a little fringe that the dyes' dose leaves out.

<!-- fig:sim-cycle -->

**What the dyes see.** The emission of every frame uses that frame's exact pattern: each blink's photons at its site,
the mean-field image under the pattern (one scene per pattern state), the background at the coverslip. One exception,
for speed: the blink modes' always-glowing dyes (dSTORM's initial ON, PALM's pre state) glow under the cycle mean,
one image as without a pattern (live dSTORM-SIM ~6x faster; over a full cycle the same photons, 1 % per pixel apart
in a 9-frame SIM2D test); `Renderer.Quality` Exhaustive (`Renderer.PatternOnContinuousDyes` On, Expert;
`--sim-frame-pattern-continuous 1`) gives them the frame's pattern too. The blinks and WideField dyes always take it.
The kinetics
(dSTORM switching, PALM activation, bleaching, the background fade) run on the **cycle mean** of the pattern, the
beams' incoherent sum, which the pattern summed over a full phase cycle equals exactly: a dye's dose within a cycle is
off by at most one frame's modulation, and the light history keeps one chapter per beam set (one component per beam
of the cycle) instead of a fringe it could not resolve. The DNA-PAINT imager background uses the cycle mean too (the
defocused column blurs the fringes). A [fiducial bead](../samples/fiducials.md) takes the pattern averaged over its
volume (the ball's form factor per fringe term: a 200 nm bead on a 200 nm fringe keeps about a third of the modulation,
and is never dark), and the [fluorescent slide](../samples/slide.md) shows the frame's fringes imaged through the PSF
at every height's defocus: in a thick layer only the heights near focus keep their fringe, so its contrast is a
fraction of the pattern's; a thin layer or TIRF-SIM shows it in full.

## BFP light maps

Beyond spots, the light in the objective's back focal plane can be any distribution, given as **maps over the pupil**
(`sim-type` Maps, LightSheet or RingTIRF; MM `Lasers.Pattern`; the equations `bfp-maps`, MM `Lasers.BfpMaps`, the
viewer's Illumination group at Expert; the physics in full: `spec/ALGORITHM.md`, "BFP light maps"). A map is a value
at every pupil point (ux, uy) in u units (1 = the critical angle, the pupil's edge umax = NA / n<sub>s</sub>):

| map | meaning |
|---|---|
| `I` | the intensity (relative; the field's amplitude is its square root) |
| `phase` | the phase in turns (it matters only within coherent light) |
| `pol`, `polLab`, `ellip` | the polarization angle (0 s, 90 p; `polLab` a fixed angle in the lab, as a polarizer before scan mirrors), the ellipticity in turns; `pol = unpolarized` the mean of the s and p light |
| `tiltX`, `tiltY` | the angle at which the light enters the pupil (degrees): where in the sample it lands, f tan(tilt) off the axis |
| `focus` | the ray's turn towards the centre of its lit region, in degrees from parallel (+ converging): a whole beam converging is `focus` growing linearly from its centre |
| `coherent` | 1: the light adds as one field (it interferes); 0: each pupil point is light of its own (intensities add) |
| `T`, `duty` | the timing: lit while (t - T) mod 1 < duty, t the time within the cycle |
| `scanX`, `scanY`, `scanRot` | a scan: the whole light shifted (degrees of tilt) or turned (degrees) with t |

The equations are statements `name = expression` separated by `;` or new lines (`#` starts a comment), in the
variables `ux uy r phi` (the pupil position; phi in radians), `t`, `nm` (the laser line), `umax`, `bfp` (the BFP
slider), `w` (the legacy beam's spot radius in u), `fwhm`, `ns`, `na`, `f` (the objective's focal length, µm),
`sheetT`, `sheetW` and names of one's own, with the usual operators and functions (`exp sqrt sin atan2 min max step
gauss spot if ...`; arguments separate by `,` or `;`, since Micro-Manager refuses commas in a property).
`img("name.png")` reads a **map image**: its square is the pupil from -umax to umax, the top row at +uy, the grey value
the map's value (any value scale: `I` is relative). The viewer reads PNG and TIFF (Map images…, or its Examples list),
the cli and Micro-Manager TIFF; a settings file carries the images its equations name.

**Coherent light** is a numerical field: the pupil's complex field (amplitude, phase, the tilt and focus turned into
phase, the polarization through the same Fresnel and evanescent fields as a beam's) transformed to the sample plane by
plane, propagating and evanescent alike, so a focused beam has its waist and a sheet its Rayleigh range. **Incoherent
light** is a plane wave per pupil point over the field stop's footprint (`illum-profile`, `illum-fwhm`), landing where
its ray angle points. **Time:** `bfp-slots` samples the cycle (t = (s + 0.5) / slots; 64 when a map depends on t);
`bfp-cycle-frames` 0 puts the whole cycle into every exposure (a scanned ring, a line scan), n spreads it over n frames
(stepped, as SIM). **Power:** whatever the shape, the light through the pupil carries the laser's power at the sample,
as the single beam does.

The **presets**: **LightSheet** (an elliptical coherent spot at the BFP position, 0.9 on a pick: an inclined sheet
through the sample, `sheet-thickness-um` 3 across (*estimate*) by `sheet-width-um` along y (0 = the field's width),
Advanced; after the tilted sheets of [[gustavsson2018](../references.md#gustavsson2018)], here through the imaging
objective itself) and **RingTIRF** (the beam's spot at the BFP position, 1.03 on a pick, turned once round within
every exposure, unpolarized: TIRF from every direction at once, without the single spot's fringes and shadows
[[ellefsen2015](../references.md#ellefsen2015)]). A pick writes the type's equations into the box; an edit makes it
Maps. A map's one spot is not the legacy beam bit for bit: the map's field on the focal plane is the pupil's Fourier
transform, so a round spot lands round, where the legacy beam is a round beam projected onto the plane (stretched along
x by 1 / cos θ).

<!-- fig:bfp-maps -->

<!-- fig:bfp-map-images -->

**What the dyes see** is as under SIM: each frame's exact light for the emission, the cycle mean for the kinetics and
the imager background. **Limits:** the light is made on the CPU (no GPU path), once per light and kept (a focused
coherent beam over the whole pupil takes from seconds to minutes: its steep rays reach far up the volume, which
`bfp-z-sample-um`, 12 µm, bounds); the light history keeps its dose on at most 512 nodes across the light (fringes
finer than a few nodes are smoothed in the dose, ~10 % at the extremes of a 400 nm fringe), the imager background on
32; the fluorescent slide takes the cycle mean, not each frame's fringes.

**Sampling.** One setting sets how finely the maps' light is computed: `Renderer.BfpSamplesPerPeriod` (cli/viewer
`bfp-samples-per-period`, set by `Renderer.Quality`: Fast 6, Realistic 12, Exhaustive 24) samples per the light's finest
period -- across the field of view (a finer tile over it plus 2 µm; the window beyond keeps at most 6 and 512 samples a
side), along z per axial beat and per evanescent decay depth, and, where lit light meets a hard edge in the pupil (its
rim, a step in a map), 512 × this / 6 pupil samples across. At Realistic a spot's light is within ~3·10⁻⁵ of a much finer
computation, RingTIRF ~10⁻³, SIM2D as maps 4·10⁻⁴ (Fast 4·10⁻³); it costs time and memory (RingTIRF 7.5 s in the viewer
without threads, 3 s at Fast). A field of view too fine for the memory (1 GB natively, 256 MB in the viewer) is sampled
coarser, and the BFP panel's caption says so.

## Confocal laser scanning (CSLM)

`sim-type` **CSLM** (MM `Lasers.Pattern`; the viewer's Pattern) focuses the laser to a diffraction-limited spot and
scans it over a field line by line, while the camera detects through a confocal pinhole (below; 0 AU = none: the
camera takes all the light the spot swept during each exposure). The spot's shape is known from the filled pupil, so it is computed directly rather
than through the BFP maps. It is the scalar Debye focus of a uniformly filled pupil of NA = `cslm-fill` × the
objective's NA, with the aplanatic √cos θ apodization [[richards1959](../references.md#richards1959)]. Angles past the
critical angle are left out, so there is no evanescent light, and the pupil carries no aberrations. At the default
NA 1.4 in a medium of 1.337, the spot at 561 nm is about 200 nm wide (FWHM) and about 420 nm long.

The **scan** covers a square of `cslm-fov-um` (MM `ScanFieldUm`; 0 = the camera's field), centred on the axis:

- Lines are `cslm-pixel-nm` apart (`ScanPixelNm`, 100 nm).
- The spot dwells `cslm-dwell-us` per pixel along each line (`ScanDwellUs`, 2 µs).
- Each line ends with a dark flyback of `cslm-flyback-us` (`ScanFlybackUs`, 10 µs).
- The scan time is lines × (pixels × dwell + flyback); MM shows it as `ScanTimeSec`.
- The defaults are *estimates*. They give a 25.6 µm field in about 0.13 s.

The scan runs freely from the start of the frame count. Each frame holds exactly the light swept during its exposure,
so the light at a point is the integral of the moving spot over the lines passed.
- **When the exposure is a whole number of scans,** every frame is alike.
- **When it is not,** each frame shows a band: the rows swept in that frame are lit, the rest stay dark, and the band
  moves from frame to frame. The readout under the Pattern says which case applies.

The **laser setting** is the irradiance averaged over the scan field and over time, flyback included. The spot carries
the setting × the field's area / the duty cycle, so its peak is thousands of times the setting. The readout shows that
factor.

**What the dyes see** is the same as under SIM. Each frame's own light drives the emission. The scan's long-run mean
drives the kinetics, the bleaching history and the imager background. A defocused high-NA spot spreads wide, and its
light reaches far beyond the field: the defocused cone of light in the figure. **Limits:** without a pinhole the
fluorescent slide takes the scan's mean, not each frame's band; computed on the CPU, and without a pinhole a frame whose
scan does not repeat over the frames makes its mean-field planes afresh.

<!-- fig:cslm-spot -->

### The pinhole

`cslm-pinhole-au` (MM `EmissionPath.PinholeAU`; the viewer's Pinhole; default **1 AU**, 0 = none) puts a pinhole in
front of the camera, in a plane conjugate to the sample. It is descanned, and the light that passes is re-scanned onto
the camera at the place it came from, as in re-scan confocal microscopy [[deluca2013](../references.md#deluca2013)]
with a re-scan factor of 1. Its diameter in the sample is the setting × 1.22 λ<sub>em</sub> / NA (one Airy unit:
about 0.5 µm for green light at NA 1.4).

A dye's light reaches the camera only while the spot excites it **and** its image falls inside the pinhole: the
camera sees the dye's PSF times the pinhole's pass, the share of the excitation spot within a pinhole-sized disk
[[wilson1984](../references.md#wilson1984)]. In focus the two overlap well: a thin layer at the focus keeps about half
of its light at 1 AU. Out of focus the excitation spot is wide and the pinhole small, so the pass falls as 1 / z²: a
uniform layer far from the focus, the DNA-PAINT imager in the chamber or a thick slide, adds little. That is the
optical sectioning. A dye emits at the laser setting's mean rate; where and when the scan lit it reaches the camera
through the frame's sweep, the share of the scan that passed each camera pixel during the exposure. A band frame's
unswept rows are therefore dark, without the out-of-focus glow the open camera shows. The kinetics still follow the
scan's long-run mean.

**Limits:** the pinhole should be small next to the scan field (the model takes the scan's coverage over a
pinhole-sized disk); beads draw no far halo under a pinhole; a point detector (PMT) and the GPU are not modelled yet.

### Re-scan magnification

`cslm-rescan` M (MM `EmissionPath.RescanMagnification`; the viewer's Re-scan magnification; Advanced, 0.25–5,
default 1) re-scans the light that passes the pinhole onto the camera at M times the spot's travel: the sweep factor
of re-scan confocal microscopy [[deluca2013](../references.md#deluca2013)]. Light that passes the pinhole at p from
the spot's centre lands at M × (the spot's place) + p, so the camera sees the sample M times larger and a dye at x
gives, in the sample's units,

\[ K(\mathbf u) = \int_{|\mathbf p| < a} h_{ex}(\mathbf u - \mathbf p / M)\; h_{em}\big(\mathbf u + (1 - 1/M)\,\mathbf p\big)\,d^2p , \]

De Luca et al.'s re-scan PSF. At M = 1 it is the plain pinhole above. At M = 2 the image is about √2 sharper than at
M = 1 for a pinhole of an Airy unit or more (they measured 245 → 170 nm at 2 AU); for a pinhole near zero M changes
nothing. The light that passes is the same at any M, only placed differently. The pixel size in the sample (`pixel-nm`)
is the optics' divided by M: Micro-Manager's `Camera.PixelSizeNm` and the viewer's pixel size follow it, and the camera's
field in the sample shrinks by M. The engine builds K by a quadrature over the pinhole's disk, each kernel plane scaled
to the M = 1 light (exact), in one to a few seconds per movie.

<!-- fig:cslm-pinhole -->

## The DNA-PAINT imager background

Unbound imager in the illuminated volume adds an offset per pixel and second of

\[ c\,N_A\,A_{px}\;k_{em}\eta F \int_0^H \int K_{|z - z_f|}(\mathbf r)\, e(\mathbf x + \mathbf r, z)\,d^2r\,dz, \]

with \(c\) the imager concentration, \(H\) the chamber height (`chamber-height-um`, default 100 µm, an *estimate*:
tape and flow chambers), \(A_{px}\) the pixel area in the sample, \(e\) the excitation factor of the illumination
geometry (`illum-bfp`) and \(K\) the spread of a dye's light at a distance \(|z - z_f|\) from the focal plane: the
light of the imager high above the focus lands on the camera defocused, spread over a disc of radius
\(|z - z_f| \tan\theta\), so a pixel collects the lit imager within that reach of it, not the column above it alone.
\(K\) is geometric optics in one medium: an isotropic emitter (a freely rotating imager), its emission angles weighted by
the Fresnel power transmittance into the coverslip (Born & Wolf 1999, section 1.5.3; s and p averaged), collected with
equal power per solid angle by an aplanatic objective (Richards & Wolf 1959) up to its NA. Without the weighting the
focal-plane irradiance of a dye at defocus \(\delta\) is \(\delta / 2\pi(\delta^2 + r^2)^{3/2}\), and on the axis of a
lit disc of radius \(a\) the column is \(\int_0^H 1 - \delta/\sqrt{a^2 + \delta^2}\,d\delta \approx a\) for
\(H \gg a\); the Fresnel weighting favours the steep rays, so the effective column is a little deeper.

So in epi the background is set by the **beam's width**, not the chamber's height: about 15 µm on the axis of the
default beam, a Gaussian of 25.6 µm FWHM (14 µm with a FlatTop that wide; 100 µm before this model), and about half
that at the beam's edge. In TIRF only the
evanescent layer is lit (about the field factor times the decay depth, ~0.5 µm), in HILO about the inclined sheet. That
is why DNA-PAINT is imaged in HILO or TIRF: the DNA-PAINT light presets set HILO (`illum-bfp` 0.95), the nanorulers TIRF
(1.03), both *estimates*; TIRF cuts the nanorulers' imager background about 13-fold against epi. The renderers evaluate
it on a node grid (a third of the beam's edge width apart) and interpolate: within 0.2 % of a dense quadrature in epi
and TIRF, 2 % in HILO. The map depends on the focus (the defocus of each height; HILO's sheet pivots at the focus), so
it is made at foci 0.25 µm apart and blended linearly between the two around the focus: a focus move reuses them, and
Micro-Manager makes the neighbouring ones ahead on a worker thread. A Flat beam (laterally infinite) lights every plane
alike, so the spread changes nothing: there the column is the plain integral, \(H\) in epi.

**Left out:** the index mismatch between the medium and the glass (the defocus is taken in one medium), the dye's
emission dipole (a free imager rotates: isotropic), the near-field (supercritical-angle) emission of dyes within a
wavelength of the coverslip, **imager depletion and its exclusion from the cells**: the background is the same over
cells and medium and does not drop as imager binds.

The background against the imager concentration, the model next to the rendered photons:

<!-- fig:light-imager -->

## Continuous populations: mean field or per dye

Pre states, the dSTORM initial ON and WideField-mode dyes emit continuously. Such a population renders either

- **mean field**: the structure's dye density binned on world-anchored z planes (`wf-plane-nm`) on a grid
  (`wf-upscale` cells per pixel, spanning the FOV plus a 2 µm margin), convolved with the state's PSF, times the exact
  mean photons per dye of the frame, \(r\,(e^{-\lambda t_0} - e^{-\lambda t_1})/\lambda\) (under a shaped beam with
  each place's own dose and rate); or
- **per dye**: each dye's window (its own address-based end: bleached at aux \(\times\) budget / \(k_{em}\), activated,
  or the initial ON's end) splatted as a unit image into a running image that changes only where windows start or end.

The switch is per frame: mean field while the expected emitters exceed `mean-field-density-per-um2` (default 20) in the
`mean-field-slab-nm` (500 nm) slab around focus, or `mean-field-max-emitters` (5000) in the z range; per dye below
(MM `Renderer.MeanField*`). Both give the same mean (checked within 1 % in total, a few % per pixel).

One population rendered both ways:

<!-- fig:light-meanfield -->

## Blinks: splat, binned or mean field

The blinks of dSTORM, PALM and DNA-PAINT render in one of three regimes, chosen per label and per frame:

| Regime | What is drawn | Exact | Lost |
|---|---|---|---|
| **SMLM** (splat) | every blink, its PSF splatted at its position | everything | -- |
| **Binned** (approximate SMLM) | the same blinks, each snapped to a grid of `blink-binned-upscale` cells per pixel, one density per PSF z plane, FFT-convolved with that plane's kernel | which dyes blink, their photons and z plane, the frame-to-frame fluctuation | the position within a cell (±half a cell, ±25 nm at the default 2 cells per 100 nm pixel) |
| **Mean field** | no blinks: each dye's *expected* ON time in the frame times the dye density, convolved once | the mean image | the blinking itself |

- **Splat or binned.** The splat costs per blink, the binned FFT per field-of-view area. A frame renders binned while
  more than `blink-binned-density-per-um2` (default 12.5; MM `Renderer.BlinkBinnedDensityPerUm2`) blinks are ON per µm² of the field of view, or
  `blink-binned-max-emitters` (1e9) in all; splatted below. The default is an *estimate*, measured on this
  implementation (the splat/binned break-even is ~10 per µm²; 12.5 sits just above it): 256 px × 100 frames of DNA-PAINT took 2.9 / 22.9 / 240 s splatted at 1 / 10 / 100 nM imager and
  13–20 s binned at any density (upscale 2; 3–4 s at upscale 1). Binned against splat, same blinks: the photons agree
  within 0.1 %, the mean image within 0.5–2 % (relative L2).
- **Mean field** is decided before any blink is drawn, from the expected ON emitters: above
  `blink-mean-field-density-per-um2` per µm² of the `mean-field-slab-nm` slab, or `blink-mean-field-max-emitters` in
  the z range. A movie that is mean-field throughout draws no blinks at all. The expected ON time is closed form:
  dSTORM and PALM follow the dye's chain (initial ON → first dark → ON → bleached | OFF → ON) as a matrix exponential
  through each piece of the light history; DNA-PAINT integrates its 1 s binding bins exactly. It matches the core's
  own blinks to within 0.2 % (some 10^5 to 10^7 dyes).
- **Mean field is off by default** (both thresholds 1e9), on purpose. For continuous emitters the mean image is exact
  up to shot noise. For blinks it is not: the blink fluctuation has a variance of about (photons per blink) times the
  shot-noise variance, and that fluctuation *is* the SMLM signal. A blink-mean-field movie has the right total signal
  (within 0.1 %), but its frame-to-frame noise is shot noise only (std 41 against 126 ADU in the check). Use it as a
  fast picture of where a dense label sits, not as SMLM data.
- The regime can change both ways within a movie (a power step, a 405 nm pulse). The progress line says which one drew
  a frame: `SMLM: N blinks (splat)`, `(binned FFT)`, or `blinks: mean-field (FFT)`.

The three regimes at a low, medium and high imager concentration:

<!-- fig:light-blink-regimes -->

## Where it lives

`engine/catalog/Spectra.*`, `LightPath.*`, `DyeLibrary.*` (data generated into `DyeLibraryData.inc` by
`tools/gen_dye_library.mjs`), `engine/scope/Movie.*` (`scope::Movie`), `BinnedBlinks.*` and `BlinkExpectation.*`; the BFP light maps in `BfpExpr.*` (the equations), `BfpMaps.*` (the map images) and `BfpField.*` (the light they make). The core's label model (ABI 10) is in
`engine/structure/dyes.*`; spec/PORT.md section 16 has the details.
