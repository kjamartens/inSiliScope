# Cell field simulation -- algorithm notes

The *why* behind every non-obvious decision in the cell-field generator. First written against the JS
prototype, the reference implementation the C++ core (`engine/structure/` and `engine/photophysics/`; `core/` until 2026-12-08) was ported from bit for bit (retired on 2026-10-28;
the golden vectors in `spec/golden` were frozen from it). Function names below are often the JS ones (the C++ uses the
same names in PascalCase). Read the relevant section before touching an algorithm, and do not "simplify" what it says
was fixed on purpose.

## The idea being tested

A continuous, panable field of cells (later: populated with microtubules, lamins,
mitochondria, NUPs, ...) where **a structure's position is a pure function of a
world coordinate, not a stored array**. That means:

- No upper bound on field size — panning to `(1_000_000, -400_000)` µm costs the
  same as panning to the origin.
- The same seed always regenerates the same structure at the same coordinate, so
  revisiting a location after panning away reproduces it exactly (needed for both
  interactive exploration and, later, drift-corrected re-analysis of a
  demoCam_SMLM_MM-style simulated acquisition, where the sample is fixed and the
  stage/FOV moves under it).
- Nothing needs to be precomputed for the whole field — only the chunks currently
  intersecting the viewport (+1 chunk margin) are ever evaluated.

## Method

**Hash**: `pcg4d`, ported line-for-line from webSMLM's `makeSimNoiseRng` /
demoCam_SMLM_MM's `sim::Pcg4d` (`CounterRng.h`) — the same counter/address-based
hash both codebases already use for camera noise. A draw depends only on its own
`(seed, a, b, c)` address, never on how many draws came before it, which is exactly
what "seed → coordinate" placement needs. Reusing it (rather than a sequential PRNG
like `mulberry32`) keeps this exploration on the same primitive as the rest of the
simulation stack, in case it's worth porting back later.

**Cell placement**: the world is divided into a square chunk grid (`chunkSize`, µm).
Each chunk gets **at most one** candidate cell centre, placed by jittering within a
`jitter` fraction of the chunk (`rawCandidate()` in `index.html`) — the standard
"stratified / jittered grid" trick for cheap, roughly blue-noise point fields used in
procedural generation (one candidate per grid cell, then jitter it). `jitter < 1`
guarantees a minimum spacing of `chunkSize*(1-jitter)` between any two
adjacent-chunk centres; `jitter = 1` allows them to touch. This is weaker than a true
Poisson-disk process, but it's O(1) per chunk with no global state, which is the
actual requirement here — a true Bridson/Poisson-disk sampler needs the whole
previously-placed point set to reject a new candidate against, which doesn't compose
with "any chunk, any order, any thread."

An `occupancy`/`density` draw independently decides whether a chunk's candidate is
even realized as a cell, so the field can be sparser than "one cell per chunk"
without changing the spacing statistics of the cells that *are* present.

**Cell footprint**: an ellipse (`semiMajor`/`semiMinor`, random short/long ratio,
random rotation) whose *geometric mean* diameter — not either single axis — is drawn
from `cellDiamMin`/`cellDiamMax`, so "diameter ~25-30 µm" stays true regardless of how
elongated the cell ends up. That ellipse is then modulated by a few angular harmonics
(`cellRadiusAt()`, amplitude set by `cellBlob`, slider goes to 4) to get a wobbly,
non-convex outline closer to a real confluent-culture cell than a plain ellipse — see
the reference phase-contrast images this round was built against.

**Keeping "diameter" meaning the same size at any blobbiness took three separate
fixes, not one** — worth knowing before touching this code again:

1. The modulation clamp (`CELL_MOD_MIN`/`CELL_MOD_MAX`) is **symmetric around 1**: an
   earlier asymmetric range visibly enlarged the average cell as blobbiness went up
   (more clamp headroom above 1 than below biases the mean radius upward once the
   clamp saturates).
2. Even a perfectly symmetric clamp doesn't fix it on its own — adding *any* angular
   wobble increases enclosed area on average (Jensen's inequality: area is a sum of
   r², and distinct-frequency cosines are exactly orthogonal over a full period, so
   the pre-clamp E[mod²] = 1 + 0.5·Σ(harmAmp²) grows with blobbiness regardless of
   clamp symmetry). `rawCandidate()` corrects for this **numerically per cell**, not
   analytically: an analytic pre-correction based on the *unclamped* variance was
   tried first and failed once the clamp started saturating (routine by blob≈1.5),
   because a saturated signal's true mean-square looks nothing like the unclamped
   formula predicts. The actual fix samples the cell's own already-clamped outline
   (48 points) and rescales `semiMajor`/`semiMinor` by the exact ratio needed so the
   sampled mean-square area matches the unmodulated ellipse's — verified numerically
   flat (equivalent diameter within 0.1 µm) across blob 0–4 in isolation.
3. `envelopNucleus()`'s own lateral correction (below) used to scale the *whole*
   ellipse uniformly to fix any single problem angle — which re-inflated cell size
   exactly in proportion to how deep a lobed outline's dips got, undoing fix #2 by a
   different path (confirmed: with fix #2 alone but the old scale-based envelopment,
   equivalent diameter still grew 27→48 µm from blob 0→3). Fixed by raising a
   *per-cell modulation floor* (`c.modFloor`) instead — see its own comment.

`rOuter` (the radius packing/overlap checks actually use) is pinned to the true
clamped ceiling (`semiMajor * CELL_MOD_MAX`), not the unclamped worst-case sum of
harmonic amplitudes — the unclamped sum routinely overshoots what `cellRadiusAt()`
ever actually draws once the clamp saturates, which was quietly forcing packing to
space cells much further apart than their drawn outlines needed.

**Edge roughness (fractal tail, 2026-10-01)**: real adherent-cell outlines are wiggly at
every scale below the lobes (BF and phase images show sub-µm to few-µm ruffles), not
smooth arcs. Box counting on cultured epithelial cells gives a contour fractal dimension
D = 1.352 ± 0.044 that varies little with cell shape (Fractal analysis of cell boundary
ultrastructure, AFM, 2015); spreading fronts are self-affine with Hurst exponents ~0.6-0.86;
rougher edges go with more filopodia/ruffles. So the outline gets a **spectral tail**:
harmonics k = 6..64 (`TAIL_K0`, `N_TAIL`) with amplitude
`u_k · cellRough · cellBlob/5 · (k/5)^-(2.5-D)` and a uniform random phase, `D =
cellFractalDim` (default 1.35, clamped to [1, 2]), `cellRough` default 0.15.
- Why that exponent: a self-affine graph r(θ) with Hurst exponent H has harmonic
  amplitudes ∝ k^-(H+½) and box-counting dimension D = 2 − H, so the exponent is 2.5 − D.
  The existing k = 2, 3, 5 terms (∝ 1/k) are H = ½, D = 1.5, and the tail starts at the
  k = 5 term's scale, so it extends the same spectrum (world_checks fits the tail's power
  spectrum: slope −(5 − 2D) within 0.25).
- **Proportional to `cellBlob`**: a round cell (blob 0) stays smooth, a lobed one is
  rough — round cells in culture are not fractal either.
- **Multiplicative, after the coarse clamp**: `r = base · clamp(mod) · (1 + tail)`.
  Inside the clamp, the wiggle would be clipped flat wherever the lobes saturate it.
  The tail is soft-clamped, `t / sqrt(1 + (t/TAIL_MAX)²)` with `TAIL_MAX = 0.3`
  (smooth, only sqrt), and `tailBound = min(TAIL_MAX, Σ a_k)` bounds it: `rOuter`
  and the packing reach get a factor `1 + tailBound` (`1 + TAIL_MAX` worst case).
- **Size stays meaning the same**: the area correction samples 256 points with the
  tail on (48 without), and `envelopNucleus()` divides each nucleus sample's
  required modulation by `1 + tail` at that angle, over 256 samples. Dividing by
  `1 − tailBound` everywhere instead was tried first: it raised the floor far too
  much and often fell through to the whole-cell scale-up, making cells ~18% larger.
- **Evaluation**: `cellTailAt()` builds z^k = e^{ikθ} by complex multiplication from
  one `cos`/`sin`. Only `+` and `×`, so it is bit-exact JS ↔ C++. It runs as four
  independent chains (k = 6+q, step z⁴) with four partial sums, because one serial
  chain of 59 dependent multiplications was the microtubule builder's bottleneck.
  Amplitudes use `exp(-e·log(k/5))` (fdlibm on both sides), not `pow`.
- Draws: two `hashStream`s (bases 50 and 51), clear of every CH channel and
  microtubule stream. With `cellRough = 0` nothing changes (bit-identical outline).

**Nucleus** (the original ellipsoid; since 2026-10-05 a shaped ellipsoid, see "Nucleus shape" below): a true 3D ellipsoid per cell — long axis, short/long ratio, and height
(as a fraction of the long axis) are tunable in the sidebar (defaults: long axis
8–12 µm, ratio 0.6–1, height 0.3–0.6× long axis). **Nucleus size is correlated with
cell size, not an independent draw**: both reuse the exact same underlying hash draw
(`sizeT` in `rawCandidate()`), so a cell at the 80th percentile of `cellDiamMin`–
`cellDiamMax` gets a nucleus at the 80th percentile of `nucLongMin`–`nucLongMax` too —
same percentile, not just "correlated noise." Offset from the cell's own centroid by a
random amount up to `nucOffsetFrac × cell radius` (default 0.1 — subtle, "somewhere in
the middle" rather than dead centre).

`envelopNucleus()` guarantees the full ellipsoid stays inside the cell with at least
`nucMargin` µm of clearance (floored at 1 µm) on every side. Vertically this grows
`height` and re-clamps `nucZ` (cheap, no interaction with blobbiness). Laterally it
samples the nucleus's own boundary (32 points) and, for any point the cell's outline
would otherwise fall short of, raises a **per-cell modulation floor**
(`c.modFloor`, read by `cellRadiusAt()` in place of the global `CELL_MOD_MIN`) just
high enough to cover it — filling in a specific dip rather than scaling
`semiMajor`/`semiMinor` (see point 3 above for why that distinction matters). Only
falls back to whole-cell scaling in the rare case even maximum modulation can't cover
the nucleus. Rendered as a stack of horizontal ellipse slices (`drawNucleus()`), sized
by the true ellipsoid equation at each slice height, coloured by absolute z with a
small blue→red depth ramp (`depthColor()`) — a deliberate echo of the "colour by
depth" convention in this project's own reference imagery, so the 3D-ness reads at a
glance instead of looking like a flat blob.

**Cytoplasm height: relaxation instead of smoothing (2026-10-01)**. The raw profile
`cytoHeightAt(dEdge, dNuc)` is a min/max of functions of two distance fields. That
gives it "folds":
- a distance field to a non-convex outline has creases on its medial axis;
- each min/max switch adds a kink.

The old fix was 12 passes of a 3×3 binomial filter on the polar (ring × angle) mesh.
That filter works in *index* space, which is anisotropic in µm: angle neighbours are
~1 µm apart near the edge, ring neighbours tens of nm. The rings are also scaled
copies of the outline, so lobes printed inward as radial spokes, and the folds stayed.

Now `buildCytoHeightGrid()` solves, on a Cartesian grid in the cell's local frame
(`CYTO_GRID_UM` = 0.25 µm), the screened Poisson problem

    h − ℓ²∇²h = h_raw,   ℓ = cytoRelaxUm (default 1 µm; 0 = raw profile)

This is the minimiser of ∫|∇h|² + (h − h_raw)²/ℓ²: a membrane under tension pulled
toward the target profile. It is isotropic and has no kinks off the obstacle; features
wider than ℓ survive, so every rim/mid/dome parameter keeps its meaning.
- **Boundary**: h = 0 on the true outline. Shortley–Weller weights put the boundary
  at its exact position along each grid edge (from the crossings of a 2048-point
  outline polygon with the grid lines), so the edge has no staircase.
- **Obstacle**: h ≥ nucleus top + `nucMargin` over the nucleus footprint (projected
  Gauss–Seidel), so the envelope guarantee survives the smoothing.
- **Solver**: fixed sweep counts (40/20/20) on 1, 0.5 and 0.25 µm grids, with bilinear
  prolongation, lexicographic order: deterministic and bit-exact in C++. Converged to
  ~5 nm against 400 sweeps per level.
- **`dEdge`**: an exact squared Euclidean distance transform of the outside nodes
  (Felzenszwalb–Huttenlocher), minus half a step.
- **`dNuc`**: only computed where the profile depends on it.
- **Edge nodes**: outside nodes next to the outline hold the linear extrapolation
  through 0 at the boundary, so bilinear sampling (clamped at 0) reaches 0 at the true
  edge.

`sampleCytoMeshHeight()` samples this grid; that covers the optical volume,
microtubule ceilings and dye heights. The polar mesh (`cytoRings` × `cytoTheta`,
default 256 angles since the tail goes to k = 64) only carries samples of it for
drawing and contours.

Effect: world_checks measures the 99th percentile of |∇²h| off the nucleus and edge
at 0.69 µm⁻¹, against 4.25 for the raw profile. ~10 ms per cell native.

**3D view**: a simple oblique projection (`project()`, one `tilt` parameter, no
azimuth) — x is untouched, y is foreshortened by `cos(tilt)` and z lifts the point on
screen by `sin(tilt)`. `tilt = 0` is exactly the original top-down view (verified: the
same seed/view produces pixel-identical cell footprints at tilt 0 as the pre-3D pass
did). The cell body itself is drawn as a simple vertical extrusion of its 2D outline
(flat top/bottom, connecting edges at a subsample of vertices) — not a dome, a
known simplification, see below.

**Packing — move, don't shrink** (this round's main ask): cells are never resized to
avoid overlap. Instead, `relax()` runs a fixed number of **Jacobi** iterations: every
candidate looks at its neighbours within a fixed chunk radius (`interactionChunks()`)
and, if overlapping, moves away by half the overlap. Because each candidate only ever
updates *its own* position from a shared same-iteration snapshot, a pair pushes apart
symmetrically with no double-counting and no dependency on Map iteration order —
see the comment above `relax()` for why that's true. If a handful of cells are still
badly stuck after relaxation (e.g. three candidates landing in the same tight
corner), `prune()` drops the lower-priority one of any pair still overlapping beyond a
stricter threshold — "moved apart, or removed entirely," never shrunk. A fixed
per-candidate priority hash means both members of a stuck pair agree on which one
gets dropped regardless of evaluation order. The HUD's "removed (stuck)" count makes
this visible; tune `Density`/`Chunk size`/`Relaxation iterations` until it's ~0 for a
demo, or crank density up to see it kick in.

Two safety nets, both real fixes found by stress-testing, not just precautions:
`CHUNK_CAP` skips packing (falls back to raw, unresolved positions) once the
relaxation window gets too large; `RENDER_CAP` skips drawing entirely once the
*visible* chunk count would mean tens of thousands of detailed polygons per frame —
without it, zooming out far enough genuinely hangs the tab (found by an automated
stress test, not a theoretical concern). Zoom in if either message appears.

**Microtubules** (start, end and the over/under-nucleus rule superseded on 2026-10-05, see "Microtubule starts, ends
and the obstacle envelope" below; `microtubules.js`, kept independent of the cell/nucleus/cytoplasm
generator in `index.html` on purpose — see that file's own header comment): rebuilt
from scratch, genuinely 3D and anchored to the real nucleus/cytoplasm geometry rather
than a free-wandering flat random walk. Per cell: a discrete azimuth-weight table is
built once around the nucleus centre (`buildMtDirectionTable()`), weighted by how much
cytoplasm sits in each direction (a ray-marched distance from the nucleus edge to the
cell's own blobby footprint edge) — directions with more room are proportionally more
likely. Each microtubule draws a weighted azimuth from that table, then a genuine 3D
start point on the nucleus ELLIPSOID's own surface (azimuth + a polar angle drawn
uniform-on-sphere, so starts land anywhere over the nucleus — including straight above
or below it — not only on its equatorial ring, which is what an earlier version did and
which turned out to be a real cause of the whole population sitting flat: with every
start pinned near one height, a path only reached the cytoplasm dome's own mid-height
slope if its wobble happened to climb there, routinely leaving that slope's mid-region
uncovered), pushed outward by a settable random distance plus a settable small XY
jitter (so multiple microtubules starting near the same nucleus region don't all emerge
from exactly one point and can cross above/below each other), an end direction (the
start direction plus a settable jitter), and an end position a settable random offset
inside the cell edge. Between them, a free correlated random walk in XY only (heading
nudged by a random perpendicular kick each step, magnitude "Wobble turn strength") is
generated with a settable path-length budget ("Wobble path length ×", larger than the
straight-line distance so there's real room to loop/double back — genuine U-bends, not
just a perturbed straight line), then corrected via a Brownian-bridge-style drift
subtraction so it lands exactly on both endpoints regardless of how far it wandered.

**z is not part of that walk.** It's tracked as a FRACTION of the LOCAL cytoplasm
ceiling (0 = floor, 1 = the actual rendered height right at that point's own x,y),
interpolated smoothly between the start and end fraction (plus a little tapered
AR(1)-ish noise for roughness) and only converted to an absolute height using the local
ceiling at *that specific point*. An earlier version derived z from the same free walk
as x/y — a roughly constant rate of descent per path-step — while the true ceiling
(`sampleCytoMeshHeight()`) stays near full nucleus height for a while, then drops over a
short band near the nucleus, then goes flat at the rim for the remaining, usually much
longer, distance to the cell edge. That mismatch meant a path's z was typically still
near its starting value once its x/y had already crossed the drop-off band, so the
containment clamp had to snap it down hard and hold it near the floor for the rest of
the path — a real, reported "hard transition, not a slope" artifact. Re-deriving z from
the local ceiling at every point instead makes it ride whatever slope is actually there,
by construction, rather than needing a late external clamp to fix it up.

**Over/under-the-nucleus crossings**: the fraction-of-local-ceiling z model has no idea
the nucleus sits in the way, so on its own a path whose x/y happens to swing across the
nucleus's footprint would just interpolate straight through solid nucleus volume — a
real, reported gap ("basically no microtubules cross over/under the nucleus"), since
every microtubule's end azimuth used to be a small jitter away from its own start azimuth
(so paths stayed radial, never actually needing to cross the nucleus at all). Fixed two
ways together: **End direction jitter now ranges up to 180°** (from a 90° ceiling), so an
end can genuinely land on the far side of the nucleus from where a microtubule started,
not just a nearby azimuth on the same side; and any INTERIOR path point (start/end
themselves are left alone) whose x/y falls within, or close to, the nucleus's own lateral
elliptical footprint (`mtNucleusFootprintBlend()`, ignoring z, smoothly blending to 0 by
40% of the nucleus's own radius beyond its edge) has its z pulled toward clearing the
nucleus vertically — above its top or below its bottom, whichever side that specific
microtubule committed to (drawn once per path, not per point, so it doesn't flip-flop
mid-crossing; "below" is only offered when there's real clearance beneath the nucleus to
begin with). The clearance itself is half of the existing **Cell margin around nucleus**
(`nucMargin`) slider — the same margin the cytoplasm height field already guarantees
above the nucleus everywhere nearby — rather than an unrelated hardcoded value, so
raising/lowering that slider scales this too. This needed no change to the containment
clamp below: a point cleared this way already sits outside the nucleus ellipsoid by
construction (z alone puts it there), so the ordinary nucleus-push clamp simply never
triggers for it.

**This crossing rule shipped with its own real bug — a "sudden, fully vertical drop"**
right where a crossing began or ended, found by the user against a real screenshot. Three
compounding causes, all fixed:

1. The clearance target was blended toward as a FIXED absolute height (`nucTopZ +
   clearance`) regardless of what the ordinary fraction-based height happened to be right
   there — so leaving the blend zone meant snapping from that fixed value back to a
   (often very different) natural one, squeezed into the blend zone's short lateral
   width. Fixed by making the clearance a FLOOR (over) / CEILING (under) applied ON TOP
   of the normal fraction-based height instead of an independent target — it now equals
   the normal height whenever that height already clears the nucleus (no snap at all),
   and only pulls upward/downward when it doesn't.
2. Which side to go — `goOverNucleus` — used to be an INDEPENDENT coin flip, disconnected
   from where the microtubule's own start point actually sits on the nucleus ellipsoid. A
   start drawn on the nucleus's underside combined with a flip that said "go over" forced
   an enormous jump right at the path's very first step, while it was still essentially
   sitting on the nucleus surface. Fixed by tying the choice to `cosPsi` — the same draw
   that already placed the start point above or below the nucleus's equator — so the
   override's first application already agrees with where the path actually begins.
3. The END point was excluded from the override entirely (reasoned, at the time, that its
   `fracEnd` draw was "a specific, meaningful construction" not to be second-guessed —
   true for the START, which is genuinely anchored to the nucleus surface, but NOT true
   for the end, which has no structural tie to the nucleus at all). So whenever the path
   was still inside the blend zone right up to its last interior point (correctly pulled
   to clear the nucleus), the true end simply reverted to its own unrelated
   `fracEnd*ceilH` with no continuity — the same class of bug as #2, just at the finish
   instead of the start. Fixed by routing the end point through the same override too.
A final safety net (`MT_MAX_Z_SLOPE`, `microtubules.js`) also caps z's own rate of change
per nominal step (not per REALIZED lateral distance — a persistent random walk can
occasionally double back to near-zero net lateral movement between two consecutive
points, and bounding purely by that would mask a genuine height change rather than
spread it out) via a few back-and-forth smoothing passes, the same "relax toward
neighbours" idiom `mtNudgeRoundGrid()`'s own collision resolution already uses elsewhere
in this file — catches whatever the three fixes above don't, rather than relying on them
being exhaustive. The step-slope check (`world_checks.microtubules`, see
below) exists specifically to catch a regression in this; its own ratio metric additionally
needs an absolute `|dz|` floor (`STEEP_MIN_DZ`) before flagging a step, since the RATIO
alone spikes on plenty of genuinely tiny, invisible height wiggles whenever the walk's
own realized lateral step happens to land near zero — an expected occurrence, not a
defect, given the z cap above is deliberately sized against the nominal step length
rather than the realized one.

Every point of every microtubule — including its own start/end — is then clamped to
stay inside the cell's actual cytoplasm volume (inside the blobby footprint, below the
cytoplasm height-field, and outside the nucleus ellipsoid), not just checked at the
endpoints; with the fraction-of-local-ceiling z model this is mostly a safety net for
the collision-nudge pass (which moves points after generation) rather than the primary
height mechanism. **The clamp's own height ceiling is the ACTUAL rendered (relaxed)
height (`sampleCytoMeshHeight()`, bilinearly sampled from the relaxed grid the drawn
mesh is sampled from), not the raw analytic `cytoHeightAt()`** — smoothing (then the
mesh's Laplacian passes, now the relaxation) lowers the sharp nucleus-adjacent dome peak below its raw
analytic value, so clamping against the raw function used to let a point sit above the
surface actually drawn (a real, reported "pokes out of the dome" bug, most visible right
near that peak). **The cell's own outer edge is a cutoff, not a clamp**: the free walk
has genuine excursions past the footprint (more of them the larger Wobble path
length/turn strength are set), and radially clamping every such point back onto the
boundary — the original behaviour — let a single microtubule cross the edge many times,
each crossing pulled onto almost exactly the same rim radius, tracing a dense ring right
along the outline (a real, reported "microtubules hugging the edge" artifact, not a real
cytoskeletal structure). A microtubule is now simply truncated at its first exit from
the footprint, scanning forward from its start — a growing microtubule reaching the
cortex reads as ending there, not bouncing along it, and there's no way for a second or
third crossing to build up a hugging run once the first one already cut the path short.
A per-cell minimum-separation pass (`mtResolveCollisions()`,
spatial-hash-grid accelerated — see its own comment for why) then nudges — and, if still
stuck after a capped number of rounds, regenerates — any microtubule within a settable
minimum 3D distance of another (2D overlap is allowed; only true 3D closeness counts).
Density is expressed as microtubules per µm² of the cell's own footprint area (up to
2/µm²), not a per-cell count.

**Minimum turn radius** (`p.mtMinTurnRadius`, **Min turn radius (µm)**, default 0.35 µm, 0
disables it): the free walk's own per-step heading kick (`heading_new =
normalize(heading_old + kick*perp)`) rotates the heading by `atan2(kick, 1)` — unbounded
as `turnMag` (Wobble turn strength) rises, so a high-wobble path could bend tens of
degrees in a single step, several such steps in a row producing an implausibly tight
hairpin/near-180° kink (a real, reported artifact — "very tight turn radii", not the
intended loopy-but-plausible wobble). Fixed WITHOUT touching Wobble turn strength's own
meaning, as asked: the heading update is recast as an explicit rotation by that same
angle (mathematically identical to the old vector-add-then-renormalize for any unclamped
value), which makes the angle a first-class value that can be clamped — `stepTurnCap` (per
path) derives from the slider via the chord-angle relation for that path's own Step
length, expressed as a radius rather than a flat degrees-per-step number specifically so
it stays a genuine geometric floor regardless of Step length.

**That cap on the raw walk alone was NOT enough — a real, reported "this hasn't happened,
I still see tight turns" follow-up, measured and confirmed**: ~16% of a real run's
interior turns still violated the intended radius, some down to a radius of ~0.001 µm
(essentially a full reversal). The raw-walk cap only bounds the RAW random walk's own
curvature; the Brownian-bridge drift correction added afterward (a separate, additive,
fixed-direction pull growing smoothly from 0 at the start to its full value at the end, no
curvature bound of its own) can still make the REALIZED point-to-point direction bend
sharply wherever the two don't point the same way, however gently the raw walk itself
curves. Fixed by `mtEnforceMinTurnRadius()`, a postprocess that runs on the FINAL rendered
(x,y) — after drift is already added — directly in segment-direction space: it reads off
each segment's own direction and length, clamps the ANGLE step between consecutive
segments to the cap EXACTLY (an explicit rotation, not an iterative pull — a first version
tried softly nudging an over-curved point toward the midpoint of its neighbours, which
needed far too many repeated passes to unwind anything but a mild violation), rebuilds
every point from the fixed start by summing the clamped segment vectors, then re-pins the
true end point with a fresh Brownian-bridge-style drift correction (which can reintroduce
a little curvature of its own, so the whole clamp+redrift cycle repeats a few rounds — each
round's own shortfall is much smaller than the last, so it converges quickly). Reduced the
measured violation rate from 16% to ~0.05% (residual attributed to the independent
containment clamp below, which moves a point's position without any awareness of its
neighbours and runs after this pass).

**Line thickness**: a settable per-cell draw thickness (**Line thickness (µm)**,
`mtLineWidth`, default 0.1 µm — the stroke width sent to Canvas2D is `mtLineWidth *
pxPerUm`, so it's a genuine physical µm thickness that scales with zoom rather than a
fixed screen-pixel width) replaces what used to be a hardcoded `0.1 * pxPerUm` in
`draw()`.

**Path smoothing** (`p.mtSmoothLen`, **Path smoothing (µm)**, default 0.3 µm, up to 3 µm)
controls a PERSISTENCE LENGTH shared by both the xy heading walk and z's fraction noise —
a real, reported follow-up ("it seems to be only in z — is the logic different here?").
It was: z's fraction noise was a flat AR(1) with a fixed 0.8-per-STEP decay coefficient,
decorrelating after a roughly constant NUMBER of steps regardless of how physically long
each step was, so at a smaller Step length (more, smaller steps over the same real
distance) the same few-step correlation window covered much less real distance and z got
visibly MORE jagged per µm exactly where a smaller Step length was chosen to look more
realistic. The xy heading walk has the identical "redraws every step regardless of step
length" shape underneath, but looked far less affected for a specific reason: its
minimum-turn-radius cap (above) already ties a large share of ordinary steps to Step
length via the chord-angle relation, incidentally giving xy a physically-anchored scale
z never had. Both are now reparametrized properly: z as a discretized Ornstein-Uhlenbeck
process in ARC LENGTH (`decay = exp(-stepLen/corrLen)`, the exact relation keeping its
correlation length fixed in real µm regardless of how many steps a given distance is
chopped into, with the innovation's own `sqrt(1-decay²)` scaling — the standard OU
identity — keeping the STATIONARY variance constant so the slider controls only frequency,
never amplitude); xy's heading kick magnitude is scaled by `sqrt(stepLen/corrLen)`, the
worm-like-chain relation for a persistent random walk's tangent angle (variance grows
linearly with arc length, so per-step variance must scale with stepLen for the total over
a fixed real distance to come out step-length-invariant). Both share ONE persistence
length (`corrLen`, floored at Step length so the slider's own minimum, 0, maps to
`corrLen=stepLen` — z's decay ≈ 0.37/step, xy's kick scale = 1 — a deliberately modest,
not zero, "off" floor, not an ever-shrinking blow-up).

Path smoothing and Min turn radius are two DIFFERENT, complementary constraints, not the
same knob under two names: smoothing shapes the TYPICAL, everyday wiggliness (how far the
walk wanders per µm, all cases, including the ones far under the turn-radius cap), while
minimum turn radius is a hard FLOOR only the rare tail ever hits (the worst-case single
step/segment). Verified together (the retired `check_cellfield_microtubules.mjs`'s scenarios
and a direct single-cell, low-density Playwright screenshot comparison): off (both 0) shows
visibly sharp kinks and zigzags; defaults (0.3 µm / 0.35 µm) already read as gently curving
strands with no visible sharp turns; pushed further (1.5 µm / 0.6 µm) reads as long, sweeping
curves.

**z still had a lot of small-scale jitter even at Path smoothing's own maximum — a real,
reported, separately-investigated follow-up, and a genuinely different bug from the
step-length asymmetry above.** The OU reparametrization keeps fracNoise's STATIONARY
amplitude constant regardless of `corrLen`, shaping only its frequency — but its own
per-step innovation scale (`sqrt(1-decay²)`, `decay=exp(-stepLen/corrLen)`) only shrinks
as `sqrt(stepLen/corrLen)` once `corrLen` exceeds `stepLen` — a SLOW rate. At the default
0.1 µm Step length, measured directly: even at the slider's own maximum (3 µm), ~26% of
the full noise amplitude was still injected fresh every single step (getting that down to
a visually-smooth ~5% would need `corrLen` roughly 800× Step length — tens of µm, far past
any practical slider range). Fixed with a genuinely separate, complementary mechanism: a
plain box-filter MOVING AVERAGE directly over z (window size in points derived from the
same Path smoothing slider and this path's own Step length, so it stays a real-µm window
regardless of Step length; endpoints excluded), applied after the frac/override
computation and before the slope limiter. This directly suppresses whatever
high-frequency content survives the OU process's own frequency-shaping, independent of how
small Step length is set — it does not replace the OU fix (which is still what keeps z
from getting WORSE at a smaller Step length in the first place), it catches what that fix
structurally cannot on its own. Measured: average local z curvature (`|z[i+1]-2z[i]+z[i-1]|`
across a real run) dropped from 0.18 (Path smoothing off) to 0.009 at the slider's maximum
(3 µm) — a ~95% reduction — while the worst single case (the deliberately steep
over/under-nucleus crossing transitions) stayed a comparable, expected magnitude, i.e. this
smooths the everyday wiggle without flattening genuine large crossings.

**Verification**: ctest `world_checks.microtubules` (`MicrotubuleGeometry` in `tests/parity/world_tests.cpp`, ~0.6 s;
until 2026-10-28 `web/tools/check_cellfield_microtubules.mjs` on the JS prototype, ported with its scenarios and
bounds) checks four things independently after generation, on one cell, across three parameter scenarios including one
with widened End direction jitter/Wobble turn strength specifically to exercise the
over/under-nucleus crossing rule: every point against the same containment bounds the
clamp is supposed to enforce (footprint, nucleus, and `sampleCytoMeshHeight`); a coarse
histogram of z-as-fraction-of-local-ceiling across every point, which should have real
density in the middle third rather than being bimodal (pinned near 0 and 1) — the
signature of the hard-snap artifact above; and, for every consecutive pair of points on a
path, the ratio of |dz| to the lateral distance moved, which should only rarely exceed a
generous multiple — the signature of the "sudden, fully vertical drop" artifact above; and the implied turn radius at
every interior point against `mtMinTurnRadius` (at most 2 % of turns under 0.9 x it). Run it after touching
microtubule or cytoplasm-height-field code. Its power, measured on 2026-10-28 by breaking the generator: a skipped
containment clamp, a floor-or-ceiling snap, sudden z drops and an xy zigzag in the final paths each fail it; removing
`MtEnforceMinTurnRadius` alone does not (tight turns 0.00 -> 0.92 %, under the 2 % bound: today's walk rarely turns
that tightly by itself), nor do removing `MtLimitZSlopeRealized` and `MtTrimSteepEnds` (no steep step either way at
these scenarios: the box smoothing already prevents them).

**Scale bar**: bottom-right, fixed in screen space (untouched by pan/tilt), picks a
round 1-2-5 length that renders near a target on-screen size at the current zoom
(`drawScaleBar()`). Uses the projection's x-axis scale specifically, which stays
`view.scale * devicePixelRatio` at any tilt (only y is foreshortened) — metrically
correct regardless of the tilt slider.

**Dragging while packing is on**: `relax()` always runs its full configured iteration
count now, including on every `pointermove` during an active drag. It used to drop to
6 iterations while dragging for perceived responsiveness, but that meant packing
looked visibly broken (still-overlapping, under-relaxed cells) for the whole drag and
only "snapped" correct on release — worse than just paying the full cost, which turned
out cheap enough at the chunk counts `CHUNK_CAP` allows through anyway.

## Nucleus shape (2026-10-05, issue 12)

Supersedes the plain ellipsoid above (it remains the special case with every shape term off). Real nuclei have smooth
egg-, bean- or rounded-triangle-shaped outlines with radius deviations of a few to ~10 % (e.g. the control nuclei in
PMC5625896, Fig. 1), and adherent nuclei are wider at the base.

**Shape coordinates**: footprint radius `s` (1 = the outline), direction `t`, height `zeta` in [-1, 1]. A point maps to
the footprint `(u, v) = s R(t) (cos t, sin t)`, then the bend `x = a u, y = b (v + bend (u^2 - 1/4))` (a shear: exactly
invertible, and -1/4 keeps the centroid, the mean of u^2 over the disc), then `z = nucZ + rz k H zeta`, in the nucleus
frame (`nucRot`, `nucOff`; a, b, rz = nucLong/2, nucShort/2, nucHeight/2).

- `R(t) = 1 + soft(sum_{k=2..8} Rc_k cos kt + Rs_k sin kt)`, soft clamp at 0.5; `H(s, t) = 1 + soft(sum_{k=1..8}
  s^k (Hc_k cos kt + Hs_k sin kt))`, soft clamp at 0.6 (`soft(t) = t / sqrt(1 + (t/max)^2)`, as the cell's fractal
  tail). The `s^k` makes H single-valued at the centre. `cos kt`, `sin kt` and `(s e^{it})^k` come from complex-multiply
  recurrences: only + - * /, so the C++ is bit-exact with the JS without any trig per query.
- `k = 2w` below the widest section, `2(1 - w)` above it: `w` (`nucWidestMin/Max`) is the widest section's height as a
  fraction of the nucleus height, and the total height stays `nucHeight` (times H).
- Inside: `|zeta| < 1` and `s < W(zeta) = q + (1 - q) f`, `q = sqrt(1 - zeta^2)`: the ellipsoid's section, widened
  toward the mid-section by the fraction f of the gap (`f = nucAsym` on the bottom half when positive, `-nucAsym` on the
  top half when negative, `|nucAsym| <= 0.9`; 1 would be vertical walls). No section is wider than the mid-section, so
  the footprint outline (s = 1) is the widest extent and every column is one interval: on a side with widening f its
  |zeta| extent is 1 for `s <= f`, else `sqrt(1 - qs^2)`, `qs = (s - f) / (1 - f)`.
- Coefficients: unit-variance uniform draws `(2u - 1) sqrt(3)` times a `k^-nucSmooth` spectrum (`exp(-gamma log k)`)
  normalised to `sum w_k^2 = 1`, so the footprint's rms relative radius deviation is the per-cell irregularity and the
  edge thickness's is `nucThickIrreg`. One hash stream per cell (base 52; the tail uses 50/51), drawn in the order
  irregularity, bend, widest point, Rc/Rs k = 2..8, Hc/Hs k = 1..8.
- All amplitudes 0, `nucAsym` 0 and `w` 0.5 leave `nucShaped` false: every caller then runs its old ellipsoid code.

**Placement.** The nucleus sits on a thin basal layer of cytoplasm: its bottom is `nucBase` (`nucBaseMin/Max`, the old
`NUC_ZFRAC` channel) above the coverslip, `nucZ = nucBase + nucDown`, and the dome top is `nucBase + nucDown + nucUp +
nucMargin` (then floored by the rim/mid heights as before). `nucUp`/`nucDown` are `rz kUp`/`rz kDown` times the largest
`H x column extent` on a 64 x 16 sample grid. This replaced a provisional `nucZ = height x [0.4, 0.6]` with a separately
drawn cell height, which left the nucleus floating; `cellHeightMin/Max` and the `HEIGHT` hash channel (6) are gone.

**Users.** The lateral envelope walks the 256-point footprint polygon (the mid-section is the widest, so the asymmetry
does not change it); the signed distance for the cytoplasm profile is the nearest point on that polygon, the sign from
`s < 1`; the relaxed height grid's obstacle is the nucleus top + margin, maximised over 3 x 3 samples at +-g/2 around a
node so the bilinear surface between nodes clears a steep rim (a wide top); the optical volume (BrightField) takes the
asymmetric chord `[nucZ - below, nucZ + above]`; the microtubule push-out works radially in (s, zeta): the boundary scale
by bisection (24 steps), divided by the containment margin. Drawing uses horizontal sections at `s = W(zeta)`,
`zeta = -cos(pi i / (n - 1))` (ABI 9 `isc_cell_nucleus_rings`). A widened half (`f` > 0, the base by default) ends at
`zeta = -1` in a flat cap of width `f`, not a pole, so its cap follows as 4 more rings at `s = f k / 4` (k = 0..3, the
centre a single point): the rings close the surface at both ends (2026-10-29; before, the drawn nucleus and lamina had a
hole in the base).

## Microtubule starts, ends and the obstacle envelope (2026-10-05)

Supersedes the direction table, the start on the nucleus ellipsoid, the end-direction jitter and the per-point
over/under-nucleus override described above: none of them fit a shaped nucleus, and the override made paths jagged
where they met it (a footprint blend, a nominal-step slope limiter and per-point clamps fighting each other).

- **Decay lengths** are a percentage of the cell's equivalent diameter `2 sqrt(area / pi)` (48-point outline), floored
  at 0.02 um, so one setting fits small and large cells (defaults 1.6 % and 20 %: ~0.5 and ~6 um).
- **Start from the nucleus footprint** (2026-12-07, `mtFootprintStartPct`, default 85, the user's choice): whether a
  microtubule (index i, resample round r) starts so is `pcg4d(seed ^ "MTFP", cx, cy, i + r x 100000)` < pct / 100, an
  address of its own, so 0 leaves every stream and every old output bit for bit. Then (x, y) uniform in the nucleus
  bounding box, kept inside the nucleus footprint (`NucleusColumnLocal`), and z uniform over the free length of that
  column: `[0, bottom - min(clearance, bottom / 2)]` under the nucleus (the room `MtObstacleBounds` leaves a path routed
  under it) and `[top + clearance, ceiling x margin]` over it; three draws per try always, at most 128 tries, else the
  surface start below. The path then goes under (start below `nucZ`) or over the nucleus by the obstacle envelope and
  heads outward by `mtDirKappa` as any other. Why: every start near the nucleus surface left the space between the
  nucleus and the coverslip nearly empty (13 % of the length below 0.5 um in the nucleus footprint; 19 % with 85 %), a
  dark patch in a low plane.
- **Start near the nucleus surface**: a point of the cytoplasm volume with density `exp(-d / lambda)`, `d` = an approximate distance to the
  nucleus surface (`mtNucleusGap`: in shape coordinates, the lateral gap `(s - W(zeta)) rDir` and the vertical gap to the
  column, combined as `gl gv / hypot(gl, gv)`, exact for a locally flat surface). Rejection sampling in the nucleus
  bounding box grown by `min(5 lambda, rMax)`, four draws per try always (so the stream position never depends on the
  geometry), at most 128 tries, then the closest valid candidate.
- **End**: a footprint point outside the nucleus footprint with density `exp(-d / lambda)`, `d` the radial gap to the
  outline: theta uniform, `d` exponential by inverse CDF, accepted with probability `r / rMax` (the polar area element).
  Twelve candidates, one picked with weight `exp(kappa (cos a - 1))`, `a` the angle between start -> end and centre ->
  start (`mtDirKappa`; 0 = any direction, so paths cross over and under the nucleus).
- **z**: the fraction-of-ceiling profile with its noise, box-smoothed with a symmetric window that shrinks toward the
  ends (a window cut on one side pulled the first points toward the inner values: a jump next to the fixed endpoint),
  then the **obstacle envelope**: per point a lower bound (top + clearance when riding over an obstacle) and an upper
  bound (ceiling x margin; bottom - clearance when going under); the shortfall is spread into a ramp of slope 1 (forward
  and backward running maxima), box-smoothed and raised back to the shortfall, lift first, then lower. The clearance
  fades in over the first 1 um of arc, so a start next to the nucleus leaves it gradually. Over or under is decided once
  per path (over when the start is above `nucZ` or there is no room below). Obstacles are a generic interface
  (`column(x, y)`, `clearance`, `goOver`), so the ER or other structures can join later.

## BrightField (2026-10-01)

Transmitted light is computed from the world's own geometry only (core `isc_optical_volume_in_window`: cytoplasm,
nucleus, microtubule volume fractions), never from added texture: a structure the world does not simulate must not
appear in brightfield. Multislice + Abbe source sum, thin screen at the phase-weighted height, margin taper against
wrap-around: see [BRIGHTFIELD.md](BRIGHTFIELD.md) for the why of each step.

## Labels, dyes and the light path (2026-10-05, issue 16)

- **Draws nest, so labelling is monotone.** A site is labelled iff its LABEL draw `u < density` -- the threshold the old
  bleaching + persistent split used, so `density = e + p` reproduces the old dye set exactly. The fluorescent fraction
  is a second draw (FLUOR) taken only for labelled dyes, and skipped at fraction 1, so a lower fraction removes dyes
  from a fixed set instead of reshuffling it. Initial ON, aux (bleach budget / pre-state budget) and orientation have
  their own channels: changing one never moves another.
- **Schedules are windowed.** A blinking dye's schedule is generated only for the blinks of `[tLo, 2 tMax)` around the
  query (a 70 % AF647 field is millions of dyes; whole lifetimes ran the JS out of memory). Determinism holds because
  the schedule is still a pure function of the dye and the window bounds only decide which blinks are emitted; the
  cover check (`horizon >= tMax && tLo <= t0`) lets a cached schedule answer a later query. DNA-PAINT keeps its 1 s
  bins (any window is O(window)).
- **Continuous populations are a separate query** (`continuousInWindow`), made per call and only for populations that
  reach the per-dye path, so the dense case (mean field) never materialises per-dye windows.
- **Mean field vs per dye is a cost switch, not a model switch.** Both give the same mean (the grid spans the FOV + the
  2 um margin since issue 16 so the PSF tails match the per-dye path; checked within 1 % total, ~4 % per pixel at low
  labelling); the per-dye path keeps shot noise per dye where it matters (sparse), the mean field keeps dense frames
  affordable. The switch is per frame on the expected emitters (density in the focal slab, or the count in the z range).
- **The per-dye running image** adds and removes unit splats only where windows start or end (a double accumulator,
  float-rounded unit splats) instead of re-splatting every dye every frame; partial frames are added by overlap.
- **The QE lives in the detected fraction**, so a dye's detected rate already holds QE(lambda); until 2026-12-18 the
  noise chain ran at QE 1 on that. Since then the detected rates are still what the images are made of (the
  expected electrons: every image and its summation order as before), each light term also carries its quantum
  efficiency q, and the camera gets the photons at the sensor with the QE per pixel ("Photons at the sensor, then
  the detector" below). BrightField, which has no dye spectrum, uses the curve at the lamp wavelength; the flat
  background the QE at the filter's centre.
- **One PSF per effective wavelength, rounded to 2 nm**: two dye states closer than that share a kernel (the kernel memo
  holds groups + 1), which keeps multi-state movies to a few kernels without a visible difference.
- **dSTORM times scale with the excitation rate** relative to the measurement's (Dempsey et al. 2011), so photons per
  blink and duty cycle stay as measured whatever the laser power; PALM activation is linear in the 405 nm intensity
  (plus the primed term).
- **Movies start at 60 s** (`start-sec`), past the dSTORM initial ON phase: the default movie shows the steady state
  without the user knowing about initial ON. The windowed schedules make the late start free.
- **A change acts from now on: the past is kept as epochs, and the core walks each dye's hazards piecewise**
  (2026-10-08, the rate history; since 2026-10-15 inside the clock map, "Exact light history" below). The past is
  segments, each in an *epoch* (the light path's and labels' kinetic inputs then: lasers, excitation filter, dichroic,
  imager concentration, dye overrides). The core walks a dye's hazards with the *same* exponential draws, consumed
  segment by segment (activation `t + E/a_i` while it lands in segment i, else `E -= a_i (s_{i+1} - t)`; ON/OFF/initial
  ON the same in scale form; the blink cycle keeps the old `t += on + off` arithmetic when both end in one segment).
  Why: re-reading the whole past at the current rates made every change act backwards -- PALM with the 405 off emptied
  the field at once (no dye had ever been activated at the new rate), a power step jumped to the look after T seconds
  at the new power. With the walk, every event before a new boundary is bit-identical to the schedule without it and
  the future follows the new rates; one segment is the old code bit for bit. DNA-PAINT changes per 1 s bin (a bin with
  a change takes each part at its own rate, 2026-10-12), so bins already shown never change. A change of dye or mode
  re-reads the past light for the new dye (the epochs' light with the current dye), since the old dye's states mean
  nothing to the new one. Light counts when a frame is *published* if it lights the sample (shutter open, power at the
  sample, and an acquisition takes it or `SampleHolder.TimeWhileIdle` = Running with a hand-opened shutter), so the
  next frame always sees it; a snap outside those counts at its take.
- **The imager background ignores depletion and exclusion from cells**: a flat offset from the concentration and the
  illuminated chamber height. Documented as such rather than modelled half-way.

## PSF pupil sampling (2026-10-07)

- **The pupil grid follows the kernel window** (`ZernikePupilSamples`, JS `pupilSamples`). The chirp-Z evaluator
  samples the pupil disc on an M x M grid with spacing dk = 2 kMax / (M - 4), so the PSF it returns is periodic with
  period 2 pi / dk = (M - 4) lambda / (2 NA). With webSMLM's fixed M = 64 that was ~14.6 um (680 nm) / ~10.9 um
  (510 nm) at NA 1.4, shorter than the 14 um wide default kernel: defocused light folded back into the window (axes
  4.7x the diagonals at 3 um defocus in the green; stepped bands of out-of-focus light in WideField, up to 3-4 sigma
  per frame). Rule: the smallest multiple of 4 in [64, 512] whose period covers the window's diagonal (light can fold
  in only from beyond it), then raised to fill the chirp-Z length (power of two >= M + size - 1, up to 512), which is
  free and shrinks the pupil-edge staircase error. Default window: 160; viewer: 140.
- **Why not more.** The geometric defocus disc (z tan theta: 18 um at 3.5 um defocus and NA 1.49) asked for 512 and
  2.5x the kernel time; measured against 768 samples, 160 is already within 9e-5 of an emitter's photons per camera
  pixel in the core, 1.3e-5 at 2-4 um and 8e-6 beyond, at NA 1.4 and 1.49, 510 and 680 nm (512 gets 1e-6 beyond 4 um).
  At 64 it was 7e-4 to 2.9e-3, 1.5e-4, 1.5e-4. `psf-pupil-samples` > 0 fixes M (64 = webSMLM, the `zernike_psf`
  fixture).

## PSF halo cut (2026-10-07)

- **What.** A blink's splat skips every camera pixel whose share of the emitter's photons is below `psf-halo-cut`
  (`WithHaloCut`, JS `withHaloCut`; MM `Renderer.PsfHaloCut`, set by `Renderer.Quality`: Fast 1e-5, Realistic 3e-6,
  Exhaustive 0). Per kernel plane and splat row dy a column span [lo, hi] (camera pixels from the emitter's pixel): the
  pixels whose largest readable block sum -- block-sum rows/columns [kc - 2 + d os, kc + os + 1 + d os], every sub-pixel
  phase and tap -- is >= threshold, divided by 1.5625 for Cubic/Fft (Catmull-Rom's sum |w| <= 1.25 per axis). The CPU
  splat (`SplatKernel.inl`), the D3D11 gather (`engine/gpu/SplatD3D11`, a span buffer) and the JS clamp each row to its span.
- **Why no renormalization.** Kept pixels stay exact and every left-out one is off by < threshold x photons; a
  renormalized cut would move the halo's light into the core instead (~0.5 % of the blink at 3e-6, 1-2 % at 1e-5,
  measured 2026-10-08 with `insiliscope_cli --splat-out`; biasing every pixel).
- **Why blinks only.** A WideField or mean-field image sums the halos of many dyes, so a per-pixel bound per dye is no
  bound on the image: cut squares or circles showed as edges of out-of-focus light (1-2 sigma per frame in the
  2026-10-07 study). Single blinks are sparse: at most 0.09 sigma per frame at 1e-5 in the same study.
- **Cost.** The spans are memoized per (kernel, threshold, interpolation); computing them is one pass over the block
  sums (~50 ms for the default kernel). On the default kernel the splat keeps ~58 % of the square's pixels at 3e-6, ~39
  % at 1e-5 (all planes alike; emitters near focus keep less).
- **Checks.** ctest `sr_render`: threshold 0 = the uncut splat bit for bit, kept pixels exact, left-out pixels <
  threshold (Nearest, Linear, Cubic, Fft).

## PSF kernel sample spacing (2026-11-03)

- **What.** The kernel is sampled at `psf-oversampling` points per camera pixel, at most: `psf-max-sample-nm`
  (MM `Renderer.PsfMaxSampleNm`, set by `Renderer.Quality`: Fast 30, Realistic 15, Exhaustive 0 = no cap; cli/viewer
  default 15) lowers it to the fewest samples that keep them at most that far apart, os = min(psf-oversampling,
  ceil(pixel / cap)) (`CappedPsfOversampling`, shared by the adapter's `BuildPsfGeneratorRequest` and the engine's
  `ScopePsfRequest`). The window stays in nm.
- **Why.** Sampling per camera pixel made a small pixel pay for detail the PSF does not have: at a 20 nm pixel the
  default 6 samples were 3.3 nm apart, the kernel 1806 samples a side, 3.5 GB and 14 s for two labels at 128 px
  (2026-11-03). The image the PSF can carry is band-limited at 2 NA / lambda (lambda / 4 NA = 89 nm Nyquist at 528 nm,
  NA 1.49); what finer samples still add is the integration over the camera pixel and the sub-pixel placement.
  Measured (engine splat vs a 1.7 nm reference, emitter swept over a 20 nm pixel, in focus, halo cut 0): worst
  relative L2 image error 0.012 % at 3.3 nm, 0.09 % at 10 nm, 0.37 % at 20 nm, 1.8 % at 60 nm, 12 % at 120 nm (528 nm,
  NA 1.49; 698 nm, NA 1.4 about half), centroid bias <= 0.06 nm up to 40 nm: a shape error, nearly independent of the
  sub-pixel position. The levels are the user's choice.
- **Not moved.** The default pixels (97.45 nm in MM, 100 nm in the cli/viewer) keep Fast's 4 and Realistic's 6
  samples (ceil(97.45 / 30) = 4, ceil(97.45 / 15) = 7): every default output bit for bit. A 20 nm pixel gets 2 (10 nm)
  at Realistic, 1 at Fast. `wf-upscale` and `blink-binned-upscale` take the largest divisor of the capped count
  (`KernelPlanePsf::ValidUpscale`).
- **Checks.** ctest `cli_probes` (the rule, the kernels' samples at 20 and 100 nm, Realistic = the defaults).

## Dim blinks (2026-10-14)

- **What.** A blink whose photons in a frame (`CollectFrameEmitters`: photons per frame x its ON share of the frame x
  brightness x the illumination) are below `blink-min-photons` is not splatted in that frame (MM
  `Renderer.BlinkMinPhotons`, set by `Renderer.Quality`: Fast 100, Realistic 50, Exhaustive 0; cli/viewer default 50).
  CPU: `RenderPhotonImage` drops it after collecting (`RenderExtras::minPhotons`, set for the blinks only); GPU:
  `CollectGpuEmitters(..., minPhotons)` (`FluorescenceSimpleGroup::minPhotons`); JS: `renderPhotonImage`'s
  `o.minPhotons`.
- **Why.** Speed (asked for by the user, 2026-10-14): a frame's dimmest blinks are mostly those that only start or end
  in it, each a whole kernel's splat for light that no localization would use. The count is known before the splat.
  The thresholds are an *estimate* of a localizable blink, not a measurement.
- **Not.** Binned frames (approximate SMLM: the same events, one FFT, no saving per event), blinks rendered mean-field,
  and the continuous populations (WideField labels, pre states, the dSTORM initial ON, per dye or mean field) keep every
  dye: dropping dim members of a dense population would darken it as a whole. Nothing is renormalized.
- **Checks.** ctest `cli_probes` (Realistic = the option defaults); until 2026-10-28 the JS reference cut the same
  blinks (100 % identical ADU).

## Blink render regimes (2026-10-08)

Blinks render per label (main group) and per frame in one of three regimes; the continuous populations keep their two
(mean field, per dye).

- **SMLM (splat).** Every event through `RenderPhotonImage` (or the adapter's GPU splat). Cost per event x footprint:
  256 px x 100 frames of DNA-PAINT took 2.9 / 22.9 / 240 s at 1 / 10 / 100 nM imager (12 threads).
- **Binned (approximate SMLM)**, `BinnedBlinks.*` (JS `binned_blinks.js`). The *same* events and the same per-event
  arithmetic as the splat (`CollectFrameEmitters`, JS `frameEmitters`: overlap, photons, illumination at the undrifted
  site, drifted position, `NearestZIndex`), deposited at the nearest cell of a grid of u = `blink-binned-upscale`
  cells per pixel (a divisor of the PSF oversampling, `KernelPlanePsf::ValidUpscale`) anchored at the FOV's pixel
  (0, 0) corner, one density per PSF plane; each occupied plane forward FFT x that plane's kernel spectrum, summed,
  one inverse, max(0, .), binned u x u. Margin R cells (no wrap-around) = the kernel radius, capped by the halo cut's
  largest radius over the planes (the cut splat draws nothing beyond it; inside it the grid kernel keeps every cell).
  FFT size `FastSize(W u + 2R, 2, no5)`: radix-5 stages were 2-3x slower per point. The kernel spectra are made on first
  use per plane and kept process-wide for the last two grids (live frames reuse them). Exact: which dyes blink, their
  photons and z plane, the fluctuation; lost: the position within a cell. Cost per FOV area: 3-4 s (u = 1), 13-20 s
  (u = 2), 30-38 s (u = 3) for the movie above at any density. Accuracy (photons): sum within 0.04 %, image relative L2
  4.3 / 2.1 / 1.8 % at u = 1 / 2 / 3 against the splat of the same events; ADU movies 0.5-2 % in the mean image (u =
  2). The C++ FFT is float (`RealFft2d`); the retired JS reference's float64 FFT gave 100 % identical ADU.
- **Mean field**, `BlinkExpectation.*`. No events: each dye's expected ON seconds in the
  frame, `ExpectedBlinkOnSeconds(mode, segments, t0, t1)`, x the detected rate x the structure's dye density image (the
  continuous populations' mean-field machinery: `BuildMeanField`, drift, per clock region with a host clock).
  - dSTORM / PALM: the chain the core walks (`dyes.cpp`): I (initial ON) -> D (first dark, activation rate) -> ON
    (1/onSec) -> B (p/onSec) | OFF ((1-p)/onSec) -> ON (1/offSec), p clamped to [0.01, 1]; piecewise constant per
    history segment; an I with initialOnSec <= 0 in a segment moves to D at once. The ON-time integral is the integral
    row of exp(Q T) for the 6x6 generator augmented with an integral state (scaling and squaring to ||A|| <= 0.5,
    Taylor order 16, `std::exp` only in DNA-PAINT; no jsm needed: the same double operations in the same order on both
    sides).
  - DNA-PAINT: per 1 s bin and per part of it in one history segment (the core's pieces, below), rate x the exact
    integral over a uniform start in that part of the overlap of a
    min(Exp(tau), 20 tau) blink with [t0, t1) (piecewise closed form at the cut points t0, t1, t0 - 20 tau, t1 - 20 tau).
  - Not modelled: the core's 1000-blink cap per dye and its normal approximation above 30 counts per bin (both
    negligible at real rates).
  - Checked against the core's own blinks (ctest `blink_regimes`, ~2e5 dyes; a first run on 1e7 dyes gave -0.18,
    +0.08, -0.05, +0.05 %): dSTORM initial ON / steady / A-B-A history, PALM +- history, DNA-PAINT +- a history step
    inside a bin, all within 2 sigma (per-dye sums: one dye's blinks are correlated).
- **Why blink mean field is off by default.** Continuous mean field is exact up to shot noise (a sum of independent
  Poisson emitters is one Poisson draw around the summed mean). Blinks are not: which dyes are ON is the signal, and the
  blink fluctuation's variance is about (photons per event) x the shot-noise variance. A mean-field blink movie has the
  right total (+0.1 % at 20 nM DNA-PAINT) but only shot noise frame to frame (std 41 vs 126 ADU): a speed / visual
  approximation, never SMLM data. Thresholds 1e9 = off.
- **Decision.** Mean field first, before the events query (so a mean-field frame draws no events and a movie
  mean-field throughout queries none), from the expected ON emitters at the reference clock (start-sec, or the host
  clock at the FOV centre): `nSlab x onFrac / FOV area > blink-mean-field-density-per-um2` or `nZ x onFrac >
  blink-mean-field-max-emitters` (nZ the structure's dyes in the query rect and z range, nSlab in the FOV within
  `mean-field-slab-nm`, `CountDyes`, half-open). Else binned when the frame's ON emitters (overlap-weighted, what the
  splat would draw) per um^2 of the *FOV* (not the slab: the splat costs per event wherever it is, the FFT per area)
  exceed `blink-binned-density-per-um2` (12.5; the measured splat/binned break-even at u = 2 is ~10 nM DNA-PAINT, ~10 ON
  per um^2: 12.5 sits just above it, 2026-10-09) or
  in all `blink-binned-max-emitters` (1e9). Unlike the continuous populations the regime can go both ways in a movie.
  Not available: blink mean field with a host clock *and* drift (the weighted scene does not follow drift).
- **Host GPU.** `FluorescenceSimpleGroup::splatFrame[f]`: the adapter's GPU splats only the SMLM frames; the binned
  and mean-field frames' blinks come with the populations (`populationsOnly`) as the extra photon image.
- **Faster FFT** found on the way: `RealFft2d` allocated its line buffers per block of lines; with 12 threads the
  Windows heap serialized them (a 432^2 transform 75-100 ms in a movie vs 5-10 ms alone). Per-thread scratch
  (`LineScratch`), bit-identical; the WideField / mean-field path gains too.

## DNA-origami nanorulers (2026-10-12)

A second specimen (`specimen` 1, `data/specimens.json`): a field of DNA-origami rods on the coverslip
(`engine/structure/origami.*`; designs `data/origami/designs.json` ->
`tools/gen_origami_designs.mjs`). The model reference is the user's `tools/origami_reference/origami_bend.py`; the public
description is `docs/samples/nanorulers/index.md`.

- **Why a specimen switch in the core, not a second world type.** The photophysics (labels, schedules, persistent
  DNA-PAINT cover, rate history, events / continuous / density3d / site queries) needs per site only `(h1, k, n,
  structure)`. So the origami world yields its sites as dye blocks with their own address (`BlockKey` cx, cy, mtIndex
  = tile x, tile y, molecule i; k = spot, n = ring position) and structure 1; everything downstream is unchanged and a
  cell field world is bit-identical to before (golden CellField lines, `adapter_pixel_hash`). Structures are global
  (`ISC_STRUCT_COUNT` 2); a world yields only its specimen's.
- **Field.** 2 um tiles, a Poisson count per tile (`density` x 4 um^2, inversion of one draw, cap 4096), Matern type
  II thinning against the 3x3 tiles (priority, then ty, tx, i break ties), so the result is a pure function of the tile
  and its neighbours: any window, any order. Placement draws are on `seed ^ ORIGAMI_SALT`, bending and landing on the
  molecule hash `h1`: changing Lp never moves or turns a rod.
- **Bending: a 2D worm-like chain** (the rod lies on the glass). n = max(8, ceil(L / (D/2))) segments, dtheta = z
  sqrt(ds / Lp) per segment, exact circular arcs (sinc form; half-angle 0 handled), placed with the chord along the
  yaw and its midpoint at the position (the "aligned" frame of `origami_bend.py`). The normals are Box-Muller on
  `pcg4d(h1, K_BEND, i >> 1, 0)` (cos for even i, sin for odd) with `jsm::` math, so C++ = JS bit for bit; the
  cross-check (`tools/origami_reference/crosscheck.py`, frozen in `tests/parity/origami_bend_ref.inc`) feeds
  `origami_bend.py` the same normals: same sites to 1e-14 nm. Statistics (checked in `world_checks.origami`): end-angle variance L/Lp, tangent
  correlation e^(-s/2Lp), <R^2> of the 2D chain. Fold-over (|kappa| D/2 >= 1) counted, kept.
- **Default Lp 1500 nm** (*estimate*): measured bending persistence lengths of origami bundles are 0.74-1 um (4HB),
  1-3 um (6HB), 3-8.2 um (8HB) (chhabra2020); a 12-helix rod is stiffer, so 1500 leans soft.
- **Sites.** Each spot is a ring of 5 strand positions (radius D/2, a modelling choice: no published count per spot);
  `origamiStrandsPerSpot` N keeps ring positions 0..N-1 (the same subset on every rod, so a lower N is a design change,
  not a labelling one). Incorporation is the label's density draw (`DYE_CH::LABEL`, the label %), the linker an
  outward half-ball (radius `origamiLinkerNm`). **v1 is 2D:** every strand at the axis height, attach + D/2 = 13.5 nm;
  `origamiHeights` 1 keeps the ring heights (the 3D path, unvalidated). The engine's default focus on a nanoruler world
  is that height (`isc_origami_heights`).
- **BrightField.** The optical volume of an origami world is empty (13 nm of DNA gives no contrast at these NAs; the
  BRIGHTFIELD.md rule), so BrightField frames hold lamp and noise only.
- **Site spacing and 2D origami (2026-10-13).** Spots are stored in lattice units (u along the body, v across, from its
  centre; the generator expands them) and placed at units x `origamiSpacingNm` (default 80, one value for all designs).
  The body follows: length = lengthUnits s + 2 endNm, in-plane width = widthUnits s + widthNm, height fixed. The rod
  (`Nanoruler`; was `Nanoruler80`) has spots at u = -1, 0, 1 and 20 nm ends: at s = 80 these are the old doubles
  exactly (x = -80, 0, 80, L = 200), so every 80 nm output is unchanged; another s is another L, hence another segment
  count and other bend draws (a different molecule, placement unchanged). A plate (`TUDelftLogo`) is a flat-topped hex
  map (odd-q-down, neighbour distance s; generator constants sqrt(3)/2 printed shortest-round-trip so C++ = JS), the
  bounding box of all cols x rows hexagons, rigid (`ORIGAMI_MIN_SEGMENTS` straight segments: transform = identity,
  outline = the rectangle), landing `flat` (roll 0, never mirrored: image rows = +y as on the camera and screen), one
  strand per cell on the top face (surface point (u s, v s, H/2), linker half-ball about +z: the rod formula at a =
  90 deg written out, so no cos(pi/2) rounding).
- **Not implemented** (schema slots, validated as "not implemented"): cuboid / mesh bodies, 3D bending, stiffness
  patches, built-in curvature, explicit strand lists, face-down plates; broken or misfolded rulers.

## DNA-PAINT rate changes act at once (2026-10-12)

The persistent (DNA-PAINT) blinks are drawn per site and 1 s bin (`PersistentGen`, `engine/structure/dyes.cpp`). Under a rate history a bin used to take the kinetics of the segment holding its start, so a change of
imager concentration showed from the next whole second (the free-imager background, computed per frame, changed at
once: users saw the background move and not the blinks). Now a bin with a segment start inside it is cut in pieces:

- **Piece 0** = the bin's own draws (count, starts, ON times, brightness: the old addresses and arithmetic) at the
  bin-start segment's kinetics, keeping only the blinks starting before the next segment's start. So everything before
  a change stays as it was shown (earlier bins and the bin's first part), and a bin without a change is bit for bit
  the old one (golden, `adapter_pixel_hash`, every movie without a history unchanged).
- **Piece i** (each later segment starting inside the bin): its own Poisson count at its rate x its length, starts
  uniform in its part, ON time and brightness from its segment, on draw channels 8 i + purpose and ids j | i << 24.
- Why not one count over the bin at the integrated rate (inverse-CDF starts)? That redraws the part before the
  change: a blink already on screen would vanish or move when the concentration is changed.
- A union of Poisson processes on disjoint intervals is the inhomogeneous process: exact. The mean-field expectation
  (`BlinkExpectation`) integrates per piece the same way. Checks: `world_checks.kinetics_history` (x10 at 60.4 s: the
  blinks before it unchanged, 1612 -> 16204 in [60.4, 61)), ctest `blink_regimes`
  (expectation vs the core across straddled bins, -0.2 sigma). In MM a 1 -> 10 nM step shows in the next frames; only
  the imagers bound at the change finish their ON time (~50 ms).

## Nuclear pore complexes, a second cell-field target (2026-10-12, issue 15)

The cell field's second labelled structure (`ISC_STRUCT_NPC` 1; the nanorulers' docking strands moved to 2, and to 3
with the lamina), imaged
together with the microtubules, each with its own label. `engine/structure/cell_pores.*`
(`NucSurfaceMesh`, `BuildNpcsForCell`), frozen by the golden `npcs` lines.

- **One pore = webSMLM's Nup96 model**: 2 rings at -+ sep/2 along the pore axis x 8 corners x 4 arc points (phi =
  -+22.5 / -+67.5 deg on an arc of radius spread/2 around the corner at R), 64 attachment points, ring 0 the
  nucleoplasmic one (inside). R 53.5 nm (webSMLM; thevathasan2019 measured 53.7), sep 50 nm, spread 12 nm. webSMLM's
  TopDown/Sideways orientation and bowl curvature are dropped: the real envelope gives every orientation.
- **Placement: uniform by area over the whole envelope.** A fixed parametric surface mesh (128 angles x 64 side bands
  in alpha, 16 rings per widened cap) with flat triangle areas and a running CDF, not rejection sampling: the side's
  area element is unbounded at zeta = -1 when the base is widened (`nucFBot` > 0, the default). A candidate is a
  triangle by area, a uniform barycentric point mapped back to surface parameters and evaluated exactly, so the centre
  lies on the membrane (apex triangles use the polar rule: no bunching at the poles). The pore axis is the outward
  normal (central differences, delta 1e-5; the face normal where they vanish), the ring orientation a Duff et al. 2017
  frame turned by a uniform angle. Candidate i is `pcg4d(seed ^ 0x4E504331, cx, cy, i)`: address-based, no stream.
- **Count and spacing.** N = round(density x area), not Poisson: a lower density keeps a subset of the same pores.
  A candidate closer than `npcMinDistNm` (180 nm; a pore is ~120 nm across: maeshima2006) to an accepted centre is rejected
  and the next one drawn, up to 50 N candidates; above the jamming density (~17 /um^2 at 200 nm) fewer pores result.
  Default 8 /um^2 (the user's choice, 2026-10-13; was 12; measured interphase densities are 5-8.6 /um^2, maeshima2006,
  dultz2010).
- **Dyes.** Per cell `H1 = pcg4d(seed ^ 0x4E504344, cx, cy, 0).a`, site (k = attachment point, n = candidate index):
  the microtubules' `DYE_CH` channels, so labelling, schedules and orientation work unchanged and the pores' dyes are
  independent of the microtubules'. Dye blocks are the pores whose centre lies in one cell-local 1 um cube, walked
  after the cell's microtubule blocks (`BlockKey` {cx, cy, structure, element, block}).
- **No cell moves**: `PackingFingerprint` and the pack keys skip `npc*`, `ISC_WORLD_VERSION` stays, the block caches stay
  valid. Pores add no BrightField contrast (BRIGHTFIELD.md).

## Nuclear lamina, a third cell-field target (2026-10-27)

The lamina under the nuclear envelope as a third labelled cell-field structure (`ISC_STRUCT_LAMIN` 2; the docking
strands moved to 3, ABI 16). For now a **random stand-in** for the lamin network: points, not filaments, placed
independently; the placement lives in one function (`BuildLaminForCell`, `engine/structure/cell_pores.*`) so a network (meshwork, filaments) can replace it later. Checks: the golden `lamin`
lines, `world_checks.lamin`.

- **Placement: uniform by area over the whole envelope**, on the pores' surface mesh (`nucSurfaceMesh`; the sampling
  `nucSamplePoint` / `nucPointNormal` was factored out of `buildNpcsForCell` with the pores' draws unchanged). Candidate
  i is `pcg4d(seed ^ 0x4C414D31 ("LAM1"), cx, cy, i)`; N = round(`laminDensity` x area), at most 50 N candidates.
- **No point at a pore**: a candidate within `laminNpcExclNm` / 2 (40 nm diameter, the user's choice; *estimate*) of
  a pore centre (3D distance, a hash grid of the pore centres; the answer of testing every pore) is rejected. The pores
  are the geometric ones (`npcDensity`), labelled or not; the lamin params never move a pore. No lamina-lamina spacing.
- **Density**: the engine's `lamin-density` 2000 per um^2 (the user's choice, 2026-10-27, was 50; *estimate*; 100 to
  10000 in the viewer and MM); the core's `laminDensity`
  defaults to **0**, so a world with the default labels (the goldens, webSMLM's block) has no lamina.
- **Dyes**: one docking site per point (k = 0, n = the candidate index); per cell `H1 = pcg4d(seed ^ 0x4C414D44
  ("LAMD"), cx, cy, 0).a` and the `DYE_CH` channels, so labelling, schedules and orientation work unchanged. The label
  linkage starts at the point along a **uniform random direction** (`u = 2 unit(pcgA(H1, 1, n, LINK_U)) - 1`, `phi = 2 pi
  unit(pcgA(H1, 1, n, LINK_PHI))`: the unused site address k = 1; the user's choice, 2026-10-27, no side of the envelope
  preferred; it pointed inward before), attachNm
  0; the built-in ("Legacy") linkage is the dye on the point. Dye blocks: the points in one cell-local 1 um cube, after
  the pores' blocks. A Fixed orientation is about the outward normal (Duff frame).
- **Off by default**: the registry's `defaultDye: "None"` makes `lamin-dye` default to None (engine, viewer, MM), so
  every default output is unchanged. Typical labels (anti-lamin antibodies, lamin-FP fusions): DNA-PAINT Cy3B 70 %,
  dSTORM AF647 70 %, PALM mEos3.2 58 %, WideField mEGFP 100 %, linkage IgG2-PAINT; DNA-PAINT kinetics as the pores'
  (*estimates*).
- **No cell moves**: `PackingFingerprint` and the pack keys skip `lamin*`, `ISC_WORLD_VERSION` stays. No BrightField
  contrast (BRIGHTFIELD.md: only simulated structures, and the lamina is no volume).

## Label linkage: binder, linker, dye (2026-10-12)

One model of the dye-to-structure distance for every structure (`LinkageOffset`, `engine/structure/dyes.*`, JS `linkedDye`):

- **Binder** (the probe: antibodies, a nanobody, SNAP/Halo, a fusion FP, a docking strand): its rigid end is the binding
  site + a (attachNm + binderNm) along the structure's axis a (microtubules: the protofilament's radial direction,
  attachNm 12.5; pores: the corner's direction, attachNm 0), as **one product**, so the old numbers are bit-identical.
  Its **flexibility** (binderFlexNm > 0 only) adds a point uniform in a ball (`DYE_CH` BIND_U / BIND_PHI / BIND_R).
- **Linker** (chemical, probe to dye): uniform direction, length uniform in volume in [min, max] (cubes as `l*l*l`).
- **Presets** (`library.json` `linkagePresets`, with sources): antibody shells from fruh2021 Table 1 (binder = shell
  radius - 12.5 nm, flexibility = FWHM / sqrt 2, linker 0.5 nm), nanobody, nanobody + docking strand, SNAP/Halo
  (nieves2019), FP; the splits within the measured bounds are estimates. `Legacy` = the numbers before the model
  (microtubules binder 12, linker 2-5; pores 0, 2-5); a label without a linkage (the core's default, NaN in the ABI)
  keeps them. Defaults (the user's, 2026-10-12): microtubules IgG2-PAINT, pores SNAP-Halo. This moved every default
  microtubule dye (new reference images, `adapter_pixel_hash`).

## Excitation geometry: epi, HILO, TIRF (2026-10-13)

One slider moves the laser spot across the objective's back focal plane (option `illum-bfp`, u): 0 = the centre
(epi), 1 = the critical angle, > 1 = TIRF up to the pupil edge u_max = NA / n_s; beyond it the spot is clipped and no
light reaches the sample (dyes and imager dark; the autofluorescence background, a camera-side term, stays). C++
`engine/lightfield/Excitation.*`.

- **Why u = r / r_crit.** The sine condition makes the BFP radius proportional to n_i sin(theta_i), so moving the spot
  linearly is linear in u = n_i sin(theta_i) / n_s, and the critical angle sits at u = 1 for every objective and
  medium (n_s = `bf-n-medium`, 1.337). The 1.40 objective's edge is 1.047, the 1.49's 1.114, a water objective's < 1.
- **The beam.** The in-plane profile P (Flat, Gaussian, FlatTop: the logistic-edged disc of the SMLM Challenge
  simulator, sage2019), FWHM as % of the FOV's longer side (its width when square; the width before 2026-11-18) (default Gaussian 100 %; FlatTop until 2026-10-20), centred on the optical axis. On a plane at
  height z it lands as P((x - (z - z_p) tan theta_s) cos theta_i, y): stretched along x by 1 / cos theta_i, and below
  the critical angle moving with z, so an inclined beam is an inclined **sheet** (HILO, tokunaga2008) crossing the axis
  at the focal plane z_p (the movie's focus). Its thickness on the axis is W / (tan theta_s cos theta_i).
- **The field factor F** = |E|^2 in the sample over its epi value, so the lasers' kW/cm^2 "at the sample" keep their
  meaning at u = 0: below the critical angle the Fresnel transmissions (bornwolf1999 1.5.2), above it Axelrod's
  evanescent intensities I_s, I_p (axelrod2001 eqs. 2-3) decaying as exp(-z / d), d = lambda / (4 pi n_s sqrt(u^2 -
  1)) (axelrod2001 eq. 1; ctest `excitation` reproduces axelrod1981's 120 nm example). The mean of s and p (*estimate*:
  unpolarised or circular light). F is continuous at u = 1 and peaks there at ~4 (the interface enhancement is a gain,
  not an artefact); the plane-wave limits diverge at u = 1 (a grazing sheet, an infinite depth), and a real spot has a
  width in the BFP, so u keeps 1e-3 away from 1.
- **Several lines.** d depends on lambda: each dye state's factor mixes its lines' factors by its excitation share per
  line (`lineShares`).
- **Uniform = the old paths.** Flat at u = 0 is exactly 1 everywhere and every renderer skips the factor: outputs are
  bit for bit the old ones. The default (Gaussian 100 %, FlatTop 100 % before 2026-10-20) is not uniform: it moved every default image.
- **Where it acts.** Blinks: photons x the factor at the emitter (`CollectFrameEmitters`, the running images' unit
  splats, the per-dye windows). Mean-field populations: per WideField plane and grid cell F x lateral(cell, plane
  centre) x the plane's exact mean of the depth decay (a 25 nm plane at d = 100 nm would be biased by its centre value);
  planes below the coverslip take z = 0's factor. The DNA-PAINT free imager: the background per pixel is the imager rate
  per um of lit column x the **collected column** over the chamber (`chamber-height-um`, now a real 100 um,
  *estimate*: tape and flow chambers): the factor at each height, convolved with the spread of a dye's light at that
  defocus (|z - z_f| tan theta; emission isotropic, weighted by the Fresnel power transmittance into the glass,
  bornwolf1999 1.5.3, collected at equal power per object-space solid angle up to the NA, richards1959). Fixed on
  purpose: the plain column (the factor straight above the pixel) counted the whole 100 um of an epi chamber, ~8x too
  much, because the light from far above the focus spreads over a disc much wider than the beam: epi's column is about
  the beam's radius (isotropic, on the axis of a disc of radius a: int 1 - d / sqrt(a^2 + d^2) ~ a), TIRF ~ F d, HILO
  about the sheet. Quadrature (excitation.js `imagerMap` = Excitation::ImagerMap): angles at 16-point Gauss-Legendre
  quantiles of the collected distribution in cos theta (equal-weight midpoints were 3 % low: the tail of wide rings),
  24 directions per ring, z intervals growing 1.15x from 50 nm around the focus (TIRF: 64 over 30 decay lengths, each
  with its exact depth integral), on a node grid a third of the profile's edge (or sigma) apart, at least a pixel, at
  most 64 per side, bilinear between; a Flat beam keeps the plain column (a laterally infinite beam: the spread changes
  nothing). **Focus grid:** the map (both parts: the flat background x the footprint, and the imager) is made at foci
  k x 0.25 um and blended linearly between the two around the focus (exact on the grid, so the default 0.5 um is
  unchanged); fixed on purpose: a map per focus cost ~0.2 s per z step in MM's live mode, plus a full GPU re-setup
  (now: the per-pixel statics alone, `PrepareLiveGpu`). The adapter caches the grid's maps (`BgMapCache`, 12 slices /
  192 MB) and makes the neighbours ahead on a worker (`SetBackgroundMapPrefetch`, native only). Left out: the medium / glass index mismatch, near-field emission, imager depletion. That is why
  DNA-PAINT is done in HILO or TIRF: the light presets of the DNA-PAINT modes set u = 0.95 (HILO), the nanorulers'
  specimen u = 1.03 (TIRF, under the 1.40 objective's pupil edge; both *estimates*); in epi the nanorulers' 20 nM
  imager over 100 um saturates the camera.
- **The kinetics follow the local light**, every dye at the dose at its own (x, y, z), on every consumer (MM, cli,
  viewer): the clock map, "Exact light history" below. DNA-PAINT binding does not depend on the light
  (photons x the factor only). The check: a Flat HILO beam (one F everywhere) = epi with every laser x F, per mode
  (ctest `excitation`: 100 % identical ADU).
- **Live under drift** (MM, fixed on purpose): the drift's z part enters a frame's focus on a 10 nm grid (the stage's
  own z stays exact), and the mean-field scenes stay posed at an anchor within 1 um of the FOV, their images shifted to
  it by a phase ramp (`FluorescenceMovie::AnchorMeanField`, the drift movies' `RenderShiftedImages`; the beam's axis
  offset in the plane factor). Before, each frame's new pose and focus refocused every mean-field scene and rebuilt its
  bleach basis, ~0.6 s per frame (dSTORM's initial-ON dyes under HILO: 1.5 -> 12 fps at 10 ms).
- **Known approximations.** The factor is read at the sample's undrifted place (drift is small against the beam);
  supercritical-angle emission (TIRF's collection gain near the interface) and the beam's angular spread in the BFP
  are not modelled; the incidence plane is the camera x axis.

## Structured illumination: beams in the back focal plane, the frame program (2026-10-30)

The light as a set of coherent beams, each a spot in the objective's back focal plane (BFP), interfering in the sample
(`engine/lightfield/SimPattern.*`, `Excitation.*`; options `sim-type` and the beam matrix, spec/PORT.md 28). The single beam
of "Excitation geometry" above is the one-beam case and stays its old arithmetic bit for bit (no beam set: `sim-type`
Off and no matrix).

- **A beam is a spot in the BFP.** Position (ux, uy) in u units (sin theta_s = |u| in the medium: the plane wave's
  direction; |u| > 1 evanescent, beyond NA / n_s clipped, as the single beam), **spot size** (the Gaussian spot's 1/e^2
  radius in the pupil, um; 0 = the legacy width `illum-fwhm`), **entry tilt** (the bundle's angle into the BFP, two
  axes), amplitude, phase (turns), polarization (an angle a: 0 s, perpendicular to the plane of incidence, 90 p; an
  ellipticity phase, 0.25 = circular), a phase step per phase index and the laser line it carries (0 = every line;
  reserved: the powers stay the lines'). The pupil's physical radius is f_obj NA with f_obj = `tube-length-mm` /
  `magnification` (200 mm / 100). Pupil and sample are a Fourier pair: a Gaussian spot of radius w_b is exactly a
  Gaussian beam of 1/e^2 radius w_s = lambda f_obj / (pi w_b) in the sample (the Rayleigh range of a beam wider than
  ~5 um is far beyond the sample's height, so the envelope does not change over it), so **the spot size sets the
  envelope's width** (`illum-profile` stays the envelope's *shape*: Gaussian, FlatTop -- the SMLM Challenge's soft
  disc, whose pupil field is not Gaussian but whose width follows the same pair -- or Flat; a beam with no spot size
  takes the width from `illum-fwhm` through the pair, the same sigma as before; the readouts give the equivalent spot
  radius); **the tilt moves the envelope's centre** by f_obj tan(tilt) (a ray through the BFP at an angle lands
  off-axis: the measured central-beam offsets of a fibre-bundle lattice-SIM setup are this). The envelope widths of a
  spot size are made at the strongest line at the sample (a 488 nm beam through the same spot is 24 % narrower:
  left out, *estimate*).
- **The field of a beam** in the sample, over the epi amplitude t0 (so |E|^2 = the single beam's F): below the
  critical angle the Fresnel amplitudes t_s, t_p (bornwolf1999 1.5.2) on the vectors s = (-sin phi, cos phi, 0) and
  p = (cos theta_s cos phi, cos theta_s sin phi, -sin theta_s), **both negated on the left half-plane**
  (`BeamFrameSign`: cos phi < 0, or the -y axis) so that a beam and its opposite carry the same lab field for the
  same amplitude, as one grating's +1 and -1 orders do (the user's choice, 2026-10-31; before, opposite beams had
  opposite lab fields, a half-turn phase on one, which put SIM3D's and the lattice's centre-side fringes at zero in
  the in-phase plane -- with equal fields SIM3D's first order is maximal there, ctest); above it Axelrod's evanescent components with their
  phases (axelrod1984: E_y for s, E_x and E_z a quarter turn apart for p, delta_s and delta_p; their |.|^2 are
  axelrod2001's I_s and I_p of the single beam), the amplitude decaying as exp(-z / 2 d). The polarization state is
  cos a E_s + sin a e^{i 2 pi ellip} E_p; the LinearX choice puts the pupil field along the lab x axis (its s part
  -sin phi, p part cos phi in the beam's signed frame);
  Unpolarized is the mean of the all-s and the all-p patterns (the single beam's "mean of s and p"). Each beam's
  envelope is stretched by 1 / cos theta_i along its azimuth and moves with height as the single beam's does.
- **The pattern** I(r) = |sum_j sqrt(P_j(r)) E_j(r)|^2 is compiled per laser line into terms (`CompilePattern`): the
  DC terms (per beam: its |E|^2, envelope and decay -- the single-beam physics) and one fringe per pair (j, l): 2 |E_j
  . E_l*| sqrt(P_j P_l) exp(-z / d_jl) cos(q . r + kz z + phi_j - phi_l + arg(E_j . E_l*)), lateral q = k0 n_s (u_j -
  u_l), axial kz = k0 n_s (cos theta_j - cos theta_l) for propagating beams, 1 / d_jl = 1 / 2 d_j + 1 / 2 d_l over the
  evanescent ones. Two beams at +-u make a fringe of period lambda / (2 n_s u), contrast 1 when s-polarized and |cos 2
  theta_s| when p-polarized (the p vectors' lateral parts oppose); beyond the critical angle the fringe stays and decays
  (TIRF-SIM, kner2009). **The axial anchor** (`sim-anchor`, 2026-10-31): the beams are in phase at the focal plane
  (Focus, default: a grating or SLM conjugate to the focal plane, so the fringes move with the focus and the sample
  moves through them -- the stage or the objective, the same relative motion; the terms' phases carry -kz z_focus,
  `CompilePattern`'s zRefUm; Brudanin's SIM package anchors its harmonics at the PSF's centre too) or at the coverslip
  (Coverslip: the fringes fixed to the sample, an illumination that does not move with the focus; the only behaviour
  before 2026-10-31). The evanescent decay is from the coverslip in both. Under z drift the pattern is still read at
  the undrifted site (below). ctest `sim_pattern`: the compiled terms equal the explicit field sum written out independently
  (the user's pattern_at_z / pattern_at_z_with_polarization3 in physical units) for every type, polarization and a
  tilted, phased custom set, 4320 points to 1e-9.
- **The types.** `sim-type` SIM2D: two beams at +-r, 3 phases x 3 orientations (gustafsson2000; the orientations 180 /
  3 degrees apart); SIM3D: + the centre beam (`sim-centre-amp`, 1, *estimate*), 5 phases x 3 orientations
  (gustafsson2008); LatticeSIM2D: +-x and +-y, 9 phases, one orientation; LatticeSIM3D: + the centre, 13 phases (the
  five-beam lattice of Zeiss's Lattice SIM, whose phase count is published; the x and y pairs step 2 : 3, the user's
  scheme); Custom: the matrix alone. r = `illum-bfp` (the BFP slider is the beams' radius: past 1 TIRF-SIM, the
  Illumination group's Epi / HILO / TIRF presets apply to the pattern); a type pick sets it to the type's default (2D
  0.95; 3D and the lattices 0.9; *estimates*) and the polarization to S (every type's proper one; the lattice's
  "orthogonal pairs" = S: the x pair and the y pair do not interfere; Circular is the alternative one picks).
  LatticeSIM3D's centre beam is linear at 45 degrees (diagonal) under S and P (the user's choice, 2026-10-31;
  circular on 2026-10-30): it interferes with both pairs alike and in phase, so both first-order fringes peak in the
  in-phase plane together and vanish half an axial period up; a circular centre (the matrix's ellip 0.25) puts the two
  a quarter axial period apart (one on where the other is off), an s- or p-polarized one favours one pair.
- **The frame program** (`FrameLightAt`, `PatternStateAt`): frame f (the sample's frame counter: the movie's f plus
  `frame0`, which a live producer passes from its counter -- not a user setting; a stack starts at 0) -> (angle index,
  phase index) in AngleMajor order (every phase of an orientation, then the next: gustafsson2008) or PhaseMajor. The
  orientation rotates every beam (position, tilt) by angle x 180 / nAngles + `sim-angle0-deg`; the phase adds
  phaseStep_j x (phase + `sim-phase0`) / nPhases turns to beam j. **phaseStep** is the per-beam column that moves the
  pattern between phase frames: a pair with steps +s / -s moves its fringe by 2 s / nPhases of a period per frame.
  Steps: SIM2D +1 / -1 (3 phases), SIM3D +1 / -1, centre 0 (5), LatticeSIM2D +1 / -1, +2 / -2 (9), LatticeSIM3D
  +2 / -2, +3 / -3 (13). Each set makes every order's phase shift distinct mod nPhases -- the orders are the distinct
  lateral q up to sign, a fringe between beams j, l shifting by (step_j - step_l) / nPhases of a turn -- which is what
  a reconstruction needs to separate them (`OrdersSeparate`, ctest; the lattice ratios are *estimates* that satisfy
  it). The program is a general mechanism (`FrameLight` carries a `scale` reserved for a stroboscopic light): a light
  that depends on the frame number goes through it.
- **The phase matrix** (Expert, 2026-11-23; `Lasers.PatternPhaseMatrix`, keys `sim-pair-phase.<s>.<k>`, cli
  `--sim-phase-matrix "<rows>"`): the phases as the **phase difference between opposing beams** (the user's ask: a
  per-frame position in phase steps, the first version, was awkward for the lattices). Rows: the states of the cycle
  (orientation a's phase p at row s = a x nPhases + p, whatever `sim-order`); columns: the opposing pairs
  (`OpposingPairs`: beams at opposite BFP positions with the same line, in the order of their first beams -- SIM2D and
  SIM3D the side pair, the lattices the x pair then the y pair; a centre beam is in none); an entry is the first
  beam's phase minus its opposite's in degrees, which moves that pair's fringe by the same (a centre beam's fringes
  with the pair by half). Given, the pair's beams take the common part of the program, (step_j + step_l) / 2 x (phase
  + `sim-phase0`) / nPhases turns (0 for the built-in symmetric pairs), +- half the difference; unpaired beams step
  as before. The default is the program's difference, 360 (step_j - step_l) (phase + `sim-phase0`) / nPhases degrees
  (SIM2D 0 240 480; LatticeSIM3D 110.77 x p and 166.15 x p), not reduced mod 360 (the half on each beam is what a
  centre beam sees). Without a matrix the program's arithmetic is untouched (bit for bit); the program given as the
  matrix agrees within rounding. Entries outside the program's states x pairs are left out, missing ones are the
  program's; MM and the viewer take a typed matrix only in the program's shape, and another `sim-phases` /
  `sim-angles`, a Pattern pick or an empty text goes back to the program. The kinetics stay on the cycle mean of the
  components (the beams' incoherent sum), as for any phase setting: uneven phases leave a fringe in the frames' true
  mean that the light history does not carry.
- **Phase drift** (Expert): each beam's phase takes a random walk, sigma turns per sqrt s (counter-based pcg4d on
  seed ^ "SIMP", frame, beam: one path per seed on every consumer, as the sample drift), plus a linear drift of
  phaseStep_j x rate x t (the pattern slides along its stepping direction). The walk is a sum over the frames before
  (O(f), once per movie).
- **The blink modes' continuous dyes glow under the cycle mean (the user's choice, 2026-10-31).** dSTORM's initial
  ON and PALM's pre state (`Population::meanLight`) render at the cycle's mean light: one mean-field node (pattern
  state -1, `ExcitePlaneFactor::cycleMean` = `Excitation::MeanPlaneMean`), per-dye windows at `MeanExciteAt`, their
  running image carried as without a pattern. A state's scene under the frame's pattern cannot keep a bleach basis
  live (the other states light its dyes between its visits, and a basis of ~12 images per state outlasts too few
  visits in its 4 s span), so it made one image per frame from streamed spectra: dSTORM-SIM live ~6x Off. Over a
  full cycle the photons agree (SIM2D, 9 frames, beams at 0.8: totals 0.03 %, per pixel 1.2 % rms). Quality
  Exhaustive (`sim-frame-pattern-continuous` 1) keeps the frame's pattern. Blinks and WideField dyes always take
  it.
- **The kinetics run on the cycle mean (the user's choice, 2026-10-30).** The pattern summed over a full phase cycle is
  nPhases x nAngles x the beams' incoherent sum (the fringes cancel exactly; ctest: 1e-10), so the dose a dye takes
  over a cycle is the mean light's. The light history records that mean: one chapter per beam set with **one
  component per beam of the cycle** (every orientation's beams, each at 1 / nAngles) -- the single beam's physics at
  the beam's own azimuth, angle, F (by its polarization) and envelope (its own grid and footprint, sheared along its
  azimuth, stretched, centred by its tilt; `Chapter::Comp`, a clock-map term per component and record: no core ABI
  change, the terms' (sx, sy) shears were there) -- and the dyes' clocks (bleaching, dSTORM switching, PALM
  activation, the background fade) run on it; ctest `history_check` (SIM3D: 9 components; TIRF-SIM). Fixed on purpose:
  the history's lattice (0.25 um, 15.6 nm at the finest) cannot hold a 200 nm fringe (~3 nm nodes, ~30 MB per frame,
  and every dye's dose recomputed every frame), and a chapter per phase state would grow without bound. The
  **emission** uses the exact pattern of each frame: a blink's photons x the pattern at its site in its frame
  (`CollectFrameEmitters`' events carry the frame's factor), a per-dye population's windows re-splatted every frame
  (no running-image carry under a varying pattern), the mean field one scene per pattern state the movie's frames
  take (each under its state's plane factor: the pattern's exact mean over the cell (sinc over the cell) and the
  plane (the damped cosine's integral), `Excitation::PlaneMean`; the state's plane spectra and bleach basis stay
  cached while the pattern steps; `MovieCache::meanField` slots per (population, state), a phase drift giving every
  frame its own state), the background's flat part x the frame's pattern on the coverslip (memoized per state), the
  **beads** at the frame's pattern over the frame's beams' incoherent sum, **both averaged over the bead's volume**
  (`Pattern::BallMean`, the user's choice 2026-10-31: a bead wider than a fringe is never dark; per term the ball's
  form factor 3 (sin k - k cos k) / k^3 at k = r |(q, kz + i / d)|, exact for the plane-wave terms, the envelopes at
  the centre; their rate and bleaching on the mean), the **fluorescent slide** with the frame's fringes
  (`SlideFringes`, `SlideFringesFor`): a cosine of lateral frequency q at height z is imaged attenuated and shifted by
  the PSF's OTF at (q, its defocus) -- the slide's whole-column model (the mean light collected defocused) extended to
  the fringes, so a thick layer shows the fringe of the heights near focus only -- per fringe term and pixel one
  complex coefficient over the layer's mean light: the term's amplitude (the line's share, its decay, over the beams'
  incoherent sum at the height) x the OTF (the kernel at the geometry's first dye's wavelength, memoized; the
  Gaussian PSF's e^(-q^2 sigma^2 / 2) without one) x e^(i (kz z + phase)), weighted as the mean light's heights (the
  geometry's nodes, linear between them, on a height grid of min(0.1 um, the kernel's z step)); the frame's image =
  the mean's x (1 + sum_t Re[c_t e^(i q_t . r)]) x the column's survival; the fringe's envelope taken as the mean's.
  Fixed on purpose: a mean-field scene per state keeps its images and not its plane spectra (`ReleaseSpectra` after
  its build; the 13 scenes of the 3D lattice at a 40 nm pixel passed the viewer's 2 GB heap, 2026-10-31), makes them
  a batch of 32 at a time, each batch added into the channel's per-level sums in plan order and dropped
  (`SetStreamSpectra`: the same bits, a batch's spectra at the peak instead of the plan's ~450), is a CPU scene in the
  viewer's GPU mode too (deferred for the WebGPU host, every state kept its spectra; the host's resident spectra are
  per scene geometry, not per plane factor), and the
  states share one set of dye tiles and one store of kernel spectra (`PlaneConvolution::ShareKernels`, under a mutex;
  the plane factor applies at the dye-plane spectra) -- a focus change re-makes a state's spectra. A state that a
  movie draws in fewer frames than `kStateBasisImages` (12, a bleach basis' usual image count) makes no bleach basis
  for it: each of its frames is one image at that frame's exact weights (`MeanFieldNode::perFrame`,
  `PlaneConvolution::RenderExact`; a state frame 0 does not draw leaves its frame-0 image dark) -- 2026-11-03: a
  20-frame SIM2D Record of a WideField label made 9 bases of 12 images (+3 rebuilt), 144 images of 149 plane FFTs,
  20 s in the viewer's worker before its first frame; now its 20 frames' 20 images (the frames differ from the basis'
  by its approximation, <= 6e-5 of the peak in that test). Keeping the spectra instead would not have helped: each
  basis image is its own channel's planes (the cache is per channel), streamed or kept the same FFTs.
  **Live frames of a state (2026-11-11).** A live producer renders one frame per movie, a new state each frame. Until
  2026-11-11 a state scene dropped its bleach basis whenever its first frame changed (`ForgetBleachBasis`), only to
  stay bit for bit with the single basis the old excitation key made: every live frame was one image, ~149 plane FFTs
  (SIM2D WideField 256 px, one thread: ~270 ms). Now (`MeanFieldNode::progressive`: one frame, no drift, not
  `fresh-basis`) a state keeps its basis across the cycles -- the kinetics run on the cycle mean, so a state's weights
  move along the same bleach path whichever state lit them, and `BleachCoefficients`' fit (1e-5 of the largest weight)
  says when they no longer do -- and renders a frame it holds from its images (`RenderFrameProgressive`). Its next
  basis is made one channel image per frame, never all at once (a 5-12-image Chebyshev basis at once stalled 1-3 s a
  state): from `kPrebuildAt` of its span, or, when a frame no longer fits, anchored at that frame (which renders from
  the new basis' first image: its anchor); a frame neither basis holds is RenderExact's image, the basis left alone.
  Under a light map that changes with height the weight entries come in windows (MapEntriesFor: bands judged over
  [Tq, Tq + 2 span], new edges each window); a new layout drops every basis, so from half a window on each state makes
  the next window's basis for that window's entries and weights (`PrepareNext`, the entries shared by the states,
  `MovieCache::sharedEntries`) and takes it when the window begins (`AdoptPrepared`, keyed by the window's start: the
  next window's entries may equal the current ones). Window `kLiveStateSpanSec` 20 s: at 4 s (the movies' span) the
  states were making bases all the time and frames were slower than before; at 40 s the bands, judged over 80 s,
  moved the frames 0.3 % rms. Native one thread, 35 s of SIM2D: ~270-400 -> 112 ms a frame (40 ms steady); the first
  ~100 frames cost about two images while the bases are made. Frames within the basis' tolerance of the exact ones
  (live_scope: a recording = one by one within 4 ADU + 1e-3 of the mean); `fresh-basis 1` keeps the old path.
  Known approximations
  (documented): a dye's dose within a cycle is off by at most one frame's modulation; the DNA-PAINT imager background
  and the TIRF collected column use the cycle mean (the fringes blur over the defocused column); the beam set's
  components in the imager column share component 0's depth intervals; the pattern is read at the undrifted site; a
  mean-field cell of 100 nm averages a 200 nm fringe to 0.64 (set `wf-upscale` 2 or more for fine fringes); the
  adapter's GPU splat is off under a varying pattern (the engine splats the blinks). `sim-type` Off = the legacy beam
  bit for bit (ctest `sim_pattern`, the reference TIFFs); a one-row matrix renders through the pattern path.
- **The matrix** (`Lasers.Beams`, `beam.<j>.<column>` keys, cli `--sim-beams`): the resolved description of the light
  in every mode -- Off shows its one row, a type its 2-5 rows -- one row per beam, columns `ux uy spot tiltX tiltY amp
  phase pol ellip phaseStep nm` (u, u, um in the pupil (0 = from `illum-fwhm`), deg, deg, 1, turns, deg (signed;
  below -180 unpolarized), turns, 1 / nPhases turns, nm (0 = every line)), rows separated by `;`, values by spaces. A
  row j < count overrides the columns given of the type's beam j; j >= count adds a beam; Custom = the matrix alone
  (the program from `sim-phases` / `sim-angles` and the phaseStep column). A beam with `nm` set enters only that
  line's pattern (beams interfere within a line): boilerplate for two-colour patterns, the powers still the lines'.
- **Readouts:** the setup JSON's `excitation.beams[]` (each beam's u, regime, angle, F, depth per line, spot) and
  `pattern` (type, polarization, phases, angles, order, period, the frame's state, the fringe periods per line, the
  pupil's radius, the legacy width's spot radius); the cli writes `<out>.pattern.csv` (frame, angle, phase, rotation,
  each beam's phase) beside the drift csv; `LiveFrameInfo` carries the frame's index and state.

## Exact light history (2026-10-15/16)

Every dye's kinetics run at the dose at its own (x, y, z): one core query per movie (core ABI 14, the **clock map**;
`engine/structure/clockmap.*`, `World::EventsInMap` / `ContinuousInMap`),
the map made by the host's light history (`engine/lightfield/LightRecords.*`) or, for a cli/viewer
movie, by the same builder from the movie's own past. No levels, z bands, clock regions or dark rule.

- **Why (fixed on purpose).** The stepped history it replaced (`IlluminationHistory`, removed 2026-10-16) counted the
  beam in levels -- 1 at >= half its peak, 1/4 down to 1/8, else 0 -- in 0.25 um tiles x 12 z bands, because each
  distinct (clock, past) was a clock region and each region a core query scanning every dye block it met: the exact
  light made ~800 regions in epi and ~2600 in HILO, seconds per live frame (`tests/parity/map_bench.cpp`: 2601 regions
  578 ms per frame, the map 6 ms). With the levels the blinks and the per-dye populations stepped at the contours (the
  fraction kept after 2 s of dSTORM 0.68 -> 0.85 across the half contour, after 0.7 s of WideField per dye 0.27 ->
  0.48; the mean field had been patched with an "excess" dose), TIRF's first band made a 2.7x jump at 0.1 um and HILO's sheet was
  read at the band's middle (up to ~2 um off).
- **Clock classes (per structure, by mode).** GLOBAL (DNA-PAINT and the off targets): the sample's time T, the
  kinetics history in T -- binding needs no light, so a mixed scene's DNA-PAINT label never reads a dose. DOSE
  (dSTORM, WideField, the initial ON): a dye's clock is its dose tau(x) = total(x) by tOpen, then rate(x) per second.
  Every dSTORM rate is linear in the excitation (the 405 return falls off like the main line, `DyeLibrary`), so the
  kinetics per unit of dose are constant while the *kind* of light is (a chapter, below), and a power or pose change
  moves only the dose: it rebuilds no schedule. Epochs (chapters with other rows) start at the dye's own dose
  bound[e - 1](x). ACTIVATION (PALM): the activation hazard -- steps (the merged past, each recent record) from 0 to
  tOpen, then rate(x) -- reaches the dye's draw; its blinks keep their times in T (the reference model scales only the
  activation, spont + lin a + quad a^2). The pre state's bleach and the photon budget of a WideField dye are the map's
  **bleach fields** (format 2, 2026-10-16): the core ends a budgeted window where the hazard bleachTotal(x) + bleachRate(x)
  (t - tOpen) reaches its draw.
- **Fields.** A field is a sum of terms scale x grid(x - ox - (z - zp) sx, y - oy - (z - zp) sy) x depth(z): bilinear on
  the grid in lerp form (equal nodes give exactly that value, so a Flat beam in epi and a fresh session answer as the
  ABI 11 queries, bit for bit and in order), the depth tables linear at 5 nm (TIRF's decay per line).
- **The history.** T advances by the exposure whenever the sample's time runs (a counted frame; a dark step while
  `TimeWhileIdle` = Running), and starts at the sample's first light (before it every dye is fresh and DNA-PAINT
  stationary: fresh-device stacks stay deterministic). **Records**: maximal intervals of one light -- chapter, magnitude
  (power at the sample over the chapter's reference), pose (the axis within 25 nm of the record's first frame, which it
  keeps; the HILO pivot on the dye planes' height grid, `wf-plane-nm`, a focus on the grid as it is (2026-11-13): foci
  within half a plane share a record, where each new focus had made a record -- under SIM 6 more terms in every later
  map, a fine focus scrub's frames 1.4 -> 0.8 s in the viewer's single-thread module; the frames move by up to 1.3e-4 of
  the signal rms in HILO WideField, 2.8e-3 under SIM2D, and not at all on the grid; a drifting stack's record holds its frames' poses weighted, so the history records the light the stack used);
  a frame costs O(1) (the open record grows). **Chapters**: maximal intervals of one kind of light -- the geometry but
  the HILO pivot, the kinetic env but the laser powers, the lines' power ratios at the sample. A chapter folds its
  closed records into sparse world-anchored grids (G = sum mag x footprint x dt; G2 = sum mag^2 footprint^2 dt, the
  primed PALM conversion's) on its lattice -- 0.25 um, halved while the profile's curvature would make the bilinear
  reading err by more than 1e-3 of the peak (`LightLatticeUm`: a 64 px FOV's FlatTop takes 0.125 um; on a fixed
  0.25 um lattice it read 2-3 % off between nodes) -- in its own sheared coordinates u = x - z tan theta_s (HILO: the
  footprint at height z is the pivot plane's moved along x). The footprint is the profile at the nodes, out to 1e-4 of
  its peak, evaluated at the record's exact pose. The 16 most recent records stay apart (PALM's steps; past 16 the
  oldest 8 merge, or those over 30 s old), totals exact. A DOSE structure's map (dSTORM, WideField, also under SIM)
  folds each chapter's closed records into its merged grid at map time, one term per component (`kLightFoldDose`,
  2026-11-13): the same nodes, so the same doses up to the additions' order; the history keeps them apart for PALM.
  Before, each record was a term of every later map (6 per focus visited under SIM2D HILO: ~100 terms at every tile x
  height band of the mean field's entries). A map is built only when a record, chapter or label changes
  (256 px HILO: 4 ms; a 60 s stage drag: fold 0.6 ms per frame, 27 MB held; ctest `history_check`).
- **cli and viewer movies** (no host history) get a map from the same builder: the past = `start-sec` at the movie's
  light and pose, then the movie, over the query box +- 2 um. An MM frame reproduced with `insiliscope_cli --spec`
  follows the MM path (defaults, dSTORM, PALM, mean field, drift: 100 % identical pixels). It replaced `localEvents`
  (every dye queried raw from t = 0 to the brightest factor x the movie's end, its times divided by its factor; PALM by
  a first-blink shift) and the mean field's dose nodes, whose spacing depended on the movie's length (the first 40
  frames of a 1000-frame FlatTop dSTORM movie decayed x0.54 in the corners, a 40-frame movie's x0.78).
- **Core caches.** Per dye block: the schedules on the dye's own clock, keyed by the schedule's fingerprint (a pose
  change: 0 rebuilt); each dye's (tau, rate) per present (the clock's `fpNow`); PALM: each dye's resumable walk and a
  lazy min-heap of activation lower bounds, the live dyes' schedules in an arena; the continuous windows per
  fingerprint sorted by their end on the own clock; with a bleach, their ends in T per present, sorted, so a query costs
  the windows still open. Fixed on purpose: the bleach was the host's (`ClockMapView::BleachEnd` per window), so a
  sample bleached down to the per-dye regime (~3000 of 3.2M dyes left) still pulled every window through the query each
  frame: 332 ms -> 0.9 ms per live frame. Order: by block, then (tOn in T, the own clock's time, dye, blink) -- the ABI 11
  order under a uniform map.
- **Mean field on the map.** Per structure the map's entries on its finest lattice x height bands (`MapEntries`; bands
  merge the scene's dye planes while the photons per dye at Tq, Tq + span and Tq + 2 span stay within 1 % of the
  largest, at most 64): per entry the hazard H at the movie's start and its rate h now; frame 0's weight rate e^-H
  (1 - e^(-h exp)) / h, frame f wb0 e^(-h f exp) (`SetWeightRates`), the bleach basis by groups (<= 8 rates) or
  Chebyshev in the rate, a rate population's frame from the basis by its decay alone (`AnchorDecay` /
  `RenderDecayed`: 9 -> 0.45 ms per frame at 256 px HILO). Each grid cell reads its weight log-bilinearly between its
  four nodes (`MappedWeight`), fixed on purpose: a weight constant per 0.25 um tile biased a bleached Gaussian centre by
  +1.3 % (light and survival anti-correlated inside a tile). Blink populations (the blink mean field, off by default)
  compute their Markov ON expectation only for the entries a dye cell reads (`UsedWeights`: 8.5 % in HILO; 2.6 s ->
  ~0.08 s per frame at 40 px). The mean-field switch: the survival averaged over the lit entries x the lit dyes; no
  windows query when fewer than 1e-4 dyes are expected in the state.
- **Semantics (documented).** PALM's spontaneous activation and DNA-PAINT binding run on T, not only while lit (with
  `TimeWhileIdle` Paused only counted frames advance T); a light-driven dye where no light reaches now is frozen and
  emits nothing (the beam's dim rim is lit and bleaches at its own rate); PALM activation older than ~30 s is merged
  (totals exact); dSTORM and WideField are exact at any age. Resolution: bilinear on the lattice (<= 1e-3 of the peak),
  depth tables at 5 nm, the pose per record (25 nm).
- **Measured** (`tools/test_history.py`, 128 px FlatTop, the fraction kept by radius in 0.03-FOV-width rings): WideField
  mean field 0.27 ... 0.86, largest step 0.10; per dye (3 % labelling): dSTORM 0.06 (the levels: 0.17), WideField 0.08
  (0.16). Live (Basic config, 256 px): where the levels made many regions it is faster (HILO / TIRF dSTORM and PALM,
  0-11 fps with the levels, 6-46 with the map, `bench_bfp`), elsewhere on par (stage moves and z scrubs within ~10 %);
  a WideField sample bleached into the per-dye regime 332 -> 0.9 ms per frame for its windows.

## Fiducial beads (2026-10-22/23)

Optional beads on any specimen, for drift correction (and the bead sample: the beads alone, below) (`engine/structure/beads.*` places them, `engine/photons/BeadEmission.*` gives their light, `engine/imaging/BeadKernel.*` and `BeadMovie.*`
render them; data `data/fiducials/`, spectra and brightness
from balinovic2019). Off by default (`fidDensity` 0): every other output is unchanged.

- **Not a labelled structure.** A bead holds 1e4-1e6 dyes that bleach as their mean, so it needs no dye list, label,
  kinetics row or clock-map block: the core gives sites (centre, diameter), the engine one emitter per bead and
  component with a deterministic decay. `PackingFingerprint` skips `fid*` (no cell moves, block caches stay valid).
- **Placement: complete spatial randomness.** A Poisson count per 2 um tile (one draw through the inverse CDF, cap
  4096), each candidate on its own pcg4d channel (`seed ^ 'FIDU'`): no hard core and no thinning, so doublets and
  overlaps happen as on a real coverslip. Any window, any order gives the same beads. Diameter normal about the mean
  (`fidDiameterCvPct`, 12 %, *estimate*), at least 10 % of it.
- **Heights.** Coverslip: centre at r (also under cells: beads go down before the cells). OnTop: the sample's surface
  there + r, the surface being the highest cytoplasm mesh over the point (`World::SurfaceHeightAt`; 0 on bare glass and
  for the nanorulers). Layer: uniform in [r, D - r]; a candidate below the surface + r is dropped, not redrawn, so the
  gel's density per volume stays uniform around the cells.
- **The bead's image: one splat, not a million.** The image of a uniformly bright solid sphere = the point PSF
  averaged over it: in z over 10 nm slabs (disc-area weights, linear between the kernel's planes), then laterally over
  its projection (column density sqrt(r^2 - rho^2), 4 x 4 sub-samples per kernel sample). Only the core needs it: the
  sphere changes the PSF within ~1 um, so the bead kernel covers |dx|, |dy| <= ceil(1 um / pixel), faded into the
  point PSF over its outer 0.4 um, with the light the z average moved past the core given back in proportion to the
  point PSF (the bead keeps the point's photons, 0.9999). Beyond the core the halo is the point kernel at its nearest
  sub-sample (one tap per pixel: the halo varies over many pixels). Bead kernels are cached per (point kernel, plane,
  diameter on a 10 nm grid; the last 256). Since 2026-10-30 (the user's choice) a plane gets one only where the sphere
  matters: its lateral variance r^2 / 5 at least 1 % (`kBeadSphereTol`) of the plane's spread sigma^2 = 1 / (2 pi x its
  peak sample); elsewhere the core is the point PSF's plane (for 100 nm beads beyond ~0.5-1 um of defocus). Beads
  through a 10 um gel layer had built ~1 ms of kernel per bead at every focus step (150 -> 29 ms for a 256 px frame of
  0.3 /um^2, one thread; the image moved ~1 % rms, its light < 0.2 %). The Gaussian PSF: sigma^2 + r^2 / 5 per axis. This design came from the timing gate
  (beads < 5 % of a movie): a full cubic point splat plus a correction kernel cost 10 % under drift.
- **The bead's halo reaches over the whole frame** (2026-10-23, the user's request). A bead is ~1e3-1e6 times a dye,
  and a bead above or below the focus spreads into a disc of radius ~ defocus x tan(theta) (2.4 um per um at NA 1.4):
  the point kernel's window (+-3 um in the viewer, +-7 um in MM) cut such a bead's light off square and gave its
  outside light to the inside (each plane is normalized in its window). So each component also has a **bead halo**:
  the point PSF at its wavelength over a window twice the FOV (half-width the FOV's larger side, at least the point
  kernel's, at most 30 um), one sample per camera pixel, on the point kernel's z planes, memoized apart from the dye
  kernels. A splat takes the point kernel out to its window but its outermost pixel ring (which its samples cover
  only half of: a visible square seam at a defocused bead otherwise), scaled to the halo's share of light there, and
  the halo beyond, nearest sample, out to where every sample beyond gives fewer than 0.1 photon per pixel (`Extent`,
  per plane a max over Chebyshev rings: a dim bead costs little; 0.1 photon is far under a camera's read noise).
  Cost: 0.55 s per colour once (256 px FOV); a drifting movie splats every bead every frame, in bands of rows on all
  cores (a pixel adds the beads in their order: the same numbers as one pass): 256 px x 200 frames, 33 TetraSpecks,
  drift: 0.65 s of 4.7 s (3.3 s on one core); without drift 0.10 s of 4.3 s.
- **Light.** Brightness is an equivalent dye count (eps 1e5 /M/cm, QY 0.5) per component at the type's reference
  diameter, fitted to the paper's max-pixel counts against single dyes in the same images, scaled with the volume
  (d^3). Spectral losses stay in the light path, not in the count: a dark-red bead at 561 nm through a 595/50 filter
  keeps ~1e-5 of its light. Bleaching: the dyes' mean, rate (kEm / kEm at the reference) x ln 2 / half-time, the
  reference being `fid-bleach-ref-kwcm2` at the component's own excitation peak (one half-time per material,
  *estimate* 288 s at 1 kW/cm^2, 8 h before 2026-10-23); gold and nanodiamonds do not bleach. Gold also scatters every laser line elastically
  (Mie, Johnson & Christy constants; bohren1983): flux x collection x the emission path's transmission at the line,
  floored at 10^-OD (OD 8 by default: dichroic ~2 x emitter ~6; at OD 6 a 100 nm bead's laser leak was 6x its
  photoluminescence, which the paper's calibration already holds all of).
- **Frames.** A bead's photons in a frame = rate x the integral of e^-L t over it. Without drift (and at one focus) the
  movie's frames come from a few static images: e^-L(tau - tm) as a Taylor series about the movie's middle, of the
  lowest order whose remainder (L_max tm)^(D+1) / (D+1)! is below 1e-9 (bleaching over hours: D = 1-3; a shaped beam
  gives every bead its own L, which ruled out grouping beads by rate); a frame adds fround(c_k) x image k. Under drift,
  or when no order <= 6 converges, one splat per bead per frame. A component under 1e-3 photons per frame for its
  brightest bead is left out (no kernel); a dye group's kernel within 10 nm of a component's wavelength is reused,
  else the component gets its own (a first-use PSF cost, memoized).
- **Measured** (cli, 128 px, 200 frames, 15 beads, DNA-PAINT default scene): beads 0.07-0.11 s of 6.4-7.0 s (1-1.6 %);
  their setup is one extra PSF kernel (~1.1 s) when no dye group's wavelength serves them.
- **Live bleaching** (MM, the viewer's live mode: a host's light history): a bead's decay starts at its past light
  (`LightPastAt`, as the fluorescent slide's pixels, below: the light now's chapter as seconds of the light now where
  it reaches the bead, exact while the light's spectrum stays the same, hours of half-time make the rest negligible;
  where it does not and from lights of other geometries as excitation, the column alike; 2026-10-30, it was
  `DoseAt / DoseRate` alone: 0 beyond the light now's footprint cut, an earlier light given the light now's heights),
  plus the frames between the history's now and the movie's start-sec (a render-ahead batch after queued frames). A bead setting is not a new world for the
  history (`BuildSampleSettings` leaves `fid*` out).
- **Clumps** (2026-10-30, ABI 17, the user's request: one setting that gives both the share of clumped beads and the
  clumps' sizes). `fidAggregationPct` p = the chance a bead is stuck to the next one, so a clump holds n beads with
  P(n) = (1 - p) p^(n-1): geometric, mean 1 / (1 - p) (the size distribution of constant-kernel Smoluchowski
  coagulation from single particles; *estimate*: not fitted to a product). `fidDensity` counts beads (the user's
  choice), so the candidates are clumps at fidDensity (1 - p) and candidate i is a clump's first bead. Its size is one
  draw on `seed ^ 'CLUM'` at (tx, ty, 64 i) (inverse CDF, at most 64); bead j >= 1 touches bead k < j (uniform), at a
  random direction, the centres the radii's sum apart: in the plane for Coverslip / OnTop (both at their radii, so
  2 sqrt(rk rj) apart in x, y; OnTop each at its own height there: a clump over a cell edge steps),
  uniform on the sphere for Layer (the mirror direction when outside the gel or inside a cell, else another try). Up to
  8 tries per bead, each its own channel, take the first that overlaps no placed bead (centres >= 0.999 x the radii's
  sum) and stays within one tile (2 um) of the first bead in x and y; none: the bead is left out (rare: a crowded
  clump of large beads). The tile bound lets a query pad by one tile only (p > 0). A clump's beads share its address
  (tx, ty, i). p = 0 draws nothing more: every output of before, bit for bit (goldens `f00`-`f03`). Drawing
  (2026-10-30, the user's idea): a clump is **one bead** of the beads' volume, d = (sum d^3)^(1/3), at their centre of
  mass (d^3 weights) with their summed light (gold too, whose scatter is not by volume) and their light-weighted
  bleaching rate and start (`fid-clumps-as-one` 1, Quality Fast and Realistic; 0 = each bead, Exhaustive; MM
  `Renderer.BeadClumpsAsOne`). Clumps of one bead are unchanged bit for bit. A pair is a 2d dumbbell, not a 1.26 d
  sphere: below the PSF's width for 100 nm beads. 256 px, 10 um layer, one frame, one thread: 27 -> 19 ms (40 %), 16 ->
  8 ms (70 %). First tried: one halo per clump at the beads' mean position with each bead's own window; it left square
  seams (each window's square around its own pixel against the halo's hole around the mean).
- **The bead sample** (2026-10-30, ABI 17): `specimen` 2 (`Beads`, `data/specimens.json`, no targets): a world with no
  cells (`World::NoCells`, as the nanorulers: no packing, block store or optical volume; surface 0) and no dye blocks,
  only `FiducialField`. Mounting it with fid-density 0 sets 0.3 /um^2 and with fid-aggregation-pct 0 sets 40 % (the
  specimen's `fiducials.densityPerUm2`, `aggregationPct`: MM `MountSpecimen`, the viewer's Sample select; the cli when
  the spec has neither), and OnTop (the glass here) becomes Coverslip, which is not offered there. The auto light
  preset, which needs a labelled target, is the specimen's `lightPreset`, `Beads-561`: 561 nm at 0.1 kW/cm^2, the
  others off (the user's choice). The cli's default z: the beads' mean radius (Layer: the layer's middle).
- **Bead size** (2026-10-30): a type's pick sets `fid-diameter-nm` to its product size in MM and the viewer (the cli's
  -1); another size keeps the spectra, the emitters x (d / d_ref)^3 (`photons/BeadEmission.cpp`; 20 nm beads, the user's choice:
  volume).
- **The beads' PSF z stack** (2026-10-30): `fid-psf-z-range-um` (14 um; the dyes' `psf-z-range-um` 7 um): beads on top
  of the cells or in a gel layer sit microns off focus. The beads drawn are those within half of it of the focus (+ the
  drift's z), not the dyes' cut `z-range-um` (CellField.ZRangeUm, 7 um), which dropped every bead 3.5 um off focus.
  Then the stack's edge was a step (a bead at 7.0 um drawn, at 7.1 gone); now every bead is drawn and beyond the
  stack (`fid-far-defocus` 1, MM `Fiducials.FarDefocus`, Expert) a bead is a photon-conserving Gaussian whose sigma
  grows linearly with |dz|, matched at the edge to that plane's spread (`BeadHalo::SigmaPx`: the halo plane's second
  moment, per side of the focus; `farSigmaPxPerUm`), the plane faded into it linearly over the stack's last
  `kBeadFarFadeUm` 0.5 um (the user's choice of a blur over the geometric defocus disc, 2026-10-30: not physical, no
  defocus shape; the light is conserved, so the totals fall only as the blur leaves the frame: 20 nm orange beads at
  512 px, 1.61e6 / 1.55e6 / 1.39e6 ADU above dark at 6 / 7 / 10 um). `fid-far-defocus` 0 draws none beyond the stack
  (a far bead's Gaussian reaches 3 sigma, tens of um). ctest `fiducials` "the beads' depth" (no step at a 7 um stack's
  edge within 15 %, light at 8 um, none with the switch off). A group's
  kernel serves a bead component (within `kFiducialKernelReuseNm`) only when its span covers the beads'; else the bead
  kernel is its own (`FiducialPsfRequest`: the dyes' request at nz = range / step + 1, its window at most
  `kFiducialKernelHalfWidthNm` 3000 nm, the halo beyond: MM's 7 um window over 14 um took ~1.2 GB per colour and two
  shipped-config tiers in one process ran out of memory), the halo on its planes.
- **Not modelled**: aggregate blinking, single-dye steps, BrightField contrast of the beads.

## Fluorescent slide (2026-10-30)

A fourth specimen, `Slide` (`specimen` 3, ABI 18 `ISC_SPECIMEN_SLIDE`; `data/specimens.json`; the user's request,
2026-10-30): a uniform layer of dye on the coverslip, `slide-thickness-um` thick (5 um), at `slide-conc-micromolar`
(10 uM, *estimate*) of each of its dyes. The core has no geometry for it (`World::NoCells`: no cells, no dye blocks;
fiducial beads as on any specimen); its light is the engine's (`engine/photons/SlideEmission.*`, `engine/imaging/SlideImage.*`, `FluorescenceMovie::Begin`).

- **Dyes** (`slide-dye`): `Mix` (default; the user's choice: a mix across the range, like TetraSpeck) = TetraSpeck's
  four components of `data/fiducials/types.json` (their spectra, as equivalent dyes: eps 1e5, QY 0.5), each at the
  concentration; or one library dye's main state. Per dye through the light path (`StatePhotophysics`): its detected
  photons per second at excitation 1; per pixel per um of layer c N_A a^2 x that.
- **The collected light**: the free DNA-PAINT imager's model, `Excitation::ImagerMap` over the layer [0, h] at rate 1
  (every height lit by the beam there, its light collected defocused onto the pixel), one map per set of line shares
  (the dyes one laser line excites share it), a slice of the background map's focus grid (`BgMapCache`,
  `BlendedBgSlice`). Its node grid is finer than the background's (`kSlideNodesPerScale` 12 nodes per beam scale, not
  3: bilinear between nodes is within ~1 / (8 n^2) of the peak; the background's ~1.4 % kinks showed in a profile of
  the slide, whose whole image this is). A uniform beam: the column, h, everywhere. Exact for an unbleached layer.
- **Bleaching** (`slide-bleach-half-sec`, 900 s, *estimate*): deterministic, as the fiducial beads: the hazard (kEm /
  kEm at 1 kW/cm^2 at the dye's excitation peak) x ln 2 / the half-time. **Per pixel column** (the user's choice,
  2026-10-30, over a full 3D model): the pixel's collected light x the mean survival of the column under it over the
  frame, each height j at its own excitation a_j (`kSlideNodes` 8 heights over the layer in HILO, over 10 decay lengths
  in TIRF; one in epi, where every height has the same), weighted by a_j (its emission): sum_j a_j e^(-k a_j t) (1 -
  e^(-k a_j T)) / (k a_j T) / sum_j a_j. Left out: the defocus blur of the bleached pattern (a fraction of the layer's
  thickness at its edges) and the drift's shift of it (the layer is the same everywhere; its bleached spot stays put).
- **The past light**: a cli or viewer movie starts at `start-sec` of its own light (t = start-sec + f T everywhere);
  under a host's light history (MM, the viewer's live view) each pixel's past comes from its dose on the coverslip
  (`LightHistory::DosesAt` on a 0.25 um grid, one footprint for all, bilinear), split by chapter (`LightPastAt`, the
  beads' too): the light now's chapter (its geometry: its heights scale as the light now's) as seconds of the light now
  where the light now reaches the coverslip there (rate >= 1 % of its peak; each height then at its own excitation,
  exact under an unchanged light: the lattice's interpolation cancels), as seconds at excitation 1 (dose / the peak's
  rate x F, the column alike) where it does not (< 0.1 %), a smooth blend between (they differ by the lattice's
  ~0.2 %); the other chapters' dose as excitation, the column alike (their heights are not recorded: the per-column
  model). Then the frames between the history's now and start-sec at each height's own excitation. Fixed on purpose
  (the user's report, 2026-10-30): dose / the local rate alone (the beads' old rule) jumped from huge to 0 at the
  footprint's 1e-4 cut where the light now barely reaches (HILO focused high above the slide: its sheet meets the
  coverslip tens of um aside), a sharp step across the image, and gave an earlier light of another geometry the light
  now's heights (epi's past under HILO came out over-bleached where the sheet is bright).
- **Light preset** (the auto preset with no target, `SlideLightPresetId`): the Mix's `Slide-561`, a library dye's the
  `Slide-*` preset with the filters of its WideField preset (its default mode's without one): each one line at
  0.02 kW/cm^2 (the user's choice), the WF presets' filters. At the defaults the beam's centre gives ~8800 photons per
  100 nm pixel per 50 ms frame (the orange component; 561 nm excites the others too little to pass 600/37).
- **Not modelled**: the layer's own refractive index (a slab of the medium's), autofluorescence of the glass, dye
  saturation and triplet blinking, BrightField contrast.

## Test specimen (2026-11-30)

A fifth specimen, `TestTarget` (`specimen` 4, ABI 22 `ISC_SPECIMEN_TESTTARGET`; `data/specimens.json`; the user's
request, 2026-11-30): an 18 x 18 mm chrome-on-glass target after the Thorlabs R1L1S1P (`thorlabsR1L1S1P`) -- grids of
100 / 50 / 10 um, USAF 1951 groups 2-7, a sector star, concentric circles, Ronchi rulings of 30-150 lp/mm -- with a
**test zone** of sub-micron chrome targets in a column on its left: hollow spheres (10 nm - 10 um, 5 nm shells), line
gratings (pitch 10-1000 nm, 10 horizontal above 10 vertical lines each, 5 nm wide), the Argo-SIM v2's crossing stairs,
2 x 16 intensity gradation (the two columns opposite) and 3D ring matrix (`argolight2024`; sizes not given there are
*estimates* from its images), a flat field, a point grid, a wedge and a nanoscale sector star. Every pattern is
labelled in chrome in one stroke font (`kGlyphs`). Layout and sizes: `docs/samples/test-target.md`; the world origin
is the centre of USAF group 7; `isc_testtarget_place` names the places. Later the same day (the user's requests): USAF
groups 8 and 9 beside group 7; every test-zone block five copies of its targets across it (0.62 mm apart), each a grid
of the targets (the labels on the grid's middle copy, the spheres' sizes and the gratings' pitches in every row: every
label repeated took the target to 290 000 polygons, ~53 MB in each viewer worker; now ~154 000); the ring matrix's
rings are a surface (`TT_RING`: centre, radius, width, height), not 24 polygons each.

- **Geometry** (`engine/structure/testtarget.*`): analytic and the same in every world (nothing is drawn at random; `ttPolarity`
  and `ttSiteSpacingNm` stay out of `PackingFingerprint`). Flat convex polygons (the chrome layer at z = 0.05 um, 100
  nm thick, and flat rings at their heights) and 3D surfaces (sphere shells, tubes along x, pillars, a tilted plane),
  each with a level (the gradation's). A 50 um bucket index of the items; queries rasterize exactly: a polygon's area
  in each grid cell (clipped), a surface's area per voxel, sampled at a fixed `TT_SAMPLE_UM` (10 nm) whatever the
  query's cells (it was half a cell: a coarse query, the mean field's height histogram per dye tile, then put a sphere's
  ring points a cell apart, missed tiles the ring only clipped, and those tiles' planes were skipped: arcs missing from
  a 10 um sphere at 25 nm planes). `Coverage` sums the layer per cell, caps it at 1 and, in the
  negative (`ttPolarity` 1, R1L1S1N: the user's choice, the fluorescence follows the chrome), takes 1 minus it within
  the slide; the 3D items stay chrome in both.
- **BrightField** (`BrightfieldRender.cpp`, `kChromeAmplitude` 10^-1.5 = OD 3 in intensity, *estimate*): the chrome's
  projected cover per slice of the multislice model scales the slice's amplitude (`atten`); the slices span the
  tallest chrome in view (`SampleSource::TestTargetTopUm`), at most `kTtMaxSlices` 24; a thin screen sits at the
  cover-weighted height. The glass is index-matched (no phase).
- **Fluorescence**: the chrome as equivalent dyes (`TT_DYES_PER_UM2` 1e4 per um^2 of surface x the level;
  `isc_density3d_in_window` bit `ISC_DENSITY_TT_CHROME`), one mean-field `PlaneConvolution` per TetraSpeck component (the
  slide's `Mix`), each at its own density, cached in the movie cache's slots `kTtSlot0 - (c x kPatternSlots + state)`;
  the excitation's shape through `ExcitePlaneFactor`: a pattern that steps, one scene per pattern state the movie
  takes, under that state's light (2026-11-30; it was the cycle mean, every SIM frame alike); else the cycle mean. The densities are solved once (`TestTargetDensities`: least
  squares, kept non-negative by elimination, over the four `Slide-*` presets) so that a large in-focus chrome area
  reaches the camera's full scale ((2^bits - 1 - offset) x gain photons per pixel) at **1.1 kW/cm^2** under each preset
  with its filters, at the default camera, exposure (50 ms) and pixel (100 nm): blue 3.4e4, green 613, orange 520,
  dark red 473 per um^2. No blinking, no bleaching (the user's choice).
- **Single molecules** (target `chrome`, structure `ISC_STRUCT_TT_SITES` 4, prefix `tt`, off by default): labelled, the
  chrome carries sites instead of its ensemble light, on a jittered lattice of `ttSiteSpacingNm` (20 nm) over the
  chrome (pcg4d, salt `TT_SITE_SALT`, by tile and lattice index: address-based), kept with the level as a probability;
  a feature smaller than two spacings, or a line thinner than one, gets sites along its centre line or at its centre;
  the 3D items on their surfaces (a Fibonacci sphere, the tubes, pillars and wedge sampled at the spacing). Dyes in 2 um
  tile blocks. DNA-PAINT without imager background (`LabelPhysics::darkImager`; the user's "magically perfect
  conditions"); imager 0.1 nM by default (*estimate*: sparse on a large chrome area).
- **Not modelled**: drift moves nothing of the chrome's ensemble light; under the CSLM pinhole the chrome's kernel is
  the PSF's, not the pinhole's; the chrome's reflection and the glass's own fluorescence.

## Large fields of view and the memory estimate (2026-11-18)

- **Size:** the camera is any width x height up to 4096 x 4096 px (spec `size` = the width, `height` 0 = square;
  `ScopeMovieDims`, `kMaxFovPx`; was square and at most 2048). MM `Camera.SensorWidthPx` / `SensorHeightPx` (16..4096,
  any time but during an acquisition; the pre-init `FovSize` is gone). On a non-square field `illum-fwhm` is a share of
  the longer side (`ExcitationSpec::fovSpanUm`; a square field's beam is unchanged).
- **Why a check:** what a fluorescence frame holds grows with the labelled dyes in the field, and the core generates
  every one of them: ~4000 per um^2 in the default cell field, so ~2e8 at 2048 x 2048 px (8.5 GB, ~4 min for 3 frames
  of the default DNA-PAINT scene) and ~5-7e8 at 4096 x 4096 (30-45 GB). A render that runs out of memory takes
  Micro-Manager down with it, so the adapter estimates first and refuses what would not fit.
- **The estimate** (`EstimateScopeMemory`, `engine/scope/MemoryEstimate.cpp`): the labelled dyes counted in a 4 x 4 grid of 10 um sample
  windows over the field and its PSF margin (the whole rect when it is at most 40 x 40 um), scaled to its area, on a
  world of its own (`isc_density3d_in_window`; the shared cache's lock is held by a live frame for its whole render);
  bytes per blink-mode dye 55 and per WideField dye 25, 0.4 GB per labelled target's PSF stack, 0.4 GB base, per pixel
  16 B plus 14 B per frame in flight (the adapter: 16, its render-ahead), a WideField target's mean-field grid 600 B per
  cell, BrightField 220 + 5 per condenser source per grid cell. Fitted to measured peaks (cli, private bytes) and kept
  above them: DNA-PAINT 1024 px estimate 3.7 / peak 2.6 GB, 2048 x 1152 px 7.3 / 5.3 GB, WideField 1024 px 2.5 / 2.1 GB,
  BrightField 2048 px 2.0 / 1.75 GB. The per-dye cost grows slowly with the field (~30 B at 1024 px, ~43 B at 2048 px).
  The sample windows put the count within roughly +-20 % in a cell field (*estimate*: cells are ~50 um, the windows
  10 um); a bead sample and the slide have no core dyes.
- **The budget** (`MemoryBudget.h`): 80 % of the physical RAM, or `ISC_MEMORY_BUDGET_GB` (tests). The refusal names
  the estimate, its largest parts and the largest square field that fits (the area-proportional parts scaled).
- **Where it is checked:** a size change (refused, the size kept), a snap and a sequence start (refused with the
  reason as MM's error), and the live producer after any change of the settings, the light or the size (then black
  frames at the exposure's pace, the reason logged once); the cli prints the estimate with `ISC_TIMING=1` and a warning
  above the budget, and renders anyway. The check takes ~2.5 s at 4096 px (the sample windows' dyes).
- **Not done:** time. A field that fits may still be slow: the default DNA-PAINT scene took ~4 min for 3 frames at
  2048 px, the WideField label over 10 min for one frame at 2048 px (stopped); BrightField 133 s at 4096 px. The
  core's queries over the whole field (every dye made, its schedule kept) are the cost; tiling them would bound the
  memory, not the time (done 2026-11-20 for movies: strips, below).

### Movies in strips (2026-11-20, docs/dev/LARGE_RECORDS.md part B)

A movie that does not fit renders in **strips**: every frame of the sensor's rows 0 .. r-1, then every frame of the
next r rows, ... (`RenderScopeMovieStrips`, `engine/scope/Movie.h`, `Strips.cpp`). Memory then follows a strip, not the field: the dyes, the
per-frame images and the ground truth's dye list of one strip (its emitter rows are kept for the whole movie, ~200 B a
row). Time stays that of the whole field plus the margins. Fresh-sample movies only (the cli, the viewer's Record):
live frames and a measurement with a light history render whole.

- **A strip is a window of the sensor** (`window-y0` / `window-rows`, internal spec options of the part "host"): the
  window's rows render as a camera of their own, and everything defined over the field is the sensor's: the beam (its
  span `fovSpanUm` and axis, so `illum-fwhm` stays a share of the whole field), the background's collected light
  (`Excitation::ImagerMap` on the sensor's node grid, the window's rows taken from it), the beads' field and halo, the
  regime counts (binned or mean-field blinks per um^2 of the field), the survey, the mean field's beam axis
  (`ExcitePlaneFactor::offY`), the camera's per-pixel maps (`NoiseSetup` runs the sensor's whole draw sequence and keeps
  the window's rows; the noise draws are counter-based on the sensor's pixel index, `pixelBase`) and the light history's
  pose. With a window a side may be up to `kMaxStripFovPx` 16384 px (`kMaxFovPx` 4096 without).
- **Margins:** each window renders m rows beyond its strip on both sides, cropped away: m = ceil((max(PSF kernel
  half-width, `wf-kernel-um`) + 0.5 um + the drift's xy range) / pixel) + 2, so every light reaching a strip's rows comes
  from inside its window (the 500 nm core box of the ground truth included).
- **What is exact:** the core's events of a sub-rect are an in-order subsequence of the whole rect's (blocks visited
  bx outer, by inner; a block's events sorted; cells, then microtubules, then blocks), so blinks, beads, the slide, SIM,
  drift, PALM, dSTORM's dose and dark frames give every pixel of the whole movie (ctest `strips`). The FFT paths agree
  within rounding: the mean field (WideField) ~0.1 % of the pixels one Poisson draw apart (a HILO beam's height bands
  and a bleach basis are chosen per window: ~1e-4 of the signal), BrightField ~1e-4 of the signal (the multislice over
  each window with its own margins and FFT size). Binned blink frames are decided per strip (the window's own density
  of blinks, the emitter cap scaled to its area).
- **Ground truth:** a blink, bead or dye belongs to the strip whose rows hold its centre (the first and last strips own
  beyond the sensor's edges; `GroundTruth::Window`); its camera y is the sensor's; frames.csv once (the first strip's);
  the emitters sorted by frame at the end (stable: within a frame, strip by strip, so the rows' order differs from a
  whole movie's; the rows are the same). Known differences: a bead's `on_camera` counts the window's pixels; the
  description's `imager_per_px_per_frame` is the first strip's mean.
- **The strip height** (`ScopeStripRows`): the whole sensor when its window's estimate (`EstimateScopeMemory`) fits the
  budget (`MemoryBudgetBytes`, in WebAssembly 2.5 GB of the module's 4 GB heap), else halved until it fits, at least
  max(64, 4 m) rows. Strips are used when a side passes 4096 px or the whole field passes the budget
  (`ScopeNeedsStrips`), or when asked (cli `--strip-rows n`). The estimate counts the movie's blinks too
  (`movieEvents`, 2026-11-20): a movie holds all its blinks from its start, so its memory grows with its length (the
  viewer's 1600 px DNA-PAINT field: ~1.4 MB per frame in a 308-row strip; a 1000-frame Record ran out of its heap). They
  are counted in the dye count's sample windows over the movie's first 20 s at the uniform clock, in its z range, and
  scaled to the window and the length, 300 bytes each (`kEstEventBytes`, on the high side); in one pass with the dye
  count (a window's blinks while its dyes are cached), the densities kept for every height tried (a field counted in
  sample windows is taken as uniform; the viewer's 1600 px plan ~100 -> ~20 s), the sample windows' dyes let go after.
  The least height is a floor: a movie whose blinks do not fit there either is made in it all the same and may run out
  (strips in time are not made).
- **Memory between strips** (2026-11-20): the world's dye cache is emptied after each strip (`SampleSource::TrimDyeCache`:
  a cap of 0 and a query of a point, then the cap again); it kept a strip's dyes while the next one's were made (the
  viewer's heap 2.0 -> 2.8 -> 3.0 GB over the first strips at 1600 px; now 2.0 -> 2.1). A movie keeps one copy of its
  blinks (the per-group lists; the merged list was a second, the query's rows a third, the core's list a fourth: the
  host's buffer and the core's are let go after a query past 32 MB).
- **Dyes within a strip** (2026-11-23, core ABI 21): one core query held every dye of its window until it ended (the
  dye cache evicts only then, so that a query never drops a block it has not reached); a strip of a wide or dense field
  is a large window (a 5000 px field's 308-row strip ~1.5e8 dyes, ~8 GB; the viewer ran out of its 4 GB heap in the
  first strip, and at 1600 px over dense cells too, the least strip height being the floor). Strips now set a hard cap
  (`isc_world_set_dye_cache_hard`, `SampleSource::SetDyeHardCap`): past it, after each cell's blocks are walked, the
  blocks the query has finished with are let go down to the usual cap (each block is walked once a query, and the
  earlier cells' blocks lie behind the current one's in the LRU), so a strip's dyes are walked through, not held. The
  cap is 20 % of the budget at `kEstBlinkDyeBytes` a dye (`StripDyeHardCap`: ~9.8 M dyes in the viewer), and the strip
  height counts the dyes up to it only. Every answer is the same, in the same order (world_checks `caches`); the cost
  is that each query over a strip makes its dyes again. Live frames and whole movies have no hard cap.
- **Writing:** the cli's TIFF writer lays every page out on the first strip (`TiffWriter::PageRows`: the page's first
  rows, the rest a hole) and fills the later strips' rows in place (`Rows`): the file is byte for byte the one written
  whole (ctest `tiff_writer`). The viewer writes each strip's rows at their place in the Record's frames file on the
  browser's disk storage (`Module.onMovieRows`, `isc_movie_strips`).

## BFP light maps (2026-11-19)

The light in the objective's back focal plane as maps over the pupil instead of a list of spots (`engine/lightfield/BfpExpr.*`,
`BfpMaps.*`, `BfpField.*`; `sim-type` 6 LightSheet, 7 RingTIRF, 8 Maps; docs/physics/dyes-and-light-path.md "BFP light
maps"). The user's decisions: equations and image files; coherent light as a numerical pupil field, kept in RAM; coherence
a binary map; `focus` an angle; area-based (a spot's size is its extent in `I`, no spot-size map); the same total power
through the pupil as the legacy beam at the line's setting; editing Expert, the presets Basic.

- **Maps** (u units: 1 the critical angle, umax = NA / n_s): `I`, `phase` (turns), `pol` / `polLab` / `ellip`, `tiltX`
  / `tiltY` (deg), `focus` (deg from parallel, towards the intensity centroid of the point's connected lit region per
  slot), `coherent` (0 / 1), `T` / `duty`, `scanX` / `scanY` / `scanRot`. Equations compile to a stack program
  (`BfpProgram`; `,` or `;` between arguments: MMCore refuses commas); `img("name")` reads an image from the store
  (`BfpRegisterImage`: uncompressed 8/16/32-bit TIFF, ImageJ stacks = time slots; the square is the pupil, row 0 at
  +uy). The text option `bfp-maps` (`ScopeSpec::text`, `key="..."` in a spec; settings files carry the images, base64).
- **Coherent regions** (per slot, line and polarization run): one complex vector field over a pupil grid: amplitude
  sqrt I, phase = `phase` + the integral of the ray angle (tilt + the radial focus angle; least squares where it is not a
  gradient), the Fresnel / Axelrod coefficients per pupil point (`BeamFieldOf`'s), then the separable chirp-Z per z
  plane (propagating and evanescent alike). The pupil grid's period exceeds the window plus the reach of the light at
  the volume's top (`bfp-z-sample-um`, 12 um): **the reach of 99.9 % of the propagating power** (`kReachPower`, a
  histogram of tan theta), not of every point above 1e-4 of the peak: a Gaussian ring's tail towards u = 1 reached
  200 um and took a focused ring's pupil to 1387^2 (31 s natively, 163 s in the viewer's worker); 655^2 now, the light
  within 9e-4 of the peak. A full-pupil coherent spot still needs ~1200^2 (minutes): its power reaches steep angles.
- **Incoherent points**: a plane wave each, over the field stop's footprint (`illum-profile`, `illum-fwhm`), centred
  at f tan(ray angle) and sheared along its direction with height; a coarse pupil (128 x N / 6 per axis) when nothing
  is coherent.
- **Sampling: one accuracy** (2026-11-20, the user's choice: one high value instead of a set of caps). N =
  `bfp-samples-per-period` (`Renderer.BfpSamplesPerPeriod`, Expert; `Renderer.Quality` Fast 6, Realistic 12,
  Exhaustive 24) samples per the light's finest period: laterally per the finest fringe 2 pi / (k span) (and per half
  the incoherent footprint's scale), along z per axial beat 2 pi / dg and per evanescent decay depth (the 0.5 um and
  1 um caps for light without beats stay); N = 6 was the grid before. **Lateral: a tile.** The window (FOV / 2 + 3 um
  up to 1.5 FOV, out to the light's reach) keeps at most 6 per period and 512 a side; a tile over the field of view
  plus 2 um (`kTileMarginUm`) takes N, its own field computed onto its grid (`BfpVolume::t`, read where all its
  bicubic taps lie on it, `InTile`; `PlaneMeanPrep::tslice` alike). Outside the field of view the light matters only
  for dyes whose halo reaches in and for the light history's neighbours. Fast (N = 6) makes no tile. The tile and one
  field's planes for it stay within a budget (1 GB natively, 256 MB in WASM, shared by the lines; `tileBudgetMB`): a
  tile that does not fit is made 5 % coarser at a time, and `BfpLight::SamplingNote` says so (the setup JSON's
  `maps.sampling_note`, the BFP panel's caption). **The pupil: edges.** A smooth lit region is sampled well at the
  period's spacing (a spot at u = 0.9: 2e-5 of the peak whatever the pupil count); a hard edge is not: the sum over the
  pupil converges only as du where lit light is cut (a RingTIRF spot at 1.03 under the rim at u = 1.047 with NA 1.4:
  1.1 % rms at 10 x 15 samples, 3.5e-4 at 70 x 107). An edge is lit light (above 1e-4 of the peak) next to the rim, or
  a neighbour 100 x darker within a region the analysis raster resolves (rms radius >= 2 raster samples; an unresolved
  spot looks like a step and is smooth); the pupil then takes 512 x N / 6 samples across (`kEdgePupil`, at most 4097).
  Measured (128 px field, 640 nm, native 12 threads, against N = 48 or 32; rms / max of the peak in the focal plane):
  epi and HILO spots 1e-4 -> 3e-5 -> 4e-6 (N 6 / 12 / 24; 0.01 s), the light sheet 1.6e-4 -> 4e-5, RingTIRF 3.9e-3 ->
  9.8e-4 -> 3.5e-4 (0.4 / 0.7 / 1.5 s), a half pupil 1e-4 -> 7.8e-5 -> 2.5e-5 (x-z 1.2e-3 -> 4.3e-4 -> 5e-5),
  an incoherent annulus 2.4e-4 -> 9.4e-5 -> 1.4e-5, SIM2D as maps 4.2e-3 -> 4e-4 -> 5.9e-5 (0.8 / 1.5 / 2.9 s; 194 / 343
  / 787 MB), a Bessel ring 8.7e-5 -> 8e-6 (4 / 10 s), a scanned disc 1.4e-4 / 2.4e-3 x-z -> 3e-4 / 8.4e-4 (3 / 27 s).
  In the single-thread viewer module at N 12: a spot, the sheet ~0.2 s, RingTIRF 7.5 s (3 at N 6), SIM2D as maps 14 s.
- **Time:** `bfp-slots` S (t = (s + 0.5) / S; 64 when a map depends on t) and `bfp-cycle-frames` (0: every slot in
  every exposure; n: slot s in frame floor(s n / S)). Shortcuts, each checked against the direct sums (ctest
  `bfp_maps`): slots that are one field rotated (RingTIRF: 64 slots in 0.04 s instead of 1.8 s) and slots that are one
  field shifted (a scan: one sparse kernel of every slot's bicubic taps, convolved once; 96 slots 22 -> 4.8 s).
- **The volumes:** per light state and line the intensity on a lateral grid (bicubic) and adaptive z planes (fine at the
  coverslip under evanescent light), the cycle mean beside; `Excitation` in maps mode reads them (`At`, `MeanAt`,
  `PlaneMean`, `Column` / `ImagerMap`, `AtBall`). Memoized by the maps' hash (512 MB in WASM, 2 GB natively).
- **The light history** without a core change: the cycle mean as one component per z plane, the plane's grid x a tent
  depth table. Its lattice is at most `kLightMapNodes` (512) across the light's reach (`BfpLight::ReachUm`, 1e-4 of the
  peak): a coherent lattice's fringes asked for 15.6 nm over +-27 um, gigabytes per chapter (the viewer ran out of
  memory); the dose map now smooths fringes finer than a few nodes (~10 % at the extremes of a 400 nm fringe). A closed
  chapter keeps a slimmed `Excitation` (no volumes; the depth tents, reach and components stay). The imager background
  under maps collects on 32 nodes (`kMapCollectNodes`).
- **One spot is not the legacy beam:** the map's field on the focal plane is the pupil's Fourier transform (the sine
  condition), so a round spot lands round; the legacy beam is a round beam projected onto the plane (1 / cos theta_i
  along x). Peaks agree; `bfp_maps` compares with the stretch taken out (3 %).
- **Presets:** LightSheet (an elliptical coherent unpolarized Gaussian at `illum-bfp`, a pick sets 0.9;
  `sheet-thickness-um` 3, *estimate*, x `sheet-width-um`; after [gustavsson2018], here through the imaging objective)
  and RingTIRF (the legacy spot at `illum-bfp`, a pick 1.03, `scanRot = 360 t`, 64 slots, unpolarized; [ellefsen2015]).
  RingTIRF's regime reads TIRF when >= 95 % of the pupil's power is evanescent (`kMapTirfShare`).
- **Limits:** CPU only (no GPU path); the slide under maps takes the cycle mean (no per-frame fringes); MM has no
  `bfp-map-px` row (a readout's).

## Confocal laser scanning (CSLM) excitation (2026-11-27)

A focused laser spot scanned over a field, with the camera detecting and no pinhole yet (`sim-type` 9 CSLM;
`engine/lightfield/ScanSpot.*`; docs/physics/dyes-and-light-path.md "Confocal laser scanning (CSLM)"). The spot's shape is
known from the filled pupil, so it is computed directly instead of through the BFP maps' numerical pupil field, which
would take minutes for a fully lit pupil. The user's choices:

- **Exact per frame.** Each frame holds the light the spot swept during its exposure: whole scans plus the partial
  scan inside the window. Where the scan time does not divide the exposure, a frame shows a band. The scan runs freely
  from t = 0 of the frame counter, so its phase carries over from frame to frame.
- **What the dyes see.** Blinks and the mean field get the frame's time-averaged light at the dye. The kinetics, the
  light history and the imager background get the scan's long-run mean, as SIM uses its cycle mean.
- **The spot.** A uniformly filled pupil of NA_ex = `cslm-fill` x NA. Supercritical angles are dropped (NA_ex <=
  0.999 n_s), and there are no aberrations.
- **The scan options.** Field `cslm-fov-um` (0 = the camera's field, its longer side), pixel `cslm-pixel-nm`, dwell
  `cslm-dwell-us` and flyback `cslm-flyback-us`. The defaults (100 nm, 2 us, 10 us) are *estimates*.
- **Power.** The laser setting is the irradiance averaged over the scan field and over time, flyback included:
  P = setting x field^2 / duty. The spot's peak is a readout.

**The spot** (`FocusedSpot`, one per lit line): scalar Debye in the medium,
I(rho, z) ~ |int_0^thx sqrt(cos t) sin t J0(k rho sin t) exp(i k z cos t) dt|^2. The sqrt(cos) is the aplanatic
apodization [richards1959]. The integral is evaluated numerically while k |z| (1 - cos thx) <= 40 rad; beyond that it
switches to its geometric limit, cos^3 t / z^2 with tan t = rho / |z|. That is |E|^2: the flux density cos^4 t / z^2
over the obliquity cos t. Using cos^4 left a 10 % step where the two met. Each plane holds unit power, because |E|^2
over a plane carries sin t dt per angle by Parseval. The reach is 99 % of that power plus 8 lambda / NA_ex, and the rest
is renormalized. Planes are spaced z_{j+1} = z_j + dz0 + 0.08 z_j
(dz0 = 0.1 lambda / (n (1 - cos thx))), out to `bfp-z-sample-um`; beyond that the end plane holds. Each plane keeps
two tables:
- C(a, b) = int_{-inf}^a I(sqrt(x^2 + b^2)) dx, the sweep of one line;
- D(a, b) = int_{-inf}^b C(a, b') db', a band of lines.

Both are read with Catmull-Rom interpolation. Above 2 lines per spot FWHM the core is 0 and every line is a strip.

**The raster** (`ScanProgram`):
- N = ceil(field / pixel) lines along x (unidirectional), stepping in +y, centred on the axis.
- line time = N tau + flyback, scan time T = N x line time, speed v = pixel / tau.
- A frame [F E, (F + 1) E] is a list of runs: lines k1..k2 swept from xs to xe, w times (`ScanRunsOf`).
- Its light relative to the setting is (K / E) x the sum of w (C(x - xs) - C(x - xe)) over the runs' lines, where
  K = field^2 / (duty v).
- Lines near the point (within 6 FWHM plus a pixel) are summed one by one; farther lines are integrated as strips
  through D (`RunSum`). The interior of one whole scan is exactly 1.
- `ScanPeriodFrames`: q <= 64 when q E is a whole number of scans (1: every frame is the mean), else 0, meaning every
  frame is a state of its own (as a SIM phase drift; `Excitation::PerFrameStates`, the movie's `driftsPhase`, the
  frame in `exciteKey`).

**In the engine:**
- `MakeScanLight` returns a `BfpLight`: its mean volume (per line, relative to the focal plane, a fine tile at
  FWHM / 2.5 over the field and a coarse window) built from the mean runs, with the `ScanLight` attached
  (`BfpLight::Scan`). So `MeanAt`, the light history's components, `ImagerMap` (16 nodes under CSLM,
  `kScanCollectNodes`: 32 took the DNA-PAINT background map 4.1 s) and `AtBall` all work unchanged.
- `Excitation::SetFrame` takes the frame's runs; `At` evaluates them.
- The mean field's plane factors (`PrepareScanPlane`): per spot plane, the swept length per grid cell times the
  cell-averaged spot plane, memoised per frame window (`PlaneImageOf`, 96 MB; one thread makes an image, the others
  wanting it wait). The grid puts the scan lines on its rows (`FocusedSpot::GridOf`: dx = p / s, a line every s rows,
  or dx = s p, s lines a row). So a run is a rectangle of swept cells plus its two end columns, and its light is four
  shifted lookups into running sums of the cell means over columns and line rows (`TablesOf`: K, Cx, Cy, Cxy, made
  once per plane). No transform runs per frame. 2026-11-29: it was an FFT convolution per spot plane and frame, with
  each line split linearly between two rows. A band frame cost ~50 transforms of up to 700^2 and ~2 s of CPU at
  256 px, and threads that wanted the same plane each made it. Banded frames went from ~390 to ~200 ms (12 threads)
  and from 1.7 to ~0.47 s (one thread). They moved by ~3 ADU mean in ~10^4, because the lines now sit exact on the
  rows. A dye plane weights the spot planes by the exact integral of their linear interpolation in
  |z|, and each cell reads those images bicubically, so no common grid is made: resampling onto one took ~0.1 s per dye
  plane.
- Beads take the frame / mean ratio (`DcAtBall` = the mean ball).
- The fluorescent slide takes the scan mean (*not yet* per frame).

**Checks:** ctest `cslm` (`cli/cslm_check.cpp`, ~2 s):
- the Airy pattern at low NA, the FWHMs;
- runs against a time-stepped sweep;
- the interior of a whole scan = 1, and q frames of T / q;
- a band's edges;
- the Excitation paths against the scan light;
- periods 1 and 5, the bead ratio.

`tools/test_sim.py` (MM: the scan time, a part scan's dark rows) and `tests/web/viewer_sim.mjs` (the readout).

**Cost:**
- WideField 128 px, 6 frames: 4.5 s.
- Live WideField x2 at 256 px on one thread, steady: 1.7 s a frame (Off 20 ms, SIM2D 0.76 s): the cell values per dye
  plane.

## CSLM pinhole: confocal detection on the camera (2026-11-29)

`cslm-pinhole-au` (MM `EmissionPath.PinholeAU`, Advanced; default 1, 0 = none; only under CSLM) puts a confocal
pinhole in front of the camera. The pinhole is descanned, and the light that passes is re-scanned onto the camera at the
place it came from (re-scan factor 1; the user's choice: a camera behind the pinhole, as re-scan confocal
[deluca2013] without its sqrt 2 factor; a point detector / PMT later = other noise on the same path). Its radius in the
sample is a = AU / 2 x 1.22 lambda_em / NA (`ScopePinholeRadiusUm`).

**The model.** With s(t) the spot's centre, x_d a dye, q a place on the camera (sample units) and disk_a the pinhole's
indicator, the camera gets

    detected(q) = R_d x int dt h_ex(s(t) - x_d, z) disk_a(q - s(t)) x h_em(q - x_d, z)

[wilson1984]. The pinhole is small next to the scan's structure, so the time integral factors:

    detected(q) ~ R_d x C_f(q) x K_pin(q - x_d, z),   K_pin = h_em x P,   P(r, z) = int_{|s - r| < a} h_ex(s, z) ds

- **P** (`FocusedSpot::PinholePassProfile`): the excitation spot's plane (unit power) convolved with the disk, 0..1;
  per plane a radial table P(r) = M(a - r) inside the disk (M the cumulative power, exact for the linear profile)
  plus the arcs of the rings crossing its edge (48 midpoints); planes interpolated in |z|; beyond the last plane the
  geometric limit's self-similarity (P(r, z) = (z1 / z)^2 P(r z1 / z, z1)).
- **C_f(q)** (`ScanLight::SweepAt` / `SweepImageOf`): the frame light (relative to the setting) of a unit-power disk of
  radius a swept as the spot is: what of the frame's scan passed within a of q. 1 inside a whole scan, its share in a
  band, 0 outside; pixel means (2-8 samples a side), memoised.
- **R_d**: the dye's rate at the setting's light. A dye no longer emits at the frame's light at its place: that light
  reaches the camera through C_f and P.

**Its limit.** The factoring takes the scan's coverage near q as the coverage near the dye: it holds when a is small
next to the distance to the field's edges and to a band's edge (ctest: within 0.9 % inside, 4 % at a band's edge 2 um
out of focus). A pinhole wider than the scan field does not hold (C_f falls as field^2 / pi a^2). Large-pinhole limit
inside a whole scan: P -> 1, C_f -> 1, today's camera.

**In the engine** (`FluorescenceMovie::Begin`, `m.pinhole`):
- The movie's `S.excite` is the setting's uniform light (flat, epi); the scan's `BfpLight` is kept (`pinLight`). The
  emission is then the same every frame: no mean-field state per frame, no frame in the excitation key. The kinetics
  keep the scan's long-run mean: the clock map is made from the spec (always under a pinhole).
- Each group's kernel planes x sum over the lines of the share x P_l(|r|, |dz|) (`PinholeKernel`, memoised by the
  base's serial, a, the weights and the light); a plane's sum is the pinhole's pass at that defocus (< 1). Every
  consumer reads it: blinks, binned blinks, per dye, the mean field (CPU and WebGPU), beads, ground truth.
- Per frame, every fluorescence (blinks, mean field, imager, beads, slide) x C_f before the lamp and the noise; one map
  per movie, at the detected light's mean wavelength (the labels' radii differ only within a of the edges).
- The DNA-PAINT imager and the slide: their column through the pinhole, the integral over the layer's heights of the
  pass at their defocus (`PinholePass::Integral`: the kernel's plane sums, beyond the stack its end x zEnd^2 / z^2,
  exactly) at the movie's focus.
- Beads: their own kernel through the pinhole too; no halo window or far Gaussian (the halo would rescale the kernel's
  window to the open PSF's share; the pinhole passes nothing that far from the spot).
- Ground truth: a blink's `on_camera` and `core_photons` x C_f at it.
- The GPU splat (the adapter's and the viewer's) is off under a pinhole.

`cslm-pinhole-au 0` = the open CSLM byte for byte. **Not yet:** a point detector, the
GPU, aberrations of the excitation spot. **Checks:** ctest `cslm` `Pinhole` (P against the Airy encircled energy at low
NA, z^2 P -> constant, C_f's interior / band / outside, the factoring against a brute-force sweep) and `Movies` (a
slide: a thin layer passes ~0.53 at 1 AU, a thick one is sectioned, 5 AU ~ open, a band's unswept rows dark).
**Cost:** live band frames, 256 px, two WideField labels, 12 threads: ~365 ms open -> ~90 ms at 1 AU.

### Re-scan magnification (2026-11-29)

`cslm-rescan` M (MM `EmissionPath.RescanMagnification`, Advanced, 0.25..5; default 1 = the above; only with a pinhole;
the user's choice: a range of 0.25..5, M = 0 would be a point detector) is the ratio of the re-scan's travel to the
scan's, as in re-scan confocal microscopy. The light that passes the pinhole at p (sample units, from the spot's centre
s) lands on the camera at M s + p. In the camera's own units over M (the sample units of its image, which is M times
larger) a dye at x is seen at u = s + p / M - x:

    K(u) = int_{|p| < a} h_ex(u - p / M) h_em(u + (1 - 1/M) p) dp

This is De Luca et al. 2013's re-scan PSF (Eq. 7, written in the scan position; M their sweep factor)
[deluca2013]. M = 1 is h_em(u) P(u), the plain pinhole. M = 2 is about sqrt 2 sharper than M = 1 for a pinhole of an
Airy unit and more (their Eqs. 1-3, Fig. 1: W = W_em / sqrt 2 at M = 1 + W_em^2 / W_ex^2 ~ 2; measured 245 -> 170 nm
at 2 AU); for a pinhole near zero K = h_ex h_em whatever M (Eq. 11). Whatever M, int K du = int_{|p| < a} (h_ex *
h_em)(p) dp: the light that passes is the same, only placed differently.
- **pixel-nm is the sample's pixel.** The engine draws in it; the hosts that work the pixel out from the optics divide
  by M under CSLM with a pinhole: MM `SceneState::PixelSizeNm` (sensor / (objective x emission x M), `PixelSizeNm` and
  the core's pixel size config follow), the viewer's `setPixelSize` (and a typed pixel size sets the relay over M).
  The camera's field in the sample is the sensor's / M.
- **The kernel** (`PinholeKernel`, M != 1), per plane, with w the excitation spot's FWHM at that defocus:
  - w > 8 a: the M = 1 formula h_em P. The shifts p / M and (1 - 1/M) p are under a / w of the widths, so the shape
    is within ~2 %.
  - Otherwise a ring quadrature over the disk, points spaced an eighth of the narrower of the two factors' widths in
    p (h_ex: M w; h_em: ~1.2 w / |1 - 1/M|), at least 0.1 a, over the box of half side 3 w + a about the centre, and
    the M = 1 formula outside it. Each point is two shifted copies with fixed sub-sample fractions: h_ex laid out on
    the box's grid (from `FocusedSpot::RadialProfile`, the lines' shares) and the emission plane, read bilinearly,
    multiplied and added.
  - Each plane's sum is then set to the M = 1 pass's (exact, from `PinholePassProfile`). The quadrature alone was
    1-4 % high at this spacing, and a spacing that converged cost 17-66 s.
  - Cost, the default 7 um kernel at a 48.7 nm pixel, one thread: 10 s at M 2 (3.7 s at M 1). It was 88 s with the
    quadrature over every plane's whole window. Made once per movie.
- **The sweep map C_f** sweeps a disk of radius a / M: the pinhole's image on the camera, in the image's units.
- The pass's radial table (`FocusedSpot::PassOf`) is on steps of at most a / 16 (a / 4 before: a linear interpolation
  of P's peak read ~1 % low at its centre; the M = 1 frames moved by ~0.1 %).
- **Checks:** ctest `cslm` `Rescan` (beads in focus at a 50 nm pixel: M = 2 keeps the light within 3 % and sum I^2 /
  (sum I)^2 x ~1.9, ~sqrt 2 narrower); `tools/test_sim.py` (the pixel halves at M 2, not without a pinhole or CSLM).
  Measured: 20 nm beads, M 1 FWHM 226 nm, M 2 149 nm, photons per bead within 2 %.

## The live events query: a window's block walk remembered (2026-11-27)

A live frame asks the core for the blinks of its window (`isc_events_in_map`). The answer is made per 1 um dye block
in parallel, but finding the window's blocks was not: per cell its assets, per block a midpoint test, a hash lookup and
an LRU splice, then one fork/join per cell -- all on the calling thread, every frame, for the same window. At 1024 px
DNA-PAINT (31229 blocks in 15 cells, 3317 blinks in the frame) that was ~11 of the query's 18 ms, so the query did not
get faster with threads (and on a 96-thread server it was most of a 2048 px frame).

- **`WalkMemo`** (`World::ForEachDyeBlock`): the last 4 walks' windows with their blocks in walk order, valid while no
  dye block was evicted and no label changed (`evictions_`, `labelVersion_`), not under a prefetch deadline or past the
  hard cap. A remembered walk preps its blocks in one parallel pass (chunks of 64 over all cells) and takes their
  answers in the walk's order. A cache: the same blocks in the same order, so the same events (frames bit for bit:
  `live_bench --hash` over 10 scenes, ctest `live_scope`, `world_checks`).
- **The window's cells stay cached** (`assetFloor_`): the asset cache holds at least the cells of the last walk. A
  window of more cells than its 48 (a 2048 px field at 100 nm: ~60) evicted its first cells' assets while walking its
  last, and built them all again on the next walk.
- **The finished background map** (`BgDoneMemo`, the engine): a shaped beam's background per pixel was blended from the
  two focus-grid slices and summed again every frame, serially (~10 ms at 1024 px); the two maps finished last are
  kept by the job's key and focus.
- Phases: `fl.events-map-set`, `fl.events-core` (events, core calls), `fl.events-rows`, `fl.events-excite`,
  `fl.events-core.walk` / `.cells` (assets made) / `.generate` / `.prep` / `.take` / `.rows`, `fl.bg-blend`,
  `fl.setup.before-events` / `.after-events` / `.after-windows` (the stretches between the named phases).
- Measured (12-thread laptop under other load, 1024 px DNA-PAINT, 2 / 6 / 12 threads): the query 23.8 / 18.0 / 33.9 ms
  -> 8.4 / 5.9 / 4.3 ms; a quiet run: 4.7 of a 130 ms frame at 6 threads. A run-ahead thread was planned for the case
  the query stayed dominant, and not built.
- Not covered: a stage move (a new window every frame) walks per cell as before; the blocks' answers are still taken
  one by one on the calling thread (~1.5 ms at 1024 px).

## Dye positions at 0.1 nm (2026-11-27)

The user's point: a dye's position needs no more than 0.1 nm, and the dyes are what a large field holds. Measured
(`ISC_MEMORY world.*`, `World::MemoryOut`): in the dense modes the dye record is the whole per-dye memory -- DNA-PAINT
at 512 px: 6.48 M dyes, 32.0 bytes each of records against 0.5 of blinks, 0.6 of clock state, 0.3 of block overhead;
WideField the same; dSTORM has few dyes (records 32, clock state 25, blinks 5 bytes per dye).

- **The record** (`World::DyeStore`, was `std::vector<PackedDye>` of three doubles + id + lattice address, 32 bytes):
  16 bytes -- three int16 offsets in 0.1 nm steps from the block's first dye (+-3.27 um: a 1 um block with its
  linkage), id, lattice address. A block that reaches further keeps int32 offsets (20 bytes).
- **The dye's position is the lattice's**: step g = floor(v x 1e4 - phase + 0.5) per axis, position (g + phase) / 1e4
  um, read the same by every consumer (`operator[]` gives a `PackedDye` as before); nothing downstream sees the
  generator's value. At most 0.05 nm per axis from it (0.087 nm in all). Single IEEE operations only (no libm): the
  same bits on every platform and thread count.
- **The phase** (0.3819660112501051, 2 - the golden ratio): on a round lattice dyes lie exactly on the hosts' grid
  edges (25 nm dye planes and cells, pixel edges, 0.25 um tiles), where a dye is in one cell or its neighbour by the
  last bit of how the edge was computed: ctest `widefield` "dye tiles == one density query" lost 12 of 139898 dyes.
  Off the round values a dye is never nearer than 0.038 nm to such an edge.
- **What moves**: every dye by up to 0.05 nm per axis, so every image by rounding -- and by more where a threshold
  is crossed (a dose-clock blink across a frame's edge or the dim-blink cut). live_bench 256 px, 8 frames, against the
  build before: DNA-PAINT 0.03 % of the pixels differ (max 5 ADU), nanorulers 0.06 % (7), WideField 1.5 % (24 of
  23298), SIM2D WideField 1.6 % (21), dSTORM 3.4 % (max 450 ADU, mean 0.5: blinks at a threshold), PALM none.
  The goldens are unchanged (`spec/golden` freezes the generators' outputs, not the blocks' world positions), no cell
  moves, `ISC_WORLD_VERSION` and the ABI stay.
- **Memory**: dye records 198 -> 99 MB at 512 px DNA-PAINT (x4 at 1024 px, x16 at 2048 px: 3.2 -> 1.6 GB);
  `kEstBlinkDyeBytes` 55 -> 39 (the memory check and the strips' dye cap). Speed unchanged or better (half the memory
  walked).
- `world_checks` `DyeDetails`: a dye with no linkage is within 0.09 nm of its site (was: on it).

## Default field: the Round, smooth cell, occupancy 0.7, jitter 1, 256 px (2026-11-27)

The user's choice. The core's compiled-in defaults (`engine/structure/params.h`), the engine's options, Micro-Manager's
`CellField` rows, the viewer's rows and the webSMLM block's wrapper: `density` (occupancy) 0.33 -> 0.70, `jitter` 0.8
-> 1, `cellDiamMin` / `Max` 25 / 35 -> 20 / 30, `cellElongMin` 0.5 -> 0.8, `cellBlob` 1.75 -> 0.6, `cellRough` 0.15 ->
0.05, `cellFractalDim` 1.35 -> 1.2 (the viewer's "Round, smooth" shape with blobbiness 0.6, was 0.3; the old default
shape is its "Blobby"); the engine's and the viewer's field of view `size` 128 -> 256 px (Micro-Manager's was 256).
`ISC_WORLD_VERSION` 2026-11-27 (a server or a block cache of the old defaults is another world).

- **Goldens:** every case of `tests/parity/make_cases.mjs` now writes the old field out (`FIELD0`), so the outputs
  frozen from the JS stay bit for bit (38 of 38 equal after the re-freeze); new cases `d00`, `m08`, `p05` (parameter
  set `defaults`: nothing set) freeze today's defaults from the C++.
- **What looks at a place of the old field keeps that field**, by name: the engine's checks (`cli/test_field.h`:
  history_check, blink_regimes, brightfield, cli_probes), `world_tests.cpp` `Cheap()` / `AbiParams`, the adapter's
  Python tests (`tools/isc_mm.py` `OLD_FIELD`, `load_scope(old_field=True)`), the browser checks and the Home page's
  3D loop (`index.html?defaults=2026-10`, added by `tests/web/browser.mjs` and `tools/build_hero.mjs`: the old field
  and 128 px), the gallery (`gallery/manifest.json` `defaults`), the physics figures (`common.py` `OLD_FIELD`), the
  overview (`build_overview.py`) and the benchmarks (`bench.py`: their history stays comparable). So the published
  images still show the old cell until new spots are chosen; `adapter_pixel_hash` (the adapter's real defaults) moved
  in every config and was rewritten.

## Photon arrivals (2026-11-29)

An optional part of the ground truth (`engine/outputs/PhotonArrivals.*`, `GroundTruth::photons`, docs/ground-truth.md
"Photon arrivals"): a list of single photons arriving at the sensor (since 2026-12-18: before its quantum
efficiency, p and the pixel terms over each light's QE, no dark counts, the wavelengths from the spectra at the
sensor; detected photons before) (time, pixel; optionally the sub-pixel landing point, source,
emitter id, wavelength). The frames stay what they are: the expected light per pixel and one noise chain. The list is
a second random draw of the same expected light (the user's choice: making the frames the binned list would change
every seeded movie and cost the GPU and mean-field paths). So a movie is bit for bit the same with and without it.

**A dye is a single-photon emitter.** A two-level cycle: excitation at rate k = `StatePhysics::excitationPerSec` x
the light at the dye (the excitation factor; a blink's `excite`), then the excited state's decay, mean tau = the
state's fluorescence lifetime (`StateData::lifetimeNs`, data/dyes/library.json; FPbase's value, a dye's own, or the
library's 2.5 ns *estimate*). A cycle ends in a detected photon with probability p = `detectedPerSec /
excitationPerSec` (quantum yield x collection x path x QE; x the blink's log-normal brightness: its spread is taken
as a spread of the detected fraction, not of the light). The gap between two detected photons is then exact and
cheap: n ~ Geometric(p) cycles, gap = Gamma(n) / k + Gamma(n) tau (two independent Gamma draws with the same n).
Mean rate p k / (1 + k tau): the engine's linear rate at low power, saturating at p / tau. The engine's frames do
not saturate, so the list holds fewer dye photons than the frames' expected values by k tau / (1 + k tau) (0.2 % at
the DNA-PAINT defaults; the user accepted this; the README gives the number). `antibunch=0`: a Poisson process at
the engine's rate. Not modelled: triplet and other dark states within a blink (bunching at microseconds), pulsed
excitation.

- A blink: one train per (event, frame) over the part of the frame it is ON, so a pattern stepping with the frame
  and the drift apply per frame; the train restarts at a frame's edge (the first photon waits one gap from the
  segment's start: an error of about one gap per frame). Every event the frame's ground truth holds (splatted or
  binned), from its true position, with no `blink-min-photons`, halo or core cut.
- A continuous dye (WideField, dSTORM initial ON, PALM pre state): a train per frame of its window too (one train
  per movie was tried first: the list then depended on how a recording is cut into movies, a live sample's runs
  frame by frame against one movie of n frames), at that frame's light under a pattern stepping with the frame
  (unless the population takes the cycle mean), from the windows the dye list fetches in 2 um strips (fetched for the photons too when the list is off; mean-field populations alike).
- The landing point: the dye's camera position in the photon's frame (drift in) plus an offset drawn from its PSF
  kernel plane at that frame's defocus (`PsfSampler`: the plane's cell masses, a row marginal and per-row
  cumulative tables per (kernel, plane), made on first use, the least recently used let go beyond 128 natively / 24
  in WASM; uniform inside a cell; a Gaussian PSF: a normal draw). The whole plane, no halo cut. Off the sensor: left
  out.
- A wavelength per photon from the state's detected spectrum (emission x dichroic x emission filter x QE on the
  spectra grid, uniform inside a 1 nm bin), drawn always (the list does not depend on the columns asked for).

**Light of many emitters is Poisson per pixel**, uniform in the frame and in the pixel, from an expected image of the
term (`PixelPhotons`): the background (the frame before anything is added: flat background and free imager; its
wavelengths a mix of the imager dyes' spectra by their light, the flat part white light through the path), the slide
(its components' spectra by their light), the beads (their image rendered once more; a mix of their components',
gold's scatter the laser line), a blink population's mean-field frames (no events exist; filed as dye light, id 0),
and the dark counts (`darkCurrentElectrons` per pixel, no wavelength). Per-pixel Poisson draws of a bead's image are
the same process as a Poisson number per bead spread by its footprint. Not in: the transmitted lamp.

**Draws.** pcg4d counter draws of 53 bits (`PhotonRng`; the camera's `CounterRng` has 23: 6 ns of a 50 ms frame) on
`seed ^ "PHOT"`, keyed (the recording's frame number, the emitter's key = a hash of its id, structure and state,
x the event's start for a blink) or (frame, the sensor's pixel index, a salt per term). Nothing depends on threads,
on the order of the queries, on how a recording is cut into movies or on a movie's strips. Nor on the platform
(2026-11-29: the viewer's list and the cli's were one ulp apart in 0.1 % of the times): the draws use no system log,
cos or exp, whose last bit differs between musl (WASM) and MSVC -- `PhotonLog` (frexp and the atanh series: exact
operations only), the polar method for normals, summed exponential waits for a Poisson number -- and a host's rates
(the excitation factor comes through the system's exp) are taken at single precision (`PhotonRound`). A strip adds the emitters whose centre it owns
(`GroundTruth::Window::Owns`; their photons land anywhere on the sensor) and the per-pixel light of the rows it
owns; the file sorts each frame's photons by (t, y, x, source, id). ctest `photon_arrivals`: strips = whole byte for
byte.

**The limit.** Photons are held (24 bytes each) until the files are written. Each batch tells the sink its mean
number first (`PhotonSink::Expect`); past `maxPhotons` (50 M natively, 20 M in WASM) the list is let go and no more
is made: the run goes on, the README says how far it was and what each source asked for. (The plan was a refusal
before the first frame from an estimate; counting as it goes needs no second estimate and stops within a frame.)

**Time bins** (2026-12-04, `bin-ms=<ms>`, `PhotonSink::Prepare`, `photon_bins.tif`): the photons counted per (bin,
pixel) with bin = floor(t / (ms / 1000)) from the sample's time 0, written as an **image stack** (the user's choice: a
dense, image-like layout with the bin size as metadata; sparse rows were written first and dropped, since the background
fills most cells). The same draws as the list, so counts do not depend on the bin size beyond summing. **Counted in
`Take`, no list is kept**: each frame's photons become cells (bin, y x, n, source), merged and appended to one vector
that is merged again when it passes twice its last merged size. So there is no limit on photons (`Expect` does not
refuse); `max` limits the merged cells (`Refuse` past it). Because the bin size is part of what is made, a binned run
differs from a list run and from another bin size (`SameRun`). `Prepare` (called by `GroundTruth::Files` before the
name and the bytes) sums the sources, takes the span of the movie's frames (`NoteSpan`, per frame: first bin =
floor(first frame start / bin), last = the bin of the last frame's end; widened by any photon outside) and writes one
image per bin: 8 bits, 16 when a count passes 255, a 32-bit float past 65535; every image deflated (`vox::Deflate`,
on threads natively) in a classic little-endian TIFF (`vox::LayoutTiff`), the bins with no photon stored once. The
ImageJ description has `images` = `frames`, `finterval` = the bin size in s, `unit=micron` with the pixel size, and
`insiliscope.bin-ms`, `.first-bin`, `.t0-s`, `.bins`, `.pixel-um`, `.sources`. The stack is refused (README, no file;
the movie is untouched) when it would pass 4 million images (1 million in the browser), 64 GB (4 GB) of raw images with
photons, or a TIFF's 4 GB deflated; the way out is larger bins. The source column and the file format of the list do
not apply.


**Files.** `.npy` (a structured little-endian array, rows packed), `.npz` (a stored or deflated `.npy` per column:
`vox::Deflate`, kept when smaller; an `.npy` instead when a column would pass 4 GB: no Zip64), `.csv`; in parts of
2^20 rows (`GroundTruth::FileSink`: a name given again right after itself continues that file).

## Photons at the sensor, then the detector (2026-12-18)

The engine as libraries, phase 7: the one deliberate change of the noisy frames in that work. Before, a frame was
`Poisson(E + dark)` per pixel, E the expected electrons (each dye's detected rate holds the QE), then read noise,
gain and offset. Now image formation and the detector are two stages with photons at the sensor between them.

**The chain.** Image formation (`engine/imaging/ShotNoise.*`, `DrawShotNoise`): N ~ Poisson(P), P the expected
photons at the pixel. Detector (`engine/detector/Camera.*`, `ApplyDetectorChain`): n ~ Binomial(N, q) with the
pixel's quantum efficiency q, + Poisson(dark), on an EMCCD + Poisson(CIC) and the register, then read noise, gain,
offset, clamp as before. Thinning a Poisson variable with probability q gives Poisson(q P) = Poisson(E): the frames'
distribution is the old one exactly (ctest `noise_stats`: mean and variance of a flat field at 6 light levels x 3
QEs, sCMOS and EMCCD, within 5 standard errors, on the old chain and on the new). What P is does not change a frame's
statistics; it is what a host gets as "photons" and what the ground truth counts.

**Why two images and not one image with a QE.** Sources have different QEs (the camera's curve weighted by each
source's spectrum behind the filters: `StatePhysics::qe` = its detected fraction with the QE curve over the one
without). The movie keeps making the electron image E term by term, unchanged (so every noise-free output, the
bleach bases, the GPU extras and the golden photon images stay bit for bit), and builds P beside it: with r = 1 / q
of the term about to be drawn, P = sum_terms r_i (E_i - E_(i-1)), which telescopes to one pass per change of r
(`Movie::Impl::Term`, `TermsEnd`) -- no second splat of anything. The detector's map is q = E / P per pixel (0
where no light falls), made in `DrawShotNoise` from the two images. A term of several colours (a bead's components
with gold's scatter, the slide's Mix, the test specimen, several free imagers in the background) has **one q, the
mean of its components weighted by their light** (`photons::MixQe`; the user's choice: exact per component would
need an image per component); its P is exact in total and off per pixel only where the components' shapes differ.
The ground truth's rows are per component and exact.

**Draws.** Counter-based as before (`CounterRng`: seed, frame, sensor pixel): image formation on `seed ^ "SHOT"`,
the detector on `seed` -- two streams, so a stage's draws do not depend on the other's and strips = whole, live =
movie, serial = parallel hold (ctest `strips`, `live_scope`, `noise_stats`). The binomial (`CounterBinomial`):
on the rarer outcome p = min(q, 1 - q); a mean n p of 60 or less by inversion from one uniform (exact), beyond it
a rounded normal clamped to 0..n (the user's choice). **Each draw is a statement of its own**: the first version
drew the binomial and the dark counts in one expression and MSVC evaluated the dark draw first (the D3D11 check:
15 % of the pixels equal); the same rule as the old sCMOS finding.

**GPU.** Both splats keep the two-pass form of phase 6 with one more value per pixel: image formation accumulates E
and P (an emitter's photons are its record's over its kernel's QE; the background over its own; the rest of the
frame's light as two extra images) and leaves P and q = E / P in the output buffer (twice the frames: no new
binding, the batch size as before); the detector's pass makes the same three draws as the CPU
(`SplatGpu.wgsl`, `SplatD3D11`'s HLSL; `SplatGpuHost::SetKernelQe`, `GpuSimulator::SetLightQe`). GPU = CPU in
99.95-100 % of the pixels (WebGPU), 99.997 % (D3D11 in the adapter), 100 % on the D3D11 check's own-QE case.

**Hosts.** `FluorescenceFrameOptions::onPhotons(f, photons, electrons)` hands over both images (P and E; the lamp
beside the lasers adds its photons to P and those x the QE at its wavelength to E); `onSource` each term as photons
at the sensor (`insiliscope_cli --sources-out`: a page per frame and source; the terms add up to the frame). The
adapter's seven direct noise calls go through `detector::MakeCameraOver` (the camera over the adapter's own maps).
`--photons-out` and the golden scenes' photon images are photons at the sensor.

**Not changed, on purpose (the user's choices).** The thresholds `blink-min-photons` and the ground truth's core
count detected electrons, so the same blinks are drawn and listed. The test specimen's densities are solved on the
photons at the sensor: its saturation power moved from 1.1 kW/cm² to 1.1 / q (docs/samples/test-target.md).
`ISC_WORLD_VERSION` and the core's goldens did not move.

**Ground truth.** The tables' photon columns are photons at the sensor (rows keep electrons, the writers divide by
the row's q), with `electrons_detected` beside; the light under a blink is read from the blink-free image as
photons at the sensor, stepped only at the terms drawn into it (`GtTerm`: a run that keeps the frames and one that
drops them must make the same float sums -- the first version stepped at the blink terms too and the viewer's
table differed from the cli's by a few roundings). Photon arrivals: at the sensor, no dark counts.

## Known limitations / not yet done

- **Wobble path length ×**'s own slider now goes down to 0.9 (from a 1.0 floor), but
  `params()` still floors the EFFECTIVE value at 1 (`Math.max(1, p.mtWobbleFactor)`,
  where the path-length budget is computed) — a value in `[0.9, 1.0)` currently behaves
  identically to 1.0, since the budget can't meaningfully go below the straight-line
  distance without a larger redesign (removing that floor would need pathBudget<straightLen
  to be handled deliberately, not just left to fall out of the math). Not fixed here since
  it wasn't asked for — flagging it so the 0.9–1.0 range doesn't read as broken.
- Microtubule collision avoidance checks point-to-point distance along each path
  (sampled ~one step length apart) rather than true segment-to-segment distance — an
  adequate proxy at the step lengths this is tuned for, not an exact geometric test.
- The minimum-separation pass is deliberately bounded to a small number of rounds
  (`MT_NUDGE_ROUNDS`/`MT_RESAMPLE_ROUNDS`, `microtubules.js`), not run to convergence —
  measured directly: many microtubules' own FIXED start points end up packed tighter
  than a typical minimum separation once density gets even moderately high (every start
  is confined to a thin band right at the nucleus edge), which can never actually
  resolve since neither point is allowed to move; running more rounds against that just
  burns time for no gain. A residual violation is expected background, not a bug to
  chase, at anything beyond a modest density/separation combination.
- Collision resolution is skipped entirely (microtubules stay individually contained,
  just not mutually separated) once a cell's total point count crosses
  `MT_COLLISION_MAX_TOTAL_POINTS` — real headroom is needed for `mtDensity`'s own
  2/µm² ceiling, which can put hundreds of thousands of points in one large cell.
- (Obsolete since 2026-10-05: the direction table is gone.) Direction weighting only accounts for lateral room (cytoplasm thickness in a given
  azimuth), not the cytoplasm's own height at that azimuth — a direction that's wide
  but very thin (close to the tapered cell edge) is weighted the same as an equally
  wide but tall one.
- (Obsolete since 2026-10-05: ends are picked by `mtDirKappa`.) Over/under-the-nucleus crossings (see above) need **End direction jitter** pushed well
  past its old 90° range to become common — at the default 20° almost every microtubule
  is still structurally radial (start and end azimuths close together) and rarely needs
  to cross the nucleus's footprint at all, so the new clearance rule mostly sits idle
  until a user actually widens the jitter (or pushes Wobble turn strength/path length
  high enough for the free walk to swing across on its own).
- Cell body extrusion is a flat-topped prism, not a dome — real adherent cells are
  much thinner at the edges than the centre. Would need a height *field* over the
  footprint rather than one scalar per cell.
- Packing resolves circle-equivalent (`rOuter`) overlap, not true polygon-vs-polygon
  intersection, so two wobbly outlines can still graze each other slightly even when
  their bounding circles don't overlap — and conversely the relaxation is sometimes
  more conservative than the true outlines would need. Good enough for "close but
  mostly non-overlapping"; not an exact tessellation.
- Relaxation uses a fixed local neighbourhood radius rebuilt from the current
  viewport + a margin, not a globally fixed window — so a cell right at the edge of
  that margin could in principle resolve to a very slightly different position
  depending on how far the margin extends, unlike the raw jittered position (exactly
  reproducible) or the microtubules (exactly reproducible). Not visible in practice
  at the margins currently used (checked: pan-away-and-return reproduces identical
  HUD/positions), but worth knowing if this is pushed further.
- Only one structure type (microtubules) plus now the cell body + nucleus. Lamins,
  mitochondria, NUPs etc. are not started — the intent is that each becomes another
  per-cell generator keyed off the same `(seed, chunkX, chunkY, purpose-channel)`
  address, same pattern as everything else here.
- Not validated against demoCam_SMLM_MM's own structure builders
  (`SMLMStructures.cpp`) or webSMLM's `buildStructure()` in any quantitative way —
  this is a placement-and-navigation prototype, not a density/parameter match yet.

## History

Started as an exploration on webSMLM's `cell-field-simulation` branch (`cell_field_sim/`), kept out of
`webSMLM.html` while the paradigm (infinite, coordinate-addressed field vs. webSMLM's finite, whole-FOV
`buildStructure()`) was open. Its history was imported into this repo under `web/`; the decision taken
is to port it once to C++ (`core/`) and consume that everywhere (see [PLAN.md](../docs/dev/PLAN.md)).

## Microtubule surface labels (debug preview)

`buildMicrotubuleLabelPoints()` (microtubules.js) treats a centerline as a 25 nm-diameter cylinder
carrying the 13_3 protofilament lattice (13 sites per 8 nm dimer ring, neighbouring protofilaments
staggered by 3/13 dimer). Each site becomes surface attachment point -> binder tip (12 nm radial stalk,
nanobody/antibody) -> dye, displaced from the tip by a uniform-in-volume 2-5 nm linker (ported from
`displaceByLinker()` in webSMLM.html). Constants (`MT_RADIUS_NM`, `MT_BINDER_NM`, `MT_LINKER_*`) sit at
the top of that section. Full-network labeling can reach millions of points, so it is not done in
`draw()`; **Debug: view MT labels** labels only 1 µm of the longest microtubule in view.

## Port spec (keep in sync)

[`PORT.md`](PORT.md) is the spec for the C++ port and the inSiliScope integration (cells,
microtubules, dyes/blinks, dummy XY stage). **While that file exists, update it in the same commit as
any change to the core that it describes** (hash channels, defaults, geometry, dye model, function
names), and re-freeze the golden vectors deliberately (`node tests/parity/golden.mjs --freeze <isc_parity>`).

## The light history under BFP maps: footprints kept (2026-11-29)

Under BFP maps (CSLM, a light sheet, ring TIRF, any maps) a light's chapter has ~25 components, the cycle mean's
planes, each a footprint (the plane's values on the chapter's 0.25 um lattice about the pose) with a tent in z; and a
focus on another 0.1 um step is another chapter (the planes are the focus's). A live focus scrub or stage move in
CSLM made all of it again per step: ~170 ms of footprints per focus step, 25 more terms in every later map per focus
ever visited, 1-4 s pauses when 8 records of 943 x 943 nodes x 25 planes were merged, ~270 MB kept per focus. What
is done now, every part the same numbers as before (golden scenes bit for bit):

- **A footprint is kept** per light object, plane and pose (`FootprintMemo`, weak on the light): the planes are kept
  relative to the focus, so a focus step finds them all.
- **It is cut** to the box of the nodes above `kLightReach` (1e-4) of its peak, the rule every footprint has; a maps'
  plane was made over the light's whole window (the scan cone's tails over 236 um about a 13 um field).
- **A chapter's grid holds it as footprint x weight** (`SparseGrid::held`, at most 4, then into the chunks), not as a
  copy per record.
- **A place a whole number of lattice steps from another takes that footprint moved by the nodes between.** The
  footprint is made at the place within half a step of the origin (rounded to 1e-9 um), so its numbers do not
  depend on which place asked first. **A place elsewhere on the step** evaluates the plane only where it reached
  before, plus 3 nodes (`FootprintExtentMemo`); a box that comes out at that edge is made over the whole window.
- **A closed chapter folds into an earlier one of the same light** when every chapter between has the same kinetic
  env (`FoldEqualChapters`), and **a map's DOSE and bleach fields take one term per footprint** for every chapter
  that shares it: sum_c w_c F_k(x, y) d_ck(z) = F_k(x, y) x sum_c w_c d_ck(z), the depth tables being samples on one
  grid (`kLightDepthStepUm` from 0) read linearly -- so a map does not grow with the foci visited.
- **A term's depth factor is read first** (`ClockMapView::Term`, `SliceAt`, `EvalRow`): a term that is 0 at a height
  adds nothing, and a row of map entries reads a term's depth factor and grid rows once.

**Considered and left out (the user's decision, 2026-11-29): the pose of a maps' record snapped to the lattice.**
A record's pose is kept to 25 nm, so a stage place is one of 100 offsets within the 0.25 um lattice step; each new
offset makes the 25 planes once (~0.9 s on one thread at 256 px with a 25 um scan), a repeated one nothing. Kept to
the lattice (0.25 um) instead, every place would take the footprints it has. It would not bring back steps in the
dose -- the footprint stays the same smooth shape, read bilinearly; it would lie up to 125 nm from where the beam
was, which shows only at a scan field's bleached edge -- but it gives up the exact place for good where the cost is
paid a bounded number of times. Do not add it without asking.
