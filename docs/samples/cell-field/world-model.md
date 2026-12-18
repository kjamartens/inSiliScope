# World model

The world is a function, not a data structure: given a seed and an address it returns what is there. Nothing is
stored for the whole field, only the blocks around the window being imaged are ever evaluated and cached.

## Address-based randomness

All randomness comes from `pcg4d` [[jarzynski2020](../../references.md#jarzynski2020)], a counter-based hash on four
`uint32` words:

$$ (a, b, c, d) = \mathrm{pcg4d}(\text{seed},\, x,\, y,\, \text{channel}) $$

A draw depends only on its own address, never on how many draws came before it. Consequences:

- Panning to \((10^6, -4\cdot 10^5)\) um costs the same as the origin; revisiting a place reproduces it exactly.
- Queries can run in any order and on any number of threads with the same result (tested: 8 threads = 1 thread).
- A fixed *channel* (purpose) number per kind of draw keeps independent decisions independent.

Caches exist for speed only. The test `world_checks` verifies results are independent of query history, cache size and
dropped caches.

## Cells

The plane is divided into chunks (default 26 µm). Each chunk has at most one candidate cell centre, jittered within the
chunk (a stratified-jitter point field: O(1) per chunk, no global state, unlike Poisson-disk sampling). An occupancy
draw decides whether the candidate becomes a cell. By default 70 % of the chunks hold a candidate and a centre may
lie anywhere in its chunk (position jitter 1); cells that stay stuck against their neighbours are dropped by the
packing.

Cell outline: an ellipse (random elongation, rotation) whose *geometric mean* diameter is drawn from a range, modulated by
a few angular harmonics ("blobbiness") to look like a confluent-culture cell. Keeping the diameter meaningful at any
blobbiness needed three separate fixes (a symmetric clamp, a numeric area correction per cell, and a per-cell modulation
floor instead of whole-cell scaling); they are described in `spec/ALGORITHM.md` and must not be "simplified" away.
On top of the lobes the outline has a fractal wiggle: harmonics 6-64 with amplitudes \(\propto k^{-(2.5-D)}\), so a
box-counting dimension \(D\) (a self-affine outline has \(D = 2 - H\) for Hurst exponent \(H\)
[[gneiting2004](../../references.md#gneiting2004)], and amplitudes \(\propto k^{-(H+1/2)}\)). Box counting on the contours of
cultured MCF10A epithelial cells gives \(D = 1.352 \pm 0.044\), whatever their shape
[[kim2015](../../references.md#kim2015)]: the viewer's *Blobby* cell shape takes 1.35. The wiggle is scaled by the
blobbiness (`cellRough` x `cellBlob`: a round cell stays smooth).

The default cell is the viewer's *Round, smooth* shape: 20-30 µm across, elongation 0.8-1, blobbiness 0.6, roughness
0.05, fractal dimension 1.2 (a choice for a clean default field, not a measured cell line). The other shapes of the
viewer's Cell shape list (Blobby -- the default until November 2026 --, Elongated, Spread, Small, Irregular) set the
same parameters.

The outline built up term by term on one cell, from the cli's geometry output:

<!-- fig:world-outline -->

**Packing - move, don't shrink.** Cells are never resized to avoid overlap. A fixed number of Jacobi relaxation
iterations moves overlapping neighbours apart by half the overlap using a same-iteration snapshot, so a pair separates
symmetrically and independent of evaluation order. Cells still stuck afterwards are removed by a per-candidate priority
hash, never shrunk. Packing is *chaotic*: a \(10^{-15}\) difference in a position changes which cells survive, which is why
the geometry has to be bit-exact between implementations.

Packing runs on fixed 8x8-chunk blocks, so the result for a cell does not depend on the viewport.

The same field without and with the packing step:

<!-- fig:world-packing -->

## Bit-exactness rules

The core was ported bit for bit from the original JS prototype (the reference implementation until 2026-10-28), and its
outputs are frozen in the golden vectors; the rules that kept it bit-exact keep those outputs fixed:

- `isc::jsm::sin/cos/asin/atan/atan2/exp/log/cbrt/hypot` are V8's fdlibm routines (generated, never hand-edited); the
  C++ standard library's transcendental functions are not used for anything the JS computes with `Math.*`.
- Types follow the JS: `double` where JS has numbers, `float` exactly where JS uses `Float32Array`; operand order is kept.
- No fast-math, no FMA contraction.
- JS `Math.pow` is the host's `std::pow` in current V8 and cannot be matched across libms: the cytoplasm mesh is bit-exact
  only on the libm Node was built with, and "near" elsewhere (accepted).
- Golden vectors (`spec/golden`) were frozen from the prototype and are checked in CI (native and WASM).

## The C ABI

Consumers see only `engine/world_abi/include/insiliscope/insiliscope.h`: `extern "C"`, flat buffers, opaque handles, no exceptions or
STL across it. Queries return cells, assets (cell geometry and microtubules), dye sites, dye events in a time window
(`isc_events_in_window`), z-resolved dye density (`isc_density3d_in_window`, used by widefield) and the optical volume
(`isc_optical_volume_in_window`: cytoplasm, nucleus and microtubule volume fractions per voxel, used by brightfield).
