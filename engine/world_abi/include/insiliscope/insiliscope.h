/* insiliscope core -- C ABI.
 *
 * The only interface consumers (WASM/JS, Micro-Manager adapter, cli) use.
 * Flat buffers and opaque handles: no exceptions, no STL across it.
 *
 * M0: RNG and cell packing. M2: the world (fixed-block packing, cytoplasm,
 * microtubules, dyes) and its window queries sitesInWindow / densityInWindow.
 * M3 (ABI 2): dye blink schedules and the event query, the full cell record
 * and per-cell geometry for the viewer. ABI 3: activation as a rate per dye,
 * non-bleaching (persistent) sites. ABI 4: isc_world_set_dye_cache, isc_world_prefetch.
 * ABI 5: isc_density3d_in_window (z-resolved, per population; WideField).
 * ABI 6: isc_optical_volume_in_window (cytoplasm/nucleus/microtubule volume
 * fractions per voxel; BrightField). ABI 7: isc_world_pack_block /
 * isc_world_set_block (hand a packed block from one world to another, so
 * several worlds of one seed -- the viewer's workers -- pack each block once).
 * ABI 8: isc_world_set_cache_dir / isc_world_flush_cache (packed blocks kept
 * in a small per-user file across runs), isc_world_version. ABI 9:
 * isc_cell_nucleus_rings (the shaped nucleus's surface, for drawing); the
 * optical volume's nucleus chord follows the shaped nucleus. ABI 10 (issue
 * 16): labels per structure (isc_world_set_label replaces
 * isc_world_set_kinetics and the labelEfficiency/labelNonBleaching params),
 * events with structure/state/aux (stride 10), isc_continuous_in_window,
 * sites with their structure (stride 5), isc_density3d_in_window by structure.
 * ABI 11: isc_world_set_kinetics_history (piecewise-constant rates in clock
 * time: a change acts from its start, the past stays). ABI 12: specimens --
 * the param 'specimen' picks the world's geometry (0 the cell field, 1 the
 * DNA-origami nanorulers), structure ISC_STRUCT_ORIGAMI_SITES (so
 * ISC_STRUCT_COUNT 2 and a wider ISC_KIN_ROW), isc_origami_in_window /
 * isc_origami_outline / isc_origami_sites. ABI 13 (issue 15): nuclear pores
 * on the cell field's nuclei (structure ISC_STRUCT_NPC 1, so the docking
 * strands move to 2 and ISC_STRUCT_COUNT is 3; params npc*), the label
 * linkage (ISC_LABEL_BINDER_NM .. ISC_LABEL_LINKER_MAX_NM: where a dye sits
 * relative to its binding site), isc_cell_npcs. ABI 14: the clock map
 * (isc_world_set_clock_map, isc_events_in_map, isc_continuous_in_map,
 * isc_world_prefetch_map): each dye's clock read at its own place from fields
 * the host gives (its light history), one query for every dye. ABI 15:
 * fiducial beads on either specimen (params fid*; isc_fiducials_in_window):
 * sites only, no label or structure (their light is the host's). ABI 16: the
 * nuclear lamina, a third cell-field target (structure ISC_STRUCT_LAMIN 2, so
 * the docking strands move to 3 and ISC_STRUCT_COUNT is 4; params lamin*:
 * points on the nuclear envelope, none at the pores), isc_cell_lamin. ABI 17:
 * the bead sample (specimen ISC_SPECIMEN_BEADS 2: a bare coverslip with only
 * the fiducial beads) and bead clumps (param fidAggregationPct: the chance a
 * bead is stuck to the next; a clump's beads share its address). ABI 18: the
 * fluorescent slide (specimen ISC_SPECIMEN_SLIDE 3: a uniform dye layer on the
 * coverslip, whose light is the host's; the world has no cells or dyes).
 * ABI 19: isc_dye_details_in_window (each dye's binding site and mean emission
 * dipole, for the ground truth); outputs unchanged. ABI 20:
 * isc_continuous_in_map_masked (the map's windows of some structures only);
 * outputs unchanged. ABI 21: isc_world_set_dye_cache_hard (a bound on the dyes
 * held while one query runs); outputs unchanged. ABI 22: the test specimen
 * (specimen ISC_SPECIMEN_TESTTARGET 4: a chrome-on-glass target; structure
 * ISC_STRUCT_TT_SITES 4, so ISC_STRUCT_COUNT is 5 and ISC_KIN_ROW wider),
 * isc_testtarget_coverage / isc_testtarget_place, the density bit
 * ISC_DENSITY_TT_CHROME; outputs of the other specimens unchanged.
 *
 * Units: um; z is height above the coverslip. Windows are half-open
 * [x0,x1) x [y0,y1) x [zMin,zMax); pass -INFINITY/INFINITY for no z limit.
 */
#ifndef INSILISCOPE_H
#define INSILISCOPE_H

#include <stdint.h>

#if defined(__EMSCRIPTEN__)
#include <emscripten/emscripten.h>
#define ISC_API EMSCRIPTEN_KEEPALIVE
#elif defined(ISC_SHARED_BUILD) && defined(_WIN32)
#define ISC_API __declspec(dllexport) /* the shared library insiliscope_world (engine/CMakeLists.txt isc_engine_capi) */
#elif defined(ISC_SHARED_BUILD)
#define ISC_API __attribute__((visibility("default")))
#else
#define ISC_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

#define ISC_ABI_VERSION 22

ISC_API int32_t isc_abi_version(void);

/* The generator's version: the date spec/golden was last re-frozen. Bump it
 * with every change that moves a cell (packing, RawCandidate): the packed
 * block caches (isc_world_set_cache_dir, the viewer's local storage) are
 * keyed on it, so stale poses are never taken for current ones. */
#define ISC_WORLD_VERSION "2026-12-07"
ISC_API const char* isc_world_version(void);

/* ---- RNG (bit-exact with the JS prototype) ---- */
ISC_API void isc_pcg4d(uint32_t a, uint32_t b, uint32_t c, uint32_t d, uint32_t out[4]);
ISC_API double isc_hash_unit(uint32_t seed, int32_t cx, int32_t cy, uint32_t k);

/* ---- Parameters (opaque; defaults = prototype UI defaults) ---- */
typedef struct IscParams IscParams;
ISC_API IscParams* isc_params_new(void);
ISC_API void isc_params_free(IscParams* p);
/* Field names as in the prototype's params(); booleans take 0/1.
 * Returns 0 on success, -1 for an unknown name. */
ISC_API int32_t isc_params_set(IscParams* p, const char* name, double value);

/* ---- Packing ----
 * Builds candidates for chunks [cx0..cx1] x [cy0..cy1], relaxes and prunes
 * them (JS packMap), and writes the surviving cells as ISC_PACKED_STRIDE
 * doubles each: cx, cy, x, y, packRot (um, radians). Writes at most `cap`
 * cells; returns the total number of surviving cells (call again with a
 * larger buffer if it exceeds cap), or -1 on bad arguments. `removed`
 * (nullable) receives the number of cells prune() dropped. */
#define ISC_PACKED_STRIDE 5
ISC_API int32_t isc_pack_window(uint32_t seed, int32_t cx0, int32_t cy0, int32_t cx1, int32_t cy1,
                                const IscParams* p, double* out, int32_t cap, int32_t* removed);

/* ---- World (M2) ----
 * A world = (seed, params) plus caches. Every answer is a pure function of
 * (seed, params, window): cells are packed on fixed 8x8-chunk blocks (or not
 * at all with enablePacking=0), so moving the window away and back gives the
 * same cells and dyes. Params are copied (and normalised) at creation; the
 * dyes follow each structure's label (isc_world_set_label; default: 70 % of
 * the sites, DNA-PAINT). Not thread-safe: use one world per thread.
 * ABI 12: the param 'specimen' (ISC_SPECIMEN_*) picks the geometry. A
 * nanoruler world has no cells (the cell calls return 0 rows or -1, its
 * optical volume is empty, isc_world_set_cache_dir keeps nothing) and only
 * ISC_STRUCT_ORIGAMI_SITES dyes; a cell field ISC_STRUCT_MICROTUBULE, _NPC and
 * _LAMIN. ABI 17: a bead world has no cells (as a nanoruler world) and no
 * dyes: only its fiducial beads (isc_fiducials_in_window). ABI 18: a slide
 * world likewise (the layer is the host's; fiducial beads as on any). */
#define ISC_SPECIMEN_CELLFIELD 0
#define ISC_SPECIMEN_NANORULERS 1
#define ISC_SPECIMEN_BEADS 2
#define ISC_SPECIMEN_SLIDE 3
/* ABI 22: the test specimen (engine/structure/testtarget.h): an 18 x 18 mm chrome-on-glass target (params ttPolarity,
 * ttSiteSpacingNm), no cells. Its chrome: as equivalent dyes through isc_density3d_in_window's bit
 * ISC_DENSITY_TT_CHROME, as projected cover through isc_testtarget_coverage; its single-molecule sites are the
 * dyes of ISC_STRUCT_TT_SITES. */
#define ISC_SPECIMEN_TESTTARGET 4
typedef struct IscWorld IscWorld;
ISC_API IscWorld* isc_world_new(uint32_t seed, const IscParams* p);
ISC_API void isc_world_free(IscWorld* w);

/* Upper bound of the dye cache, in dyes (ABI 4; default 2e6). Each cached dye
 * costs ~100-200 bytes with its blink schedule; the blocks one query uses are
 * never evicted, so this bounds what is kept beyond the current window
 * (e.g. the rest of the z column, or where the window was before). Caches
 * only: no answer depends on it. Returns 0, or -1 on bad arguments. */
ISC_API int32_t isc_world_set_dye_cache(IscWorld* w, double maxDyes);

/* ABI 21. A bound on the dyes held while a query runs (default none, i.e.
 * 1e15): once the cache holds more, the blocks the query has finished with are
 * let go (down to the cap above) before it goes on, so a window of more dyes
 * than fit in memory is walked through, not held whole. The next query over
 * that window makes them again. Caches only: no answer depends on it. Returns
 * 0, or -1 on bad arguments. */
ISC_API int32_t isc_world_set_dye_cache_hard(IscWorld* w, double maxDyes);

/* Cells whose footprint circle intersects the window, ISC_CELL_STRIDE doubles
 * each: cx, cy, x, y, packRot, rOuter, height, nucOffX, nucOffY, nucRot,
 * nucLong, nucShort, nucHeight, nucZ (the prototype's cell fields; nuc* are
 * in the cell's local frame). Writes at most `cap`; returns the total (call
 * again with a larger buffer if it exceeds cap), or -1 on bad arguments. */
#define ISC_CELL_STRIDE 14
ISC_API int32_t isc_cells_in_window(IscWorld* w, double x0, double y0, double x1, double y1,
                                    double* out, int32_t cap);

/* ABI 7. The packed cells of one 8x8-chunk block (bx, by) -- the chunks
 * [8 bx, 8 bx + 7] x [8 by, 8 by + 7] -- as ISC_CELL_STRIDE rows (the layout
 * of isc_cells_in_window), in the block's order; packs it if needed. Same
 * cap/return convention, -1 on bad arguments. */
ISC_API int32_t isc_world_pack_block(IscWorld* w, int32_t bx, int32_t by, double* out, int32_t cap);

/* ABI 7. Installs the packed cells of block (bx, by) as another world of the
 * same seed and parameters packed them (rows as isc_world_pack_block writes
 * them; only cx, cy, x, y and packRot are read, each cell's shape is
 * recomputed from its address), so this world does not pack that block.
 * Returns 1 when installed, 0 when the block was cached already (nothing
 * changes), -1 when a row is not a present cell of that block or the rows
 * are out of order (nothing changes). A cache only: every answer stays a
 * pure function of (seed, params, window). */
ISC_API int32_t isc_world_set_block(IscWorld* w, int32_t bx, int32_t by, const double* rows, int32_t n);

/* ABI 8. Keeps this world's packed blocks in dir/packed_blocks.bin (the
 * directory is made if needed): blocks found there -- written by an earlier
 * run of the same seed, parameters and ISC_WORLD_VERSION -- are installed as
 * isc_world_set_block would (validated; a bad row costs a repack, never a
 * wrong cell), blocks packed from now on are added and written every 16
 * blocks, at isc_world_flush_cache and when the world is freed. One file per
 * directory, rewritten whole, at most 4096 blocks (a few MB): a world of
 * another key overwrites it. Five numbers per cell (cx, cy, x, y, packRot),
 * nothing else is stored. NULL or "" turns it off. Returns 0, or -1 when the
 * directory cannot be used (no store then; WASM has none). */
ISC_API int32_t isc_world_set_cache_dir(IscWorld* w, const char* dir);
/* ABI 8. Writes the pending blocks now. 0, -1 without a store or on an I/O error. */
ISC_API int32_t isc_world_flush_cache(IscWorld* w);

/* Fluorescent dyes in the window, ISC_SITE_STRIDE doubles each: x, y, z, id
 * (a per-dye uint32 hash, stable across windows), structure (ISC_STRUCT_*).
 * Same cap/return convention as above. */
#define ISC_SITE_STRIDE 5
ISC_API int32_t isc_sites_in_window(IscWorld* w, double x0, double y0, double x1, double y1,
                                    double zMin, double zMax, double* out, int32_t cap);
/* ABI 19. The dyes of isc_sites_in_window (same order), ISC_DYE_DETAIL_STRIDE
 * doubles each: x, y, z, id, structure, then the binding site x, y, z (world
 * um: where the label's linkage starts -- the microtubule surface, the pore's
 * Nup96 site, the lamina point; a docking strand's is the dye itself) and the
 * mean emission dipole x, y, z (a unit vector; NaN for Free orientation, the
 * docking strands, or an element the world no longer finds; the site NaN then
 * too). ids (nIds of them, the dyes' uint32 ids as doubles): only those dyes
 * (the details cost more than the dyes); nIds 0: every dye. Same cap/return
 * convention. */
#define ISC_DYE_DETAIL_STRIDE 11
ISC_API int32_t isc_dye_details_in_window(IscWorld* w, double x0, double y0, double x1, double y1,
                                          double zMin, double zMax, const double* ids, int32_t nIds,
                                          double* out, int32_t cap);

/* ---- Labels (ABI 10, issue 16; spec/PORT.md 16) ----
 * The structures that carry dyes, one label each: */
#define ISC_STRUCT_MICROTUBULE 0
#define ISC_STRUCT_NPC 1             /* ABI 13: the nuclear pores of a cell field (64 Nup96 sites each) */
#define ISC_STRUCT_LAMIN 2           /* ABI 16: the nuclear lamina of a cell field (points on the envelope, none at a pore) */
#define ISC_STRUCT_ORIGAMI_SITES 3   /* ABI 12 (2 since ABI 13, 3 since ABI 16): the docking strands of a nanoruler world */
#define ISC_STRUCT_TT_SITES 4        /* ABI 22: the test specimen's single-molecule (docking) sites on its chrome */
#define ISC_STRUCT_COUNT 5
/* A label is ISC_LABEL_COUNT doubles at these indices:
 *   DENSITY              fraction of the structure's binding sites labelled (0..1)
 *   FLUORESCENT_FRACTION fraction of those whose dye is fluorescent (0..1; 1 = all)
 *   MODE                 ISC_MODE_DSTORM | _PALM | _DNA_PAINT | _WIDEFIELD
 *   ACTIVATION_RATE      per dark dye per second (DNA-PAINT: the binding rate k_on c)
 *   ON_SEC, OFF_SEC      mean ON / dark time (s)
 *   BLEACH_PROB          per blink (clamped to [0.01, 1]); PHOTON_CV per-blink brightness CV
 *   INITIAL_ON_SEC       dSTORM: ON from t = 0 for Exp(this) first (0 = none)
 *   PRE_STATE            PALM: 1 = a pre state until the first activation
 *   ORIENT_MODE          ISC_ORIENT_FREE | _FIXED | _RANDOM; ORIENT_POLAR_DEG,
 *                        ORIENT_AZIMUTH_DEG (Fixed), WOBBLE_DEG (cone half-angle)
 *   MOTION               0 = Static (SPT: not implemented yet)
 *   OFFTARGET_COUNT      0 (off-target binding: not implemented yet)
 *   BINDER_NM, BINDER_FLEX_NM, LINKER_MIN_NM, LINKER_MAX_NM (ABI 13): the
 *                        label linkage -- the probe reaches BINDER_NM from the
 *                        binding site along the structure's axis (microtubule:
 *                        radially out of the lattice; pore: its corner's
 *                        direction in the ring plane; lamina: a uniform
 *                        random direction), its end lies uniformly in
 *                        a ball of BINDER_FLEX_NM about that, and the dye at the
 *                        end of a linker of length uniform in volume in
 *                        [LINKER_MIN_NM, LINKER_MAX_NM], direction uniform.
 *                        Negative values count as 0 (LINKER_MAX at least
 *                        LINKER_MIN). Not given (n <= 16) or any of the four NaN:
 *                        the structure's built-in numbers (microtubules 12, 0,
 *                        2, 5; pores 0, 0, 2, 5; lamina 0, 0, 0, 0). The docking strands ignore it
 *                        (their own origamiLinkerNm).
 * Schedules: dSTORM = initial ON, then blinks (first after Exp(1/rate), ON
 * Exp(onSec), bleach with BLEACH_PROB or dark Exp(offSec), at most 1000
 * blinks); PALM = the same blinks (with a pre state: a PRE window until the
 * first); DNA-PAINT = blinks as a Poisson process of that rate for ever
 * (persistent sites); WideField = one always-on window per dye. Per-blink
 * brightness log-normal, mean 1, CV PHOTON_CV. */
#define ISC_LABEL_DENSITY 0
#define ISC_LABEL_FLUORESCENT_FRACTION 1
#define ISC_LABEL_MODE 2
#define ISC_LABEL_ACTIVATION_RATE 3
#define ISC_LABEL_ON_SEC 4
#define ISC_LABEL_OFF_SEC 5
#define ISC_LABEL_BLEACH_PROB 6
#define ISC_LABEL_PHOTON_CV 7
#define ISC_LABEL_INITIAL_ON_SEC 8
#define ISC_LABEL_PRE_STATE 9
#define ISC_LABEL_ORIENT_MODE 10
#define ISC_LABEL_ORIENT_POLAR_DEG 11
#define ISC_LABEL_ORIENT_AZIMUTH_DEG 12
#define ISC_LABEL_WOBBLE_DEG 13
#define ISC_LABEL_MOTION 14
#define ISC_LABEL_OFFTARGET_COUNT 15
#define ISC_LABEL_BINDER_NM 16
#define ISC_LABEL_BINDER_FLEX_NM 17
#define ISC_LABEL_LINKER_MIN_NM 18
#define ISC_LABEL_LINKER_MAX_NM 19
#define ISC_LABEL_COUNT 20
#define ISC_MODE_DSTORM 0
#define ISC_MODE_PALM 1
#define ISC_MODE_DNA_PAINT 2
#define ISC_MODE_WIDEFIELD 3
#define ISC_ORIENT_FREE 0
#define ISC_ORIENT_FIXED 1
#define ISC_ORIENT_RANDOM 2
/* Sets structure's label from v[0..n) (n <= ISC_LABEL_COUNT; the indices not
 * given keep the defaults: density 0.7, fraction 1, DNA-PAINT, rate 0.01,
 * ON 0.05, dark 1, bleach 1, CV 0.5, no initial ON, no pre state, Free, 90,
 * 0, 0, Static, 0, the structure's linkage). A change of density, fraction
 * or linkage redraws the dyes (the geometry stays cached), any other change
 * only re-schedules them. Returns 0;
 * -1 on bad arguments (unknown structure or mode, a pre state without PALM,
 * ON <= 0, negative rates); -2 for what is not implemented yet (a motion
 * other than Static, off-target entries). Nothing changes on an error. */
ISC_API int32_t isc_world_set_label(IscWorld* w, int32_t structure, const double* v, int32_t n);

/* ABI 11. Kinetics history: nSeg rows of ISC_KIN_ROW doubles, a segment start
 * tStart (clock seconds; the first 0, then increasing, the last lasting for
 * ever) and, per structure s, ISC_KIN_COUNT kinetics at 1 + s*ISC_KIN_COUNT.
 * The following isc_events_in_window, isc_continuous_in_window and
 * isc_world_prefetch calls schedule each dye with the rates of the segment
 * its clock is in (the same draws: everything before a segment start is what
 * the shorter history gives). One segment = those kinetics from t = 0; a
 * DNA-PAINT bin takes each part between segment starts at its own rates (its
 * part before a change as without it). The rest of the label
 * (mode, pre state, density) is the label's. nSeg = 0: no history (each
 * label's own kinetics, the default). Returns 0; -1 on bad arguments
 * (nothing changes then). */
#define ISC_KIN_ACTIVATION_RATE 0
#define ISC_KIN_ON_SEC 1
#define ISC_KIN_OFF_SEC 2
#define ISC_KIN_BLEACH_PROB 3
#define ISC_KIN_PHOTON_CV 4
#define ISC_KIN_INITIAL_ON_SEC 5
#define ISC_KIN_COUNT 6
#define ISC_KIN_ROW (1 + ISC_KIN_COUNT * ISC_STRUCT_COUNT)
ISC_API int32_t isc_world_set_kinetics_history(IscWorld* w, const double* rows, int32_t nSeg);

/* Blinks overlapping [t0, t1) (tOn < t1 and tOff > t0) of the fluorescent
 * dyes in the window, ISC_EVENT_STRIDE doubles each: x, y, z, tOn, tOff,
 * brightness, id, structure, state (ISC_STATE_BLINK here), aux (0 here).
 * Each dye's blinks are a pure function of its address, so the same dye
 * blinks the same way whenever it is queried. Same cap/return convention. */
#define ISC_EVENT_STRIDE 10
#define ISC_STATE_BLINK 0
#define ISC_STATE_PRE 1
#define ISC_STATE_INITIAL_ON 2
#define ISC_STATE_ALWAYS_ON 3
ISC_API int32_t isc_events_in_window(IscWorld* w, double x0, double y0, double x1, double y1,
                                     double zMin, double zMax, double t0, double t1, double* out, int32_t cap);

/* The continuous emission windows of the dyes in the window that end after
 * tMin, ISC_EVENT_STRIDE doubles each (as isc_events_in_window, brightness 1):
 * a PALM pre state [0, first activation) (ISC_STATE_PRE), the dSTORM initial
 * ON [0, Exp(initialOnSec)) (ISC_STATE_INITIAL_ON), a WideField dye's
 * [0, INFINITY) (ISC_STATE_ALWAYS_ON). aux: a unit-exponential draw per dye
 * (PRE, ALWAYS_ON) the imaging side scales into the dye's own bleach time
 * (photon budget / emission rate). Dye order; nothing for DNA-PAINT. Made on
 * each call (not cached). Same cap/return convention. */
ISC_API int32_t isc_continuous_in_window(IscWorld* w, double x0, double y0, double x1, double y1,
                                         double zMin, double zMax, double tMin, double* out, int32_t cap);

/* Warms the caches for a window (cells, dyes, blink schedules, and the
 * DNA-PAINT sites' blinks around [t0, t1)) for at most about budgetMs, so a
 * later isc_events_in_window there is fast: e.g. a margin around the current
 * window and the whole z column, in the idle time before the next frame
 * (ABI 4). Changes no answer. Returns 1 when the whole window is cached (a
 * repeat over a window already done returns at once), 0 if the budget ran
 * out first, -1 on bad arguments. */
ISC_API int32_t isc_world_prefetch(IscWorld* w, double x0, double y0, double x1, double y1, double zMin,
                                   double zMax, double t0, double t1, double budgetMs);

/* ABI 14. The clock map (spec/ALGORITHM.md "Exact light history"): each dye's
 * kinetic clock read at its own place, for the map queries below (the ABI 11
 * history stays for isc_events_in_window and the others). The core knows no
 * light: the host gives, per structure, how a dye's clock depends on where it
 * is (mode ISC_CLOCK_*):
 *   GLOBAL      every dye on the sample's time T, the kinetics history in T;
 *   DOSE        a dye's clock is its dose (dSTORM, WideField, the initial ON:
 *               every rate is linear in the excitation): total(x) at tOpen,
 *               then rate(x) per second; epoch e >= 1 of the kinetics starts
 *               at the dye's dose bound[e - 1](x);
 *   ACTIVATION  PALM: a dye activates when its hazard (the steps' increments
 *               from 0 to tOpen, then rate(x) per second) reaches its draw,
 *               then blinks in T with the kinetics history in T (whose
 *               activation rates are not used).
 * A DNA-PAINT label reads its clock as GLOBAL (binding needs no light), as
 * does any label but PALM under ACTIVATION. One flat buffer of n doubles:
 *   ISC_CLOCK_MAP_FORMAT, nGrids, nDepths, then
 *   per grid:  x0, y0, h, nx, ny, then nx * ny values (node (i, j) at
 *              (x0 + i h, y0 + j h) is value j nx + i);
 *   per depth: z0, dz, m, then m values (at z0 + k dz, um above the
 *              coverslip; linear between, the end values beyond; m = 0: 1);
 *   per structure s = 0 .. ISC_STRUCT_COUNT - 1: mode, nEpochs, then nEpochs
 *              rows of tStart (T: 0, then increasing) and ISC_KIN_COUNT
 *              kinetics; nBounds (DOSE with epochs: nEpochs - 1, else 0) and
 *              the bound fields; the total field and totalC; the rate field
 *              and rateC; tOpen; nSteps (ACTIVATION only) and per step t0, t1,
 *              c and its field (contiguous from 0 to tOpen); the bleachTotal
 *              and bleachRate fields (format 2): the photon-budget bleach of
 *              the structure's budgeted continuous state (a WideField dye's
 *              always-on window, a PALM pre state) as a hazard, bleachTotal(x)
 *              by tOpen, then bleachRate(x) per second; such a window ends
 *              where it reaches the window's aux (its unit-exponential draw),
 *              at tOpen + (aux - bleachTotal) / bleachRate (at a rate <= 0:
 *              never if aux > bleachTotal, else by tOpen). Both empty (0
 *              terms): no bleach.
 * A field is nTerms, then ISC_CLOCK_TERM doubles per term: grid (-1: 1),
 * depth (-1: 1), ox, oy, zp, sx, sy, scale. Its value at (x, y, z) is its
 * constant (totalC, rateC, a step's c; 0 for a bound) plus, term by term in
 * order, scale x grid(x - ox - (z - zp) sx, y - oy - (z - zp) sy) x depth(z);
 * a grid is bilinear between its nodes, the nodes outside it counting as 0 (it
 * falls to 0 over one cell beyond its outer nodes). Returns 0; -1 on bad
 * input (nothing changes then). n = 0 removes the map (the map queries are
 * then the ABI 11 ones). A uniform map answers as the ABI 11 queries, bit for
 * bit and in order: DOSE without terms, totalC 0, rateC 1, tOpen 0; ACTIVATION
 * without steps, rateC the activation rate, tOpen 0; GLOBAL with the history. */
#define ISC_CLOCK_MAP_FORMAT 2
#define ISC_CLOCK_GLOBAL 0
#define ISC_CLOCK_DOSE 1
#define ISC_CLOCK_ACTIVATION 2
#define ISC_CLOCK_TERM 8
ISC_API int32_t isc_world_set_clock_map(IscWorld* w, const double* v, int32_t n);

/* ABI 14. Blinks overlapping [t0, t1) of the sample's time T of the dyes in
 * the window, each dye on its own clock (the clock map), times in T; rows as
 * isc_events_in_window. A dye at a dose rate 0 now is frozen and emits
 * nothing. Order: by block, then (tOn, the blink's time on the dye's own
 * clock, dye, blink) -- isc_events_in_window's order under a uniform map.
 * Without a map: isc_events_in_window. Same cap/return convention. */
ISC_API int32_t isc_events_in_map(IscWorld* w, double x0, double y0, double x1, double y1, double zMin, double zMax,
                                  double t0, double t1, double* out, int32_t cap);

/* ABI 14. The continuous windows ending after tMin (T) of the dyes in the
 * window, each on its own clock, times in T, ISC_MAP_WINDOW_STRIDE doubles
 * each: the ISC_EVENT_STRIDE of isc_continuous_in_window, then the dye's clock
 * and rate (DOSE: its dose at tOpen and per second after; ACTIVATION: its
 * activation time and 1; GLOBAL: tOpen and 1). A frozen dye's window that
 * holds its dose lasts from -INFINITY to INFINITY; its other windows are
 * left out. A budgeted window ends at its bleach when that is earlier (the
 * map's bleach fields). Dye order per block. Cached per block on the dyes'
 * own clocks, and with a bleach the windows' ends in T per map: a query then
 * costs the windows still open. Same cap/return convention. */
#define ISC_MAP_WINDOW_STRIDE 12
ISC_API int32_t isc_continuous_in_map(IscWorld* w, double x0, double y0, double x1, double y1, double zMin,
                                      double zMax, double tMin, double* out, int32_t cap);
/* ABI 20. isc_continuous_in_map for the structures in structMask (bit s, ISC_STRUCT_*) only: the same windows, in
 * the same order, as isc_continuous_in_map's rows of those structures; the other structures' dye blocks are skipped
 * whole (a host that renders one structure dye by dye beside others mean-field fetches only its windows). -1 = all. */
ISC_API int32_t isc_continuous_in_map_masked(IscWorld* w, double x0, double y0, double x1, double y1, double zMin,
                                             double zMax, double tMin, int32_t structMask, double* out, int32_t cap);

/* ABI 14. isc_world_prefetch for the map queries over [t0, t1) of T. */
ISC_API int32_t isc_world_prefetch_map(IscWorld* w, double x0, double y0, double x1, double y1, double zMin,
                                       double zMax, double t0, double t1, double budgetMs);

/* ---- Per-cell geometry (viewer), cell-local frame (before packRot) ----
 * The cell is addressed by its home chunk (cx, cy); all return -1 if that
 * chunk holds no cell. */
/* Footprint outline: n points as x, y pairs. Returns n. */
ISC_API int32_t isc_cell_outline(IscWorld* w, int32_t cx, int32_t cy, double* out, int32_t capPts);
/* Smoothed cytoplasm mesh: (rings+1) x n vertices as x, y, h triples, index
 * k*n + i; dims[0] = rings, dims[1] = n. Returns the vertex count. */
ISC_API int32_t isc_cell_mesh(IscWorld* w, int32_t cx, int32_t cy, int32_t dims[2], double* out, int32_t capVerts);
/* Microtubule centrelines: all points as x, y, z triples (up to capPts) and
 * the point count of each microtubule in lens (up to capMts). *totalPts
 * receives the total point count. Returns the microtubule count. */
ISC_API int32_t isc_cell_microtubules(IscWorld* w, int32_t cx, int32_t cy, double* xyz, int32_t capPts,
                                      int32_t* lens, int32_t capMts, int32_t* totalPts);
/* Nucleus surface (ABI 9): `slices` horizontal sections of `pts` points each,
 * bottom to top (zeta = -cos(pi i / (slices - 1)): both poles included), as
 * x, y, z triples, index k*pts + i (up to capPts points). Returns
 * slices*pts. */
/* Nuclear pores (ABI 13): the pores of the cell of chunk (cx, cy) in candidate
 * order, ISC_NPC_STRIDE doubles each, cell-local: centre x, y, z (on the
 * membrane), the outward unit normal (the pore axis) and e1 (the ring plane's
 * direction of corner 0; e2 = n x e1). Up to cap pores; returns the pore
 * count (0 with npcDensity 0), or -1 if the chunk holds no cell. */
#define ISC_NPC_STRIDE 9
ISC_API int32_t isc_cell_npcs(IscWorld* w, int32_t cx, int32_t cy, double* out, int32_t cap);
/* Nuclear lamina (ABI 16): the lamina points of the cell of chunk (cx, cy) in
 * candidate order, ISC_LAMIN_STRIDE doubles each, cell-local: x, y, z (on the
 * membrane) and the outward unit normal. Up to cap points; returns the point
 * count (0 with laminDensity 0), or -1 if the chunk holds no cell. */
#define ISC_LAMIN_STRIDE 6
ISC_API int32_t isc_cell_lamin(IscWorld* w, int32_t cx, int32_t cy, double* out, int32_t cap);
/* The nucleus surface for drawing (ABI 9): rings of pts points, bottom to top,
 * cell-local xyz: slices horizontal sections (zeta = -cos(pi i / (slices - 1)))
 * and, for a widened half (a flat base or top), its cap as 4 more rings from
 * the cap's centre outward, so the rings close the surface at both ends (a
 * point at each end). Up to capPts points; returns the point count (a multiple
 * of pts: slices, slices + 4 or slices + 8 rings), or -1. */
ISC_API int32_t isc_cell_nucleus_rings(IscWorld* w, int32_t cx, int32_t cy, int32_t slices, int32_t pts,
                                       double* out, int32_t capPts);

/* Fluorescent-dye counts (every structure) on an nx x ny grid over the window
 * (row-major, row = y), written to out[nx*ny]. Returns the total count, or -1
 * on bad arguments. */
ISC_API int32_t isc_density_in_window(IscWorld* w, double x0, double y0, double x1, double y1,
                                      double zMin, double zMax, int32_t nx, int32_t ny, float* out);

/* Fluorescent-dye counts on an nx x ny x nz grid (ABI 5), written to
 * out[(k*ny + iy)*nx + ix]; plane k spans [zMin + k*(zMax-zMin)/nz, ...),
 * x/y binned as isc_density_in_window. structureMask selects whose dyes count
 * (ABI 10: bit s = ISC_STRUCT_s; 0 counts none; was a population mask). The
 * core bins its cached dyes straight into the voxels, so nothing crosses the
 * ABI per dye. zMin/zMax may be infinite only with nz = 1. Returns the total
 * count, or -1 on bad arguments. */
ISC_API int32_t isc_density3d_in_window(IscWorld* w, double x0, double y0, double x1, double y1,
                                        double zMin, double zMax, int32_t nx, int32_t ny, int32_t nz,
                                        int32_t structureMask, float* out);
/* ABI 22: in structureMask, the test specimen's chrome as equivalent dyes (10^4 per um^2 of chrome surface, x a
 * gradation's level), analytic (no dye records; 0 on another specimen). */
#define ISC_DENSITY_TT_CHROME (1 << 30)

/* The test specimen's chrome on an nx x ny x nz grid (ABI 22), ADDED to out[(k*ny + iy)*nx + ix] (as
 * isc_density3d_in_window's planes). mode ISC_TT_COVER_FLUOR: equivalent dyes (as ISC_DENSITY_TT_CHROME);
 * ISC_TT_COVER_BF: the chrome's projected area per voxel as a fraction of the pixel (x a gradation's level; a 3D
 * item at the heights it covers). zMin/zMax may be infinite only with nz = 1. Returns the sum added (0 on a world
 * of another specimen), or -1 on bad arguments. */
/* A named place of the test specimen (ABI 22; world um, the world origin = the centre of USAF group 7): "usaf7",
 * "testzone", "spheres", "gratings", "stairs", "gradation", "rings", "flat", "points", "wedge", "nanostar", "grid100",
 * "grid50", "grid10", "star", "circles", "ronchi", "slide" (the slide's centre). Writes xy[2]; 0, or -1 if unknown. */
ISC_API int32_t isc_testtarget_place(const char* name, double* xy);
#define ISC_TT_COVER_FLUOR 0
#define ISC_TT_COVER_BF 1
ISC_API double isc_testtarget_coverage(IscWorld* w, double x0, double y0, double x1, double y1, double zMin,
                                       double zMax, int32_t nx, int32_t ny, int32_t nz, int32_t mode, float* out);

/* Optical volume (ABI 6, BrightField): the volume fractions of cytoplasm
 * (cell body minus nucleus), nucleus and microtubules (12.5 nm tubes) in
 * each voxel of an nx x ny x nz grid over the window, written channel-major
 * to out[3*nx*ny*nz]: out[((ch*nz + k)*ny + iy)*nx + ix], ch = 0 cytoplasm,
 * 1 nucleus, 2 microtubule. Pure geometry (no refractive indices). Each
 * voxel column is sampled at sub x sub points (1..16) across its footprint;
 * z overlaps are exact. zMin/zMax must be finite. Returns the number of
 * cells that reach the window, or -1 on bad arguments. */
#define ISC_OPT_CYTOPLASM 0
#define ISC_OPT_NUCLEUS 1
#define ISC_OPT_MICROTUBULE 2
ISC_API int32_t isc_optical_volume_in_window(IscWorld* w, double x0, double y0, double x1, double y1,
                                             double zMin, double zMax, int32_t nx, int32_t ny, int32_t nz,
                                             int32_t sub, float* out);

/* ---- DNA origami (ABI 12; a nanoruler world, specimen 1) ----
 * Molecules whose reach meets the window, ISC_ORIGAMI_STRIDE doubles each:
 * tx, ty, i (the molecule's address: 2 um tile, index), design (index into
 * data/origami/designs.json), x, y (um, the end-to-end chord's midpoint), yaw,
 * roll (rad), end angle (rad, the bend's tangent turn end to end), fold (1
 * when the curvature folds a cross-section over). Order: tile x, tile y,
 * index. Same cap/return convention; 0 rows in a cell field. */
#define ISC_ORIGAMI_STRIDE 10
ISC_API int32_t isc_origami_in_window(IscWorld* w, double x0, double y0, double x1, double y1, double* out,
                                      int32_t cap);
/* The bent top-view outline of molecule (tx, ty, i), world um, as x, y pairs:
 * 2 (nPerSide + max(2, nPerSide / 4)) points (nPerSide >= 2). Returns the
 * point count, -1 when there is no such molecule (or a cell field). */
ISC_API int32_t isc_origami_outline(IscWorld* w, int32_t tx, int32_t ty, int32_t i, int32_t nPerSide, double* out,
                                    int32_t capPts);
/* Every designed docking strand of molecule (tx, ty, i) (strands per spot
 * applied), ISC_ORIGAMI_SITE_STRIDE doubles each: spot k, ring position n,
 * x, y, z (world um), the straight-frame x, y, h and the bent X, Y (nm,
 * molecule frame), fluorescent (1 when the label's incorporation and
 * fluorescent-fraction draws keep it: the dyes isc_sites_in_window gives).
 * Same cap/return convention, -1 when there is no such molecule. */
#define ISC_ORIGAMI_SITE_STRIDE 11
ISC_API int32_t isc_origami_sites(IscWorld* w, int32_t tx, int32_t ty, int32_t i, double* out, int32_t cap);
/* ---- Fiducial beads (ABI 15; every specimen, params fid*) ----
 * Beads whose centre lies in the window, ISC_FIDUCIAL_STRIDE doubles each: tx,
 * ty, i (the bead's address: 2 um tile, candidate index; ABI 17: the beads of
 * a clump share their candidate's), x, y, z (um, the centre; z above the
 * coverslip), d (diameter, nm). Order: tile x, tile y, index, the clump's
 * beads in their order. Same cap/return convention; 0 rows at fidDensity 0. */
#define ISC_FIDUCIAL_STRIDE 7
ISC_API int32_t isc_fiducials_in_window(IscWorld* w, double x0, double y0, double x1, double y1, double* out,
                                        int32_t cap);
/* The designs (data/origami/designs.json): their count, and the id of design
 * i (NULL out of range). */
ISC_API int32_t isc_origami_design_count(void);
ISC_API const char* isc_origami_design_id(int32_t i);
/* Heights of a nanoruler world of params p (normalised as the world does),
 * um above the coverslip: out[0] the docking strands' in 2D (attach + D/2,
 * where one focuses), out[1] the highest a dye can sit (attach + D + linker).
 * Returns 0, -1 on bad arguments. */
ISC_API int32_t isc_origami_heights(const IscParams* p, double out[2]);

#ifdef __cplusplus
}
#endif

#endif /* INSILISCOPE_H */
