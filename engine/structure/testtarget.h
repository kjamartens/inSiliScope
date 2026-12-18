// The test specimen (specimen 4, data/specimens.json `TestTarget`): an 18 x 18 mm chrome-on-glass target after the
// Thorlabs R1L1S1P (positive) / R1L1S1N (negative) -- grids, USAF 1951 groups 2-7, a sector star, concentric circles,
// Ronchi rulings -- with a test zone of sub-micron targets (hollow spheres, line gratings, Argo-SIM v2 crossing stairs,
// a 2 x 16 intensity gradation and a 3D ring matrix (argolight2024), a flat field, a point grid, a wedge and a
// nanoscale sector star), every pattern labelled in a stroke font. spec/ALGORITHM.md "Test specimen".
//
// The geometry is analytic: flat convex polygons (the chrome layer at TT_LAYER_Z and flat rings at their heights) and
// 3D surfaces (sphere shells, tubes, a tilted plane). Nothing is random: the target is the same in every world.
// Queries rasterize it exactly (polygon x cell areas) on any grid:
//   TT_COVER_FLUOR  equivalent dyes per voxel (TT_DYES_PER_UM2 per um^2 of chrome surface, x the gradation level);
//                   the engine's mean-field scene renders them (isc_density3d_in_window bit ISC_DENSITY_TT_CHROME)
//   TT_COVER_BF     the chrome's projected (xy) area per voxel as a fraction of the cell, x the level (BrightField)
// The negative (polarity 1) inverts the chrome layer within the slide; the test zone's 3D items stay chrome.
// BSD-3-Clause.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace isc::structure {

constexpr int TT_COVER_FLUOR = 0;
constexpr int TT_COVER_BF = 1;
// Equivalent dyes per um^2 of chrome surface (the unit of TT_COVER_FLUOR; the engine scales its photons per dye).
constexpr double TT_DYES_PER_UM2 = 1e4;
// The 3D surfaces' (spheres, tubes, pillars) sample spacing, um: fixed, not the query's cells, so every query sees the
// same points (a coarse height histogram with points a cell apart missed tiles a sphere's ring only clipped, and the
// mean field then skipped them: arcs missing from a 10 um sphere, 2026-11-30).
constexpr double TT_SAMPLE_UM = 0.01;
// The chrome layer's height (um; 100 nm of chrome on the glass at z = 0: its middle).
constexpr double TT_LAYER_Z = 0.05;
// The slide, 18 x 18 mm, in world um (the world origin is the centre of USAF group 7).
struct TtRect { double x0, y0, x1, y1; };

// A convex polygon (counter-clockwise in x-right / y-down... any orientation: normalized at build) at height z.
struct TtPoly {
   double x[8], y[8];
   int n = 0;
   double z = TT_LAYER_Z;
   float level = 1.0f;
   bool layer = true;   // part of the chrome layer (the polarity inverts it)
   double bx0 = 0, by0 = 0, bx1 = 0, by1 = 0;
};

enum TtSurfKind { TT_SPHERE = 0, TT_TUBE_X = 1, TT_PILLAR = 2, TT_WEDGE = 3, TT_RING = 4 };
// TT_SPHERE: centre (cx, cy, cz), radius r. TT_TUBE_X: a hollow tube along x, axis (cy, cz), x in [x0, x1], radius r.
// TT_PILLAR: a hollow vertical tube, axis (cx, cy), z in [z0, z1], radius r. TT_WEDGE: the plane z = z0 + (x - x0)
// (z1 - z0) / (x1 - x0) over [x0, x1] x [y0, y1]. TT_RING: a flat chrome ring at height cz, centre (cx, cy), radius r
// (its centre line), width w (the 3D ring matrix: a surface, not polygons, so it repeats cheaply; 2026-11-30).
struct TtSurf {
   int kind = TT_SPHERE;
   double cx = 0, cy = 0, cz = 0, r = 0;
   double x0 = 0, x1 = 0, y0 = 0, y1 = 0, z0 = 0, z1 = 0, w = 0;
   float level = 1.0f;
   double bx0 = 0, by0 = 0, bx1 = 0, by1 = 0, bz0 = 0, bz1 = 0;
};

// A label as placed (tests, drawing): its text, the anchor (world um), cap height, alignment (-1 left, 0 centre,
// 1 right).
struct TtLabel {
   std::string text;
   double x = 0, y = 0, h = 0;
   int align = 0;
};

class TestTarget {
public:
   explicit TestTarget(bool negative);
   bool Negative() const { return negative_; }
   // Adds the target's mode (TT_COVER_*) on an nx x ny x nz grid over [x0,x1) x [y0,y1) x [zMin,zMax), out[(k ny +
   // iy) nx + ix] (nz 1: every height, zMin/zMax may be infinite). Returns the sum added.
   double Coverage(double x0, double y0, double x1, double y1, double zMin, double zMax, int nx, int ny, int nz,
                   int mode, float* out) const;
   // The single-molecule sites (docking strands) over [x0,x1) x [y0,y1): a lattice of spacing a (um) on the chrome
   // layer (each node jittered by a quarter of a), sites along the centre line of every feature thinner than a, and
   // on the 3D surfaces at spacing a. xyz (um) appended, 3 per site, with their ids (stable across windows).
   void Sites(double x0, double y0, double x1, double y1, double a, std::vector<double>& xyz,
              std::vector<uint32_t>& ids) const;
   const std::vector<TtPoly>& Polys() const { return polys_; }
   const std::vector<TtSurf>& Surfs() const { return surfs_; }
   const std::vector<TtLabel>& Labels() const { return labels_; }
   static TtRect Slide();
   // Named places (world um): "usaf7", "testzone", "spheres", "gratings", "stairs", "gradation", "rings", "flat",
   // "points", "wedge", "nanostar", "grid100", "grid50", "grid10", "star", "circles", "ronchi". False if unknown.
   static bool Place(const char* name, double& x, double& y);

private:
   bool negative_;
   std::vector<TtPoly> polys_;
   std::vector<TtSurf> surfs_;
   std::vector<TtLabel> labels_;
   // Bucket index of the polygons (TT_BUCKET_UM squares over the slide and its margin).
   long nbx_ = 0, nby_ = 0;
   double ix0_ = 0, iy0_ = 0;
   std::vector<std::vector<uint32_t>> buckets_;
   void Index();
   void Candidates(double x0, double y0, double x1, double y1, std::vector<uint32_t>& out) const;
};

// The two targets (positive, negative), built once.
const TestTarget& TestTargetFor(bool negative);

// The stroke font (cap height 6 units, advance 5.5): the polylines of a character (x, y pairs, y down; -1e9 ends a
// polyline). Unknown characters: none.
const std::vector<double>& TtGlyph(char c);

} // namespace isc::structure
