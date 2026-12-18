// The test specimen (testtarget.h). BSD-3-Clause.
#include "structure/testtarget.h"

#include "base/jsmath.h"
#include "base/rng.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <mutex>

namespace isc::structure {

namespace {
using jsm::PI;

constexpr double TT_BUCKET_UM = 50.0;
constexpr double TT_SLIDE_MM = 18.0;
// Chrome wall thickness seen edge-on (a hollow pillar's projected ring), um.
constexpr double TT_WALL_UM = 0.005;
constexpr uint32_t TT_SITE_SALT = 0x54544731u;   // 'TTG1'

// ---- the stroke font: cap height 6, y down, ';' between polylines ----
struct GlyphDef { char c; const char* s; };
const GlyphDef kGlyphs[] = {
   { 'A', "0,6 2,0 4,6;0.7,4 3.3,4" },
   { 'B', "0,3 0,0 3,0 4,0.8 4,2.2 3,3 0,3 0,6 3,6 4,5.2 4,3.8 3,3" },
   { 'C', "4,1 3,0 1,0 0,1 0,5 1,6 3,6 4,5" },
   { 'D', "0,0 0,6 2.5,6 4,4.5 4,1.5 2.5,0 0,0" },
   { 'E', "4,0 0,0 0,6 4,6;0,3 3,3" },
   { 'F', "4,0 0,0 0,6;0,3 3,3" },
   { 'G', "4,1 3,0 1,0 0,1 0,5 1,6 3,6 4,5 4,3.5 2.5,3.5" },
   { 'H', "0,0 0,6;4,0 4,6;0,3 4,3" },
   { 'I', "1,0 3,0;2,0 2,6;1,6 3,6" },
   { 'J', "4,0 4,5 3,6 1,6 0,5" },
   { 'K', "0,0 0,6;4,0 0,4;1.4,2.6 4,6" },
   { 'L', "0,0 0,6 4,6" },
   { 'M', "0,6 0,0 2,3.5 4,0 4,6" },
   { 'N', "0,6 0,0 4,6 4,0" },
   { 'O', "1,0 3,0 4,1 4,5 3,6 1,6 0,5 0,1 1,0" },
   { 'P', "0,6 0,0 3,0 4,1 4,2 3,3 0,3" },
   { 'Q', "1,0 3,0 4,1 4,5 3,6 1,6 0,5 0,1 1,0;2.5,4.5 4,6" },
   { 'R', "0,6 0,0 3,0 4,1 4,2 3,3 0,3;2,3 4,6" },
   { 'S', "4,1 3,0 1,0 0,1 0,2 1,3 3,3 4,4 4,5 3,6 1,6 0,5" },
   { 'T', "0,0 4,0;2,0 2,6" },
   { 'U', "0,0 0,5 1,6 3,6 4,5 4,0" },
   { 'V', "0,0 2,6 4,0" },
   { 'W', "0,0 1,6 2,3 3,6 4,0" },
   { 'X', "0,0 4,6;4,0 0,6" },
   { 'Y', "0,0 2,3 4,0;2,3 2,6" },
   { 'Z', "0,0 4,0 0,6 4,6" },
   { '0', "1,0 3,0 4,1 4,5 3,6 1,6 0,5 0,1 1,0;3.6,1 0.4,5" },
   { '1', "1,1 2,0 2,6;1,6 3,6" },
   { '2', "0,1 1,0 3,0 4,1 4,2 0,6 4,6" },
   { '3', "0,1 1,0 3,0 4,1 4,2 3,3 1.5,3;3,3 4,4 4,5 3,6 1,6 0,5" },
   { '4', "3,6 3,0 0,4 4,4" },
   { '5', "4,0 0,0 0,3 3,3 4,4 4,5 3,6 1,6 0,5" },
   { '6', "4,1 3,0 1,0 0,1 0,5 1,6 3,6 4,5 4,4 3,3 0,3" },
   { '7', "0,0 4,0 1.5,6" },
   { '8', "1,3 0,2 0,1 1,0 3,0 4,1 4,2 3,3 1,3 0,4 0,5 1,6 3,6 4,5 4,4 3,3" },
   { '9', "0,5 1,6 3,6 4,5 4,1 3,0 1,0 0,1 0,2 1,3 4,3" },
   { '.', "1.7,5.6 2.3,5.6 2.3,6 1.7,6 1.7,5.6" },
   { ',', "2,5.4 1.4,7" },
   { '-', "1,3 3,3" },
   { '/', "0,6 4,0" },
   { '(', "3,0 2,1 1.6,3 2,5 3,6" },
   { ')', "1,0 2,1 2.4,3 2,5 1,6" },
   // lower case (units): n m l p r x, and u for the micro sign
   { 'n', "0,2 0,6;0,3 1,2 3,2 4,3 4,6" },
   { 'm', "0,2 0,6;0,3 0.6,2 1.4,2 2,3 2,6;2,3 2.6,2 3.4,2 4,3 4,6" },
   { 'l', "2,0 2,6" },
   { 'p', "0,2 0,8;0,3 1,2 3,2 4,3 4,5 3,6 1,6 0,5" },
   { 'r', "0,2 0,6;0,3.2 1.2,2 3,2 4,2.8" },
   { 'x', "0.6,2.4 3.4,6;3.4,2.4 0.6,6" },
   { 'u', "0.5,2 0.5,8;0.5,5 1.5,6 3,6 3.5,5;3.5,2 3.5,6" },
};

std::vector<double> ParseGlyph(const char* s)
{
   std::vector<double> out;
   const char* p = s;
   while (*p) {
      if (*p == ';') {
         out.push_back(-1e9);
         out.push_back(-1e9);
         ++p;
         continue;
      }
      if (*p == ' ') {
         ++p;
         continue;
      }
      char* e = nullptr;
      const double x = std::strtod(p, &e);
      p = e + 1;   // ','
      const double y = std::strtod(p, &e);
      p = e;
      out.push_back(x);
      out.push_back(y);
   }
   out.push_back(-1e9);
   out.push_back(-1e9);
   return out;
}

struct GlyphTable {
   std::vector<double> g[128];
   GlyphTable()
   {
      for (const GlyphDef& d : kGlyphs) g[(unsigned char)d.c] = ParseGlyph(d.s);
   }
};

const GlyphTable& Glyphs()
{
   static const GlyphTable t;
   return t;
}

double SignedArea(const double* x, const double* y, int n)
{
   double a = 0;
   for (int i = 0; i < n; i++) {
      const int j = (i + 1) % n;
      a += x[i] * y[j] - x[j] * y[i];
   }
   return a / 2;
}

// The area of convex polygon (x, y, n; counter-clockwise in its own frame: positive signed area) inside the box.
double ClipArea(const TtPoly& p, double bx0, double by0, double bx1, double by1)
{
   double ax[16], ay[16], cx[16], cy[16];
   int n = p.n;
   for (int i = 0; i < n; i++) {
      ax[i] = p.x[i];
      ay[i] = p.y[i];
   }
   // Clip against x >= bx0, x <= bx1, y >= by0, y <= by1.
   for (int side = 0; side < 4 && n > 0; side++) {
      int m = 0;
      for (int i = 0; i < n; i++) {
         const int j = (i + 1) % n;
         double vi, vj;
         switch (side) {
         case 0: vi = ax[i] - bx0; vj = ax[j] - bx0; break;
         case 1: vi = bx1 - ax[i]; vj = bx1 - ax[j]; break;
         case 2: vi = ay[i] - by0; vj = ay[j] - by0; break;
         default: vi = by1 - ay[i]; vj = by1 - ay[j]; break;
         }
         if (vi >= 0) {
            cx[m] = ax[i];
            cy[m] = ay[i];
            m++;
         }
         if ((vi >= 0) != (vj >= 0)) {
            const double t = vi / (vi - vj);
            cx[m] = ax[i] + t * (ax[j] - ax[i]);
            cy[m] = ay[i] + t * (ay[j] - ay[i]);
            m++;
         }
      }
      n = m;
      for (int i = 0; i < n; i++) {
         ax[i] = cx[i];
         ay[i] = cy[i];
      }
   }
   if (n < 3) return 0.0;
   return std::fabs(SignedArea(ax, ay, n));
}

bool Inside(const TtPoly& p, double x, double y)
{
   for (int i = 0; i < p.n; i++) {
      const int j = (i + 1) % p.n;
      if ((p.x[j] - p.x[i]) * (y - p.y[i]) - (p.y[j] - p.y[i]) * (x - p.x[i]) < 0) return false;
   }
   return true;
}

double Overlap(double a0, double a1, double b0, double b1)
{
   return std::max(0.0, std::min(a1, b1) - std::max(a0, b0));
}

// ---- the builder (slide um: x right, y down from the slide's top-left corner; shifted to world um at the end) ----
struct Builder {
   std::vector<TtPoly> polys;
   std::vector<TtSurf> surfs;
   std::vector<TtLabel> labels;

   void Poly(const double* x, const double* y, int n, double z = TT_LAYER_Z, float level = 1.0f, bool layer = true)
   {
      TtPoly p;
      p.n = n;
      for (int i = 0; i < n; i++) {
         p.x[i] = x[i];
         p.y[i] = y[i];
      }
      if (SignedArea(p.x, p.y, n) < 0) {
         std::reverse(p.x, p.x + n);
         std::reverse(p.y, p.y + n);
      }
      p.z = z;
      p.level = level;
      p.layer = layer;
      polys.push_back(p);
   }
   void Rect(double x0, double y0, double x1, double y1, float level = 1.0f)
   {
      const double x[4] = { x0, x1, x1, x0 }, y[4] = { y0, y0, y1, y1 };
      Poly(x, y, 4, TT_LAYER_Z, level);
   }
   void Seg(double xa, double ya, double xb, double yb, double w, double z = TT_LAYER_Z, bool layer = true)
   {
      const double L = jsm::hypot(xb - xa, yb - ya);
      if (!(L > 0)) return;
      const double nx = -(yb - ya) / L * w / 2, ny = (xb - xa) / L * w / 2;
      const double x[4] = { xa + nx, xb + nx, xb - nx, xa - nx }, y[4] = { ya + ny, yb + ny, yb - ny, ya - ny };
      Poly(x, y, 4, z, 1.0f, layer);
   }
   void Disc(double cx, double cy, double r, double z = TT_LAYER_Z, bool layer = true)
   {
      double x[8], y[8];
      for (int i = 0; i < 8; i++) {
         const double a = (i + 0.5) * PI / 4;
         // (the octagon of the disc's area)
         const double R = r * 1.0547;   // sqrt(pi / (2 sqrt 2))
         x[i] = cx + R * jsm::cos(a);
         y[i] = cy + R * jsm::sin(a);
      }
      Poly(x, y, 8, z, 1.0f, layer);
   }
   void Ring(double cx, double cy, double r, double w, double z = TT_LAYER_Z, bool layer = true, int n = 0)
   {
      if (n <= 0) {
         // The chord's sagitta under 20 nm (and at least 24 segments).
         const double tol = std::min(0.02, w / 4);
         n = std::max(24, (int)std::ceil(PI / (jsm::PI / 2 - jsm::asin(std::max(-1.0, 1 - tol / (r + w / 2))))));
      }
      const double ri = std::max(0.0, r - w / 2), ro = r + w / 2;
      for (int i = 0; i < n; i++) {
         const double a0 = 2 * PI * i / n, a1 = 2 * PI * (i + 1) / n;
         const double c0 = jsm::cos(a0), s0 = jsm::sin(a0), c1 = jsm::cos(a1), s1 = jsm::sin(a1);
         const double x[4] = { cx + ri * c0, cx + ro * c0, cx + ro * c1, cx + ri * c1 };
         const double y[4] = { cy + ri * s0, cy + ro * s0, cy + ro * s1, cy + ri * s1 };
         Poly(x, y, 4, z, 1.0f, layer);
      }
   }
   void Wedge(double cx, double cy, double r0, double r1, double a0, double a1)
   {
      const double c0 = jsm::cos(a0), s0 = jsm::sin(a0), c1 = jsm::cos(a1), s1 = jsm::sin(a1);
      const double x[4] = { cx + r0 * c0, cx + r1 * c0, cx + r1 * c1, cx + r0 * c1 };
      const double y[4] = { cy + r0 * s0, cy + r1 * s0, cy + r1 * s1, cy + r0 * s1 };
      Poly(x, y, 4);
   }
   // Text with its cap height h centred at y; x the left, centre or right per align (-1, 0, 1).
   void Text(const std::string& s, double x, double y, double h, int align = 0)
   {
      const double u = h / 6, adv = 5.5 * u, sw = 0.85 * u;
      const double width = s.empty() ? 0 : (s.size() * 5.5 - 1.5) * u;
      double x0 = align < 0 ? x : align > 0 ? x - width : x - width / 2;
      TtLabel l;
      l.text = s;
      l.x = x;
      l.y = y;
      l.h = h;
      l.align = align;
      labels.push_back(l);
      for (char c : s) {
         const std::vector<double>& g = TtGlyph(c);
         double px = 0, py = 0;
         bool have = false;
         for (size_t i = 0; i + 1 < g.size(); i += 2) {
            if (g[i] < -1e8) {
               have = false;
               continue;
            }
            const double qx = x0 + g[i] * u, qy = y + (g[i + 1] - 3) * u;
            if (have) Seg(px, py, qx, qy, sw);
            Disc(qx, qy, sw / 2);
            px = qx;
            py = qy;
            have = true;
         }
         x0 += adv;
      }
   }
   void Frame(double x0, double y0, double x1, double y1, double w)
   {
      Rect(x0, y0, x1, y0 + w);
      Rect(x0, y1 - w, x1, y1);
      Rect(x0, y0 + w, x0 + w, y1 - w);
      Rect(x1 - w, y0 + w, x1, y1 - w);
   }
   void Sphere(double cx, double cy, double cz, double r)
   {
      TtSurf s;
      s.kind = TT_SPHERE;
      s.cx = cx;
      s.cy = cy;
      s.cz = cz;
      s.r = r;
      surfs.push_back(s);
   }
   void TubeX(double x0, double x1, double cy, double cz, double r)
   {
      TtSurf s;
      s.kind = TT_TUBE_X;
      s.x0 = x0;
      s.x1 = x1;
      s.cy = cy;
      s.cz = cz;
      s.r = r;
      surfs.push_back(s);
   }
   void Pillar(double cx, double cy, double z0, double z1, double r)
   {
      TtSurf s;
      s.kind = TT_PILLAR;
      s.cx = cx;
      s.cy = cy;
      s.z0 = z0;
      s.z1 = z1;
      s.r = r;
      surfs.push_back(s);
   }
   void FlatRing(double cx, double cy, double z, double r, double w)
   {
      TtSurf s;
      s.kind = TT_RING;
      s.cx = cx;
      s.cy = cy;
      s.cz = z;
      s.r = r;
      s.w = w;
      surfs.push_back(s);
   }
   void WedgePlane(double x0, double x1, double y0, double y1, double z0, double z1)
   {
      TtSurf s;
      s.kind = TT_WEDGE;
      s.x0 = x0;
      s.x1 = x1;
      s.y0 = y0;
      s.y1 = y1;
      s.z0 = z0;
      s.z1 = z1;
      surfs.push_back(s);
   }
};

// mm -> slide um
constexpr double MM = 1000.0;

// USAF 1951: group g element e at lp/mm 2^(g + (e - 1) / 6); a bar is w = 1 / (2 lp) mm wide and 5 w long; an element
// = three horizontal bars (5w x w, 2w apart), a 2w gap, three vertical bars. A group's column: elements 1-6 from the
// top, 2w between them; its number above, each element's number to its left.
double UsafW(int g, int e) { return MM / (2.0 * jsm::pow(2.0, g + (e - 1) / 6.0)); }

void UsafGroup(Builder& B, int g, double x0, double y0, double* cx = nullptr, double* cy = nullptr)
{
   const double w1 = UsafW(g, 1);
   const double hg = 0.8 * 5 * w1;
   B.Text(std::to_string(g), x0 + 6 * w1, y0 - 2 * w1 - hg / 2, hg);
   double y = y0;
   for (int e = 1; e <= 6; e++) {
      const double w = UsafW(g, e);
      for (int k = 0; k < 3; k++) B.Rect(x0, y + 2 * k * w, x0 + 5 * w, y + (2 * k + 1) * w);
      for (int k = 0; k < 3; k++) B.Rect(x0 + 7 * w + 2 * k * w, y, x0 + 7 * w + (2 * k + 1) * w, y + 5 * w);
      B.Text(std::to_string(e), x0 - w, y + 2.5 * w, 0.6 * 5 * w, 1);
      y += 7 * w;
   }
   if (cx) *cx = x0 + 6 * w1;
   if (cy) *cy = (y0 + y - 2 * UsafW(g, 6)) / 2;
}

// The layout's named places (slide um), filled by Build.
struct Places {
   std::vector<std::pair<std::string, std::pair<double, double>>> at;
   void Add(const char* n, double x, double y) { at.push_back({ n, { x, y } }); }
};

void Build(Builder& B, bool negative, Places& P, double& ox, double& oy)
{
   const double S = TT_SLIDE_MM * MM;
   // ---- title and footer ----
   B.Text(std::string("INSILISCOPE TEST SPECIMEN - ") + (negative ? "NEGATIVE" : "POSITIVE"), S / 2, 1.0 * MM,
          0.35 * MM);
   B.Text("CHROME ON GLASS, 18 x 18 mm", S / 2, 16.6 * MM, 0.2 * MM);

   // ---- grids (20 x 20 at 100 / 50 / 10 um; line widths are estimates) ----
   auto grid = [&](double x0, double y0, double pitch, double w, const char* label, double ly) {
      const double span = 20 * pitch;
      for (int k = 0; k <= 20; k++) {
         B.Rect(x0 + k * pitch - w / 2, y0 - w / 2, x0 + k * pitch + w / 2, y0 + span + w / 2);
         B.Rect(x0 + w / 2, y0 + k * pitch - w / 2, x0 + span - w / 2, y0 + k * pitch + w / 2);
      }
      B.Text(label, x0 + span / 2, ly, 0.12 * MM);
   };
   grid(4.4 * MM, 2.5 * MM, 100, 5, "GRID 100 um", 4.75 * MM);
   P.Add("grid100", 5.4 * MM, 3.5 * MM);
   grid(4.9 * MM, 5.2 * MM, 50, 2.5, "GRID 50 um", 6.45 * MM);
   P.Add("grid50", 5.4 * MM, 5.7 * MM);
   grid(5.3 * MM, 7.0 * MM, 10, 1, "GRID 10 um", 7.45 * MM);
   P.Add("grid10", 5.4 * MM, 7.1 * MM);

   // ---- USAF 1951 groups 2-7 ----
   double c7x = 0, c7y = 0;
   UsafGroup(B, 2, 7.6 * MM, 2.9 * MM);
   UsafGroup(B, 3, 9.6 * MM, 2.9 * MM);
   UsafGroup(B, 4, 9.6 * MM, 5.35 * MM);
   UsafGroup(B, 5, 10.15 * MM, 5.35 * MM);
   UsafGroup(B, 6, 10.15 * MM, 6.05 * MM);
   UsafGroup(B, 7, 10.15 * MM, 6.42 * MM, &c7x, &c7y);
   // groups 8 and 9 to the right of group 7, their tops level with its (bars of 1.95 .. 0.28 um)
   UsafGroup(B, 8, 10.15 * MM + 60, 6.42 * MM);
   UsafGroup(B, 9, 10.15 * MM + 100, 6.42 * MM);
   B.Text("USAF 1951 GROUPS 2-9", 9.0 * MM, 7.45 * MM, 0.15 * MM);
   ox = c7x;
   oy = c7y;
   P.Add("usaf7", c7x, c7y);

   // ---- sector star: 36 bars (5 deg each), a 10 um centre circle, circles r 50..500 um ----
   {
      const double cx = 14.5 * MM, cy = 3.9 * MM;
      for (int k = 0; k < 36; k++) B.Wedge(cx, cy, 10, 500, (10.0 * k) * PI / 180, (10.0 * k + 5) * PI / 180);
      B.Ring(cx, cy, 10, 1);
      for (int k = 1; k <= 10; k++) B.Ring(cx, cy, 50.0 * k, 1);
      B.Text("SECTOR STAR, 36 BARS", cx, 4.65 * MM, 0.12 * MM);
      P.Add("star", cx, cy);
   }
   // ---- concentric circles r 0.1..1 mm (5 um lines, an estimate), numbered ----
   {
      const double cx = 14.5 * MM, cy = 7.3 * MM;
      for (int k = 1; k <= 10; k++) {
         B.Ring(cx, cy, 100.0 * k, 5);
         B.Text(std::to_string(k), cx + 100.0 * k - 50, cy, 40);
      }
      B.Text("CONCENTRIC CIRCLES, r 0.1-1 mm", cx, 8.55 * MM, 0.12 * MM);
      P.Add("circles", cx, cy);
   }
   // ---- Ronchi rulings 30..150 lp/mm, 1.2 x 2 mm each ----
   for (int i = 0; i < 13; i++) {
      const int lp = 30 + 10 * i;
      const double x0 = (0.9 + 1.25 * i) * MM, x1 = x0 + 1.2 * MM, y0 = 12.8 * MM, y1 = 14.8 * MM;
      const double period = MM / lp;
      for (int k = 0;; k++) {
         const double a = x0 + k * period;
         if (a + period / 2 > x1 + 1e-9) break;
         B.Rect(a, y0, a + period / 2, y1);
      }
      B.Text(std::to_string(lp), (x0 + x1) / 2, 12.6 * MM, 0.15 * MM);
   }
   B.Text("RONCHI RULINGS (lp/mm)", 9.0 * MM, 15.2 * MM, 0.2 * MM);
   P.Add("ronchi", 9.0 * MM, 13.8 * MM);

   // ---- the test zone: a frame, nine blocks, each a cluster in an inner frame and its label ----
   B.Frame(0.5 * MM, 2.0 * MM, 4.0 * MM, 11.65 * MM, 20);
   B.Text("TEST ZONE", 2.25 * MM, 2.3 * MM, 0.2 * MM);
   P.Add("testzone", 2.25 * MM, 7.0 * MM);
   const char* blockNames[9] = { "HOLLOW SPHERES", "LINE GRATINGS", "CROSSING STAIRS", "INTENSITY STEPS",
                                 "RING MATRIX", "FLAT FIELD", "POINT GRID", "WEDGE", "NANO SECTOR STAR" };
   const char* placeNames[9] = { "spheres", "gratings", "stairs", "gradation", "rings", "flat", "points", "wedge",
                                 "nanostar" };
   const double lh = 2.5;   // the items' labels, um
   for (int b = 0; b < 9; b++) {
      const double y0 = (2.6 + 0.995 * b) * MM;
      B.Frame(0.65 * MM, y0, 3.85 * MM, y0 + 0.95 * MM, 10);
      const double cy0 = y0 + 0.40 * MM;
      B.Text(blockNames[b], 2.25 * MM, y0 + 0.80 * MM, 0.09 * MM);
      P.Add(placeNames[b], 2.25 * MM, cy0);
      // Five copies of the block's targets across it, 0.62 mm apart, each an inner frame holding a grid of the
      // targets (2026-11-30: the test zone filled out; the place is the middle copy's middle target). The grids per
      // block: offsets from the inner frame's centre, um (every grid has its middle at 0).
      static const std::vector<double> gx[9] = {
         { 0 }, { 0 }, { 0 }, { -240, -180, -120, -60, 0, 60, 120, 180, 240 }, { -140, 0, 140 }, { -140, 0, 140 },
         { -140, 0, 140 }, { -140, 0, 140 }, { -240, -180, -120, -60, 0, 60, 120, 180, 240 } };
      static const std::vector<double> gy[9] = {
         { -160, -80, 0, 80, 160 }, { -180, -120, -60, 0, 60, 120, 180 }, { -180, -135, -90, -45, 0, 45, 90, 135, 180 },
         { -180, -135, -90, -45, 0, 45, 90, 135, 180 }, { -140, 0, 140 }, { -140, 0, 140 }, { 0 },
         { -140, 0, 140 }, { -180, -135, -90, -45, 0, 45, 90, 135, 180 } };
      for (int copy = -2; copy <= 2; copy++) {
      const double fx = 2.25 * MM + 620 * copy;
      B.Frame(fx - 300, cy0 - 220, fx + 300, cy0 + 220, 4);
      for (const double ox : gx[b])
      for (const double oy : gy[b]) {
      const double cx = fx + ox, cy = cy0 + oy;
      // (the labels only on the grid's middle copy, but the gratings' pitches and the spheres' sizes in every row: a
      // character is a dozen stroke polygons, and every label repeated took the target to 290 000 polygons)
      const bool middle = ox == 0 && oy == 0;
      switch (b) {
      case 0: {   // hollow spheres, 5 nm shells (the shell is the TT_COVER units' surface), 3 copies, on the glass
         const double d[10] = { 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10 };
         const char* names[10] = { "10 nm", "20 nm", "50 nm", "100 nm", "200 nm", "500 nm",
                                   "1 um", "2 um", "5 um", "10 um" };
         for (int i = 0; i < 10; i++) {
            const double x = cx - 135 + 30 * i;
            for (int c = 0; c < 3; c++) B.Sphere(x, cy - 30 + 20 * c, d[i] / 2, d[i] / 2);
            B.Text(names[i], x, cy + 28, lh);
         }
         break;
      }
      case 1: {   // line gratings: per pitch 10 horizontal lines above 10 vertical lines, 5 nm wide, 10 um long
         const int pitch[17] = { 10, 20, 30, 40, 50, 60, 70, 80, 100, 120, 150, 200, 250, 300, 400, 600, 1000 };
         const double w = 0.005;
         for (int i = 0; i < 17; i++) {
            const double x = cx - 128 + 16 * i, p = pitch[i] / 1000.0;
            for (int k = 0; k < 10; k++) {
               const double yy = cy - 7 + (k - 4.5) * p;
               B.Rect(x - 5, yy - w / 2, x + 5, yy + w / 2);
               const double xx = x + (k - 4.5) * p;
               B.Rect(xx - w / 2, cy + 2, xx + w / 2, cy + 12);
            }
            B.Text(std::to_string(pitch[i]), x, cy + 20, lh);
         }
         if (middle) B.Text("PITCH (nm)", cx, cy - 22, 3);
         break;
      }
      case 2: {   // Argo-SIM v2 3D crossing stairs (argolight2024; sizes are estimates): 2 x 11 hollow tubes
         const double step[4] = { 1, 0.5, 0.25, 0.125 };
         const char* names[4] = { "1 um", "0.5 um", "0.25 um", "0.125 um" };
         for (int i = 0; i < 4; i++) {
            const double x = cx - 120 + 80 * i, z0 = 1.0;
            for (int k = 0; k <= 10; k++) {
               const double xk = x - 10 + 2 * k;
               B.TubeX(xk - 0.8, xk + 0.8, cy - 2.5, z0 + k * step[i], 0.15);
               B.TubeX(xk - 0.8, xk + 0.8, cy + 2.5, z0 + (10 - k) * step[i], 0.15);
            }
            for (int sx = -1; sx <= 1; sx += 2)
               for (int sy = -1; sy <= 1; sy += 2) B.Pillar(x + 12 * sx, cy + 6 * sy, 0, z0 + 10 * step[i] + 1, 0.25);
            B.Text(names[i], x, cy + 14, lh);
         }
         break;
      }
      case 3: {   // Argo-SIM v2 2 x 16 intensity gradation: 15 x 0.7 um bars, 2 um apart, the columns opposite
         for (int k = 0; k < 16; k++) {
            const double y = cy - 15 + 2 * k;
            B.Rect(cx - 16.5, y - 0.35, cx - 1.5, y + 0.35, (k + 1) / 16.0f);
            B.Rect(cx + 1.5, y - 0.35, cx + 16.5, y + 0.35, (16 - k) / 16.0f);
         }
         if (middle) {
            B.Text("1", cx - 19, cy - 15, lh, 1);
            B.Text("16", cx - 19, cy + 15, lh, 1);
            B.Text("16", cx + 19, cy - 15, lh, -1);
            B.Text("1", cx + 19, cy + 15, lh, -1);
         }
         break;
      }
      case 4: {   // Argo-SIM v2 3D matrix of rings: 9 x 9 x 9, 5 um apart (ring 1 um across, 0.1 um wide: estimates)
         for (int k = 0; k < 9; k++)
            for (int j = 0; j < 9; j++)
               for (int i = 0; i < 9; i++) B.FlatRing(cx - 20 + 5 * i, cy - 20 + 5 * j, 1.0 + 5 * k, 0.5, 0.1);
         if (middle) B.Text("9 x 9 x 9, 5 um PITCH", cx, cy + 28, lh);
         break;
      }
      case 5:   // flat field
         B.Rect(cx - 50, cy - 50, cx + 50, cy + 50);
         if (middle) B.Text("100 x 100 um", cx, cy + 58, lh);
         break;
      case 6:   // point grid: 20 nm dots, 2 um apart
         for (int j = 0; j <= 50; j++)
            for (int i = 0; i <= 50; i++) B.Disc(cx - 50 + 2 * i, cy - 50 + 2 * j, 0.01);
         if (middle) B.Text("20 nm DOTS, 2 um PITCH", cx, cy + 58, lh);
         break;
      case 7:   // wedge: a plane rising 10 um over 100 um
         B.WedgePlane(cx - 50, cx + 50, cy - 50, cy + 50, 0.1, 10.1);
         if (middle) {
            B.Text("0", cx - 50, cy + 56, lh);
            B.Text("10 um", cx + 50, cy + 56, lh);
         }
         break;
      default:   // nanoscale sector star: 36 bars, r 5 um
         for (int k = 0; k < 36; k++) B.Wedge(cx, cy, 0.05, 5, (10.0 * k) * PI / 180, (10.0 * k + 5) * PI / 180);
         if (middle) B.Text("r 5 um, 36 BARS", cx, cy + 10, lh);
         break;
      }
      }
      }
   }
}

} // namespace

const std::vector<double>& TtGlyph(char c)
{
   static const std::vector<double> none;
   const unsigned char u = (unsigned char)c;
   return u < 128 ? Glyphs().g[u] : none;
}

namespace {
using jsm::PI;
struct Layout {
   double ox = 0, oy = 0;
   Places places;
};
Layout& TheLayout()
{
   static Layout L;
   return L;
}
} // namespace

TestTarget::TestTarget(bool negative) : negative_(negative)
{
   Builder B;
   Places P;
   double ox = 0, oy = 0;
   Build(B, negative, P, ox, oy);
   polys_ = std::move(B.polys);
   surfs_ = std::move(B.surfs);
   labels_ = std::move(B.labels);
   for (TtPoly& p : polys_) {
      p.bx0 = p.by0 = 1e300;
      p.bx1 = p.by1 = -1e300;
      for (int i = 0; i < p.n; i++) {
         p.x[i] -= ox;
         p.y[i] -= oy;
         p.bx0 = std::min(p.bx0, p.x[i]);
         p.bx1 = std::max(p.bx1, p.x[i]);
         p.by0 = std::min(p.by0, p.y[i]);
         p.by1 = std::max(p.by1, p.y[i]);
      }
   }
   for (TtSurf& s : surfs_) {
      s.cx -= ox;
      s.cy -= oy;
      s.x0 -= ox;
      s.x1 -= ox;
      s.y0 -= oy;
      s.y1 -= oy;
      switch (s.kind) {
      case TT_SPHERE:
         s.bx0 = s.cx - s.r; s.bx1 = s.cx + s.r; s.by0 = s.cy - s.r; s.by1 = s.cy + s.r;
         s.bz0 = s.cz - s.r; s.bz1 = s.cz + s.r;
         break;
      case TT_TUBE_X:
         s.bx0 = s.x0; s.bx1 = s.x1; s.by0 = s.cy - s.r; s.by1 = s.cy + s.r; s.bz0 = s.cz - s.r; s.bz1 = s.cz + s.r;
         break;
      case TT_PILLAR:
         s.bx0 = s.cx - s.r; s.bx1 = s.cx + s.r; s.by0 = s.cy - s.r; s.by1 = s.cy + s.r; s.bz0 = s.z0; s.bz1 = s.z1;
         break;
      case TT_RING:
         s.bx0 = s.cx - s.r - s.w / 2; s.bx1 = s.cx + s.r + s.w / 2; s.by0 = s.cy - s.r - s.w / 2; s.by1 = s.cy + s.r + s.w / 2;
         s.bz0 = s.bz1 = s.cz;
         break;
      default:
         s.bx0 = s.x0; s.bx1 = s.x1; s.by0 = s.y0; s.by1 = s.y1;
         s.bz0 = std::min(s.z0, s.z1); s.bz1 = std::max(s.z0, s.z1);
         break;
      }
   }
   for (TtLabel& l : labels_) {
      l.x -= ox;
      l.y -= oy;
   }
   Layout& L = TheLayout();
   static std::once_flag once;
   std::call_once(once, [&] {
      L.ox = ox;
      L.oy = oy;
      L.places = P;
   });
   Index();
}

TtRect TestTarget::Slide()
{
   const Layout& L = TheLayout();
   TestTargetFor(false);
   const double S = TT_SLIDE_MM * MM;
   return { -L.ox, -L.oy, S - L.ox, S - L.oy };
}

bool TestTarget::Place(const char* name, double& x, double& y)
{
   TestTargetFor(false);
   const Layout& L = TheLayout();
   for (const auto& p : L.places.at)
      if (p.first == name) {
         x = p.second.first - L.ox;
         y = p.second.second - L.oy;
         return true;
      }
   return false;
}

void TestTarget::Index()
{
   const TtRect s = { -TheLayout().ox, -TheLayout().oy, 0, 0 };
   (void)s;
   double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300;
   for (const TtPoly& p : polys_) {
      x0 = std::min(x0, p.bx0);
      y0 = std::min(y0, p.by0);
      x1 = std::max(x1, p.bx1);
      y1 = std::max(y1, p.by1);
   }
   ix0_ = std::floor(x0 / TT_BUCKET_UM) * TT_BUCKET_UM;
   iy0_ = std::floor(y0 / TT_BUCKET_UM) * TT_BUCKET_UM;
   nbx_ = (long)std::floor((x1 - ix0_) / TT_BUCKET_UM) + 1;
   nby_ = (long)std::floor((y1 - iy0_) / TT_BUCKET_UM) + 1;
   buckets_.assign((size_t)(nbx_ * nby_), {});
   for (uint32_t i = 0; i < polys_.size(); i++) {
      const TtPoly& p = polys_[i];
      const long a0 = (long)std::floor((p.bx0 - ix0_) / TT_BUCKET_UM), a1 = (long)std::floor((p.bx1 - ix0_) / TT_BUCKET_UM);
      const long b0 = (long)std::floor((p.by0 - iy0_) / TT_BUCKET_UM), b1 = (long)std::floor((p.by1 - iy0_) / TT_BUCKET_UM);
      for (long b = b0; b <= b1; b++)
         for (long a = a0; a <= a1; a++) buckets_[(size_t)(b * nbx_ + a)].push_back(i);
   }
}

void TestTarget::Candidates(double x0, double y0, double x1, double y1, std::vector<uint32_t>& out) const
{
   out.clear();
   const long a0 = std::max(0L, (long)std::floor((x0 - ix0_) / TT_BUCKET_UM));
   const long a1 = std::min(nbx_ - 1, (long)std::floor((x1 - ix0_) / TT_BUCKET_UM));
   const long b0 = std::max(0L, (long)std::floor((y0 - iy0_) / TT_BUCKET_UM));
   const long b1 = std::min(nby_ - 1, (long)std::floor((y1 - iy0_) / TT_BUCKET_UM));
   for (long b = b0; b <= b1; b++)
      for (long a = a0; a <= a1; a++)
         for (uint32_t i : buckets_[(size_t)(b * nbx_ + a)]) {
            const TtPoly& p = polys_[i];
            if (p.bx1 < x0 || p.bx0 > x1 || p.by1 < y0 || p.by0 > y1) continue;
            out.push_back(i);
         }
   std::sort(out.begin(), out.end());
   out.erase(std::unique(out.begin(), out.end()), out.end());
}

double TestTarget::Coverage(double x0, double y0, double x1, double y1, double zMin, double zMax, int nx, int ny,
                            int nz, int mode, float* out) const
{
   if (nx <= 0 || ny <= 0 || nz <= 0 || !(x1 > x0) || !(y1 > y0)) return 0.0;
   const double dx = (x1 - x0) / nx, dy = (y1 - y0) / ny, cellA = dx * dy;
   const double dz = nz > 1 ? (zMax - zMin) / nz : 0.0;
   const size_t plane = (size_t)nx * ny;
   const bool fluor = mode == TT_COVER_FLUOR;
   const double unit = fluor ? TT_DYES_PER_UM2 : 1.0 / cellA;   // per um^2 of chrome
   auto planeOf = [&](double z) -> int {
      if (!(z >= zMin && z < zMax)) return -1;
      if (nz == 1) return 0;
      return std::min(nz - 1, std::max(0, (int)std::floor((z - zMin) / dz)));
   };
   double sum = 0.0;
   auto add = [&](int k, long ix, long iy, double v) {
      if (k < 0 || ix < 0 || iy < 0 || ix >= nx || iy >= ny || v == 0.0) return;
      out[(size_t)k * plane + (size_t)iy * nx + (size_t)ix] += (float)v;
      sum += v;
   };
   // A z segment [za, zb] of amount v spread over the planes it crosses (a point: its plane).
   auto addZ = [&](long ix, long iy, double za, double zb, double v) {
      if (zb <= za) {
         add(planeOf(za), ix, iy, v);
         return;
      }
      if (nz == 1) {
         const double f = Overlap(za, zb, zMin, zMax) / (zb - za);
         add(0, ix, iy, v * f);
         return;
      }
      const int k0 = std::max(0, (int)std::floor((za - zMin) / dz)), k1 = std::min(nz - 1, (int)std::floor((zb - zMin) / dz));
      for (int k = k0; k <= k1; k++) {
         const double f = Overlap(za, zb, zMin + k * dz, zMin + (k + 1) * dz) / (zb - za);
         add(k, ix, iy, v * f);
      }
   };

   // ---- flat polygons (the chrome layer gathered apart: capped per cell, inverted in the negative) ----
   const int kl = planeOf(TT_LAYER_Z);
   std::vector<double> lay;
   if (kl >= 0) lay.assign(plane, 0.0);
   std::vector<uint32_t> cand;
   Candidates(x0, y0, x1, y1, cand);
   for (uint32_t pi : cand) {
      const TtPoly& p = polys_[pi];
      int k = -1;
      if (p.layer) {
         if (kl < 0) continue;
      } else if ((k = planeOf(p.z)) < 0)
         continue;
      const long ia = std::max(0L, (long)std::floor((p.bx0 - x0) / dx)), ib = std::min((long)nx - 1, (long)std::floor((p.bx1 - x0) / dx));
      const long ja = std::max(0L, (long)std::floor((p.by0 - y0) / dy)), jb = std::min((long)ny - 1, (long)std::floor((p.by1 - y0) / dy));
      for (long j = ja; j <= jb; j++) {
         const double cy0 = y0 + j * dy, cy1 = cy0 + dy;
         for (long i = ia; i <= ib; i++) {
            const double cx0 = x0 + i * dx, cx1 = cx0 + dx;
            double a;
            if (Inside(p, cx0, cy0) && Inside(p, cx1, cy0) && Inside(p, cx0, cy1) && Inside(p, cx1, cy1))
               a = cellA;
            else
               a = ClipArea(p, cx0, cy0, cx1, cy1);
            if (a <= 0) continue;
            if (p.layer)
               lay[(size_t)j * nx + i] += a * p.level;
            else
               add(k, i, j, a * p.level * unit);
         }
      }
   }
   if (kl >= 0) {
      const TtRect S = Slide();
      for (long j = 0; j < ny; j++) {
         const double cy0 = y0 + j * dy;
         for (long i = 0; i < nx; i++) {
            const double cx0 = x0 + i * dx;
            double a = std::min(lay[(size_t)j * nx + i], cellA);
            if (negative_) a = std::max(0.0, Overlap(cx0, cx0 + dx, S.x0, S.x1) * Overlap(cy0, cy0 + dy, S.y0, S.y1) - a);
            if (a > 0) add(kl, i, j, a * unit);
         }
      }
   }

   // ---- 3D surfaces ----
   const double h = TT_SAMPLE_UM;
   auto cellX = [&](double x) { return (long)std::floor((x - x0) / dx); };
   auto cellY = [&](double y) { return (long)std::floor((y - y0) / dy); };
   for (const TtSurf& s : surfs_) {
      if (s.bx1 < x0 || s.bx0 > x1 || s.by1 < y0 || s.by0 > y1) continue;
      if (nz > 1 || std::isfinite(zMin))
         if (s.bz1 < zMin || s.bz0 >= zMax) continue;
      const double lv = s.level;
      switch (s.kind) {
      case TT_SPHERE: {
         if (fluor) {
            // Shell area between heights: 2 pi r dz (Archimedes), on the circle at the slice's middle.
            const double sub = std::min(h, s.r / 4);
            const int ns = std::max(2, (int)std::ceil(2 * s.r / sub));
            for (int js = 0; js < ns; js++) {
               const double za = s.cz - s.r + 2 * s.r * js / ns, zb = s.cz - s.r + 2 * s.r * (js + 1) / ns;
               const double zm = (za + zb) / 2, rho = jsm::sqrt(std::max(0.0, s.r * s.r - (zm - s.cz) * (zm - s.cz)));
               const int kk = planeOf(zm);
               if (kk < 0) continue;
               const int N = std::max(6, (int)std::ceil(2 * PI * rho / h));
               const double v = 2 * PI * s.r * (zb - za) / N * lv * unit;
               const double c1 = jsm::cos(2 * PI / N), s1 = jsm::sin(2 * PI / N);
               double c = 1, sn = 0;
               for (int n = 0; n < N; n++) {
                  const double px = s.cx + rho * c, py = s.cy + rho * sn;
                  if (px >= x0 && px < x1 && py >= y0 && py < y1) add(kk, cellX(px), cellY(py), v);
                  const double cn = c * c1 - sn * s1;
                  sn = sn * c1 + c * s1;
                  c = cn;
               }
            }
         } else {
            // The projected disc, once per hemisphere at its height (3 x 3 samples per cell).
            const long ia = std::max(0L, cellX(s.bx0)), ib = std::min((long)nx - 1, cellX(s.bx1));
            const long ja = std::max(0L, cellY(s.by0)), jb = std::min((long)ny - 1, cellY(s.by1));
            for (long j = ja; j <= jb; j++)
               for (long i = ia; i <= ib; i++)
                  for (int q = 0; q < 9; q++) {
                     const double px = x0 + (i + (q % 3 + 0.5) / 3) * dx, py = y0 + (j + (q / 3 + 0.5) / 3) * dy;
                     const double rr = (px - s.cx) * (px - s.cx) + (py - s.cy) * (py - s.cy);
                     if (rr >= s.r * s.r) continue;
                     const double dzs = jsm::sqrt(s.r * s.r - rr);
                     // (one plane: the projection once)
                     add(planeOf(s.cz + dzs), i, j, lv / 9);
                     if (nz > 1 || std::isfinite(zMin)) add(planeOf(s.cz - dzs), i, j, lv / 9);
                  }
         }
         break;
      }
      case TT_TUBE_X: {
         const double L = s.x1 - s.x0;
         const int Nx = std::max(1, (int)std::ceil(L / h));
         if (fluor) {
            const int Nt = std::max(12, (int)std::ceil(2 * PI * s.r / h));
            const double v = 2 * PI * s.r / Nt * L / Nx * lv * unit;
            for (int t = 0; t < Nt; t++) {
               const double a = 2 * PI * (t + 0.5) / Nt;
               const double py = s.cy + s.r * jsm::sin(a), pz = s.cz + s.r * jsm::cos(a);
               const int kk = planeOf(pz);
               if (kk < 0 || py < y0 || py >= y1) continue;
               for (int ix = 0; ix < Nx; ix++) {
                  const double px = s.x0 + L * (ix + 0.5) / Nx;
                  if (px >= x0 && px < x1) add(kk, cellX(px), cellY(py), v);
               }
            }
         } else {
            const long ia = std::max(0L, cellX(s.bx0)), ib = std::min((long)nx - 1, cellX(s.bx1));
            const long ja = std::max(0L, cellY(s.by0)), jb = std::min((long)ny - 1, cellY(s.by1));
            for (long j = ja; j <= jb; j++)
               for (long i = ia; i <= ib; i++) {
                  const double fx = Overlap(x0 + i * dx, x0 + (i + 1) * dx, s.x0, s.x1) / dx;
                  for (int q = 0; q < 3; q++) {
                     const double py = y0 + (j + (q + 0.5) / 3) * dy, d = py - s.cy;
                     if (d * d >= s.r * s.r) continue;
                     const double dzs = jsm::sqrt(s.r * s.r - d * d);
                     add(planeOf(s.cz + dzs), i, j, lv * fx / 3);
                     if (nz > 1 || std::isfinite(zMin)) add(planeOf(s.cz - dzs), i, j, lv * fx / 3);
                  }
               }
         }
         break;
      }
      case TT_PILLAR: {
         const int N = std::max(12, (int)std::ceil(2 * PI * s.r / h));
         const double c1 = jsm::cos(2 * PI / N), s1 = jsm::sin(2 * PI / N);
         double c = 1, sn = 0;
         for (int n = 0; n < N; n++) {
            const double px = s.cx + s.r * c, py = s.cy + s.r * sn;
            const double cn = c * c1 - sn * s1;
            sn = sn * c1 + c * s1;
            c = cn;
            if (!(px >= x0 && px < x1 && py >= y0 && py < y1)) continue;
            if (fluor)
               addZ(cellX(px), cellY(py), s.z0, s.z1, 2 * PI * s.r / N * (s.z1 - s.z0) * lv * unit);
            else
               add(planeOf(s.z0), cellX(px), cellY(py), 2 * PI * s.r / N * TT_WALL_UM * lv * unit);
         }
         break;
      }
      case TT_RING: {   // its area along the centre line, at its height (both modes; BF: the covered fraction)
         const int kk = planeOf(s.cz);
         if (kk < 0) break;
         const int N = std::max(12, (int)std::ceil(2 * PI * s.r / h));
         const double v = 2 * PI * s.r * s.w / N * lv * unit;
         const double c1 = jsm::cos(2 * PI / N), s1 = jsm::sin(2 * PI / N);
         double c = 1, sn = 0;
         for (int n = 0; n < N; n++) {
            const double px = s.cx + s.r * c, py = s.cy + s.r * sn;
            const double cn = c * c1 - sn * s1;
            sn = sn * c1 + c * s1;
            c = cn;
            if (px >= x0 && px < x1 && py >= y0 && py < y1) add(kk, cellX(px), cellY(py), v);
         }
         break;
      }
      default: {   // TT_WEDGE
         const double slope = (s.z1 - s.z0) / (s.x1 - s.x0), stretch = jsm::sqrt(1 + slope * slope);
         const long ia = std::max(0L, cellX(s.x0)), ib = std::min((long)nx - 1, cellX(s.x1));
         const long ja = std::max(0L, cellY(s.y0)), jb = std::min((long)ny - 1, cellY(s.y1));
         for (long j = ja; j <= jb; j++) {
            const double fy = Overlap(y0 + j * dy, y0 + (j + 1) * dy, s.y0, s.y1);
            for (long i = ia; i <= ib; i++) {
               const double xa = std::max(x0 + i * dx, s.x0), xb = std::min(x0 + (i + 1) * dx, s.x1);
               if (xb <= xa || fy <= 0) continue;
               const double a = (xb - xa) * fy;
               addZ(i, j, s.z0 + (xa - s.x0) * slope, s.z0 + (xb - s.x0) * slope,
                    a * (fluor ? stretch : 1.0) * lv * unit);
            }
         }
         break;
      }
      }
   }
   return sum;
}

void TestTarget::Sites(double x0, double y0, double x1, double y1, double a, std::vector<double>& xyz,
                       std::vector<uint32_t>& ids) const
{
   if (!(a > 0) || !(x1 > x0) || !(y1 > y0)) return;
   std::vector<uint32_t> cand;
   Candidates(x0 - a, y0 - a, x1 + a, y1 + a, cand);
   const TtRect S = Slide();
   // The layer's lattice: node (i, j) at ((i + 1/2 + jx) a, (j + 1/2 + jy) a), jx, jy in [-1/4, 1/4).
   const long i0 = (long)std::floor(x0 / a) - 1, i1 = (long)std::floor(x1 / a) + 1;
   const long j0 = (long)std::floor(y0 / a) - 1, j1 = (long)std::floor(y1 / a) + 1;
   // Small features (a quad thinner than a, a polygon within 2a both ways: grating lines, dots) take sites on their
   // centre line (or centre) instead of the lattice, which would miss them; in the negative they are clear.
   auto small = [&](const TtPoly& p) {
      if (p.bx1 - p.bx0 < 2 * a && p.by1 - p.by0 < 2 * a) return true;
      if (p.n != 4) return false;
      return std::min(jsm::hypot(p.x[1] - p.x[0], p.y[1] - p.y[0]), jsm::hypot(p.x[3] - p.x[0], p.y[3] - p.y[0])) < a;
   };
   std::vector<uint32_t> layerCand;
   for (uint32_t pi : cand)
      if (polys_[pi].layer && (negative_ || !small(polys_[pi]))) layerCand.push_back(pi);
   for (long j = j0; j <= j1; j++)
      for (long i = i0; i <= i1; i++) {
         const Pcg4dOut r = Pcg4d(TT_SITE_SALT, (uint32_t)(int32_t)i, (uint32_t)(int32_t)j, 0);
         const double px = (i + 0.5 + (r.a / 4294967296.0 - 0.5) / 2) * a;
         const double py = (j + 0.5 + (r.b / 4294967296.0 - 0.5) / 2) * a;
         if (!(px >= x0 && px < x1 && py >= y0 && py < y1)) continue;
         double level = 0;
         for (uint32_t pi : layerCand) {
            const TtPoly& p = polys_[pi];
            if (px < p.bx0 || px > p.bx1 || py < p.by0 || py > p.by1) continue;
            if (Inside(p, px, py)) level = std::max(level, (double)p.level);
         }
         if (negative_) level = (px >= S.x0 && px < S.x1 && py >= S.y0 && py < S.y1) ? 1 - level : 0;
         if (level <= 0 || (level < 1 && r.c / 4294967296.0 >= level)) continue;
         xyz.push_back(px);
         xyz.push_back(py);
         xyz.push_back(TT_LAYER_Z);
         ids.push_back(r.d & 0x7FFFFFFFu);
      }
   // The small features (the positive's chrome) and the flat rings at their heights: sites along the long axis.
   for (uint32_t pi : cand) {
      const TtPoly& p = polys_[pi];
      if (p.layer && (negative_ || !small(p))) continue;
      double cx = 0, cy = 0;
      for (int i = 0; i < p.n; i++) {
         cx += p.x[i] / p.n;
         cy += p.y[i] / p.n;
      }
      double ex = 0, ey = 0;   // the long axis (a quad's longer side; else none: one site at the centre)
      if (p.n == 4) {
         const double ax = p.x[1] - p.x[0], ay = p.y[1] - p.y[0], bx = p.x[3] - p.x[0], by = p.y[3] - p.y[0];
         if (jsm::hypot(ax, ay) >= jsm::hypot(bx, by)) {
            ex = ax;
            ey = ay;
         } else {
            ex = bx;
            ey = by;
         }
      }
      const double L = jsm::hypot(ex, ey);
      const int N = std::max(1, (int)std::floor(L / a));
      for (int k = 0; k < N; k++) {
         const double t = (k + 0.5) / N - 0.5;
         const double px = cx + ex * t, py = cy + ey * t;
         if (!(px >= x0 && px < x1 && py >= y0 && py < y1)) continue;
         if (p.level < 1 && Pcg4d(TT_SITE_SALT, pi, (uint32_t)k, 1).c / 4294967296.0 >= p.level) continue;
         xyz.push_back(px);
         xyz.push_back(py);
         xyz.push_back(p.z);
         ids.push_back(0x80000000u | ((pi * 2654435761u) ^ (uint32_t)k));
      }
   }
   // 3D surfaces at spacing a.
   for (size_t si = 0; si < surfs_.size(); si++) {
      const TtSurf& s = surfs_[si];
      if (s.bx1 < x0 || s.bx0 > x1 || s.by1 < y0 || s.by0 > y1) continue;
      const uint32_t base = 0xC0000000u | (uint32_t)(si * 40503u);
      auto put = [&](double px, double py, double pz, uint32_t k) {
         if (!(px >= x0 && px < x1 && py >= y0 && py < y1)) return;
         xyz.push_back(px);
         xyz.push_back(py);
         xyz.push_back(pz);
         ids.push_back(base ^ (k * 2246822519u));
      };
      switch (s.kind) {
      case TT_SPHERE: {   // a Fibonacci lattice of 4 pi r^2 / a^2 points
         const int N = std::max(1, (int)std::ceil(4 * PI * s.r * s.r / (a * a)));
         const double ga = PI * (3 - jsm::sqrt(5.0));
         for (int k = 0; k < N; k++) {
            const double zz = 1 - 2 * (k + 0.5) / N, rr = jsm::sqrt(std::max(0.0, 1 - zz * zz)), th = ga * k;
            put(s.cx + s.r * rr * jsm::cos(th), s.cy + s.r * rr * jsm::sin(th), s.cz + s.r * zz, (uint32_t)k);
         }
         break;
      }
      case TT_TUBE_X: {
         const int Nt = std::max(3, (int)std::ceil(2 * PI * s.r / a)), Nx = std::max(1, (int)std::ceil((s.x1 - s.x0) / a));
         for (int t = 0; t < Nt; t++)
            for (int ix = 0; ix < Nx; ix++) {
               const double an = 2 * PI * (t + 0.5) / Nt;
               put(s.x0 + (s.x1 - s.x0) * (ix + 0.5) / Nx, s.cy + s.r * jsm::sin(an), s.cz + s.r * jsm::cos(an),
                   (uint32_t)(t * Nx + ix));
            }
         break;
      }
      case TT_PILLAR: {
         const int Nt = std::max(3, (int)std::ceil(2 * PI * s.r / a)), Nz = std::max(1, (int)std::ceil((s.z1 - s.z0) / a));
         for (int t = 0; t < Nt; t++)
            for (int iz = 0; iz < Nz; iz++) {
               const double an = 2 * PI * (t + 0.5) / Nt;
               put(s.cx + s.r * jsm::cos(an), s.cy + s.r * jsm::sin(an), s.z0 + (s.z1 - s.z0) * (iz + 0.5) / Nz,
                   (uint32_t)(t * Nz + iz));
            }
         break;
      }
      case TT_RING: {   // along the centre line
         const int N = std::max(3, (int)std::floor(2 * PI * s.r / a));
         for (int k = 0; k < N; k++) {
            const double an = 2 * PI * (k + 0.5) / N;
            put(s.cx + s.r * jsm::cos(an), s.cy + s.r * jsm::sin(an), s.cz, (uint32_t)k);
         }
         break;
      }
      default: {
         const double slope = (s.z1 - s.z0) / (s.x1 - s.x0), stepX = a / jsm::sqrt(1 + slope * slope);
         const long ia = (long)std::floor((std::max(x0, s.x0) - s.x0) / stepX);
         const long ib = (long)std::floor((std::min(x1, s.x1) - s.x0) / stepX);
         const long ja = (long)std::floor((std::max(y0, s.y0) - s.y0) / a);
         const long jb = (long)std::floor((std::min(y1, s.y1) - s.y0) / a);
         for (long j = std::max(0L, ja); j <= jb; j++)
            for (long i = std::max(0L, ia); i <= ib; i++) {
               const double px = s.x0 + (i + 0.5) * stepX, py = s.y0 + (j + 0.5) * a;
               if (px > s.x1 || py > s.y1) continue;
               put(px, py, s.z0 + (px - s.x0) * slope, (uint32_t)(j * 65536 + i));
            }
         break;
      }
      }
   }
}

const TestTarget& TestTargetFor(bool negative)
{
   static std::once_flag f0, f1;
   static std::unique_ptr<TestTarget> t0, t1;
   if (negative) {
      std::call_once(f1, [] { t1.reset(new TestTarget(true)); });
      return *t1;
   }
   std::call_once(f0, [] { t0.reset(new TestTarget(false)); });
   return *t0;
}

} // namespace isc::structure
