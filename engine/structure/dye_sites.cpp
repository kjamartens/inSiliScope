// Where the dyes are: the labelled sites of each structure, the label linkage and the dye's orientation (dye_sites.h).
#include "structure/dye_sites.h"

#include "base/jsmath.h"
#include "structure/cell_lamina.h"
#include "structure/cell_pores.h"

#include <algorithm>
#include <cmath>

namespace isc::structure {

namespace {
constexpr double NM = 1e-3;

inline double Unit(uint32_t a) { return ((double)(a >> 9) + 0.5) * 1.1920928955078125e-7; }
} // namespace

size_t MtSegmentAt(const MtFrames& fr, double S)
{
   const size_t nseg = fr.T.size();
   // first seg in [0, nseg-1] with cum[seg+1] >= S, else nseg-1
   size_t lo = 0, hi = nseg - 1;
   while (lo < hi) {
      const size_t mid = (lo + hi) / 2;
      if (fr.cum[mid + 1] < S) lo = mid + 1; else hi = mid;
   }
   return lo;
}

double MtProtofilamentTheta(double phase, int k) { return phase + k * 2 * jsm::PI / MT_N_PROTOFILAMENTS; }

double MtProtofilamentOffsetNm(int k)
{
   return std::fmod(k * MT_LATTICE_START * MT_DIMER_NM / MT_N_PROTOFILAMENTS, MT_DIMER_NM);
}

double MtSeamPhase(uint32_t seed, int32_t cx, int32_t cy, int mtIndex)
{
   return 2 * jsm::PI * HashUnit(seed, cx, cy, MT_CH_SEAM_PHASE + (uint32_t)mtIndex);
}

namespace {
// MtSiteGeometry with the per-protofilament (cos, sin theta) and the linker
// shell's cubed radii passed in: DyesInBlock evaluates those once, not per
// site. Same operands in the same order, so the same bits.
SiteGeom SiteGeometryWith(const std::vector<Pt3>& pts, const MtFrames& fr, size_t seg, double S, double ct,
                          double st, double minL3, double maxL3, double r1, double r2, double r3)
{
   const Pt3& t = fr.T[seg]; const Pt3& u = fr.U[seg]; const Pt3& v = fr.V[seg];
   const double f = S - fr.cum[seg];
   const double cx = pts[seg].x + t.x * f, cy = pts[seg].y + t.y * f, cz = pts[seg].z + t.z * f;
   const double rx = ct * u.x + st * v.x, ry = ct * u.y + st * v.y, rz = ct * u.z + st * v.z;
   const double R = MT_RADIUS_NM * NM, B = (MT_RADIUS_NM + MT_BINDER_NM) * NM;
   SiteGeom g;
   g.att = { cx + rx * R, cy + ry * R, cz + rz * R };
   g.tip = { cx + rx * B, cy + ry * B, cz + rz * B };
   // mtDisplaceByLinker: uniform direction, radius uniform in volume.
   const double lu = r1 * 2 - 1, phi = r2 * 2 * jsm::PI, sn = jsm::sqrt(1 - lu * lu);
   const double r = jsm::cbrt(minL3 + (maxL3 - minL3) * r3);
   g.dye = { g.tip.x + r * sn * jsm::cos(phi), g.tip.y + r * sn * jsm::sin(phi), g.tip.z + r * lu };
   return g;
}

constexpr double LINK_MIN_UM = MT_LINKER_MIN_NM * NM, LINK_MAX_UM = MT_LINKER_MAX_NM * NM;
} // namespace

Linkage LegacyLinkage(int structure)
{
   Linkage l;
   if (structure == 0) { l.binderNm = MT_BINDER_NM; l.linkerMinNm = MT_LINKER_MIN_NM; l.linkerMaxNm = MT_LINKER_MAX_NM; }
   else if (structure == 1) { l.linkerMinNm = NPC_LINKER_MIN_NM; l.linkerMaxNm = NPC_LINKER_MAX_NM; }
   return l;
}

Linkage NormLinkage(const Linkage& lk)
{
   auto nz = [](double v) { return v > 0 ? v : 0.0; };
   Linkage o;
   o.binderNm = nz(lk.binderNm);
   o.binderFlexNm = nz(lk.binderFlexNm);
   o.linkerMinNm = nz(lk.linkerMinNm);
   o.linkerMaxNm = std::max(o.linkerMinNm, nz(lk.linkerMaxNm));
   return o;
}

LinkageSetup::LinkageSetup(const Linkage& l) : lk(l)
{
   const double lMin = l.linkerMinNm * NM, lMax = l.linkerMaxNm * NM;
   minL3 = lMin * lMin * lMin;
   maxL3 = lMax * lMax * lMax;
   flexUm = l.binderFlexNm * NM;
}

Pt3 LinkedDye(const Pt3& b, const Pt3& a, double attachNm, const LinkageSetup& L, uint32_t h1, int32_t k, int32_t n,
              double r1, double r2, double r3, LinkageParts* parts)
{
   const Linkage& lk = L.lk;
   const double B = (attachNm + lk.binderNm) * NM;
   double tx = b.x + a.x * B, ty = b.y + a.y * B, tz = b.z + a.z * B;
   if (parts) {
      const double A = attachNm * NM;
      parts->site = { b.x + a.x * A, b.y + a.y * A, b.z + a.z * A };
      parts->rigid = { tx, ty, tz };
   }
   if (lk.binderFlexNm > 0) {
      const double fu = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::BIND_U).a) * 2 - 1;
      const double fphi = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::BIND_PHI).a) * 2 * jsm::PI;
      const double fr = L.flexUm * jsm::cbrt(Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::BIND_R).a));
      const double fs = jsm::sqrt(1 - fu * fu);
      tx += fr * fs * jsm::cos(fphi);
      ty += fr * fs * jsm::sin(fphi);
      tz += fr * fu;
   }
   if (parts) parts->tip = { tx, ty, tz };
   // The linker: uniform direction, radius uniform in volume (mtDisplaceByLinker, webSMLM's displaceByLinker).
   const double lu = r1 * 2 - 1, phi = r2 * 2 * jsm::PI, sn = jsm::sqrt(1 - lu * lu);
   const double r = jsm::cbrt(L.minL3 + (L.maxL3 - L.minL3) * r3);
   return { tx + r * sn * jsm::cos(phi), ty + r * sn * jsm::sin(phi), tz + r * lu };
}

SiteGeom MtSiteGeometry(const std::vector<Pt3>& pts, const MtFrames& fr, size_t seg, double S, double theta,
                        double r1, double r2, double r3)
{
   return SiteGeometryWith(pts, fr, seg, S, jsm::cos(theta), jsm::sin(theta), jsm::pow(LINK_MIN_UM, 3),
                           jsm::pow(LINK_MAX_UM, 3), r1, r2, r3);
}

void DyesInBlock(uint32_t seed, int32_t cx, int32_t cy, int mtIndex, const std::vector<Pt3>& pts, const MtFrames& fr,
                 int blockIndex, double density, double fluorescentFraction, std::vector<Dye>& out,
                 const Linkage& linkage, std::vector<LinkageParts>* parts)
{
   if (pts.size() < 2 || blockIndex < 0) return;
   const double total = fr.Length();
   const double blockNm0 = blockIndex * DYE_BLOCK_UM * 1000;
   const double labelledBelow = std::min(1.0, std::max(0.0, density));
   const double ff = std::min(1.0, std::max(0.0, fluorescentFraction));
   if (blockNm0 * NM >= total || !(labelledBelow > 0) || !(ff > 0)) return;
   const uint32_t h1 = DyeH1(seed, cx, cy, mtIndex);
   const double phase = MtSeamPhase(seed, cx, cy, mtIndex);
   const LinkageSetup L(linkage);
   for (int k = 0; k < MT_N_PROTOFILAMENTS; k++) {
      const double off = MtProtofilamentOffsetNm(k);
      const double theta = MtProtofilamentTheta(phase, k);
      const double ct = jsm::cos(theta), st = jsm::sin(theta);
      // Block membership is decided on sNm = off + 8n alone, so every site
      // lands in exactly one block.
      long n = std::max(0L, (long)std::floor((blockNm0 - off) / MT_DIMER_NM) - 1);
      for (;; n++) {
         const double sNm = off + n * MT_DIMER_NM;
         const double blk = std::floor(sNm / (DYE_BLOCK_UM * 1000));
         if (blk < blockIndex) continue;
         if (blk > blockIndex) break;
         const double S = sNm * NM;
         if (S >= total) break;
         const uint32_t label = Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LABEL).a;
         const double u = Unit(label);
         if (u >= labelledBelow) continue;
         if (ff < 1.0 && Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::FLUOR).a) >= ff) continue;
         const double r1 = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LINK_U).a);
         const double r2 = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LINK_PHI).a);
         const double r3 = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LINK_R).a);
         // The site: the axis point at arc S, the protofilament's radial direction in the segment's frame.
         const size_t seg = MtSegmentAt(fr, S);
         const Pt3& ft = fr.T[seg]; const Pt3& fu = fr.U[seg]; const Pt3& fv = fr.V[seg];
         const double f = S - fr.cum[seg];
         const Pt3 c = { pts[seg].x + ft.x * f, pts[seg].y + ft.y * f, pts[seg].z + ft.z * f };
         const Pt3 a = { ct * fu.x + st * fv.x, ct * fu.y + st * fv.y, ct * fu.z + st * fv.z };
         LinkageParts lp;
         const Pt3 pos = LinkedDye(c, a, MT_RADIUS_NM, L, h1, k, (int32_t)n, r1, r2, r3, parts ? &lp : nullptr);
         out.push_back({ pos, mtIndex, k, (int32_t)n, label, theta });
         if (parts) parts->push_back(lp);
      }
   }
}

uint32_t DyeH1(uint32_t seed, int32_t cx, int32_t cy, int mtIndex)
{
   return Pcg4d(seed ^ DYE_SALT, (uint32_t)cx, (uint32_t)cy, (uint32_t)mtIndex).a;
}

uint32_t NpcH1(uint32_t seed, int32_t cx, int32_t cy)
{
   return Pcg4d(seed ^ NPC_DYE_SALT, (uint32_t)cx, (uint32_t)cy, 0u).a;
}

void NpcDyesInBlock(uint32_t seed, int32_t cx, int32_t cy, const std::vector<Npc>& pores, const std::vector<int32_t>& ids,
                    const double* sites, double density, double fluorescentFraction, std::vector<NpcDye>& out,
                    const Linkage& linkage, std::vector<LinkageParts>* parts)
{
   const double labelledBelow = std::min(1.0, std::max(0.0, density));
   const double ff = std::min(1.0, std::max(0.0, fluorescentFraction));
   if (!(labelledBelow > 0) || !(ff > 0)) return;
   const uint32_t h1 = NpcH1(seed, cx, cy);
   const LinkageSetup L(linkage);
   double corner[8][2];
   for (int c = 0; c < 8; c++) { corner[c][0] = jsm::cos(c * jsm::PI / 4); corner[c][1] = jsm::sin(c * jsm::PI / 4); }
   for (int32_t pi : ids) {
      const Npc& q = pores[(size_t)pi];
      const int32_t n = q.cand;
      for (int32_t k = 0; k < NPC_SITES; k++) {
         const uint32_t label = Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LABEL).a;
         if (Unit(label) >= labelledBelow) continue;
         if (ff < 1.0 && Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::FLUOR).a) >= ff) continue;
         const double r1 = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LINK_U).a);
         const double r2 = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LINK_PHI).a);
         const double r3 = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LINK_R).a);
         const double sa = sites[3 * k] * NM, sb = sites[3 * k + 1] * NM, sc = sites[3 * k + 2] * NM;
         const Pt3 at = { q.c.x + sa * q.e1.x + sb * q.e2.x + sc * q.n.x, q.c.y + sa * q.e1.y + sb * q.e2.y + sc * q.n.y,
                          q.c.z + sa * q.e1.z + sb * q.e2.z + sc * q.n.z };
         const double ct = corner[(k & 31) >> 2][0], st = corner[(k & 31) >> 2][1];
         const Pt3 a = { ct * q.e1.x + st * q.e2.x, ct * q.e1.y + st * q.e2.y, ct * q.e1.z + st * q.e2.z };
         LinkageParts lp;
         const Pt3 pos = LinkedDye(at, a, 0, L, h1, k, n, r1, r2, r3, parts ? &lp : nullptr);
         out.push_back({ pos, pi, k, n, label });
         if (parts) parts->push_back(lp);
      }
   }
}

uint32_t LaminH1(uint32_t seed, int32_t cx, int32_t cy)
{
   return Pcg4d(seed ^ LAMIN_DYE_SALT, (uint32_t)cx, (uint32_t)cy, 0u).a;
}

void LaminDyesInBlock(uint32_t seed, int32_t cx, int32_t cy, const std::vector<LaminPoint>& pts, const std::vector<int32_t>& ids,
                      double density, double fluorescentFraction, std::vector<NpcDye>& out, const Linkage& linkage,
                      std::vector<LinkageParts>* parts)
{
   const double labelledBelow = std::min(1.0, std::max(0.0, density));
   const double ff = std::min(1.0, std::max(0.0, fluorescentFraction));
   if (!(labelledBelow > 0) || !(ff > 0)) return;
   const uint32_t h1 = LaminH1(seed, cx, cy);
   const LinkageSetup L(linkage);
   const int32_t k = 0;
   for (int32_t pi : ids) {
      const LaminPoint& q = pts[(size_t)pi];
      const int32_t n = q.cand;
      const uint32_t label = Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LABEL).a;
      if (Unit(label) >= labelledBelow) continue;
      if (ff < 1.0 && Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::FLUOR).a) >= ff) continue;
      const double r1 = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LINK_U).a);
      const double r2 = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LINK_PHI).a);
      const double r3 = Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::LINK_R).a);
      // The binder's direction: uniform (no side of the envelope preferred), drawn at the unused site address k = 1.
      const double au = Unit(Pcg4d(h1, 1u, (uint32_t)n, DYE_CH::LINK_U).a) * 2 - 1;
      const double aphi = Unit(Pcg4d(h1, 1u, (uint32_t)n, DYE_CH::LINK_PHI).a) * 2 * jsm::PI;
      const double as = jsm::sqrt(1 - au * au);
      const Pt3 a = { as * jsm::cos(aphi), as * jsm::sin(aphi), au };
      LinkageParts lp;
      const Pt3 pos = LinkedDye(q.c, a, 0, L, h1, k, n, r1, r2, r3, parts ? &lp : nullptr);
      out.push_back({ pos, pi, k, n, label });
      if (parts) parts->push_back(lp);
   }
}

bool DyeOrientation(uint32_t h1, int32_t k, int32_t n, const Labelling& label, const MtFrames& fr, size_t seg, double theta,
                    Pt3& dir)
{
   const Orientation& o = label.orientation;
   if (o.mode == OrientationMode::Free) return false;
   if (DyeOrientationRandom(h1, k, n, o, dir)) return true;
   const Pt3& t = fr.T[seg]; const Pt3& u = fr.U[seg]; const Pt3& v = fr.V[seg];
   const double ct = jsm::cos(theta), st = jsm::sin(theta);
   const Pt3 r = { ct * u.x + st * v.x, ct * u.y + st * v.y, ct * u.z + st * v.z };            // radial
   dir = DyeOrientationFixed(o, t, r);
   return true;
}

bool DyeOrientationRandom(uint32_t h1, int32_t k, int32_t n, const Orientation& o, Pt3& dir)
{
   if (o.mode != OrientationMode::Random) return false;
   const double cz = 2 * Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::ORIENT_U).a) - 1;
   const double phi = 2 * jsm::PI * Unit(Pcg4d(h1, (uint32_t)k, (uint32_t)n, DYE_CH::ORIENT_PHI).a);
   const double sz = jsm::sqrt(1 - cz * cz);
   dir = { sz * jsm::cos(phi), sz * jsm::sin(phi), cz };
   return true;
}

Pt3 DyeOrientationFixed(const Orientation& o, const Pt3& t, const Pt3& r)
{
   const Pt3 q = { t.y * r.z - t.z * r.y, t.z * r.x - t.x * r.z, t.x * r.y - t.y * r.x };    // T x r
   const double pol = o.polarDeg * jsm::PI / 180, az = o.azimuthDeg * jsm::PI / 180;
   const double sp = jsm::sin(pol), cp = jsm::cos(pol), ca = jsm::cos(az), sa = jsm::sin(az);
   return { cp * t.x + sp * (ca * r.x + sa * q.x), cp * t.y + sp * (ca * r.y + sa * q.y),
            cp * t.z + sp * (ca * r.z + sa * q.z) };
}

const char* ValidateLabelling(const Labelling& l)
{
   const int orient = (int)l.orientation.mode;
   if (orient < 0 || orient > 2) return "orientation is not one of Free, Fixed, Random";
   if (l.motion != 0) return "motion is not implemented yet (only Static)";
   if (l.offTargetCount != 0) return "off-target binding is not implemented yet (offTarget must be empty)";
   return nullptr;
}

bool LabelNotImplemented(const Labelling& l) { return l.motion != 0 || l.offTargetCount != 0; }

} // namespace isc::structure
