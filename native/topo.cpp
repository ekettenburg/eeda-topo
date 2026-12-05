#include <chrono>
// topo.cpp -- planar map for the topological router: constrained Delaunay triangulation of the free copper space of one layer.
// Written for eeda (CC0) from the published description of topology-first routing: obstacle outlines are constrained edges,
// every triangle edge between two free triangles is a "gate" a wire crosses, a gate's capacity follows from its width.
// Exact integer predicates (coordinates in micrometres, __int128 for incircle), incremental Bowyer-Watson insertion with a
// walking point locator, constraint recovery by edge flipping, region classification by flood fill across constraint edges.
extern "C" {
#include "cmm_runtime.h"
static inline double fhypot(double a, double b) { return __builtin_sqrt(a * a + b * b); }   // libm hypot is several times slower and the coordinates here never over/underflow
}
#include <vector>
#include <set>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <random>
#include <math.h>
#include <stdint.h>
#include <algorithm>
#include <stdio.h>
#include <stdlib.h>
#include <array>
#include <queue>
#include "clipper2/clipper.h"

namespace {
typedef long long ll; typedef __int128 i128;
static inline int64_t I(CmmValue v){ return v.tag==CV_INT?v.i: v.tag==CV_FLOAT?(int64_t)v.f: v.tag==CV_BOOL?v.b:0; }
static inline double  F(CmmValue v){ return v.tag==CV_FLOAT?v.f: v.tag==CV_INT?(double)v.i: v.tag==CV_BOOL?v.b:0.0; }

struct P2 { ll x, y; };
static inline ll orient(const P2& a, const P2& b, const P2& c) { i128 d = (i128)(b.x - a.x) * (c.y - a.y) - (i128)(b.y - a.y) * (c.x - a.x); return d > 0 ? 1 : d < 0 ? -1 : 0; }
// > 0 when d lies strictly inside the circle through counter-clockwise a, b, c
static inline int incircle(const P2& a, const P2& b, const P2& c, const P2& d) {
    i128 adx = a.x - d.x, ady = a.y - d.y, bdx = b.x - d.x, bdy = b.y - d.y, cdx = c.x - d.x, cdy = c.y - d.y;
    i128 ad = adx * adx + ady * ady, bd = bdx * bdx + bdy * bdy, cd = cdx * cdx + cdy * cdy;
    i128 det = adx * (bdy * cd - bd * cdy) - ady * (bdx * cd - bd * cdx) + ad * (bdx * cdy - bdy * cdx);
    return det > 0 ? 1 : det < 0 ? -1 : 0;
}

struct Tri { int v[3]; int n[3]; uint8_t alive; uint8_t region; };      // n[i]: neighbour across the edge opposite v[i]
struct Poly { int net; int kind; std::vector<int> vs; };             // kind 1 outline, 2 copper obstacle; vs = vertex ids around

static double g_edgeClr = 0;   // clearance of the board edge (0: same as copper clearance)
struct Topo {
    std::vector<P2> pt; std::vector<Tri> tr; std::vector<int> vtri;   // vertex -> one incident triangle
    std::unordered_map<ll, int> vid; int nReal = 0, superBase = 0;
    struct RawPoly { int net, kind; bool keep; std::vector<P2> pts; }; std::vector<RawPoly> raw; std::vector<int> rawMap;   // polygons as given; build() unions the copper ones
    std::vector<Poly> polys; std::vector<int> vObs;                   // vertex -> obstacle (poly index) or -1
    std::unordered_map<uint64_t, uint8_t> cons;                        // constrained edges: key(min,max) -> kind
    int hint = 0; int dropped = 0;
    // results
    std::vector<int> freeTris;
    // gates and topological state (prepare)
    struct Edge { int v0, v1; int t[2]; int nt; int owner; float cap; float len, mx, my; std::vector<int> order; int8_t ob0 = 0, ob1 = 0; };   // ob0/ob1: the end is on an obstacle (a wire beside it keeps clearance + half its width)
    std::vector<Edge> ed; std::vector<std::array<int,3>> teid; std::vector<std::array<int,3>> corner;   // per triangle: edge ids and corner counts
    std::unordered_map<uint64_t, int> edgePoly;          // obstacle edge -> polygon index
    struct Step { int e; int tri; int corner; };         // gate crossed, triangle entered after it, corner cut there
    std::vector<std::vector<Step>> wires;                // wire id -> steps (empty = not inserted)
    // search scratch
    std::vector<float> g; std::vector<int> gst; std::vector<int> par; std::vector<int> parCorner; int sstamp = 0;
};
static std::vector<Topo*> g_tp; static std::vector<int64_t> g_tp_free;
static Topo* TP(CmmValue v) { int64_t i = I(v); return (i >= 0 && (size_t)i < g_tp.size()) ? g_tp[i] : nullptr; }
static inline uint64_t ekey(int a, int b) { if (a > b) std::swap(a, b); return ((uint64_t)a << 32) | (uint32_t)b; }
static inline int idxOf(const Tri& t, int v) { return t.v[0] == v ? 0 : t.v[1] == v ? 1 : 2; }

static int newTri(Topo* T, int a, int b, int c) { Tri t; t.v[0] = a; t.v[1] = b; t.v[2] = c; t.n[0] = t.n[1] = t.n[2] = -1; t.alive = 1; t.region = 0; T->tr.push_back(t); int id = (int)T->tr.size() - 1; T->vtri[a] = id; T->vtri[b] = id; T->vtri[c] = id; return id; }
static void linkTri(Topo* T, int a, int ea, int b, int eb) { if (a >= 0) T->tr[a].n[ea] = b; if (b >= 0) T->tr[b].n[eb] = a; }
// the triangle (and local edge index) on the other side of directed edge u->w seen from triangle t
static int edgeIdx(const Tri& t, int u, int w) { for (int i = 0; i < 3; i++) { int a = t.v[(i + 1) % 3], b = t.v[(i + 2) % 3]; if ((a == u && b == w) || (a == w && b == u)) return i; } return -1; }

static int locate(Topo* T, const P2& p) {
    int t = T->hint; if (t < 0 || t >= (int)T->tr.size() || !T->tr[t].alive) { t = 0; while (!T->tr[t].alive) t++; }
    for (int guard = 0; guard < (int)T->tr.size() * 2 + 10; guard++) {
        const Tri& tt = T->tr[t]; int moved = -1;
        for (int i = 0; i < 3; i++) { const P2& a = T->pt[tt.v[(i + 1) % 3]]; const P2& b = T->pt[tt.v[(i + 2) % 3]]; if (orient(a, b, p) < 0 && tt.n[i] >= 0) { moved = tt.n[i]; break; } }
        if (moved < 0) return t; t = moved;
    }
    return t;
}
static bool insertPoint(Topo* T, int pid) {
    const P2 p = T->pt[pid]; int t0 = locate(T, p);
    std::vector<int> cav; std::vector<int> stack; stack.push_back(t0); static std::vector<int> mark; static int stamp = 0; if (mark.size() < T->tr.size() + 8) mark.resize(T->tr.size() * 2 + 16, 0); stamp++; mark[t0] = stamp;
    while (!stack.empty()) { int t = stack.back(); stack.pop_back(); cav.push_back(t); const Tri& tt = T->tr[t];
        for (int i = 0; i < 3; i++) { int nb = tt.n[i]; if (nb < 0 || mark[nb] == stamp) continue; const Tri& q = T->tr[nb];
            if (incircle(T->pt[q.v[0]], T->pt[q.v[1]], T->pt[q.v[2]], p) > 0) { mark[nb] = stamp; stack.push_back(nb); } } }
    // boundary edges of the cavity
    struct BE { int a, b, outside; }; std::vector<BE> bd;
    for (int t : cav) { const Tri& tt = T->tr[t]; for (int i = 0; i < 3; i++) { int nb = tt.n[i]; if (nb >= 0 && mark[nb] == stamp) continue; bd.push_back({tt.v[(i + 1) % 3], tt.v[(i + 2) % 3], nb}); } }
    for (int t : cav) T->tr[t].alive = 0;
    std::vector<int> nt(bd.size()); std::unordered_map<int, int> byA;   // first vertex of the boundary edge -> new triangle (edges are ccw around the cavity)
    for (size_t i = 0; i < bd.size(); i++) { nt[i] = newTri(T, pid, bd[i].a, bd[i].b); byA[bd[i].a] = (int)i; }
    for (size_t i = 0; i < bd.size(); i++) {
        int t = nt[i]; Tri& tt = T->tr[t];
        // edge opposite pid (index 0) is a-b: outside neighbour
        if (bd[i].outside >= 0) { int ob = bd[i].outside; int ei = edgeIdx(T->tr[ob], bd[i].a, bd[i].b); tt.n[0] = ob; T->tr[ob].n[ei] = t; }
        // edge opposite a (index 1) is b-pid: neighbour is the triangle whose boundary edge starts at b
        auto it = byA.find(bd[i].b); if (it != byA.end()) { tt.n[1] = nt[it->second]; }
        // edge opposite b (index 2) is pid-a: neighbour is the triangle whose boundary edge ends at a
        // (found when that triangle sets its own n[1]); fill below
    }
    for (size_t i = 0; i < bd.size(); i++) { int nb = T->tr[nt[i]].n[1]; if (nb >= 0) T->tr[nb].n[2] = nt[i]; }
    T->hint = nt.empty() ? 0 : nt[0]; return true;
}

static int findTriWithEdge(Topo* T, int u, int w, int* ei) {
    int t = T->vtri[u]; if (t < 0) return -1;
    // rotate around u
    int start = t; int guard = 0;
    do { const Tri& tt = T->tr[t]; if (tt.alive) { int k = edgeIdx(tt, u, w); if (k >= 0) { *ei = k; return t; } }
        // move to next triangle around u
        int iu = idxOf(tt, u); int nb = tt.n[(iu + 1) % 3]; if (nb < 0 || !T->tr[nb].alive) { nb = tt.n[(iu + 2) % 3]; if (nb < 0) break; }
        t = nb; if (++guard > 100000) break; } while (t != start);
    // fallback: linear scan
    for (size_t i = 0; i < T->tr.size(); i++) { const Tri& tt = T->tr[i]; if (!tt.alive) continue; int k = edgeIdx(tt, u, w); if (k >= 0) { *ei = k; return (int)i; } }
    return -1;
}
// flip the edge shared by triangle t (edge index e) and its neighbour; false when the quadrilateral is not strictly convex
static bool flipEdge(Topo* T, int t, int e) {
    int s = T->tr[t].n[e]; if (s < 0) return false;
    Tri A = T->tr[t], B = T->tr[s];
    int u = A.v[(e + 1) % 3], w = A.v[(e + 2) % 3], a = A.v[e]; int es = edgeIdx(B, u, w); int b = B.v[es];
    if (orient(T->pt[a], T->pt[u], T->pt[b]) <= 0 || orient(T->pt[a], T->pt[b], T->pt[w]) <= 0) return false;
    int nAu = A.n[idxOf(A, w)], nAw = A.n[idxOf(A, u)];     // neighbours across (a,u) and (w,a)
    int bu = B.n[idxOf(B, w)], bw = B.n[idxOf(B, u)];       // neighbours across (u,b) and (b,w)
    Tri& T1 = T->tr[t]; Tri& T2 = T->tr[s];
    T1.v[0] = a; T1.v[1] = u; T1.v[2] = b; T1.n[0] = bu; T1.n[1] = s; T1.n[2] = nAu;
    T2.v[0] = a; T2.v[1] = b; T2.v[2] = w; T2.n[0] = bw; T2.n[1] = nAw; T2.n[2] = t;
    auto fix = [&](int nb, int newT, int va, int vb) { if (nb < 0) return; int k = edgeIdx(T->tr[nb], va, vb); if (k >= 0) T->tr[nb].n[k] = newT; };
    fix(bu, t, u, b); fix(bw, s, b, w); fix(nAu, t, a, u); fix(nAw, s, w, a);
    T->vtri[a] = t; T->vtri[u] = t; T->vtri[b] = t; T->vtri[w] = s;
    return true;
}

static bool onSeg(const P2& a, const P2& b, const P2& c) { return orient(a, b, c) == 0 && std::min(a.x, b.x) <= c.x && c.x <= std::max(a.x, b.x) && std::min(a.y, b.y) <= c.y && c.y <= std::max(a.y, b.y); }

// insert constraint a-b; returns false when it had to be dropped
static bool addConstraint(Topo* T, int a, int b, uint8_t kind, int depth = 0) {
    if (a == b) return true; if (depth > 8) return false;
    auto have = [&](int u, int w) { int e; return findTriWithEdge(T, u, w, &e) >= 0; };
    if (have(a, b)) { auto it = T->cons.find(ekey(a, b)); if (it == T->cons.end()) T->cons[ekey(a, b)] = kind; else if (it->second != kind) it->second = (uint8_t)(it->second | kind); return true; }
    const P2 &pa = T->pt[a], &pb = T->pt[b];
    // a vertex exactly on the open segment splits it
    // walk the fan of a to the triangle whose opposite edge the segment crosses
    int t = T->vtri[a]; int start = t; int cross = -1; int guard = 0;
    do { const Tri& tt = T->tr[t]; int ia = idxOf(tt, a); int u = tt.v[(ia + 1) % 3], w = tt.v[(ia + 2) % 3];
        ll o1 = orient(pa, pb, T->pt[u]), o2 = orient(pa, pb, T->pt[w]);
        if (o1 == 0 && onSeg(pa, pb, T->pt[u]) && u != a && u != b) return addConstraint(T, a, u, kind, depth + 1) && addConstraint(T, u, b, kind, depth + 1);
        if (o2 == 0 && onSeg(pa, pb, T->pt[w]) && w != a && w != b) return addConstraint(T, a, w, kind, depth + 1) && addConstraint(T, w, b, kind, depth + 1);
        if (o1 < 0 && o2 > 0 && orient(T->pt[u], T->pt[w], pb) <= 0) { cross = t; break; }   // segment leaves through edge (u,w), counter-clockwise order a,u,w
        int nb = tt.n[(ia + 2) % 3]; if (nb < 0) break; t = nb; if (++guard > 100000) return false; } while (t != start);
    if (cross < 0) { // try the other rotation direction for robustness
        t = start; guard = 0;
        do { const Tri& tt = T->tr[t]; int ia = idxOf(tt, a); int u = tt.v[(ia + 1) % 3], w = tt.v[(ia + 2) % 3];
            if (orient(pa, pb, T->pt[u]) > 0 && orient(pa, pb, T->pt[w]) < 0) { cross = t; break; }
            int nb = tt.n[(ia + 1) % 3]; if (nb < 0) break; t = nb; if (++guard > 100000) return false; } while (t != start);
        if (cross < 0) return false;
    }
    // collect the edges crossed, walking towards b
    std::vector<std::pair<int,int>> crossed; int cur = cross; int ia = idxOf(T->tr[cur], a); int u = T->tr[cur].v[(ia + 1) % 3], w = T->tr[cur].v[(ia + 2) % 3];
    for (int step = 0; step < 100000; step++) {
        if (T->cons.count(ekey(u, w))) return false;      // crossing another constraint: the segment is dropped
        crossed.push_back({u, w});
        int k = edgeIdx(T->tr[cur], u, w); int nb = T->tr[cur].n[k]; if (nb < 0) return false;
        const Tri& q = T->tr[nb]; int ke = edgeIdx(q, u, w); int x = q.v[ke];
        if (x == b) break;
        ll ox = orient(pa, pb, T->pt[x]);
        if (ox == 0 && onSeg(pa, pb, T->pt[x])) return addConstraint(T, a, x, kind, depth + 1) && addConstraint(T, x, b, kind, depth + 1);
        if (ox > 0) { /* x on the u side? decide by sign relative to u */ }
        ll ou = orient(pa, pb, T->pt[u]);
        if (ox == ou) u = x; else w = x;
        cur = nb;
    }
    // flip until no crossing edge is left
    std::vector<std::pair<int,int>> queue = crossed; std::vector<std::pair<int,int>> fresh; int rounds = 0;
    auto segCross = [&](int p, int q) { const P2 &c = T->pt[p], &d = T->pt[q]; if (p == a || p == b || q == a || q == b) return false; ll o1 = orient(pa, pb, c), o2 = orient(pa, pb, d), o3 = orient(c, d, pa), o4 = orient(c, d, pb); return o1 * o2 < 0 && o3 * o4 < 0; };
    while (!queue.empty() && rounds < 200000) {
        rounds++; auto e = queue.back(); queue.pop_back(); int ei; int t1 = findTriWithEdge(T, e.first, e.second, &ei); if (t1 < 0) continue;
        if (!segCross(e.first, e.second)) continue;
        int s = T->tr[t1].n[ei]; if (s < 0) continue; int ks = edgeIdx(T->tr[s], e.first, e.second); int na = T->tr[t1].v[ei], nb2 = T->tr[s].v[ks];
        if (flipEdge(T, t1, ei)) { if (segCross(na, nb2)) queue.insert(queue.begin(), {na, nb2}); else fresh.push_back({na, nb2}); }
        else queue.insert(queue.begin(), e);
    }
    if (!queue.empty()) return false;
    int e; if (findTriWithEdge(T, a, b, &e) < 0) return false;
    T->cons[ekey(a, b)] = kind; return true;
}

static int addVertex(Topo* T, ll x, ll y) {
    ll key = (x + 4000000000LL) * 8000000000LL + (y + 4000000000LL); auto it = T->vid.find(key); if (it != T->vid.end()) return it->second;
    int id = (int)T->pt.size(); T->pt.push_back({x, y}); T->vtri.push_back(-1); T->vObs.push_back(-1); T->vid[key] = id; return id;
}

// region: 0 outside the board / unknown, 1 free copper-free space, 2 inside an obstacle
static void classify(Topo* T) {
    size_t n = T->tr.size(); std::vector<int> st(n, -1); std::vector<int> stack;
    for (size_t i = 0; i < n; i++) { if (!T->tr[i].alive) continue; bool sup = false; for (int k = 0; k < 3; k++) if (T->tr[i].v[k] >= T->superBase) sup = true; if (sup && st[i] < 0) { st[i] = 0; stack.push_back((int)i); } }
    while (!stack.empty()) { int t = stack.back(); stack.pop_back(); const Tri& tt = T->tr[t];
        for (int i = 0; i < 3; i++) { int nb = tt.n[i]; if (nb < 0 || !T->tr[nb].alive || st[nb] >= 0) continue;
            int a = tt.v[(i + 1) % 3], b = tt.v[(i + 2) % 3]; auto it = T->cons.find(ekey(a, b)); int s = st[t];
            if (it != T->cons.end()) { uint8_t k = it->second; if (k & 1) s = (s == 0) ? 1 : (s == 1 ? 0 : s); else if (k & 2) s = (s == 1) ? 2 : (s == 2 ? 1 : s); }
            st[nb] = s; stack.push_back(nb); } }
    for (size_t i = 0; i < n; i++) { if (!T->tr[i].alive) continue; T->tr[i].region = st[i] < 0 ? 0 : (uint8_t)st[i]; }
}


static inline int cornerOf(const Tri& t, int v) { return idxOf(t, v); }
// build the gate tables: every edge of a free triangle that has a free triangle on the other side, or is the outline of a pad
static void deadEdges(Topo* T, double clr, double wid);
static void prepare(Topo* T, double pitch, double clr = 0.0, double wid = 0.0) {
    std::vector<char> isOut(T->pt.size(), 0); for (auto& P : T->polys) if (P.kind == 1) for (int v : P.vs) isOut[v] = 1;
    T->ed.clear(); T->teid.assign(T->tr.size(), {-1, -1, -1}); T->corner.assign(T->tr.size(), {0, 0, 0}); T->wires.clear();
    std::unordered_map<uint64_t, int> idx;
    for (size_t i = 0; i < T->tr.size(); i++) { const Tri& t = T->tr[i]; if (!t.alive || t.region != 1) continue;
        for (int k = 0; k < 3; k++) {
            int a = t.v[(k + 1) % 3], b = t.v[(k + 2) % 3]; uint64_t key = ekey(a, b); int nb = t.n[k];
            bool freeNb = (nb >= 0 && T->tr[nb].alive && T->tr[nb].region == 1);
            int owner = -1; if (!freeNb) { auto it = T->edgePoly.find(key); if (it == T->edgePoly.end()) continue; owner = it->second; }   // outline / foreign wall: not a gate
            auto f = idx.find(key); int e;
            if (f == idx.end()) { Topo::Edge E; E.v0 = std::min(a, b); E.v1 = std::max(a, b); E.t[0] = (int)i; E.t[1] = -1; E.nt = 1; E.owner = owner;
                const P2 &p0 = T->pt[E.v0], &p1 = T->pt[E.v1]; E.len = (float)(fhypot((double)(p1.x - p0.x), (double)(p1.y - p0.y)) / 1000.0); E.mx = (float)((p0.x + p1.x) * 0.5 / 1000.0); E.my = (float)((p0.y + p1.y) * 0.5 / 1000.0);
                // width: the edge itself; between two different obstacles the distance of each end to the other obstacle's outline
                double w = E.len; int o0 = T->vObs[E.v0], o1 = T->vObs[E.v1];
                auto distToPoly = [&](int v, int po) { double best = 1e18; const Poly& P = T->polys[po]; size_t m = P.vs.size(); const P2& q = T->pt[v];
                    for (size_t j = 0; j < m; j++) { const P2& A = T->pt[P.vs[j]]; const P2& B = T->pt[P.vs[(j + 1) % m]]; double dx = (double)(B.x - A.x), dy = (double)(B.y - A.y), l2 = dx * dx + dy * dy; double tt = l2 > 0 ? ((double)(q.x - A.x) * dx + (double)(q.y - A.y) * dy) / l2 : 0; tt = tt < 0 ? 0 : tt > 1 ? 1 : tt; double ex = A.x + tt * dx - q.x, ey = A.y + tt * dy - q.y; best = std::min(best, sqrt(ex * ex + ey * ey)); } return best / 1000.0; };
                if (o0 >= 0 && o1 >= 0 && o0 != o1) w = std::min(w, std::min(distToPoly(E.v0, o1), distToPoly(E.v1, o0)));
                if (clr > 0) { double red = 0; int ends[2] = {E.v0, E.v1}; for (int k = 0; k < 2; k++) { int v = ends[k]; bool obst = isOut[v]; if (T->vObs[v] >= 0 && T->polys[T->vObs[v]].net != -2) obst = true; if (obst) { red += (isOut[v] ? std::max(clr, g_edgeClr) : clr) + wid / 2.0; if (k == 0) E.ob0 = 1; else E.ob1 = 1; } }
                    E.cap = (w >= red + 0.03) ? (float)floor((w - red - 0.03) / pitch) + 1.0f : 0.0f; if (E.cap < 0) E.cap = 0; }
                else E.cap = (float)floor(w / pitch);
                if (E.cap < 1 && owner >= 0) E.cap = 1;
                T->ed.push_back(E); e = (int)T->ed.size() - 1; idx[key] = e;
            } else { e = f->second; Topo::Edge& E = T->ed[e]; E.t[1] = (int)i; E.nt = 2; }
            T->teid[i][k] = e;
        } }
    if (clr > 0 && wid > 0) deadEdges(T, clr, wid);
    for (auto& E : T->ed) E.order.clear();
}
static const int SLOTS = 16;
struct GStep { int e; int slot; int tri; int corner; };     // gate crossed, slot among the wires on it, triangle entered (-1 = the goal pad), corner cut there
struct SearchOut { bool ok = false; float cost = 0; std::vector<GStep> steps; std::vector<int> blockers; };
// the move from gate ea (slot p, just crossed into triangle t) over gate eb: ranks, feasibility and blockers
struct Move { bool feasible; int pb; float extra; };
static Move moveOver(Topo* T, int t, int ea, int p, int eb, bool relaxed, float crossPen, float capPen, std::vector<int>* blk) {
    Move M{false, 0, 0.f}; const Tri& tt = T->tr[t]; int ia = -1, ib = -1; for (int k = 0; k < 3; k++) { if (T->teid[t][k] == ea) ia = k; if (T->teid[t][k] == eb) ib = k; }
    if (ia < 0 || ib < 0) return M;
    const Topo::Edge &A = T->ed[ea], &B = T->ed[eb]; int third = 3 - ia - ib; int C = tt.v[third];
    int usageA = (int)A.order.size(), usageB = (int)B.order.size(); int r = (C == A.v0) ? p : usageA - p; int cnt = T->corner[t][third];
    if (r > cnt) { if (!relaxed) return M; M.extra += crossPen * (float)(r - cnt);
        if (blk) for (int j = cnt; j < r; j++) { int pos = (C == A.v0) ? j : usageA - 1 - j; if (pos >= 0 && pos < usageA) blk->push_back(A.order[pos]); }
        r = cnt; }
    if (usageB >= (int)B.cap || usageB >= SLOTS - 1) { if (!relaxed) return M; M.extra += capPen; if (blk) for (int w : B.order) blk->push_back(w); }
    int pb = (C == B.v0) ? r : usageB - r; if (pb < 0) pb = 0; if (pb > usageB) pb = usageB; if (pb >= SLOTS) return M;
    M.pb = pb; M.feasible = true; return M;
}
// slot-aware A* over (gate, slot). startPoly/goalPoly: the pad polygons; relaxed: infeasible moves cost extra and the wires in the way are reported
static SearchOut search(Topo* T, int startPoly, int goalPoly, double tx, double ty, bool relaxed, float crossPen, float capPen, float congW, const std::vector<float>* hist) {
    SearchOut R; size_t NE = T->ed.size(); size_t NN = NE * 2 * SLOTS; if (NE == 0) return R;
    if (T->g.size() != NN) { T->g.assign(NN, 0); T->gst.assign(NN, 0); T->par.assign(NN, -1); T->sstamp = 0; }
    T->sstamp++; int ST = T->sstamp;
    typedef std::pair<float, int> QE; std::priority_queue<QE, std::vector<QE>, std::greater<QE>> pq;
    auto heur = [&](int e) { return (float)fhypot(T->ed[e].mx - tx, T->ed[e].my - ty) * 0.97f; };
    for (size_t e = 0; e < NE; e++) { Topo::Edge& E = T->ed[e]; if (E.owner != startPoly || E.nt != 1) continue;
        int u = (int)E.order.size(); if (!relaxed && u >= (int)E.cap) continue;
        for (int p = 0; p <= u && p < SLOTS; p++) { int n = ((int)e * 2 + 0) * SLOTS + p; T->g[n] = 0; T->gst[n] = ST; T->par[n] = -1; pq.push({heur((int)e), n}); } }
    float goalG = 1e30f; int goalNode = -1, goalEdge = -1, goalSlot = 0;
    std::vector<int> scratch;
    while (!pq.empty()) {
        QE q = pq.top(); pq.pop(); int n = q.second; if (q.first >= goalG) break;
        float g = T->g[n]; int p = n % SLOTS; int h = n / SLOTS; int e = h / 2, side = h % 2; if (q.first > g + heur(e) + 1e-3f) continue;   // stale entry
        const Topo::Edge& A = T->ed[e]; int t = A.t[side]; if (t < 0) continue;
        for (int dk = 1; dk <= 2; dk++) {
            int ia = -1; for (int k = 0; k < 3; k++) if (T->teid[t][k] == e) ia = k; if (ia < 0) break;
            int ib = (ia + dk) % 3; int eb = T->teid[t][ib]; if (eb < 0) continue; const Topo::Edge& B = T->ed[eb];
            Move M = moveOver(T, t, e, p, eb, relaxed, crossPen, capPen, nullptr); if (!M.feasible) continue;
            float len = (float)fhypot(A.mx - B.mx, A.my - B.my);
            float ng = g + len * (1.f + congW * ((float)((int)B.order.size() + 1) / std::max(1.f, B.cap))) + M.extra; if (hist && (size_t)eb < hist->size()) ng += (*hist)[eb];
            if (B.owner >= 0 && B.nt == 1) { if (B.owner == goalPoly && ng < goalG) { goalG = ng; goalNode = n; goalEdge = eb; goalSlot = M.pb; } continue; }   // pad terminal: only the goal pad may be entered
            if (B.nt < 2) continue; int sideB = (B.t[0] == t) ? 1 : 0; int nn = (eb * 2 + sideB) * SLOTS + M.pb;
            if (T->gst[nn] == ST && T->g[nn] <= ng) continue; T->g[nn] = ng; T->gst[nn] = ST; T->par[nn] = n; pq.push({ng + heur(eb), nn});
        }
    }
    if (goalNode < 0) return R;
    std::vector<int> nodes; for (int c = goalNode; c >= 0; c = T->par[c]) nodes.push_back(c); std::reverse(nodes.begin(), nodes.end());
    for (size_t i = 0; i < nodes.size(); i++) { int h = nodes[i] / SLOTS; int e = h / 2, side = h % 2; R.steps.push_back({e, nodes[i] % SLOTS, T->ed[e].t[side], 0}); }
    R.steps.push_back({goalEdge, goalSlot, -1, 0});
    { std::vector<int> es; for (auto& st : R.steps) es.push_back(st.e); std::sort(es.begin(), es.end()); if (std::adjacent_find(es.begin(), es.end()) != es.end()) { R.steps.clear(); return R; } }   // a path crossing a gate twice has no consistent insertion
    for (size_t i = 0; i + 1 < R.steps.size(); i++) { int t = R.steps[i].tri; int ia = -1, ib = -1; for (int k = 0; k < 3; k++) { if (T->teid[t][k] == R.steps[i].e) ia = k; if (T->teid[t][k] == R.steps[i + 1].e) ib = k; } R.steps[i].corner = 3 - ia - ib;
        if (relaxed) moveOver(T, t, R.steps[i].e, R.steps[i].slot, R.steps[i + 1].e, true, 0, 0, &R.blockers); }
    std::sort(R.blockers.begin(), R.blockers.end()); R.blockers.erase(std::unique(R.blockers.begin(), R.blockers.end()), R.blockers.end());
    R.cost = goalG; R.ok = true; return R;
}
static void insertWire(Topo* T, int wid, const std::vector<GStep>& st) {
    if ((int)T->wires.size() <= wid) T->wires.resize(wid + 1);
    // positions come from the state the search saw: every gate is crossed once, so inserting them one by one is consistent
    for (auto& s : st) { auto& o = T->ed[s.e].order; int p = std::min<int>(s.slot, (int)o.size()); o.insert(o.begin() + p, wid); }
    std::vector<Topo::Step>& W = T->wires[wid]; W.clear();
    for (auto& s : st) { W.push_back({s.e, s.tri, s.corner}); if (s.tri >= 0) T->corner[s.tri][s.corner]++; }
}
static void removeWire(Topo* T, int wid) {
    if (wid < 0 || (size_t)wid >= T->wires.size()) return;
    for (auto& s : T->wires[wid]) { auto& o = T->ed[s.e].order; auto it = std::find(o.begin(), o.end(), wid); if (it != o.end()) o.erase(it); if (s.tri >= 0) T->corner[s.tri][s.corner]--; }
    T->wires[wid].clear();
}
// ===== multi-layer planning: via sites ==================================================================================
// A via site is a tiny hole (a few micrometres) at the same place in the planar map of every layer. Dormant it takes no room;
// active (a via of net N) its spokes (the gates running to the hole's corners) lose keep-off width, and wires of N may end on
// its hole edges. A route is a chain of pieces, one per layer, joined at sites. Activation never changes the triangulation.
struct MPiece { int layer; std::vector<GStep> steps; };
struct MLOut { bool ok = false; float cost = 0; std::vector<MPiece> pieces; std::vector<int> sites; std::vector<int> blockers; };
struct ConnRec { int sAlt = -1, gAlt = -1; bool has = false; int net = -1; std::vector<int> sp, gp; double tx = 0, ty = 0, air = 0; MLOut plan; };
static double g_tSearch = 0, g_tCommit = 0, g_tRip = 0; static long g_nExpFail = 0, g_nExp = 0, g_nSearch = 0, g_nFail = 0;
static inline double nowMs() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
// ---- Phase 1 of WeaveEngine (plan/candidates.py, select.py, commit.py): K candidate routes per connection and layer, one chosen per connection by iterated conditional modes, committed in regret order ----
struct GPath { std::vector<int> g; std::vector<char> ul; std::unordered_map<int, int> pos; };   // gates crossed in order; ul[i]: the u (v0) end of gate i lies to the left of the direction of travel
struct Cand { int layer = 0; MLOut plan; double cost = 0, score = 0, len = 0; GPath path; std::vector<int> gid; };   // gid: global gate ids (all gates, terminals included)
struct Barrier {   // union-find over obstacle groups: welds are wires (their two end pads) and full gates (their two end obstacles); a weld inside one group closes a loop
    std::unordered_map<int, int> parent; std::unordered_map<int, std::vector<std::pair<int, long long>>> adj;
    int find(int x) { int root = x; for (;;) { auto it = parent.find(root); if (it == parent.end()) { parent[root] = root; break; } if (it->second == root) break; root = it->second; }
        int y = x; for (;;) { auto it = parent.find(y); if (it == parent.end()) { parent[y] = root; break; } if (it->second == root) break; int nx = it->second; it->second = root; y = nx; } return root; }
    bool weld(int a, int b, long long el) { int ra = find(a), rb = find(b); if (ra == rb) return true; parent[ra] = rb; adj[a].push_back({b, el}); adj[b].push_back({a, el}); return false; }
    bool loop(int a, int b, const std::unordered_map<int, std::vector<std::pair<int, long long>>>& extra, std::vector<int>& nodes, std::vector<long long>& els) const {
        if (a == b) { nodes = {a}; els.clear(); return true; }
        std::unordered_map<int, std::pair<int, long long>> prev; prev[a] = {a, -1}; std::vector<int> q{a}; size_t qi = 0;
        while (qi < q.size()) { int x = q[qi++]; std::vector<std::pair<int, long long>> nb; { auto it = adj.find(x); if (it != adj.end()) nb = it->second; } { auto it = extra.find(x); if (it != extra.end()) nb.insert(nb.end(), it->second.begin(), it->second.end()); }
            for (auto& yz : nb) { int y = yz.first; if (prev.count(y)) continue; prev[y] = {x, yz.second};
                if (y == b) { nodes.assign(1, b); els.clear(); int c = y; while (c != a) { auto pr = prev[c]; c = pr.first; nodes.push_back(c); els.push_back(pr.second); } return true; }
                q.push_back(y); } }
        return false; }
};
struct Ph1Conn { bool pending = false, reg = false; int net = -1; std::vector<int> sp, gp, layers; double sx = 0, sy = 0, tx = 0, ty = 0, airLen = 0; std::vector<GPath> air; std::vector<std::vector<int>> demandG; std::vector<Cand> cands; int sel = 0; double regret = 0; };
struct Ph1 { std::vector<Ph1Conn> c; std::vector<float> demand; std::vector<std::vector<int>> airIdx, users, vobs;   // vobs[layer][vertex]: obstacle group (a polygon, -2 the outline)
    int K = 6, restarts = 3; double alpha = 0.5, wD = 0.5, lamX = 2, lamSev = 50, lamConf = 5, presFac = 0.5, pitch = 1; unsigned seed = 1; bool regretOrder = true, lookahead = true, demandOn = true;
    std::vector<Barrier> bars; std::vector<std::vector<GPath>> pools; bool barBuilt = false;
    double msGen = 0, msSel = 0; long nCand = 0, nPairs = 0, placedCorr = 0, placedWide = 0, placedFree = 0, placeFail = 0; };
struct ML {
    std::vector<double> xd;   // extra discs (x, y, r)* for the next traces: copper a trace met that its own triangles do not show (repair, WeaveEngine 13.2)
    double clrG = 0; double curW = 0;   // clearance of the build, trace width of the connection being searched
    std::vector<float> connW;   // trace width per connection (mixed widths: wires on a gate owe each other clearance plus half of each width)
    long capExp = 0;   // strict searches give up after this many expansions (0: no limit); the relaxed search then finds what is in the way
    float hw = 1.0f;   // heuristic weight of the search (>1: weighted A*, much fewer expansions, slightly longer plans that refinement shortens)
    std::vector<ConnRec> conns;
    std::vector<Topo*> L; int nl = 0;
    struct Site { double x = 0, y = 0; int net = -1, refs = 0; std::vector<int> poly; };
    std::vector<Site> sites;
    std::vector<std::vector<int>> sop;                       // [layer][poly] -> site or -1
    std::vector<std::vector<int>> hole;                      // [site*nl+layer] -> hole terminal edges
    std::vector<std::vector<std::pair<int,int>>> spokes;     // [site] -> (layer, edge)
    std::vector<std::vector<float>> capBase;                 // [layer][edge]
    std::vector<std::vector<int>> actNet;                    // [layer][edge] net of an active site at an end, else -1
    std::vector<int> edgeOff; int totalEdges = 0;
    double pitch = 0.3, rho = 0.5, viaCost = 3.0, clr = 0.0, wid = 0.0;
    std::vector<int> wireNet, wireConn, pieceLayer;          // by piece id
    std::vector<std::vector<int>> connPieces, connSites;     // by connection id
    // search table
    struct Rec { uint32_t key, stamp; float g; int par; int term; int8_t tslot; int8_t vc; };
    std::vector<Rec> tab; uint32_t mask = 0, cnt = 0, stamp = 0;
    std::vector<uint32_t> okStamp; std::vector<int8_t> okVal;
    std::vector<std::vector<int>> altS, altG, altSi, altGi;   // [layer] polys a route may also start from / end on (pads already joined to its ends: Weave's 'through'), and the alternative each is
    bool relaxHard = true;   // the relaxed search also refuses gates that can never take the wire (false: it prices them, so it finds a way to every pad)
    bool soft = false;   // negotiation: a full gate costs (capPen per unit of overflow) instead of being refused
    std::vector<std::vector<float>> hist; float histW = 2.0f;   // congestion history per gate, raised wherever a relaxed search had to break a rule
    std::vector<float> pen;    // extra cost per global gate id (candidate generation penalises the gates of the routes found so far); empty: none
    std::vector<char> corr;    // corridor: only these global gates may be crossed (placing a chosen candidate); empty: no restriction
    Ph1* p1 = nullptr; ~ML() { delete p1; }
};
static std::vector<ML*> g_ml; static std::vector<int64_t> g_ml_free;
static ML* MLp(CmmValue v) { int64_t i = I(v); return (i >= 0 && (size_t)i < g_ml.size()) ? g_ml[i] : nullptr; }

static float mlCapWith(ML* M, int l, int e, int asSite, int asNet) {
    Topo* T = M->L[l]; const Topo::Edge& E = T->ed[e]; float c = M->capBase[l][e]; if (E.owner >= 0 && E.nt == 1) return c;
    int vs[2] = {E.v0, E.v1}; double red = 0; int cntR = 0;
    for (int k = 0; k < 2; k++) { int po = T->vObs[vs[k]]; if (po < 0) continue; int s = M->sop[l][po]; if (s < 0) continue; int other = vs[1 - k]; if (T->vObs[other] == po) continue;
        int net = (s == asSite) ? asNet : M->sites[s].net; if (net >= 0) { red += M->rho; cntR++; } }
    if (cntR == 0) return c;
    double len = E.len; double nc = (len >= red) ? floor((len - red) / M->pitch) + 1 : 0; if (nc < c) c = (float)nc; return c;
}
static void mlRecap(ML* M, int l, int e) {
    Topo* T = M->L[l]; Topo::Edge& E = T->ed[e]; E.cap = mlCapWith(M, l, e, -1, -1); int an = -1; int vs[2] = {E.v0, E.v1};
    for (int k = 0; k < 2; k++) { int po = T->vObs[vs[k]]; if (po < 0) continue; int s = M->sop[l][po]; if (s >= 0 && M->sites[s].net >= 0 && T->vObs[vs[1 - k]] != po) an = M->sites[s].net; }
    M->actNet[l][e] = an;
}
static bool mlCanActivate(ML* M, int s, int net) {
    for (auto& sp : M->spokes[s]) { int l = sp.first, e = sp.second; float nc = mlCapWith(M, l, e, s, net); const auto& o = M->L[l]->ed[e].order; int foreign = 0; for (int w : o) if (M->wireNet[w] != net) foreign++; if (foreign > (int)nc) return false; }
    return true;
}
static void mlSetSite(ML* M, int s, int net) { M->sites[s].net = net; for (auto& sp : M->spokes[s]) mlRecap(M, sp.first, sp.second); }
static void mlSiteBlockers(ML* M, int s, int net, std::vector<int>* blk) {
    for (auto& sp : M->spokes[s]) { const auto& o = M->L[sp.first]->ed[sp.second].order; for (int w : o) if (M->wireNet[w] != net && M->wireConn[w] >= 0) blk->push_back(M->wireConn[w]); }
}
static void mlRipConn(ML* M, int ci) {
    if (ci < 0 || (size_t)ci >= M->connPieces.size()) return;
    for (int pid : M->connPieces[ci]) removeWire(M->L[M->pieceLayer[pid]], pid);
    M->connPieces[ci].clear();
    for (int s : M->connSites[ci]) { if (--M->sites[s].refs <= 0) { M->sites[s].refs = 0; mlSetSite(M, s, -1); } }
    M->connSites[ci].clear();
}


static inline uint32_t hsh(uint32_t k) { k ^= k >> 16; k *= 0x7feb352dU; k ^= k >> 15; k *= 0x846ca68bU; k ^= k >> 16; return k; }
static ML::Rec* mlFind(ML* M, uint32_t key, bool create) {
    uint32_t h = hsh(key) & M->mask;
    while (true) { ML::Rec& r = M->tab[h]; if (r.stamp != M->stamp) { if (!create) return nullptr; if (M->cnt * 10 > (M->mask + 1) * 6) return nullptr; r.stamp = M->stamp; r.key = key; r.g = 1e30f; r.par = -1; r.term = -1; r.tslot = 0; r.vc = 0; M->cnt++; return &r; } if (r.key == key) return &r; h = (h + 1) & M->mask; }
}
static int mlLayerOfGid(ML* M, int gid) { int l = 0; while (l + 1 < M->nl && gid >= M->edgeOff[l + 1]) l++; return l; }

// effective capacity of gate e on layer l for a wire of `net`
static inline float effCap(ML* M, int l, int e, int net) { return M->actNet[l][e] == net ? M->capBase[l][e] : M->L[l]->ed[e].cap; }
static inline double wireW(ML* M, int w) { size_t cj = (size_t)w / 8; return (cj < M->connW.size() && M->connW[cj] > 0) ? M->connW[cj] : M->curW; }
// does a wire of width curW and `net` fit on gate e of layer l at slot p, given the widths of the wires already there (each neighbour keeps clearance + half of both widths)?
static bool widthFits(ML* M, int l, int e, int p, int net) {
    const Topo::Edge& E = M->L[l]->ed[e]; if (M->clrG <= 0 || M->curW <= 0) return true; const auto& o = E.order; int n = (int)o.size();
    std::vector<int> ord; ord.reserve(n + 1); for (int i = 0; i < n; i++) { if (i == p) ord.push_back(-1); ord.push_back(o[i]); } if (p >= n) ord.push_back(-1);
    auto netOf = [&](int w) { return w < 0 ? net : M->wireNet[w]; }; auto wOf = [&](int w) { return w < 0 ? M->curW : wireW(M, w); };
    double need = 0; for (size_t i = 0; i + 1 < ord.size(); i++) { if (netOf(ord[i]) != netOf(ord[i + 1])) need += M->clrG + (wOf(ord[i]) + wOf(ord[i + 1])) / 2.0; }
    if (E.ob0) need += M->clrG + wOf(ord.front()) / 2.0; if (E.ob1) need += M->clrG + wOf(ord.back()) / 2.0;
    return need + 0.03 <= E.len;
}
static const int g_hardCap = getenv("EEDA_HARDCAP") ? atoi(getenv("EEDA_HARDCAP")) : 1;
static Move moveOverML(ML* M, int l, int t, int ea, int p, int eb, bool relaxed, float crossPen, float capPen, int net, std::vector<int>* blk, std::vector<int>* viol = nullptr) {
    Topo* T = M->L[l]; Move R{false, 0, 0.f}; const Tri& tt = T->tr[t]; int ia = -1, ib = -1; for (int k = 0; k < 3; k++) { if (T->teid[t][k] == ea) ia = k; if (T->teid[t][k] == eb) ib = k; }
    if (ia < 0 || ib < 0) return R;
    const Topo::Edge &A = T->ed[ea], &B = T->ed[eb]; int third = 3 - ia - ib; int C = tt.v[third];
    int usageA = (int)A.order.size(), usageB = (int)B.order.size(); int r = (C == A.v0) ? p : usageA - p; int cnt = T->corner[t][third];
    if (r > cnt) { if (!relaxed) return R; R.extra += crossPen * (float)(r - cnt); if (viol) viol->push_back(M->edgeOff[l] + ea);
        if (blk) for (int j = cnt; j < r; j++) { int pos = (C == A.v0) ? j : usageA - 1 - j; if (pos >= 0 && pos < usageA) { int w = A.order[pos]; if (M->wireConn[w] >= 0) blk->push_back(M->wireConn[w]); } }
        r = cnt; }
    if (effCap(M, l, eb, net) < 1.0f && g_hardCap == 1 && (!relaxed || M->relaxHard)) return R;
    if (effCap(M, l, eb, net) < 1.0f && g_hardCap == 2 && relaxed) R.extra += capPen * 3.f;   // a gate this narrow can never take the wire: no rip-up frees it
    if (usageB >= (int)effCap(M, l, eb, net) || usageB >= SLOTS - 1) { if (!relaxed && !(M->soft && usageB < SLOTS - 1)) return R; R.extra += (M->soft && !relaxed) ? capPen * (float)(usageB + 1 - (int)effCap(M, l, eb, net)) : capPen; if (viol) viol->push_back(M->edgeOff[l] + eb); if (blk) for (int w : B.order) if (M->wireConn[w] >= 0) blk->push_back(M->wireConn[w]); }
    int pb = (C == B.v0) ? r : usageB - r; if (pb < 0) pb = 0; if (pb > usageB) pb = usageB; if (pb >= SLOTS) return R;
    if (B.owner < 0 && B.nt == 2 && !widthFits(M, l, eb, pb, net)) { if (!relaxed && !M->soft) return R; R.extra += capPen; if (viol) viol->push_back(M->edgeOff[l] + eb); if (blk) for (int w : B.order) if (M->wireConn[w] >= 0) blk->push_back(M->wireConn[w]); }
    R.pb = pb; R.feasible = true; return R;
}

static void mlEnsureAlt(ML* M) { if ((int)M->altS.size() != M->nl) { M->altS.assign(M->nl, {}); M->altG.assign(M->nl, {}); M->altSi.assign(M->nl, {}); M->altGi.assign(M->nl, {}); } }
static MLOut mlSearch(ML* M, int net, const std::vector<int>& sp, const std::vector<int>& gp, double tx, double ty, bool relaxed, float crossPen, float capPen, float congW, int maxVias) {
    mlEnsureAlt(M); MLOut R; M->stamp++; M->cnt = 0; if (M->stamp == 0) { for (auto& r : M->tab) r.stamp = 0; M->stamp = 1; }
    if (M->okStamp.size() != M->sites.size()) { M->okStamp.assign(M->sites.size(), 0); M->okVal.assign(M->sites.size(), 0); }
    typedef std::pair<float, uint32_t> QE; std::priority_queue<QE, std::vector<QE>, std::greater<QE>> pq;
    auto heur = [&](int l, int e) { const Topo::Edge& E = M->L[l]->ed[e]; return (float)fhypot(E.mx - tx, E.my - ty) * 0.97f * M->hw; };
    auto keyOf = [&](int l, int e, int side, int p) { return (uint32_t)(((M->edgeOff[l] + e) * 2 + side) * SLOTS + p); };
    for (int l = 0; l < M->nl; l++) { if (sp[l] < 0 && M->altS[l].empty()) continue; Topo* T = M->L[l];
        for (size_t e = 0; e < T->ed.size(); e++) { Topo::Edge& E = T->ed[e]; if (!M->corr.empty() && !M->corr[M->edgeOff[l] + (int)e]) continue; if (E.nt != 1 || E.owner < 0 || !(E.owner == sp[l] || (!M->altS[l].empty() && std::find(M->altS[l].begin(), M->altS[l].end(), E.owner) != M->altS[l].end()))) continue;
            int u = (int)E.order.size(); if (!relaxed && u >= (int)effCap(M, l, (int)e, net)) continue;
            for (int p = 0; p <= u && p < SLOTS; p++) { ML::Rec* r = mlFind(M, keyOf(l, (int)e, 0, p), true); if (!r) continue; r->g = 0; pq.push({heur(l, (int)e), r->key}); } } }
    long expStart = g_nExp; float goalG = 1e30f; uint32_t goalKey = 0; bool haveGoal = false; int goalEdge = -1, goalSlot = 0, goalLayer = 0;
    while (!pq.empty()) {
        QE q = pq.top(); pq.pop(); if (q.first >= goalG) break; g_nExp++; if (!relaxed && M->capExp > 0 && (g_nExp - expStart) > M->capExp) break;
        uint32_t key = q.second; ML::Rec* rec = mlFind(M, key, false); if (!rec) continue; float g = rec->g;
        int p = key % SLOTS; int h = key / SLOTS; int side = h % 2; int gid = h / 2; int l = mlLayerOfGid(M, gid); int e = gid - M->edgeOff[l];
        if (q.first > g + heur(l, e) + 1e-3f) continue;
        Topo* T = M->L[l]; const Topo::Edge& A = T->ed[e]; int t = A.t[side]; if (t < 0) continue; int8_t vcHere = rec->vc;
        for (int dk = 1; dk <= 2; dk++) {
            int ia = -1; for (int k = 0; k < 3; k++) if (T->teid[t][k] == e) ia = k; if (ia < 0) break;
            int ib = (ia + dk) % 3; int eb = T->teid[t][ib]; if (eb < 0) continue; const Topo::Edge& B = T->ed[eb];
            int gB = M->edgeOff[l] + eb; if (!M->corr.empty() && !M->corr[gB]) continue;
            Move m = moveOverML(M, l, t, e, p, eb, relaxed, crossPen, capPen, net, nullptr); if (!m.feasible) continue;
            float len = (float)fhypot(A.mx - B.mx, A.my - B.my);
            float ng = g + len * (1.f + congW * ((float)((int)B.order.size() + 1) / std::max(1.f, B.cap))) + m.extra + M->hist[l][eb] * M->histW + (M->pen.empty() ? 0.f : M->pen[gB]);
            if (B.owner >= 0 && B.nt == 1) {
                if (B.owner == gp[l] || (!M->altG[l].empty() && std::find(M->altG[l].begin(), M->altG[l].end(), B.owner) != M->altG[l].end())) { if (ng < goalG) { goalG = ng; goalKey = key; haveGoal = true; goalEdge = eb; goalSlot = m.pb; goalLayer = l; } continue; }
                int s = M->sop[l][B.owner]; if (s < 0 || vcHere >= maxVias) continue;
                // via hop: needs a site that is dormant and fits, or already a via of this net
                int ok;
                if (M->sites[s].net == net) ok = 1; else if (M->sites[s].net >= 0) ok = 0; else { if (M->okStamp[s] != M->stamp) { M->okStamp[s] = M->stamp; M->okVal[s] = mlCanActivate(M, s, net) ? 1 : 0; } ok = M->okVal[s]; }
                float hopG = ng + (float)M->viaCost; if (!ok) { if (!relaxed) continue; hopG += capPen; }
                for (int l2 = 0; l2 < M->nl; l2++) { if (l2 == l) continue; const auto& he = M->hole[(size_t)s * M->nl + l2];
                    for (int he_e : he) { Topo* T2 = M->L[l2]; const Topo::Edge& H = T2->ed[he_e]; if (H.nt != 1) continue; if (!M->corr.empty() && !M->corr[M->edgeOff[l2] + he_e]) continue; int u = (int)H.order.size(); if (u >= (int)M->capBase[l2][he_e]) continue;
                        for (int p2 = 0; p2 <= u && p2 < SLOTS; p2++) { ML::Rec* r2 = mlFind(M, keyOf(l2, he_e, 0, p2), true); if (!r2) continue; if (r2->g <= hopG) continue; r2->g = hopG; r2->par = (int)key; r2->term = M->edgeOff[l] + eb; r2->tslot = (int8_t)m.pb; r2->vc = vcHere + 1; pq.push({hopG + heur(l2, he_e), r2->key}); } } }
                continue; }
            if (B.nt < 2) continue; int sideB = (B.t[0] == t) ? 1 : 0; uint32_t nk = keyOf(l, eb, sideB, m.pb);
            ML::Rec* r = mlFind(M, nk, true); if (!r) continue; if (r->g <= ng) continue; r->g = ng; r->par = (int)key; r->term = -1; r->vc = vcHere; pq.push({ng + heur(l, eb), nk});
        }
    }
    if (!haveGoal) return R;
    // read back: chain of nodes from the goal to the start, cut into pieces where a hop happened
    std::vector<uint32_t> chain; { uint32_t k = goalKey; while (true) { chain.push_back(k); ML::Rec* r = mlFind(M, k, false); if (!r || r->par < 0) break; k = (uint32_t)r->par; if (chain.size() > 100000) return R; } }
    std::reverse(chain.begin(), chain.end());
    MPiece cur; cur.layer = -1; std::vector<MPiece> pcs;
    for (size_t i = 0; i < chain.size(); i++) {
        uint32_t k = chain[i]; int p = k % SLOTS; int h = k / SLOTS; int gid = h / 2; int l = mlLayerOfGid(M, gid); int e = gid - M->edgeOff[l]; int side = h % 2; ML::Rec* r = mlFind(M, k, false);
        if (r && r->term >= 0 && i > 0) { int tg = r->term; int tl = mlLayerOfGid(M, tg); int te = tg - M->edgeOff[tl]; cur.steps.push_back({te, r->tslot, -1, 0}); pcs.push_back(cur); cur = MPiece(); R.sites.push_back(M->sop[tl][M->L[tl]->ed[te].owner]); }
        cur.layer = l; cur.steps.push_back({e, p, M->L[l]->ed[e].t[side], 0});
    }
    cur.steps.push_back({goalEdge, goalSlot, -1, 0}); pcs.push_back(cur);
    for (auto& pc : pcs) { Topo* T = M->L[pc.layer];
        std::vector<int> es; for (auto& st : pc.steps) es.push_back(st.e); std::sort(es.begin(), es.end()); if (std::adjacent_find(es.begin(), es.end()) != es.end()) return R;
        for (size_t i = 0; i + 1 < pc.steps.size(); i++) { int t = pc.steps[i].tri; int ia = -1, ib = -1; for (int k = 0; k < 3; k++) { if (T->teid[t][k] == pc.steps[i].e) ia = k; if (T->teid[t][k] == pc.steps[i + 1].e) ib = k; } if (ia < 0 || ib < 0) return R; pc.steps[i].corner = 3 - ia - ib;
            if (relaxed) { std::vector<int> vi; moveOverML(M, pc.layer, t, pc.steps[i].e, pc.steps[i].slot, pc.steps[i + 1].e, true, 0, 0, net, &R.blockers, &vi); for (int g : vi) { int gl = mlLayerOfGid(M, g); M->hist[gl][g - M->edgeOff[gl]] += 1.0f; } } } }
    for (size_t a = 0; a < pcs.size(); a++) for (size_t b = a + 1; b < pcs.size(); b++) if (pcs[a].layer == pcs[b].layer) { for (auto& x : pcs[a].steps) for (auto& y : pcs[b].steps) if (x.e == y.e) return R; }
    { std::vector<int> ss = R.sites; std::sort(ss.begin(), ss.end()); if (std::adjacent_find(ss.begin(), ss.end()) != ss.end()) return R; }
    if (relaxed) for (int s : R.sites) { if (M->sites[s].net != net && !(M->sites[s].net < 0 && mlCanActivate(M, s, net))) mlSiteBlockers(M, s, net, &R.blockers); }
    std::sort(R.blockers.begin(), R.blockers.end()); R.blockers.erase(std::unique(R.blockers.begin(), R.blockers.end()), R.blockers.end());
    R.pieces = pcs; R.cost = goalG; R.ok = true; return R;
}

// ---- geometry realisation: the rubber band with thickness ----
// Each wire is pulled taut on its own through the windows its gates leave it. A window on a gate is the stretch between the keep-off
// discs of the two gate ends; a disc's radius is what the wire owes the obstacle plus what it owes the wires between it and the vertex
// (known from the order on the gates alone), so two wires round one vertex are concentric and a pitch apart. Chords that would cut a disc
// get a contact point on the disc, and the band is pulled again: the result is tangent lines and arcs (as short chords).
struct V2 { double x, y; };
static double segPolyDist(Topo* T, const Poly& P, V2 a, V2 b);
static inline double d2(V2 a, V2 b) { return fhypot(a.x - b.x, a.y - b.y); }
static double segDist(V2 a, V2 b, V2 p, V2* foot) { double dx = b.x - a.x, dy = b.y - a.y, l2 = dx * dx + dy * dy; double t = l2 > 0 ? ((p.x - a.x) * dx + (p.y - a.y) * dy) / l2 : 0; t = t < 0 ? 0 : t > 1 ? 1 : t; V2 f{a.x + t * dx, a.y + t * dy}; if (foot) *foot = f; return d2(f, p); }
struct BPt { V2 p; int kind; int gate; V2 c; double r; int tri; };   // kind 0 fixed end, 1 on gate window, 2 contact on a disc; tri = triangle the segment after this point lies in (-1: none)
static void exitFix(Topo* T, int wnet, double w, double clr, std::vector<V2>& pts);
static bool mlTrace(ML* M, int ci, int kpiece, V2 S, V2 G, double w, double clr, double extra, int wnet, std::vector<V2>& out) {
    int pid = ci * 8 + kpiece; if ((size_t)pid >= M->pieceLayer.size()) return false; int l = M->pieceLayer[pid]; Topo* T = M->L[l]; if ((size_t)pid >= T->wires.size()) return false;
    const auto& steps = T->wires[pid]; int m = (int)steps.size(); if (m < 2) return false; double eps = 0.004 + extra;
    auto vpt = [&](int v) { return V2{T->pt[v].x / 1000.0, T->pt[v].y / 1000.0}; };
    std::vector<char> isOut(T->pt.size(), 0); for (auto& P : T->polys) if (P.kind == 1) for (int v : P.vs) isOut[v] = 1;   // (cheap enough per wire for the sizes seen; cache later)
    auto keep = [&](int v, bool terminal) -> double { if (terminal) return 0.0; int po = T->vObs[v]; if (isOut[v]) return std::max(clr, g_edgeClr) + w / 2.0 + eps;
        if (po >= 0) { if (T->polys[po].net == -2) { int s = M->sop[l][po]; if (s >= 0 && M->sites[s].net >= 0 && M->sites[s].net != wnet) return M->rho + eps; return 0.0; } if (wnet >= 0 && T->polys[po].net == wnet) return 0.0; return clr + w / 2.0 + eps; } return 0.0; };
    struct GI { int v0, v1; V2 p0, p1, A, B; double r0, r1; }; std::vector<GI> gi(m);
    for (int i = 0; i < m; i++) { const Topo::Edge& E = T->ed[steps[i].e]; GI g; g.v0 = E.v0; g.v1 = E.v1; g.p0 = vpt(E.v0); g.p1 = vpt(E.v1); const auto& o = E.order; int p = -1, n = (int)o.size(); for (int j = 0; j < n; j++) if (o[j] == pid) p = j; if (p < 0) return false;
        bool term = (i == 0 || i == m - 1); double r0 = keep(E.v0, term), r1 = keep(E.v1, term);
        // a gate end on an obstacle: the window must start where the wire is the clearance away from the obstacle's EDGES at that corner,
        // not just from the corner (a slanted gate leaves only r*sin(angle) to the edge)
        auto angF = [&](int v, int u) { double f = 1.0; for (int k = 0; k < E.nt; k++) { const Tri& tt = T->tr[E.t[k]]; int w = -1; for (int c = 0; c < 3; c++) if (tt.v[c] != v && tt.v[c] != u) w = tt.v[c]; if (w < 0 || !T->cons.count(ekey(v, w))) continue;
                V2 pv = vpt(v), pu = vpt(u), pw = vpt(w); double ax = pu.x - pv.x, ay = pu.y - pv.y, bx = pw.x - pv.x, by = pw.y - pv.y; double la = fhypot(ax, ay), lb = fhypot(bx, by); if (la < 1e-9 || lb < 1e-9) continue;
                double c = (ax * bx + ay * by) / (la * lb); if (c <= 0) continue; double sn = sqrt(std::max(0.0, 1 - c * c)); f = std::max(f, 1.0 / std::max(sn, 0.25)); } return f; };
        double wf0 = (r0 > 0) ? angF(E.v0, E.v1) : 1.0, wf1 = (r1 > 0) ? angF(E.v1, E.v0) : 1.0; double kw0 = r0 * wf0 - r0, kw1 = r1 * wf1 - r1;
        for (int j = 0; j < n; j++) { if (j == p) continue; int wj = o[j]; size_t cj = (size_t)wj / 8; double wjW = (cj < M->connW.size() && M->connW[cj] > 0) ? M->connW[cj] : w; double owe = (M->wireNet[wj] == wnet) ? 0.0 : clr + w / 2.0 + wjW / 2.0 + eps; if (j < p) r0 += owe; else r1 += owe; }
        g.r0 = r0; g.r1 = r1; double wr0 = r0 + kw0, wr1 = r1 + kw1; double L = d2(g.p0, g.p1); double ux = (g.p1.x - g.p0.x) / L, uy = (g.p1.y - g.p0.y) / L;
        if (wr0 + wr1 >= L) { double t = (wr0 + wr1) > 0 ? wr0 / (wr0 + wr1) : 0.5; g.A = g.B = V2{g.p0.x + ux * L * t, g.p0.y + uy * L * t}; }
        else { g.A = V2{g.p0.x + ux * wr0, g.p0.y + uy * wr0}; g.B = V2{g.p1.x - ux * wr1, g.p1.y - uy * wr1}; }
        // Weave's exit window: a stub from the pad anchor to the crossing must keep its clearance from the neighbouring pads, so only the part of
        // the pad edge it can reach that way is usable (fine-pitch parts: the gap between pads is narrower than the stub allows)
        static const bool nowin = getenv("EEDA_NOWIN") != nullptr;
        if (!nowin && term && E.owner >= 0 && E.nt == 1 && L > 1e-9) { V2 c = (i == 0) ? S : G; double need = clr + w / 2.0 - 0.002; const int NS = 17; char ok[NS]; int nok = 0;
            double cx0 = std::min(g.p0.x, g.p1.x) - need - 0.3, cx1 = std::max(g.p0.x, g.p1.x) + need + 0.3, cy0 = std::min(g.p0.y, g.p1.y) - need - 0.3, cy1 = std::max(g.p0.y, g.p1.y) + need + 0.3;
            std::vector<int> fo; for (size_t j = 0; j < T->polys.size(); j++) { const Poly& Q = T->polys[j]; if ((int)j == E.owner || Q.kind != 2 || Q.net == -2 || Q.vs.size() < 3) continue; if (wnet >= 0 && Q.net == wnet) continue;
                double bx0 = 1e30, by0 = 1e30, bx1 = -1e30, by1 = -1e30; for (int v : Q.vs) { V2 q = vpt(v); bx0 = std::min(bx0, q.x); by0 = std::min(by0, q.y); bx1 = std::max(bx1, q.x); by1 = std::max(by1, q.y); }
                if (bx1 < cx0 || bx0 > cx1 || by1 < cy0 || by0 > cy1) continue; fo.push_back((int)j); }
            if (!fo.empty()) { for (int k = 0; k < NS; k++) { double f = (double)k / (NS - 1); V2 q{g.p0.x + f * (g.p1.x - g.p0.x), g.p0.y + f * (g.p1.y - g.p0.y)}; ok[k] = 1;
                    for (int j : fo) if (segPolyDist(T, T->polys[j], c, q) < need) { ok[k] = 0; break; } nok += ok[k]; }
                if (nok > 0 && nok < NS) { int bs = 0, be = 0, st = -1; for (int k = 0; k <= NS; k++) { bool gd = k < NS && ok[k]; if (gd && st < 0) st = k; else if (!gd && st >= 0) { if (k - st > be - bs) { bs = st; be = k; } st = -1; } }
                    double f0 = (double)bs / (NS - 1), f1 = (double)(be - 1) / (NS - 1); double ta = ((g.A.x - g.p0.x) * ux + (g.A.y - g.p0.y) * uy) / L, tb = ((g.B.x - g.p0.x) * ux + (g.B.y - g.p0.y) * uy) / L;
                    double na = std::max(ta, f0), nb = std::min(tb, f1); if (na > nb) na = nb = (f0 + f1) / 2; g.A = V2{g.p0.x + ux * L * na, g.p0.y + ux * 0 + uy * L * na}; g.B = V2{g.p0.x + ux * L * nb, g.p0.y + uy * L * nb}; } } }
        gi[i] = g; }
    std::vector<BPt> P; P.push_back({S, 0, -1, {0, 0}, 0, -1});
    for (int i = 0; i < m; i++) { V2 mid{(gi[i].A.x + gi[i].B.x) / 2, (gi[i].A.y + gi[i].B.y) / 2}; P.push_back({mid, 1, i, {0, 0}, 0, (i + 1 < m) ? steps[i].tri : -1}); }
    P.push_back({G, 0, -1, {0, 0}, 0, -1});
    // discs of the triangle after gate i: its three vertices with the radius of the gate they end (gate i, else gate i+1)
    auto discsOf = [&](int i, std::vector<std::pair<V2, double>>& ds) { ds.clear(); int t = steps[i].tri; if (t < 0 || i + 1 >= m) return; const Tri& tt = T->tr[t];
        for (int c = 0; c < 3; c++) { int v = tt.v[c]; double r = -1; if (gi[i].v0 == v) r = gi[i].r0; else if (gi[i].v1 == v) r = gi[i].r1; if (gi[i + 1].v0 == v) r = std::max(r, gi[i + 1].r0); else if (gi[i + 1].v1 == v) r = std::max(r, gi[i + 1].r1); if (r > 0) ds.push_back({vpt(v), r}); } };
    std::vector<std::pair<V2, double>> ds;
    auto relax = [&](int sweeps) { for (int s = 0; s < sweeps; s++) { double moved = 0; for (size_t i = 1; i + 1 < P.size(); i++) { BPt& q = P[i]; V2 a = P[i - 1].p, b = P[i + 1].p; V2 np{q.p.x + 1.7 * ((a.x + b.x) / 2 - q.p.x), q.p.y + 1.7 * ((a.y + b.y) / 2 - q.p.y)};
            if (q.kind == 1) { const GI& g = gi[q.gate]; double dx = g.B.x - g.A.x, dy = g.B.y - g.A.y, l2 = dx * dx + dy * dy; double t = l2 > 1e-18 ? ((np.x - g.A.x) * dx + (np.y - g.A.y) * dy) / l2 : 0; t = t < 0 ? 0 : t > 1 ? 1 : t; np = V2{g.A.x + t * dx, g.A.y + t * dy}; }
            else if (q.kind == 2) { double dd = d2(np, q.c); if (dd < q.r) { if (dd < 1e-9) np = V2{q.c.x + q.r, q.c.y}; else np = V2{q.c.x + (np.x - q.c.x) * q.r / dd, q.c.y + (np.y - q.c.y) * q.r / dd}; } }
            moved = std::max(moved, d2(np, q.p)); q.p = np; } if (moved < 1e-6) break; } };
    // exact start (WeaveEngine's funnel, 13.1): the shortest path from S to G through every gate's window [A, B]; the relaxation then only
    // has the discs to wrap. Started from the gate midpoints, the relaxation could settle in a zigzag that crossed neighbouring wires.
    static const bool nofun = getenv("EEDA_NOFUNNEL") != nullptr || (getenv("EEDA_FUNNEL") && atoi(getenv("EEDA_FUNNEL")) == 0);
    bool funneled = false, skipRelax = false;
    if (!nofun) {
        auto cr = [](V2 a, V2 b, V2 c) { return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x); };
        std::vector<V2> PL(m + 2), PR(m + 2); PL[0] = PR[0] = S; PL[m + 1] = PR[m + 1] = G; bool okf = true;
        std::vector<V2> CL(m + 2, S), CR(m + 2, S); std::vector<double> RL(m + 2, 0.0), RR(m + 2, 0.0);
        for (int i = 0; i < m; i++) { V2 w3; int t = steps[i].tri; bool have = false;
            if (t >= 0) { const Tri& tt = T->tr[t]; for (int c = 0; c < 3; c++) if (tt.v[c] != gi[i].v0 && tt.v[c] != gi[i].v1) { w3 = vpt(tt.v[c]); have = true; } }
            if (!have) w3 = G;
            double o = cr(gi[i].p0, gi[i].p1, w3); if (fabs(o) < 1e-12) { okf = false; break; }
            // travel goes to the w3 side of p0->p1: if w3 is left of p0->p1, p0 is on the left of the travel
            double ra = (gi[i].r0 > 0) ? d2(gi[i].A, gi[i].p0) : 0.0, rb = (gi[i].r1 > 0) ? d2(gi[i].B, gi[i].p1) : 0.0;
            if (o > 0) { PL[i + 1] = gi[i].A; PR[i + 1] = gi[i].B; CL[i + 1] = gi[i].p0; RL[i + 1] = ra; CR[i + 1] = gi[i].p1; RR[i + 1] = rb; }
            else { PL[i + 1] = gi[i].B; PR[i + 1] = gi[i].A; CL[i + 1] = gi[i].p1; RL[i + 1] = rb; CR[i + 1] = gi[i].p0; RR[i + 1] = ra; } }
        if (okf) {
            std::vector<V2> path; std::vector<int> pidx, pside; path.push_back(S); pidx.push_back(0); pside.push_back(0);
            V2 apex = S, lft = S, rgt = S; int ai = 0, li = 0, ri = 0; int guard = 0;
            for (int i = 1; i <= m + 1 && guard < 100000; i++, guard++) {
                V2 pl = PL[i], pr = PR[i];
                // right side
                if (cr(apex, rgt, pr) >= 0) {
                    if ((apex.x == rgt.x && apex.y == rgt.y) || cr(apex, lft, pr) < 0) { rgt = pr; ri = i; }
                    else { path.push_back(lft); pidx.push_back(li); pside.push_back(1); apex = lft; ai = li; rgt = apex; ri = ai; i = ai; continue; } }
                // left side
                if (cr(apex, lft, pl) <= 0) {
                    if ((apex.x == lft.x && apex.y == lft.y) || cr(apex, rgt, pl) > 0) { lft = pl; li = i; }
                    else { path.push_back(rgt); pidx.push_back(ri); pside.push_back(2); apex = rgt; ai = ri; lft = apex; li = ai; i = ai; continue; } }
            }
            path.push_back(G); pidx.push_back(m + 1); pside.push_back(0);
            static const bool direct = !(getenv("EEDA_FUNNEL") && atoi(getenv("EEDA_FUNNEL")) == 1);   // default: drawn from the funnel; EEDA_FUNNEL=1 only starts the relaxation there
            if (direct) {
                // each corner is the end of a window, on the disc round its gate end (radius: what the wire owes that vertex); runs of corners
                // round one vertex become one arc, entered and left on tangents
                struct Cn { V2 c; double r; std::vector<V2> pts; };
                std::vector<Cn> grp; std::vector<V2> fixedPts;
                for (size_t k = 1; k + 1 < path.size(); k++) { int pi = pidx[k]; V2 c = pside[k] == 1 ? CL[pi] : CR[pi]; double r = pside[k] == 1 ? RL[pi] : RR[pi];
                    if (!grp.empty() && d2(grp.back().c, c) < 1e-9 && fabs(grp.back().r - r) < 0.02) { grp.back().r = std::max(grp.back().r, r); grp.back().pts.push_back(path[k]); }
                    else { Cn g; g.c = c; g.r = r; g.pts.push_back(path[k]); grp.push_back(g); } }
                // tangent points: from the point before (previous group's exit, else S) and to the point after, refined three times
                size_t ng = grp.size(); std::vector<V2> tin(ng), tout(ng);
                for (size_t g = 0; g < ng; g++) { tin[g] = grp[g].pts.front(); tout[g] = grp[g].pts.back(); }
                auto tangent = [&](V2 from, const Cn& g, V2 near, V2* t) -> bool { double dd = d2(from, g.c); if (g.r < 1e-6 || dd <= g.r * 1.0001) return false;
                    double a0 = atan2(from.y - g.c.y, from.x - g.c.x), h = acos(g.r / dd); V2 t1{g.c.x + g.r * cos(a0 + h), g.c.y + g.r * sin(a0 + h)}, t2{g.c.x + g.r * cos(a0 - h), g.c.y + g.r * sin(a0 - h)};
                    *t = d2(t1, near) < d2(t2, near) ? t1 : t2; return true; };
                for (int it2 = 0; it2 < 3; it2++) for (size_t g = 0; g < ng; g++) { V2 prev = g == 0 ? S : tout[g - 1], next = g + 1 == ng ? G : tin[g + 1]; V2 t;
                    if (tangent(prev, grp[g], grp[g].pts.front(), &t)) tin[g] = t; if (tangent(next, grp[g], grp[g].pts.back(), &t)) tout[g] = t; }
                std::vector<V2> res; res.push_back(S);
                auto angDiff = [](double x, double y) { return fmod(x - y + 3 * M_PI, 2 * M_PI) - M_PI; };
                for (size_t g = 0; g < ng; g++) { const Cn& G0 = grp[g]; if (G0.r < 1e-6) { for (auto& q : G0.pts) res.push_back(q); continue; }
                    // sweep from tin through the corners to tout, step by step the short way between consecutive angles
                    std::vector<double> an; an.push_back(atan2(tin[g].y - G0.c.y, tin[g].x - G0.c.x)); for (auto& q : G0.pts) an.push_back(atan2(q.y - G0.c.y, q.x - G0.c.x)); an.push_back(atan2(tout[g].y - G0.c.y, tout[g].x - G0.c.x));
                    double sw = 0; for (size_t q = 1; q < an.size(); q++) sw += angDiff(an[q], an[q - 1]);
                    int stp = std::max(1, (int)ceil(fabs(sw) / (8.0 * M_PI / 180.0))); double rr = G0.r * 1.0002, rm = rr / cos(fabs(sw) / stp / 2.0);
                    for (int q = 0; q <= stp; q++) { double ang = an[0] + sw * q / stp; double rad = (q == 0 || q == stp) ? rr : rm; res.push_back(V2{G0.c.x + rad * cos(ang), G0.c.y + rad * sin(ang)}); } }
                res.push_back(G);
                // a straight run past a vertex it does not bend round can still cut that vertex's disc (a chord): wrap it round the disc
                { std::vector<std::pair<V2, double>> vd; std::map<int, double> vr;
                  for (int i = 0; i < m; i++) { if (gi[i].r0 > 0) { double r = d2(gi[i].A, gi[i].p0); if (r > vr[gi[i].v0]) vr[gi[i].v0] = r; } if (gi[i].r1 > 0) { double r = d2(gi[i].B, gi[i].p1); if (r > vr[gi[i].v1]) vr[gi[i].v1] = r; } }
                  for (auto& kv : vr) if (kv.second > 1e-6) vd.push_back({vpt(kv.first), kv.second});
                  for (size_t xk = 0; xk + 2 < M->xd.size(); xk += 3) vd.push_back({V2{M->xd[xk], M->xd[xk + 1]}, M->xd[xk + 2]});
                  { int nfix = 0;
                    for (size_t i = 0; i + 1 < res.size() && nfix < 400; i++) { bool fixed = false; V2 a = res[i], b = res[i + 1];
                        double bx0 = std::min(a.x, b.x), bx1 = std::max(a.x, b.x), by0 = std::min(a.y, b.y), by1 = std::max(a.y, b.y);
                        for (auto& dv : vd) { if (dv.first.x < bx0 - dv.second || dv.first.x > bx1 + dv.second || dv.first.y < by0 - dv.second || dv.first.y > by1 + dv.second) continue; V2 foot; double dist = segDist(a, b, dv.first, &foot); double r = dv.second; if (dist >= r - 2e-4) continue;
                            V2 cc = dv.first; double da = d2(a, cc), db = d2(b, cc); if (da <= r * 1.0001 || db <= r * 1.0001) continue;
                            double fa = (dist < 1e-9) ? atan2(-(b.x - a.x), (b.y - a.y)) : atan2(foot.y - cc.y, foot.x - cc.x);
                            double aa = atan2(a.y - cc.y, a.x - cc.x), ab = atan2(b.y - cc.y, b.x - cc.x), ha = acos(r / da), hb = acos(r / db);
                            double ta = (fabs(angDiff(aa + ha, fa)) < fabs(angDiff(aa - ha, fa))) ? aa + ha : aa - ha;
                            double tb = (fabs(angDiff(ab + hb, fa)) < fabs(angDiff(ab - hb, fa))) ? ab + hb : ab - hb;
                            double sweep = angDiff(tb, ta); int steps = std::max(1, (int)ceil(fabs(sweep) / (8.0 * M_PI / 180.0))); double rr = r * 1.0002, rm = rr / cos(fabs(sweep) / steps / 2.0);
                            std::vector<V2> ins; for (int k = 0; k <= steps; k++) { double ang = ta + sweep * k / steps; double rad = (k == 0 || k == steps) ? rr : rm; ins.push_back(V2{cc.x + rad * cos(ang), cc.y + rad * sin(ang)}); }
                            res.insert(res.begin() + i + 1, ins.begin(), ins.end()); fixed = true; nfix++; break; }
                        if (fixed) i--; } } }
                P.clear(); for (auto& q : res) P.push_back(BPt{q, 0, -1, {0, 0}, 0, -1});
                funneled = true; skipRelax = true;
            }
            // put each gate point where the path crosses its window
            size_t k = 0;
            if (!skipRelax)
            for (int i = 0; i < m; i++) { int pi = i + 1; while (k + 1 < pidx.size() && pidx[k + 1] < pi) k++;
                V2 q; if (k + 1 < pidx.size() && pidx[k + 1] == pi) q = path[k + 1]; else if (k + 1 < pidx.size()) {
                    V2 a = path[k], b = path[k + 1], c = gi[i].A, dd = gi[i].B; double den = (b.x - a.x) * (dd.y - c.y) - (b.y - a.y) * (dd.x - c.x);
                    double t = 0.5; if (fabs(den) > 1e-15) { t = ((c.x - a.x) * (b.y - a.y) - (c.y - a.y) * (b.x - a.x)) / den; } t = t < 0 ? 0 : t > 1 ? 1 : t;
                    q = V2{c.x + t * (dd.x - c.x), c.y + t * (dd.y - c.y)}; } else q = P[pi].p;
                P[pi].p = q; }
            funneled = true; }
    }
    if (!skipRelax) {
    for (int round = 0; round < 10; round++) {
        relax(round == 0 ? (funneled ? 0 : 120) : 40);
        bool added = false;
        for (size_t i = 0; i + 1 < P.size() && P.size() < 600; i++) { int tri = (P[i].kind == 1) ? P[i].tri : P[i].tri; if (P[i].kind == 0 || tri < 0) continue; int gidx = -1;
            // the triangle of this segment is the one after the last gate point before it
            int j = (int)i; while (j >= 0 && P[j].kind != 1) j--; if (j < 0) continue; gidx = P[j].gate; if (gidx + 1 >= m) continue;
            discsOf(gidx, ds);
            for (size_t xk = 0; xk + 2 < M->xd.size(); xk += 3) ds.push_back({V2{M->xd[xk], M->xd[xk + 1]}, M->xd[xk + 2]});
            for (auto& dv : ds) { V2 foot; double dist = segDist(P[i].p, P[i + 1].p, dv.first, &foot); if (dist < dv.second - 1e-5) { V2 dir{foot.x - dv.first.x, foot.y - dv.first.y}; double dl = fhypot(dir.x, dir.y);
                    if (dl < 1e-9) { V2 sd{P[i + 1].p.x - P[i].p.x, P[i + 1].p.y - P[i].p.y}; double sl = fhypot(sd.x, sd.y); if (sl < 1e-12) continue; dir = V2{-sd.y / sl, sd.x / sl}; dl = 1; }
                    // the taut path round the disc between the segment's ends: tangent from each end, joined by an arc of short chords
                    { V2 a = P[i].p, b = P[i + 1].p, cc = dv.first; double r = dv.second, da = d2(a, cc), db = d2(b, cc); double fa = atan2(foot.y - cc.y, foot.x - cc.x);
                      if (da > r * 1.0001 && db > r * 1.0001) {
                        auto angDiff = [](double x, double y) { double d = fmod(x - y + 3 * M_PI, 2 * M_PI) - M_PI; return d; };
                        double aa = atan2(a.y - cc.y, a.x - cc.x), ab = atan2(b.y - cc.y, b.x - cc.x), ha = acos(r / da), hb = acos(r / db);
                        double ta = (fabs(angDiff(aa + ha, fa)) < fabs(angDiff(aa - ha, fa))) ? aa + ha : aa - ha;
                        double tb = (fabs(angDiff(ab + hb, fa)) < fabs(angDiff(ab - hb, fa))) ? ab + hb : ab - hb;
                        double sweep = angDiff(tb, ta); int steps = std::max(1, (int)ceil(fabs(sweep) / (20.0 * M_PI / 180.0))); double rr = r * 1.0002, rm = rr / cos(fabs(sweep) / steps / 2.0);
                        std::vector<BPt> ins; for (int k = 0; k <= steps; k++) { double ang = ta + sweep * k / steps; double rad = (k == 0 || k == steps) ? rr : rm; ins.push_back(BPt{V2{cc.x + rad * cos(ang), cc.y + rad * sin(ang)}, 2, -1, cc, r, P[i].tri}); }
                        P.insert(P.begin() + i + 1, ins.begin(), ins.end()); added = true; i += ins.size(); break; } }
                    V2 np{dv.first.x + dir.x / dl * (dv.second + 1e-4), dv.first.y + dir.y / dl * (dv.second + 1e-4)}; BPt c{np, 2, -1, dv.first, dv.second, P[i].tri}; P.insert(P.begin() + i + 1, c); added = true; i++; break; } } }
        if (!added) break; }
    relax(60);
    }
    if (getenv("EEDA_TRACE_DEBUG") && P.size() > 100 && m < 14) { fprintf(stderr, "trace: gates %d points %zu start %.3f,%.3f goal %.3f,%.3f\n", m, P.size(), S.x, S.y, G.x, G.y);
        for (int i = 0; i < m; i++) fprintf(stderr, "   gate %d len %.3f r0 %.3f r1 %.3f window %.3f order %zu\n", i, d2(gi[i].p0, gi[i].p1), gi[i].r0, gi[i].r1, d2(gi[i].A, gi[i].B), T->ed[steps[i].e].order.size());
        for (size_t i = 0; i < P.size() && i < 40; i++) fprintf(stderr, "   p%zu kind %d (%.3f,%.3f) c(%.3f,%.3f) r %.3f\n", i, P[i].kind, P[i].p.x, P[i].p.y, P[i].c.x, P[i].c.y, P[i].r); }
    // drop contact points that ended up straight on the line, then collinear ones
    out.clear(); for (auto& q : P) out.push_back(q.p);
    std::vector<V2> o2; for (size_t i = 0; i < out.size(); i++) { if (!o2.empty() && d2(o2.back(), out[i]) < 1e-6) continue; if (o2.size() >= 2 && i > 0) { V2 a = o2[o2.size() - 2], b = o2.back(), c = out[i]; double cr = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x); if (fabs(cr) < 1e-7 * (d2(a, c) + 1e-9)) { o2.back() = c; continue; } } o2.push_back(out[i]); }
    out = o2;
    static const bool exw = getenv("EEDA_EXITFIX") != nullptr;   // experimental pad exit waypoint, off: the first segment is already clear
    if (exw && out.size() >= 2) { exitFix(T, wnet, w, clr, out); std::reverse(out.begin(), out.end()); exitFix(T, wnet, w, clr, out); std::reverse(out.begin(), out.end()); }
    return out.size() >= 2;
}

// ---- pad exit windows -------------------------------------------------------------------------------------------------------------------
// A long thin pad of a fine-pitch part (QFP, QFN) can only be left along its own axis: a taut trace that starts at the pad's centre and heads
// off at an angle passes the corners of the neighbouring pads too close. Where the first (or last) segment of a trace would, a waypoint is put on
// the pad's axis, a clearance beyond its end, and the trace leaves through it (kept only if both segments are then clear of every foreign pad).
static double segPolyDist(Topo* T, const Poly& P, V2 a, V2 b) {
    double best = 1e30; size_t n = P.vs.size();
    for (size_t i = 0; i < n; i++) { int u = P.vs[i], v = P.vs[(i + 1) % n]; V2 p{T->pt[u].x / 1000.0, T->pt[u].y / 1000.0}, q{T->pt[v].x / 1000.0, T->pt[v].y / 1000.0};
        // distance between segments a-b and p-q: endpoints to the other segment (they do not cross when clear)
        V2 f; best = std::min(best, segDist(a, b, p, &f)); best = std::min(best, segDist(a, b, q, &f)); best = std::min(best, segDist(p, q, a, &f)); best = std::min(best, segDist(p, q, b, &f)); }
    return best;
}
static bool ptInPoly(Topo* T, const Poly& P, V2 c) {
    bool in = false; size_t n = P.vs.size();
    for (size_t i = 0, j = n - 1; i < n; j = i++) { V2 a{T->pt[P.vs[i]].x / 1000.0, T->pt[P.vs[i]].y / 1000.0}, b{T->pt[P.vs[j]].x / 1000.0, T->pt[P.vs[j]].y / 1000.0};
        if (((a.y > c.y) != (b.y > c.y)) && (c.x < (b.x - a.x) * (c.y - a.y) / (b.y - a.y) + a.x)) in = !in; }
    return in;
}

// Pad exit windows (WeaveEngine geom/exits.py): a trace leaves its pad on a straight stub from the pad centre to a point of the pad edge it uses.
// Where foreign copper is closer to every such stub than the clearance (the side edges of a fine-pitch pad), that edge is no way out of the pad.
static void deadEdges(Topo* T, double clr, double wid) {
    static const double kf = getenv("EEDA_EXITF") ? atof(getenv("EEDA_EXITF")) : 1.0; if (kf <= 0) return;
    double need = clr + kf * wid / 2.0 - 0.002; const int NS = 9;
    size_t np = T->polys.size(); std::vector<double> bx0(np, 1e30), by0(np, 1e30), bx1(np, -1e30), by1(np, -1e30);
    for (size_t i = 0; i < np; i++) for (int v : T->polys[i].vs) { double x = T->pt[v].x / 1000.0, y = T->pt[v].y / 1000.0; bx0[i] = std::min(bx0[i], x); by0[i] = std::min(by0[i], y); bx1[i] = std::max(bx1[i], x); by1[i] = std::max(by1[i], y); }
    std::unordered_map<int, std::vector<int>> near;
    for (auto& E : T->ed) { if (E.owner < 0 || E.nt != 1 || E.cap <= 0) continue; const Poly& P = T->polys[E.owner]; if (P.kind != 2 || P.net < 0) continue;
        auto it = near.find(E.owner); if (it == near.end()) { std::vector<int> f; double cx = (bx0[E.owner] + bx1[E.owner]) / 2, cy = (by0[E.owner] + by1[E.owner]) / 2, rr = std::max(bx1[E.owner] - bx0[E.owner], by1[E.owner] - by0[E.owner]) / 2 + need + 0.5;
            for (size_t j = 0; j < np; j++) { if ((int)j == E.owner) continue; const Poly& Q = T->polys[j]; if (Q.kind != 2 || Q.vs.size() < 3) continue; if (Q.net == P.net) continue;
                if (bx1[j] < cx - rr || bx0[j] > cx + rr || by1[j] < cy - rr || by0[j] > cy + rr) continue; f.push_back((int)j); }
            it = near.emplace(E.owner, std::move(f)).first; }
        const std::vector<int>& foreign = it->second; if (foreign.empty()) continue;
        V2 c{(bx0[E.owner] + bx1[E.owner]) / 2, (by0[E.owner] + by1[E.owner]) / 2}; const P2 &p0 = T->pt[E.v0], &p1 = T->pt[E.v1];
        bool any = false;
        for (int k = 0; k < NS && !any; k++) { double f = (double)k / (NS - 1); V2 q{(p0.x + f * (double)(p1.x - p0.x)) / 1000.0, (p0.y + f * (double)(p1.y - p0.y)) / 1000.0}; bool ok = true;
            for (int j : foreign) if (segPolyDist(T, T->polys[j], c, q) < need) { ok = false; break; }
            if (ok) any = true; }
        if (!any) E.cap = 0; }
}
// pts[0] is the pad centre (flip the polyline for the goal end before calling)
static void exitFix(Topo* T, int wnet, double w, double clr, std::vector<V2>& pts) {
    if (pts.size() < 2) return; V2 S = pts[0], N = pts[1]; double need = clr + w / 2.0 - 0.002;
    // the pad: the copper obstacle holding S
    int pad = -1; for (size_t i = 0; i < T->polys.size(); i++) { const Poly& P = T->polys[i]; if (P.kind != 2 || P.net < 0 || P.vs.size() < 3) continue; if (ptInPoly(T, P, S)) { pad = (int)i; break; } }
    static int dbgc[6] = {0}; dbgc[0]++; if (pad < 0) { dbgc[1]++;  return; } const Poly& PP = T->polys[pad];
    // long axis = direction of the longest edge; extents of the pad along and across it
    double bl = 0; V2 u{1, 0}; size_t n = PP.vs.size();
    for (size_t i = 0; i < n; i++) { V2 a{T->pt[PP.vs[i]].x / 1000.0, T->pt[PP.vs[i]].y / 1000.0}, b{T->pt[PP.vs[(i + 1) % n]].x / 1000.0, T->pt[PP.vs[(i + 1) % n]].y / 1000.0}; double l = d2(a, b); if (l > bl) { bl = l; u = V2{(b.x - a.x) / l, (b.y - a.y) / l}; } }
    double tmin = 1e30, tmax = -1e30, vmin = 1e30, vmax = -1e30;
    for (int vi : PP.vs) { double dx = T->pt[vi].x / 1000.0 - S.x, dy = T->pt[vi].y / 1000.0 - S.y; double tu = dx * u.x + dy * u.y, tv = -dx * u.y + dy * u.x; tmin = std::min(tmin, tu); tmax = std::max(tmax, tu); vmin = std::min(vmin, tv); vmax = std::max(vmax, tv); }
    double len = tmax - tmin, wid = vmax - vmin; if (len < 1.8 * wid || wid > 0.5) { dbgc[2]++; return; }   // only long thin pads
    // foreign copper near the pad
    std::vector<int> foreign; for (size_t i = 0; i < T->polys.size(); i++) { const Poly& P = T->polys[i]; if ((int)i == pad || P.kind != 2 || P.vs.size() < 3) continue; if (P.net == wnet && wnet >= 0) continue; if (P.net == -2) continue;
        V2 c0{T->pt[P.vs[0]].x / 1000.0, T->pt[P.vs[0]].y / 1000.0}; if (d2(c0, S) < 6.0) foreign.push_back((int)i); }
    auto clear = [&](V2 a, V2 b) { for (int i : foreign) if (segPolyDist(T, T->polys[i], a, b) < need) return false; return true; };
    if (clear(S, N)) { dbgc[3]++; return; }
    double sgn = ((N.x - S.x) * u.x + (N.y - S.y) * u.y) >= 0 ? 1.0 : -1.0; double e = sgn > 0 ? tmax : -tmin;
    V2 E{S.x + sgn * u.x * (e + need + 0.03), S.y + sgn * u.y * (e + need + 0.03)};
    if (clear(S, E) && clear(E, N)) { pts.insert(pts.begin() + 1, E); dbgc[4]++; }
    
}

// ---- connection records, commit, refinement ----
static double mlPlanLen(ML* M, const MLOut& R, double worth) {
    double t = 0;
    for (auto& pc : R.pieces) { Topo* T = M->L[pc.layer]; for (size_t i = 0; i + 1 < pc.steps.size(); i++) { const Topo::Edge &a = T->ed[pc.steps[i].e], &b = T->ed[pc.steps[i + 1].e]; t += fhypot(a.mx - b.mx, a.my - b.my); } }
    return t + worth * (double)R.sites.size();
}
// put a found plan in: activates sites (refusing if one does not fit), inserts the pieces. Returns false (and leaves the map as it was) when a site does not fit.
static bool mlCommit(ML* M, int ci, int net, const MLOut& R, int* failSite) {
    if ((size_t)ci >= M->connPieces.size()) { M->connPieces.resize(ci + 1); M->connSites.resize(ci + 1); }
    std::vector<int> act; if (R.pieces.size() > 8) return false;
    for (int s : R.sites) { if (M->sites[s].net == net) continue; if (!mlCanActivate(M, s, net)) { if (failSite) *failSite = s; for (size_t i = act.size(); i-- > 0;) mlSetSite(M, act[i], -1); return false; } mlSetSite(M, s, net); act.push_back(s); }
    for (int s : R.sites) { M->sites[s].refs++; M->connSites[ci].push_back(s); }
    size_t need = (size_t)ci * 8 + 8; if (M->wireNet.size() < need) { M->wireNet.resize(need, -1); M->wireConn.resize(need, -1); M->pieceLayer.resize(need, 0); }
    for (size_t k = 0; k < R.pieces.size(); k++) { int pid = ci * 8 + (int)k; M->wireNet[pid] = net; M->wireConn[pid] = ci; M->pieceLayer[pid] = R.pieces[k].layer; insertWire(M->L[R.pieces[k].layer], pid, R.pieces[k].steps); M->connPieces[ci].push_back(pid); }
    return true;
}
// ======== Phase 1 (WeaveEngine plan/candidates.py, select.py, commit.py, topo/runs.py, topo/barrier.py) =======================================
static inline V2 vptT(Topo* T, int v) { return V2{T->pt[v].x / 1000.0, T->pt[v].y / 1000.0}; }
static inline V2 triCen(Topo* T, int t) { const Tri& tt = T->tr[t]; V2 a = vptT(T, tt.v[0]), b = vptT(T, tt.v[1]), c = vptT(T, tt.v[2]); return V2{(a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0}; }
static int commonTri(Topo* T, int ea, int eb) { const Topo::Edge &A = T->ed[ea], &B = T->ed[eb]; for (int i = 0; i < A.nt; i++) for (int j = 0; j < B.nt; j++) if (A.t[i] >= 0 && A.t[i] == B.t[j]) return A.t[i]; return -1; }
static int sharedVertex(Topo* T, int ea, int eb) { const Topo::Edge &A = T->ed[ea], &B = T->ed[eb]; if (A.v0 == B.v0 || A.v0 == B.v1) return A.v0; if (A.v1 == B.v0 || A.v1 == B.v1) return A.v1; return -1; }
static bool triHasEdge(Topo* T, int t, int e) { for (int k = 0; k < 3; k++) if (T->teid[t][k] == e) return true; return false; }
// the path as the ordered gates it crosses (topo/runs.py path_from_steps); S: GStep or Topo::Step (e, tri = the triangle entered after the gate)
template <class S> static void gpFromSteps(Topo* T, const std::vector<S>& st, GPath& P) {
    P.g.clear(); P.ul.clear(); P.pos.clear(); size_t m = st.size();
    for (size_t i = 0; i < m; i++) { const Topo::Edge& E = T->ed[st[i].e]; double mx = E.mx, my = E.my, dx = 0, dy = 0;
        if (i == 0) { int t1 = st[0].tri; if (t1 >= 0) { V2 c = triCen(T, t1); dx = c.x - mx; dy = c.y - my; } }
        else { int tp = st[i - 1].tri; if (tp >= 0) { V2 c = triCen(T, tp); dx = mx - c.x; dy = my - c.y; } }
        V2 u = vptT(T, E.v0); P.ul.push_back(dx * (u.y - my) - dy * (u.x - mx) > 0); P.g.push_back(st[i].e); P.pos[st[i].e] = (int)i; }
}
// every gate or terminal crossed by the straight segment p -> q, in order (topo/runs.py airwire_path)
static void airPath(Topo* T, V2 p, V2 q, GPath& P) {
    struct H { double t; int e; bool ul; }; std::vector<H> hits; double dx = q.x - p.x, dy = q.y - p.y; double bx0 = std::min(p.x, q.x), bx1 = std::max(p.x, q.x), by0 = std::min(p.y, q.y), by1 = std::max(p.y, q.y);
    for (size_t e = 0; e < T->ed.size(); e++) { const Topo::Edge& E = T->ed[e]; V2 u = vptT(T, E.v0), v = vptT(T, E.v1);
        if ((u.x < bx0 && v.x < bx0) || (u.x > bx1 && v.x > bx1) || (u.y < by0 && v.y < by0) || (u.y > by1 && v.y > by1)) continue;
        double ux = u.x - p.x, uy = u.y - p.y, vx = v.x - p.x, vy = v.y - p.y; double su = dx * uy - dy * ux, sv = dx * vy - dy * vx; if (!(su * sv < 0)) continue;
        double ex = vx - ux, ey = vy - uy; double den = dx * ey - dy * ex; if (fabs(den) < 1e-18) continue; double t = (ux * ey - uy * ex) / den; if (t > 0 && t < 1) hits.push_back({t, (int)e, su > 0}); }
    std::sort(hits.begin(), hits.end(), [](const H& a, const H& b) { return a.t < b.t; });
    P.g.clear(); P.ul.clear(); P.pos.clear(); for (size_t i = 0; i < hits.size(); i++) { P.g.push_back(hits[i].e); P.ul.push_back(hits[i].ul); P.pos[hits[i].e] = (int)i; }
}
// is b to the left of a (a's direction of travel) where the shared run ends? 1/0, -1 undetermined (topo/runs.py _b_left)
static int bLeft(Topo* T, const GPath& a, const GPath& b, int i, int j, int dir) {
    int ia = i + dir; if (ia < 0 || ia >= (int)a.g.size()) return -1; int g = a.g[i], ax = a.g[ia]; int t = commonTri(T, g, ax); if (t < 0) return -1;
    int bx = -1; for (int jb : {j - 1, j + 1}) if (jb >= 0 && jb < (int)b.g.size() && b.g[jb] != g && triHasEdge(T, t, b.g[jb])) bx = b.g[jb];
    if (bx < 0 || bx == ax) return -1;
    bool aNearU = sharedVertex(T, g, ax) == T->ed[g].v0; return (aNearU != (a.ul[i] != 0)) ? 1 : 0;
}
// forced crossings between two paths on one layer, from the gate sequences alone (topo/runs.py cross_count)
static int crossCount(Topo* T, const GPath& a, const GPath& b) {
    std::vector<int> shared; for (auto& kv : a.pos) if (b.pos.count(kv.first)) shared.push_back(kv.second); if (shared.empty()) return 0; std::sort(shared.begin(), shared.end());
    int na = (int)a.g.size(), count = 0, done = -1;
    for (int i : shared) { if (i <= done) continue; int j = b.pos.at(a.g[i]); int iE = i, jE = j, step = 0;
        while (iE + 1 < na) { auto it = b.pos.find(a.g[iE + 1]); if (it == b.pos.end()) break; int jn = it->second; if (abs(jn - jE) != 1 || (step && jn - jE != step)) break; step = jn - jE; iE++; jE = jn; }
        int first = bLeft(T, a, b, i, j, -1), last = bLeft(T, a, b, iE, jE, +1); if (first >= 0 && last >= 0 && first != last) count++; done = iE; }
    return count;
}
static inline bool gateFull(ML* M, int l, int e, float extra) { return (float)M->L[l]->ed[e].order.size() + extra >= M->L[l]->ed[e].cap - 1e-6f; }
// demand overflow of a path (plan/candidates.py demand_overflow): the gates the demand map and the wires there already put over capacity
static double p1Demand(ML* M, Ph1& P, const Ph1Conn& C, const Cand& cd) {
    Topo* T = M->L[cd.layer]; double share = 1.0 / (double)std::max<size_t>(1, C.layers.size()); const std::vector<int>& own = C.demandG[cd.layer]; double tot = 0;
    for (int e : cd.path.g) { int gid = M->edgeOff[cd.layer] + e; bool mine = C.pending && std::find(own.begin(), own.end(), gid) != own.end();
        double over = (double)T->ed[e].order.size() + (double)P.demand[gid] - (mine ? share : 0.0) + 1.0 - (double)T->ed[e].cap; if (over > 1e-9) tot += over; }
    return tot;
}
// how many unrouted airwires the path separates (plan/candidates.py airwire_crossings)
static int p1AirCross(ML* M, Ph1& P, int ci, const Cand& cd) {
    Topo* T = M->L[cd.layer]; std::vector<int> others; for (int e : cd.path.g) for (int o : P.airIdx[M->edgeOff[cd.layer] + e]) others.push_back(o);
    std::sort(others.begin(), others.end()); others.erase(std::unique(others.begin(), others.end()), others.end()); int n = 0;
    for (int o : others) { if (o == ci) continue; const Ph1Conn& O = P.c[o]; if ((size_t)cd.layer >= O.air.size()) continue; n += crossCount(T, cd.path, O.air[cd.layer]); }
    return n;
}
// the barrier of a layer as the committed wires leave it (plan/context.py rebuild_barrier / _weld)
static void p1Barrier(ML* M, Ph1& P, int l, Barrier& B, std::vector<GPath>& pool) {
    Topo* T = M->L[l];
    for (size_t ci = 0; ci < M->conns.size(); ci++) { const ConnRec& C = M->conns[ci]; if (!C.has || (size_t)l >= C.sp.size() || C.sp[l] < 0 || C.gp[l] < 0) continue;
        for (size_t k = 0; k < C.plan.pieces.size(); k++) { const MPiece& pc = C.plan.pieces[k]; if (pc.layer != l) continue; GPath gp; gpFromSteps(T, pc.steps, gp); pool.push_back(gp);
            B.weld(C.sp[l], C.gp[l], (1LL << 40) + (long long)pool.size() - 1);
            for (int e : gp.g) { const Topo::Edge& E = T->ed[e]; if (E.owner < 0 && E.nt == 2 && gateFull(M, l, e, 0)) B.weld(P.vobs[l][E.v0], P.vobs[l][E.v1], e); } } }
}
// unrouted connections this path cuts off by closing a barrier loop (plan/candidates.py severed)
static int p1Severed(ML* M, Ph1& P, int ci, const Cand& cd, Barrier& B, std::vector<GPath>& pool) {
    Topo* T = M->L[cd.layer]; int l = cd.layer; const Ph1Conn& C = P.c[ci];
    pool.push_back(cd.path); long long selfEl = (1LL << 40) + (long long)pool.size() - 1;
    struct W { int a, b; long long el; }; std::vector<W> welds; welds.push_back({C.sp[l], C.gp[l], selfEl});
    for (int e : cd.path.g) { const Topo::Edge& E = T->ed[e]; if (E.owner < 0 && E.nt == 2 && !gateFull(M, l, e, 0) && gateFull(M, l, e, 1.f)) welds.push_back({P.vobs[l][E.v0], P.vobs[l][E.v1], e}); }
    std::unordered_map<int, std::vector<std::pair<int, long long>>> extra; std::vector<std::pair<std::vector<int>, std::vector<long long>>> loops;
    for (auto& w : welds) { std::vector<int> nodes; std::vector<long long> els; if (B.loop(w.a, w.b, extra, nodes, els)) { els.push_back(w.el); loops.push_back({nodes, els}); } else { extra[w.a].push_back({w.b, w.el}); extra[w.b].push_back({w.a, w.el}); } }
    std::set<int> cut;
    for (auto& lp : loops) { std::set<int> onLoop(lp.first.begin(), lp.first.end());
        for (size_t wid = 0; wid < P.c.size(); wid++) { const Ph1Conn& O = P.c[wid]; if ((int)wid == ci || !O.pending || cut.count((int)wid) || (size_t)l >= O.air.size() || O.sp[l] < 0 || O.gp[l] < 0) continue;
            if (onLoop.count(O.sp[l]) || onLoop.count(O.gp[l])) continue; const GPath& air = O.air[l]; int parity = 0;
            for (long long el : lp.second) { if (el >= (1LL << 40)) { int pi = (int)(el - (1LL << 40)); parity += crossCount(T, pool[pi], air); } else if (air.pos.count((int)el)) parity += 1; }
            if (parity & 1) cut.insert((int)wid); } }
    return (int)cut.size();
}
static void p1Score(ML* M, Ph1& P, int ci, Cand& cd, std::vector<Barrier>& bars, std::vector<std::vector<GPath>>& pools) {
    double total = cd.cost;
    if (P.demandOn) total += P.wD * p1Demand(M, P, P.c[ci], cd);
    if (P.lookahead) { double share = 1.0 / (double)std::max(1, M->nl); total += share * P.lamX * p1AirCross(M, P, ci, cd); total += share * P.lamSev * p1Severed(M, P, ci, cd, bars[cd.layer], pools[cd.layer]); }
    cd.score = total;
}
static void p1SingleLayer(ML* M, const Ph1Conn& C, int l, std::vector<int>& sp1, std::vector<int>& gp1) { sp1.assign(M->nl, -1); gp1.assign(M->nl, -1); sp1[l] = C.sp[l]; gp1[l] = C.gp[l]; }
static void p1Gids(ML* M, const MLOut& R, std::vector<int>& g) { g.clear(); for (auto& pc : R.pieces) for (auto& st : pc.steps) g.push_back(M->edgeOff[pc.layer] + st.e); }
static const float P1_CP = 8.f, P1_CAP = 30.f, P1_CW = 0.3f;
// the cost of the search without the penalties it was charged on the gates it crossed (all but the first)
static float p1NetCost(ML* M, const MLOut& R) { float c = R.cost; if (!M->pen.empty()) for (auto& pc : R.pieces) for (size_t i = 1; i < pc.steps.size(); i++) c -= M->pen[M->edgeOff[pc.layer] + pc.steps[i].e]; return c; }
// prepare a connection's airwires (the straight line between its pads on every layer it may use) and, when asked, its demand: the plain shortest route on each layer, congestion off
static void p1Add(ML* M, int ci, int net, const std::vector<int>& sp, const std::vector<int>& gp, double sx, double sy, double tx, double ty) {
    Ph1& P = *M->p1; if ((size_t)ci >= P.c.size()) P.c.resize(ci + 1); Ph1Conn& C = P.c[ci]; C = Ph1Conn(); C.reg = true; C.pending = true; C.net = net; C.sp = sp; C.gp = gp; C.sx = sx; C.sy = sy; C.tx = tx; C.ty = ty; C.airLen = fhypot(tx - sx, ty - sy);
    C.air.assign(M->nl, GPath()); C.demandG.assign(M->nl, std::vector<int>());
    for (int l = 0; l < M->nl; l++) if (sp[l] >= 0 && gp[l] >= 0 && sp[l] != gp[l]) { C.layers.push_back(l); airPath(M->L[l], V2{sx, sy}, V2{tx, ty}, C.air[l]); for (int e : C.air[l].g) P.airIdx[M->edgeOff[l] + e].push_back(ci); }
}
static void p1Prep(ML* M, int ci) {
    Ph1& P = *M->p1; if (ci < 0 || (size_t)ci >= P.c.size() || !P.c[ci].reg || !P.demandOn) return; Ph1Conn& C = P.c[ci]; M->curW = ((size_t)ci < M->connW.size() && M->connW[ci] > 0) ? M->connW[ci] : 0.0;
    for (int l : C.layers) { std::vector<int> sp1, gp1; sp1.assign(M->nl, -1); gp1.assign(M->nl, -1); sp1[l] = C.sp[l]; gp1[l] = C.gp[l];
        MLOut R = mlSearch(M, C.net, sp1, gp1, C.tx, C.ty, false, 8.f, 30.f, 0.f, 0); if (!R.ok) continue;
        std::vector<int> g; for (auto& pc : R.pieces) for (auto& st : pc.steps) g.push_back(M->edgeOff[pc.layer] + st.e); std::sort(g.begin(), g.end()); g.erase(std::unique(g.begin(), g.end()), g.end());
        C.demandG[l] = g; double share = 1.0 / (double)C.layers.size(); for (int x : g) P.demand[x] += (float)share; }
}
// up to K topologically distinct routes per usable layer on the current state: route, penalise every gate of the result, search again (plan/candidates.py generate / _layer_routes); each scored
static void p1Gen(ML* M, int ci, std::vector<Barrier>& bars, std::vector<std::vector<GPath>>& pools) {
    Ph1& P = *M->p1; Ph1Conn& C = P.c[ci]; C.cands.clear(); C.sel = 0; if (!C.reg || C.layers.empty()) return;
    M->curW = ((size_t)ci < M->connW.size() && M->connW[ci] > 0) ? M->connW[ci] : 0.0; std::vector<int> touched;
    struct F { MLOut R; std::vector<int> gates; };
    for (int l : C.layers) { std::vector<int> sp1, gp1; sp1.assign(M->nl, -1); gp1.assign(M->nl, -1); sp1[l] = C.sp[l]; gp1[l] = C.gp[l];
        M->pen.assign(M->totalEdges, 0.f); touched.clear();
        MLOut first = mlSearch(M, C.net, sp1, gp1, C.tx, C.ty, false, P1_CP, P1_CAP, P1_CW, 0); if (!first.ok || first.pieces.size() != 1) continue;
        std::vector<F> found; { F f; f.R = first; p1Gids(M, first, f.gates); found.push_back(f); }
        double limit = (1.0 + P.alpha) * first.cost + 1e-9; double len1 = mlPlanLen(M, first, 0.0); MLOut last = first;
        for (int it = 0; it < 3 * P.K; it++) { if ((int)found.size() >= P.K) break;
            double bump = P.alpha * std::max(len1, 1e-6) / (double)std::max<size_t>(last.pieces[0].steps.size(), 1);
            { std::vector<int> lg; p1Gids(M, last, lg); for (int g : lg) { M->pen[g] += (float)bump; touched.push_back(g); } }
            MLOut r = mlSearch(M, C.net, sp1, gp1, C.tx, C.ty, false, P1_CP, P1_CAP, P1_CW, 0); if (!r.ok || r.pieces.size() != 1) break;
            r.cost = p1NetCost(M, r); last = r; if (r.cost > limit) break;
            std::vector<int> g; p1Gids(M, r, g); bool dup = false; for (auto& f : found) if (f.gates == g) { dup = true; break; } if (!dup) { F f; f.R = r; f.gates = g; found.push_back(f); } }
        M->pen.clear();
        for (auto& f : found) { Cand cd; cd.layer = l; cd.plan = f.R; cd.cost = f.R.cost; cd.len = mlPlanLen(M, f.R, 0.0); gpFromSteps(M->L[l], f.R.pieces[0].steps, cd.path); cd.gid = f.gates; C.cands.push_back(cd); } }
    for (auto& cd : C.cands) p1Score(M, P, ci, cd, bars, pools);
    std::stable_sort(C.cands.begin(), C.cands.end(), [](const Cand& a, const Cand& b) { return a.score < b.score; });
    for (auto& cd : C.cands) for (int g : cd.gid) { auto& u = P.users[g]; if (u.empty() || u.back() != ci) u.push_back(ci); }
}
// Phase 1 selection: iterated conditional modes with random restarts over a sparse conflict table (plan/select.py)
static double p1Select(ML* M) {
    Ph1& P = *M->p1; std::vector<int> ids; std::vector<int> off(P.c.size() + 1, 0); size_t N = 0;
    for (size_t ci = 0; ci < P.c.size(); ci++) { off[ci] = (int)N; if (P.c[ci].reg && P.c[ci].pending && !P.c[ci].cands.empty()) { ids.push_back((int)ci); N += P.c[ci].cands.size(); } } off[P.c.size()] = (int)N;
    if (ids.empty()) return 0.0;
    std::vector<std::pair<int, int>> who(N); for (int ci : ids) for (size_t k = 0; k < P.c[ci].cands.size(); k++) who[off[ci] + k] = {ci, (int)k};
    std::vector<std::vector<int>> bg(M->totalEdges); for (size_t i = 0; i < N; i++) for (int g : P.c[who[i].first].cands[who[i].second].gid) bg[g].push_back((int)i);
    std::vector<std::vector<std::pair<int, int>>> conf(N); std::unordered_set<uint64_t> seen; long pairs = 0;
    for (int g = 0; g < M->totalEdges; g++) { auto& us = bg[g]; for (size_t i = 0; i < us.size(); i++) for (size_t j = i + 1; j < us.size(); j++) { int a = us[i], b = us[j]; if (who[a].first == who[b].first) continue; uint64_t key = (uint64_t)std::min(a, b) * N + (uint64_t)std::max(a, b); if (!seen.insert(key).second) continue;
            const Cand &ca = P.c[who[a].first].cands[who[a].second], &cb = P.c[who[b].first].cands[who[b].second]; int n = crossCount(M->L[ca.layer], ca.path, cb.path); pairs++; if (n) { conf[a].push_back({b, n}); conf[b].push_back({a, n}); } } }
    std::vector<float> held(M->totalEdges, 0.f), cap(M->totalEdges, 0.f); for (int l = 0; l < M->nl; l++) for (size_t e = 0; e < M->L[l]->ed.size(); e++) { held[M->edgeOff[l] + e] = (float)M->L[l]->ed[e].order.size(); cap[M->edgeOff[l] + e] = M->L[l]->ed[e].cap; }
    std::mt19937 rng(P.seed); std::vector<int> sel(P.c.size(), 0), bestSel; double bestCost = 1e300; std::vector<float> load(M->totalEdges, 0.f);
    auto marginal = [&](int ci, int k) { int cid = off[ci] + k; double crossings = 0; for (auto& bn : conf[cid]) if (sel[who[bn.first].first] == who[bn.first].second) crossings += bn.second;
        double overflow = 0; for (int g : P.c[ci].cands[k].gid) { double over = held[g] + load[g] + 1.0 - cap[g]; if (over > 1e-9) overflow += over; } return P.c[ci].cands[k].score + P.lamConf * (crossings + overflow); };
    auto run = [&]() { std::fill(load.begin(), load.end(), 0.f); for (int ci : ids) for (int g : P.c[ci].cands[sel[ci]].gid) load[g] += 1.f;
        for (int sweep = 0; sweep < 30; sweep++) { bool changed = false; std::vector<int> visit = ids; std::shuffle(visit.begin(), visit.end(), rng);
            for (int ci : visit) { for (int g : P.c[ci].cands[sel[ci]].gid) load[g] -= 1.f; int best = 0; double bm = 1e300; for (size_t k = 0; k < P.c[ci].cands.size(); k++) { double m = marginal(ci, (int)k); if (m < bm) { bm = m; best = (int)k; } }
                changed |= best != sel[ci]; sel[ci] = best; for (int g : P.c[ci].cands[best].gid) load[g] += 1.f; }
            if (!changed) break; }
        double total = 0; for (int ci : ids) total += P.c[ci].cands[sel[ci]].score; double pr = 0; for (int ci : ids) { int cid = off[ci] + sel[ci]; for (auto& bn : conf[cid]) if (sel[who[bn.first].first] == who[bn.first].second) pr += bn.second; } pr /= 2.0;
        double ov = 0; for (size_t g = 0; g < load.size(); g++) if (load[g] > 0) { double o = held[g] + load[g] - cap[g]; if (o > 0) ov += o; } return total + P.lamConf * (pr + ov); };
    for (int restart = 0; restart <= P.restarts; restart++) { for (int ci : ids) sel[ci] = (restart == 0) ? 0 : (int)(rng() % P.c[ci].cands.size()); double cost = run(); if (cost < bestCost) { bestCost = cost; bestSel = sel; } }
    for (int ci : ids) P.c[ci].sel = bestSel[ci];
    return bestCost;
}
} // namespace
// ---- cmm API ----
extern "C" {
CmmValue Topo_create(CmmValue self) { (void)self; Topo* T = new Topo(); int64_t h; if (!g_tp_free.empty()) { h = g_tp_free.back(); g_tp_free.pop_back(); g_tp[h] = T; } else { g_tp.push_back(T); h = (int64_t)g_tp.size() - 1; } return cmm_int(h); }
CmmValue Topo_free(CmmValue self, CmmValue hv) { (void)self; int64_t i = I(hv); if (i >= 0 && (size_t)i < g_tp.size() && g_tp[i]) { delete g_tp[i]; g_tp[i] = nullptr; g_tp_free.push_back(i); } return cmm_int(0); }
// addPoly(h, kind, net, flat xy in mm)
CmmValue Topo_addPoly(CmmValue self, CmmValue hv, CmmValue kindv, CmmValue netv, CmmValue ptsv) {
    (void)self; Topo* T = TP(hv); if (!T || ptsv.tag != CV_LIST) return cmm_int(-1);
    Topo::RawPoly p; p.kind = (int)I(kindv); p.net = (int)I(netv); p.keep = false; size_t n = ptsv.list->len / 2;
    for (size_t i = 0; i < n; i++) { P2 q{llround(F(ptsv.list->items[2 * i]) * 1000.0), llround(F(ptsv.list->items[2 * i + 1]) * 1000.0)}; if (p.pts.empty() || p.pts.back().x != q.x || p.pts.back().y != q.y) p.pts.push_back(q); }
    while (p.pts.size() > 1 && p.pts.front().x == p.pts.back().x && p.pts.front().y == p.pts.back().y) p.pts.pop_back();
    if (p.pts.size() < 3) return cmm_int(-1);
    T->raw.push_back(p); return cmm_int((int64_t)T->raw.size() - 1);
}
// raw polygons -> triangulation polygons: the outline and kept polygons as they are, all other copper unioned (overlapping pads and tracks become one obstacle)
static void materialize(Topo* T) {
    T->polys.clear(); T->rawMap.assign(T->raw.size(), -1);
    auto direct = [&](size_t i) { Poly p; p.kind = T->raw[i].kind; p.net = T->raw[i].net; for (auto& q : T->raw[i].pts) { int v = addVertex(T, q.x, q.y); if (p.vs.empty() || p.vs.back() != v) p.vs.push_back(v); } while (p.vs.size() > 1 && p.vs.front() == p.vs.back()) p.vs.pop_back(); if (p.vs.size() < 3) return; T->rawMap[i] = (int)T->polys.size(); T->polys.push_back(p); };
    Clipper2Lib::Paths64 subj;
    for (size_t i = 0; i < T->raw.size(); i++) { if (T->raw[i].kind == 1 || T->raw[i].keep) { direct(i); continue; } Clipper2Lib::Path64 path; for (auto& q : T->raw[i].pts) path.push_back(Clipper2Lib::Point64(q.x, q.y)); if (Clipper2Lib::Area(path) < 0) std::reverse(path.begin(), path.end()); subj.push_back(path); }
    Clipper2Lib::Paths64 res = Clipper2Lib::Union(subj, Clipper2Lib::FillRule::NonZero);
    struct C { int poly; double area; ll x0, y0, x1, y1; std::vector<P2> pts; }; std::vector<C> cs;
    for (auto& path : res) { if (path.size() < 3) continue; Poly p; p.kind = 2; p.net = -1; C c; c.area = Clipper2Lib::Area(path); c.x0 = c.y0 = (1LL << 60); c.x1 = c.y1 = -(1LL << 60);
        for (auto& q : path) { int v = addVertex(T, q.x, q.y); if (p.vs.empty() || p.vs.back() != v) p.vs.push_back(v); c.pts.push_back({q.x, q.y}); c.x0 = std::min<ll>(c.x0, q.x); c.y0 = std::min<ll>(c.y0, q.y); c.x1 = std::max<ll>(c.x1, q.x); c.y1 = std::max<ll>(c.y1, q.y); }
        while (p.vs.size() > 1 && p.vs.front() == p.vs.back()) p.vs.pop_back(); if (p.vs.size() < 3) continue; c.poly = (int)T->polys.size(); T->polys.push_back(p); cs.push_back(c); }
    for (size_t i = 0; i < T->raw.size(); i++) { if (T->raw[i].kind == 1 || T->raw[i].keep) continue; double cx = 0, cy = 0; for (auto& q : T->raw[i].pts) { cx += (double)q.x; cy += (double)q.y; } cx /= T->raw[i].pts.size(); cy /= T->raw[i].pts.size();
        int best = -1; double ba = 1e300;
        for (auto& c : cs) { if (c.area <= 0 || cx < c.x0 || cx > c.x1 || cy < c.y0 || cy > c.y1) continue; bool in = false; size_t m = c.pts.size(); for (size_t k = 0; k < m; k++) { const P2 &a = c.pts[k], &b = c.pts[(k + 1) % m]; if ((a.y > cy) != (b.y > cy)) { double x = a.x + (cy - a.y) * (double)(b.x - a.x) / (double)(b.y - a.y); if (cx < x) in = !in; } } if (in && c.area < ba) { ba = c.area; best = c.poly; } }
        T->rawMap[i] = best; }
    // a merged piece of copper keeps the net its members share (a pad with its fan-out via and stub is still that net's pad); a mix of nets is an obstacle
    std::vector<int> nn(T->polys.size(), -3);
    for (size_t i = 0; i < T->raw.size(); i++) { int pi = T->rawMap[i]; if (pi < 0 || T->raw[i].kind == 1 || T->raw[i].keep) continue; int rn = T->raw[i].net; if (nn[pi] == -3) nn[pi] = rn; else if (nn[pi] != rn) nn[pi] = -1; }
    for (size_t k = 0; k < nn.size(); k++) if (nn[k] != -3 && T->polys[k].kind == 2) T->polys[k].net = nn[k];
}
static inline int rawPoly(Topo* T, int64_t raw) { return (raw >= 0 && (size_t)raw < T->rawMap.size()) ? T->rawMap[raw] : -1; }
// build(h) -> [vertices, triangles, free triangles, dropped constraints]
CmmValue Topo_build(CmmValue self, CmmValue hv) {
    (void)self; CmmValue out = cmm_new_list(); Topo* T = TP(hv); if (!T) return out;
    materialize(T);
    T->nReal = (int)T->pt.size(); ll mnx = 1LL << 60, mny = 1LL << 60, mxx = -(1LL << 60), mxy = -(1LL << 60);
    for (auto& p : T->pt) { mnx = std::min(mnx, p.x); mny = std::min(mny, p.y); mxx = std::max(mxx, p.x); mxy = std::max(mxy, p.y); }
    if (T->pt.empty()) return out;
    ll cx = (mnx + mxx) / 2, cy = (mny + mxy) / 2, R = std::max<ll>(std::max(mxx - mnx, mxy - mny), 1000) * 20;
    T->superBase = (int)T->pt.size();
    int s0 = (int)T->pt.size(); T->pt.push_back({cx - 2 * R, cy - R}); T->vtri.push_back(-1); T->vObs.push_back(-1);
    int s1 = (int)T->pt.size(); T->pt.push_back({cx + 2 * R, cy - R}); T->vtri.push_back(-1); T->vObs.push_back(-1);
    int s2 = (int)T->pt.size(); T->pt.push_back({cx, cy + 2 * R}); T->vtri.push_back(-1); T->vObs.push_back(-1);
    newTri(T, s0, s1, s2);
    // insertion in a spatially coherent order (sorted by x then y keeps the walking locator short)
    std::vector<int> order(T->nReal); for (int i = 0; i < T->nReal; i++) order[i] = i;
    std::sort(order.begin(), order.end(), [&](int a, int b) { ll ka = (T->pt[a].x / 4000), kb = (T->pt[b].x / 4000); if (ka != kb) return ka < kb; return ((ka & 1) ? T->pt[a].y > T->pt[b].y : T->pt[a].y < T->pt[b].y); });
    for (int v : order) insertPoint(T, v);
    for (size_t pi = 0; pi < T->polys.size(); pi++) { Poly& p = T->polys[pi]; size_t m = p.vs.size();
        for (size_t k = 0; k < m; k++) { int a = p.vs[k], b = p.vs[(k + 1) % m]; if (p.kind == 2) { if (T->vObs[a] < 0) T->vObs[a] = (int)pi; } if (!addConstraint(T, a, b, (uint8_t)p.kind)) T->dropped++; else if (p.kind == 2) T->edgePoly[ekey(a, b)] = (int)pi; } }
    classify(T);
    int nt = 0, nf = 0; for (auto& t : T->tr) { if (!t.alive) continue; nt++; if (t.region == 1) { nf++; } }
    cmm_list_add(out, cmm_int(T->nReal)); cmm_list_add(out, cmm_int(nt)); cmm_list_add(out, cmm_int(nf)); cmm_list_add(out, cmm_int(T->dropped));
    return out;
}
// check(h) -> [bad adjacency count, triangles not counter-clockwise, constrained edges missing]
CmmValue Topo_check(CmmValue self, CmmValue hv) {
    (void)self; CmmValue out = cmm_new_list(); Topo* T = TP(hv); if (!T) return out; int badAdj = 0, badOri = 0, missing = 0;
    for (size_t i = 0; i < T->tr.size(); i++) { const Tri& t = T->tr[i]; if (!t.alive) continue;
        if (orient(T->pt[t.v[0]], T->pt[t.v[1]], T->pt[t.v[2]]) <= 0) badOri++;
        for (int k = 0; k < 3; k++) { int nb = t.n[k]; if (nb < 0) continue; if (!T->tr[nb].alive) { badAdj++; continue; } int a = t.v[(k + 1) % 3], b = t.v[(k + 2) % 3]; int kk = edgeIdx(T->tr[nb], a, b); if (kk < 0 || T->tr[nb].n[kk] != (int)i) badAdj++; } }
    for (auto& p : T->polys) { size_t m = p.vs.size(); for (size_t k = 0; k < m; k++) { int e; if (findTriWithEdge(T, p.vs[k], p.vs[(k + 1) % m], &e) < 0) missing++; } }
    cmm_list_add(out, cmm_int(badAdj)); cmm_list_add(out, cmm_int(badOri)); cmm_list_add(out, cmm_int(missing)); return out;
}

// prepare(h, pitch) -> [gates]
CmmValue Topo_prepare(CmmValue self, CmmValue hv, CmmValue pitchv) { (void)self; CmmValue out = cmm_new_list(); Topo* T = TP(hv); if (!T) return out; prepare(T, F(pitchv)); cmm_list_add(out, cmm_int((int64_t)T->ed.size())); return out; }
// route(h, wid, startPoly, goalPoly, tx, ty, relaxed, [crossPen, capPen, congW]) -> [ok, cost, gates, blockers...]; strict success inserts the wire
CmmValue Topo_route(CmmValue self, CmmValue hv, CmmValue widv, CmmValue spv, CmmValue gpv, CmmValue txv, CmmValue tyv, CmmValue relv, CmmValue parv) {
    (void)self; CmmValue out = cmm_new_list(); Topo* T = TP(hv); if (!T) return out; int wid = (int)I(widv);
    float cp = 8.f, cap = 30.f, cw = 0.3f; if (parv.tag == CV_LIST && parv.list->len >= 3) { cp = (float)F(parv.list->items[0]); cap = (float)F(parv.list->items[1]); cw = (float)F(parv.list->items[2]); }
    int mode = (int)I(relv); bool relaxed = (mode == 1); removeWire(T, wid);   // 0 strict + insert, 1 relaxed (blockers, no insert), 2 strict dry run
    SearchOut R = search(T, rawPoly(T, I(spv)), rawPoly(T, I(gpv)), F(txv), F(tyv), relaxed, cp, cap, cw, nullptr);
    cmm_list_add(out, cmm_int(R.ok ? 1 : 0)); cmm_list_add(out, cmm_float(R.cost)); cmm_list_add(out, cmm_int((int64_t)R.steps.size()));
    if (R.ok && mode == 0) insertWire(T, wid, R.steps);
    for (int b : R.blockers) cmm_list_add(out, cmm_int(b));
    return out;
}
CmmValue Topo_rip(CmmValue self, CmmValue hv, CmmValue widv) { (void)self; Topo* T = TP(hv); if (T) removeWire(T, (int)I(widv)); return cmm_int(0); }
// gates(h, wid) -> flat [x1,y1,x2,y2]* of the gates the wire crosses (the corridor)
CmmValue Topo_gates(CmmValue self, CmmValue hv, CmmValue widv) {
    (void)self; CmmValue out = cmm_new_list(); Topo* T = TP(hv); if (!T) return out; int wid = (int)I(widv); if (wid < 0 || (size_t)wid >= T->wires.size()) return out;
    for (auto& s : T->wires[wid]) { const Topo::Edge& E = T->ed[s.e]; const P2 &a = T->pt[E.v0], &b = T->pt[E.v1]; cmm_list_add(out, cmm_float(a.x / 1000.0)); cmm_list_add(out, cmm_float(a.y / 1000.0)); cmm_list_add(out, cmm_float(b.x / 1000.0)); cmm_list_add(out, cmm_float(b.y / 1000.0)); }
    return out;
}
// polyEdges(h, poly) -> number of terminal gates the polygon owns
CmmValue Topo_terminals(CmmValue self, CmmValue hv, CmmValue pv) { (void)self; Topo* T = TP(hv); int n = 0; if (T) for (auto& E : T->ed) if (E.owner == rawPoly(T, I(pv)) && E.nt == 1) n++;
    return cmm_int(n); }
// checkState(h) -> [violations of the corner invariant, gates over capacity]
CmmValue Topo_checkState(CmmValue self, CmmValue hv) {
    (void)self; CmmValue out = cmm_new_list(); Topo* T = TP(hv); if (!T) return out; int bad = 0, over = 0;
    for (auto& E : T->ed) if ((int)E.order.size() > (int)E.cap + 0 && E.owner < 0) over++;
    for (size_t t = 0; t < T->tr.size(); t++) { if (!T->tr[t].alive || T->tr[t].region != 1) continue;
        for (int k = 0; k < 3; k++) { int c = T->corner[t][k]; if (c == 0) continue; const Tri& tt = T->tr[t]; int C = tt.v[k]; int ea = T->teid[t][(k + 1) % 3], eb = T->teid[t][(k + 2) % 3]; if (ea < 0 || eb < 0) { bad++; continue; }
            const auto &oa = T->ed[ea].order, &ob = T->ed[eb].order; std::vector<int> la, lb;
            for (int j = 0; j < c; j++) { la.push_back((C == T->ed[ea].v0) ? oa[j] : oa[oa.size() - 1 - j]); lb.push_back((C == T->ed[eb].v0) ? ob[j] : ob[ob.size() - 1 - j]); }
            if (la != lb) bad++; } }
    cmm_list_add(out, cmm_int(bad)); cmm_list_add(out, cmm_int(over)); return out;
}
// ---- multi-layer API ----
// create([topo handles, one per layer]) -> ml; addSite before build
CmmValue Topo_mlCreate(CmmValue self, CmmValue hl) {
    (void)self; if (hl.tag != CV_LIST) return cmm_int(-1); ML* M = new ML(); M->nl = (int)hl.list->len;
    for (int i = 0; i < M->nl; i++) { Topo* T = TP(hl.list->items[i]); if (!T) { delete M; return cmm_int(-1); } M->L.push_back(T); }
    int64_t h; if (!g_ml_free.empty()) { h = g_ml_free.back(); g_ml_free.pop_back(); g_ml[h] = M; } else { g_ml.push_back(M); h = (int64_t)g_ml.size() - 1; } return cmm_int(h);
}
CmmValue Topo_mlFree(CmmValue self, CmmValue mv) { (void)self; int64_t i = I(mv); if (i >= 0 && (size_t)i < g_ml.size() && g_ml[i]) { delete g_ml[i]; g_ml[i] = nullptr; g_ml_free.push_back(i); } return cmm_int(0); }
CmmValue Topo_mlAddSite(CmmValue self, CmmValue mv, CmmValue xv, CmmValue yv) {
    (void)self; ML* M = MLp(mv); if (!M) return cmm_int(-1); ML::Site S; S.x = F(xv); S.y = F(yv); ll cx = llround(S.x * 1000.0), cy = llround(S.y * 1000.0);
    for (int l = 0; l < M->nl; l++) { Topo* T = M->L[l]; Topo::RawPoly p; p.kind = 2; p.net = -2; p.keep = true; ll ox[3] = {0, -3, 3}, oy[3] = {3, -2, -2}; for (int k = 0; k < 3; k++) p.pts.push_back({cx + ox[k], cy + oy[k]}); T->raw.push_back(p); S.poly.push_back((int)T->raw.size() - 1); }
    M->sites.push_back(S); return cmm_int((int64_t)M->sites.size() - 1);
}
// build(ml, pitch, rho, viaCost) -> [sites, total gates]
CmmValue Topo_mlBuild(CmmValue self, CmmValue mv, CmmValue pitchv, CmmValue rhov, CmmValue vcv, CmmValue clrv, CmmValue widv) {
    (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); if (!M) return out; M->pitch = F(pitchv); M->rho = F(rhov); M->viaCost = F(vcv); M->clr = F(clrv); M->wid = F(widv); M->clrG = M->clr;
    M->edgeOff.assign(M->nl + 1, 0); M->sop.assign(M->nl, {}); M->capBase.assign(M->nl, {}); M->actNet.assign(M->nl, {}); M->hole.assign((size_t)M->sites.size() * M->nl, {}); M->spokes.assign(M->sites.size(), {});
    for (int l = 0; l < M->nl; l++) { Topo* T = M->L[l]; T->nReal = 0; T->dropped = 0; CmmValue hv = cmm_int(0); (void)hv;
        // build + prepare through the single-layer routines
        int64_t hnd = -1; for (size_t i = 0; i < g_tp.size(); i++) if (g_tp[i] == T) hnd = (int64_t)i;
        Topo_build(cmm_int(0), cmm_int(hnd)); prepare(T, M->pitch, M->clr, M->wid);
        M->edgeOff[l + 1] = M->edgeOff[l] + (int)T->ed.size(); M->sop[l].assign(T->polys.size(), -1); }
    for (size_t s = 0; s < M->sites.size(); s++) for (int l = 0; l < M->nl; l++) { int fp = rawPoly(M->L[l], M->sites[s].poly[l]); if (fp >= 0) M->sop[l][fp] = (int)s; }
    for (int l = 0; l < M->nl; l++) { Topo* T = M->L[l]; size_t NE = T->ed.size(); M->capBase[l].assign(NE, 0); M->actNet[l].assign(NE, -1); M->hist.resize(M->nl); M->hist[l].assign(NE, 0.f);
        for (size_t e = 0; e < NE; e++) { Topo::Edge& E = T->ed[e];
            if (E.owner >= 0 && E.nt == 1) { int s = M->sop[l][E.owner]; if (s >= 0) { E.cap = 4; M->hole[(size_t)s * M->nl + l].push_back((int)e); } M->capBase[l][e] = E.cap; continue; }
            M->capBase[l][e] = E.cap; int vs[2] = {E.v0, E.v1};
            for (int k = 0; k < 2; k++) { int po = T->vObs[vs[k]]; if (po < 0) continue; int s = M->sop[l][po]; if (s < 0) continue; if (T->vObs[vs[1 - k]] != po) M->spokes[s].push_back({l, (int)e}); } } }
    M->totalEdges = M->edgeOff[M->nl]; size_t want = 1 << 18; while (want < (size_t)M->totalEdges * 32 && want < (1u << 24)) want <<= 1;
    M->tab.assign(want, ML::Rec{0, 0, 0, 0, 0, 0, 0}); M->mask = (uint32_t)want - 1; M->stamp = 0; M->cnt = 0;
    cmm_list_add(out, cmm_int((int64_t)M->sites.size())); cmm_list_add(out, cmm_int(M->totalEdges)); return out;
}
// route(ml, ci, net, [start poly per layer], [goal poly per layer], tx, ty, mode, [crossPen, capPen, congW], maxVias) -> [ok, cost, pieces, vias, failSite, blockers...]
static CmmValue mlRouteRun(ML* M, int ci, int net, const std::vector<int>& sp, const std::vector<int>& gp, double tx, double ty, int mode, float cp, float cap, float cw, int maxVias) {
    CmmValue out = cmm_new_list();
    for (int l = 0; l < M->nl; l++) if (sp[l] >= 0 && sp[l] == gp[l]) { cmm_list_add(out, cmm_int(2)); return out; }   // both ends are one piece of copper already
    if ((size_t)ci >= M->connPieces.size()) { M->connPieces.resize(ci + 1); M->connSites.resize(ci + 1); }
    double t0_ = nowMs(); if (mode == 0) mlRipConn(M, ci); double t1_ = nowMs(); g_tRip += t1_ - t0_;
    M->curW = ((size_t)ci < M->connW.size() && M->connW[ci] > 0) ? M->connW[ci] : 0.0; long e0_ = g_nExp; MLOut R = mlSearch(M, net, sp, gp, tx, ty, mode == 1, cp, cap, cw, maxVias); int failSite = -1; double t2_ = nowMs(); g_tSearch += t2_ - t1_; g_nSearch++; if (!R.ok) { g_nFail++; g_nExpFail += g_nExp - e0_; }
    if (R.ok && mode == 0) {
        if (!mlCommit(M, ci, net, R, &failSite)) R.ok = false;
        else { if ((size_t)ci >= M->conns.size()) M->conns.resize(ci + 1); ConnRec& C = M->conns[ci]; C.has = true; C.net = net; C.sp = sp; C.gp = gp; C.tx = tx; C.ty = ty; C.plan = R; C.sAlt = -1; C.gAlt = -1; if (!R.pieces.empty() && !R.pieces[0].steps.empty()) { mlEnsureAlt(M); { const MPiece& P0 = R.pieces[0]; int ow = M->L[P0.layer]->ed[P0.steps[0].e].owner; for (size_t k = 0; k < M->altS[P0.layer].size(); k++) if (M->altS[P0.layer][k] == ow && ow != sp[P0.layer]) C.sAlt = M->altSi[P0.layer][k]; } { const MPiece& PL = R.pieces.back(); int ow = M->L[PL.layer]->ed[PL.steps.back().e].owner; for (size_t k = 0; k < M->altG[PL.layer].size(); k++) if (M->altG[PL.layer][k] == ow && ow != gp[PL.layer]) C.gAlt = M->altGi[PL.layer][k]; } }
               double ax = 0, ay = 0; bool f = false; for (int l = 0; l < M->nl && !f; l++) if (sp[l] >= 0) for (auto& E : M->L[l]->ed) if (E.owner == sp[l] && E.nt == 1) { ax = E.mx; ay = E.my; f = true; break; }
               C.air = fhypot(ax - C.tx, ay - C.ty); }
    }
    cmm_list_add(out, cmm_int(R.ok ? 1 : 0)); cmm_list_add(out, cmm_float(R.cost)); cmm_list_add(out, cmm_int((int64_t)R.pieces.size())); cmm_list_add(out, cmm_int((int64_t)R.sites.size())); cmm_list_add(out, cmm_int(failSite));
    g_tCommit += nowMs() - t2_;
    for (int b : R.blockers) if (b != ci) cmm_list_add(out, cmm_int(b));
    return out;
}
CmmValue Topo_mlRoute(CmmValue self, CmmValue mv, CmmValue civ, CmmValue netv, CmmValue spv, CmmValue gpv, CmmValue txv, CmmValue tyv, CmmValue modev, CmmValue parv, CmmValue mvv) {
    (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); if (!M || spv.tag != CV_LIST || gpv.tag != CV_LIST) return out;
    int ci = (int)I(civ), net = (int)I(netv), mode = (int)I(modev); std::vector<int> sp(M->nl, -1), gp(M->nl, -1);
    for (int l = 0; l < M->nl; l++) { if ((size_t)l < spv.list->len) sp[l] = rawPoly(M->L[l], I(spv.list->items[l])); if ((size_t)l < gpv.list->len) gp[l] = rawPoly(M->L[l], I(gpv.list->items[l])); }
    float cp = 8.f, cap = 30.f, cw = 0.3f; if (parv.tag == CV_LIST && parv.list->len >= 3) { cp = (float)F(parv.list->items[0]); cap = (float)F(parv.list->items[1]); cw = (float)F(parv.list->items[2]); }
    return mlRouteRun(M, ci, net, sp, gp, F(txv), F(tyv), mode, cp, cap, cw, (int)I(mvv));
}
CmmValue Topo_mlRip(CmmValue self, CmmValue mv, CmmValue civ) { (void)self; ML* M = MLp(mv); if (M) mlRipConn(M, (int)I(civ)); return cmm_int(0); }
// pieces(ml, ci) -> [[layer, gate coords...]..., [via x, y ...]]
CmmValue Topo_mlPieces(CmmValue self, CmmValue mv, CmmValue civ) {
    (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); int ci = (int)I(civ); if (!M || ci < 0 || (size_t)ci >= M->connPieces.size()) return out;
    for (int pid : M->connPieces[ci]) { CmmValue pl = cmm_new_list(); int l = M->pieceLayer[pid]; Topo* T = M->L[l]; cmm_list_add(pl, cmm_int(l));
        if ((size_t)pid < T->wires.size()) for (auto& s : T->wires[pid]) { const Topo::Edge& E = T->ed[s.e]; const P2 &a = T->pt[E.v0], &b = T->pt[E.v1]; cmm_list_add(pl, cmm_float(a.x / 1000.0)); cmm_list_add(pl, cmm_float(a.y / 1000.0)); cmm_list_add(pl, cmm_float(b.x / 1000.0)); cmm_list_add(pl, cmm_float(b.y / 1000.0)); }
        cmm_list_add(out, pl); }
    CmmValue vl = cmm_new_list(); for (int s : M->connSites[ci]) { cmm_list_add(vl, cmm_float(M->sites[s].x)); cmm_list_add(vl, cmm_float(M->sites[s].y)); } cmm_list_add(out, vl);
    return out;
}
// refine(ml, worth, margin) -> number of connections that came out shorter: each is taken out and planned again (no congestion price, hard capacities), longest detours first; kept only if shorter, else put back exactly
CmmValue Topo_mlStats(CmmValue self) { (void)self; CmmValue o = cmm_new_list(); cmm_list_add(o, cmm_float(g_tSearch)); cmm_list_add(o, cmm_float(g_tCommit)); cmm_list_add(o, cmm_float(g_tRip)); cmm_list_add(o, cmm_int(g_nSearch)); cmm_list_add(o, cmm_int(g_nExp)); cmm_list_add(o, cmm_int(g_nFail)); cmm_list_add(o, cmm_int(g_nExpFail)); return o; }
// penalise(ml, ci, x, y) -> 1 when a gate was found: the capacity estimate was too high where the realisation of ci failed. The gate of ci nearest to (x, y)
// loses room for one wire (it may not carry more than the others it holds) and gets history, so a re-plan moves a wire away from there.
CmmValue Topo_mlPenalise(CmmValue self, CmmValue mv, CmmValue civ, CmmValue xv, CmmValue yv) {
    (void)self; ML* M = MLp(mv); int ci = (int)I(civ); if (!M || ci < 0 || (size_t)ci >= M->connPieces.size()) return cmm_int(0);
    double px = F(xv), py = F(yv), best = 1e30; int bl = -1, be = -1;
    for (int pid : M->connPieces[ci]) { int l = M->pieceLayer[pid]; Topo* T = M->L[l]; if ((size_t)pid >= T->wires.size()) continue;
        for (auto& st : T->wires[pid]) { const Topo::Edge& E = T->ed[st.e]; if (E.nt != 2 || E.owner >= 0) continue; V2 a{T->pt[E.v0].x / 1000.0, T->pt[E.v0].y / 1000.0}, b{T->pt[E.v1].x / 1000.0, T->pt[E.v1].y / 1000.0}; double dd = segDist(a, b, V2{px, py}, nullptr); if (dd < best) { best = dd; bl = l; be = st.e; } } }
    if (bl < 0) return cmm_int(0);
    Topo::Edge& E = M->L[bl]->ed[be]; float load = (float)E.order.size(); E.cap = std::min(E.cap, std::max(0.f, load - 1.f)); M->hist[bl][be] += 3.0f; return cmm_int(1);
}
CmmValue Topo_mlSetWidth(CmmValue self, CmmValue mv, CmmValue civ, CmmValue wv) { (void)self; ML* M = MLp(mv); int ci = (int)I(civ); if (!M || ci < 0) return cmm_empty(); if ((size_t)ci >= M->connW.size()) M->connW.resize(ci + 1, 0.f); M->connW[ci] = (float)F(wv); return cmm_empty(); }
CmmValue Topo_setEdgeClr(CmmValue self, CmmValue cv) { (void)self; g_edgeClr = F(cv); return cmm_empty(); }
CmmValue Topo_mlSetWeight(CmmValue self, CmmValue mv, CmmValue wv) { (void)self; ML* M = MLp(mv); if (M) M->hw = (float)F(wv); return cmm_empty(); }
CmmValue Topo_mlSetRelaxHard(CmmValue self, CmmValue mv, CmmValue v) { (void)self; ML* M = MLp(mv); if (M) M->relaxHard = I(v) != 0; return cmm_empty(); }
CmmValue Topo_mlSetCap(CmmValue self, CmmValue mv, CmmValue cv) { (void)self; ML* M = MLp(mv); if (M) M->capExp = (long)I(cv); return cmm_empty(); }
CmmValue Topo_mlRefine(CmmValue self, CmmValue mv, CmmValue worthv, CmmValue marginv, CmmValue parv) {
    (void)self; ML* M = MLp(mv); if (!M) return cmm_int(0); double worth = F(worthv), margin = F(marginv); int moved = 0;
    float cp = 8.f, cap = 30.f; if (parv.tag == CV_LIST && parv.list->len >= 2) { cp = (float)F(parv.list->items[0]); cap = (float)F(parv.list->items[1]); }
    std::vector<std::pair<double, int>> order; for (size_t i = 0; i < M->conns.size(); i++) { ConnRec& C = M->conns[i]; if (!C.has || M->connPieces.size() <= i || M->connPieces[i].empty()) continue; double was = mlPlanLen(M, C.plan, worth); order.push_back({C.air - was, (int)i}); }
    std::sort(order.begin(), order.end());
    for (auto& oc : order) { int ci = oc.second; ConnRec C = M->conns[ci]; double was = mlPlanLen(M, C.plan, worth); double need = (C.plan.sites.empty() ? margin : margin * 20); if (C.air + (C.plan.sites.empty() ? worth : 0.0) >= was) continue;
        { for (size_t k = 0; k < C.plan.pieces.size(); k++) { int pid = ci * 8 + (int)k; Topo* T = M->L[C.plan.pieces[k].layer]; for (auto& st : C.plan.pieces[k].steps) { auto& o = T->ed[st.e].order; auto it = std::find(o.begin(), o.end(), pid); if (it != o.end()) st.slot = (int)(it - o.begin()); } } }   // positions as they are now, so the plan can be put back exactly
        mlRipConn(M, ci); MLOut R = mlSearch(M, C.net, C.sp, C.gp, C.tx, C.ty, false, cp, cap, 0.f, (int)C.plan.sites.size() + 1); bool ok = false;
        if (R.ok && mlPlanLen(M, R, worth) < was - need) { int fs = -1; if (mlCommit(M, ci, C.net, R, &fs)) { M->conns[ci].plan = R; ok = true; moved++; } }
        if (!ok) { int fs = -1; if (!mlCommit(M, ci, C.net, C.plan, &fs)) { M->conns[ci].has = false; } } }
    return cmm_int(moved);
}
// untangle(ml, worth, [pitch, detour, most, crossPen, capPen]) -> number kept (Weave's untangle): longest detours first, the wires that block a connection's short way are lifted with it,
// it goes in by the short way and they go back where they now fit; kept only when all fit and the copper (vias at their worth) is less by a pitch, else everything is put back exactly
CmmValue Topo_mlUntangle(CmmValue self, CmmValue mv, CmmValue worthv, CmmValue parv) {
    (void)self; ML* M = MLp(mv); if (!M) return cmm_int(0); double worth = F(worthv); int kept = 0;
    double pitch = 1.0, detour = 1.25; int most = 12; float cp = 4.f, cap = 4.f, cp2 = 8.f, cap2 = 30.f;
    if (parv.tag == CV_LIST && parv.list->len >= 5) { pitch = F(parv.list->items[0]); detour = F(parv.list->items[1]); most = (int)I(parv.list->items[2]); cp = (float)F(parv.list->items[3]); cap = (float)F(parv.list->items[4]); }
    std::set<std::pair<int, std::vector<int>>> failed;
    auto snap = [&](int c) { ConnRec& C = M->conns[c]; for (size_t k = 0; k < C.plan.pieces.size(); k++) { int pid = c * 8 + (int)k; Topo* T = M->L[C.plan.pieces[k].layer]; for (auto& st : C.plan.pieces[k].steps) { auto& o = T->ed[st.e].order; auto it = std::find(o.begin(), o.end(), pid); if (it != o.end()) st.slot = (int)(it - o.begin()); } } };
    for (int sweep = 0; sweep < 3; sweep++) {
        std::vector<std::pair<double, int>> order;
        for (size_t i = 0; i < M->conns.size(); i++) { ConnRec& C = M->conns[i]; if (!C.has || M->connPieces.size() <= i || M->connPieces[i].empty()) continue; double was = mlPlanLen(M, C.plan, worth); if (was > detour * C.air + 2.0 * pitch) order.push_back({C.air - was, (int)i}); }
        std::sort(order.begin(), order.end()); int changed = 0;
        for (auto& oc : order) { int ci = oc.second; if (!M->conns[ci].has || M->connPieces[ci].empty()) continue;
            snap(ci); ConnRec C = M->conns[ci]; double was = mlPlanLen(M, C.plan, worth); mlRipConn(M, ci);
            MLOut Rr = mlSearch(M, C.net, C.sp, C.gp, C.tx, C.ty, true, cp, cap, 0.f, (int)C.plan.sites.size() + 1);
            bool skip = !Rr.ok || (was - mlPlanLen(M, Rr, worth) < 2.0 * pitch);
            std::vector<int> mv2; if (!skip) { for (int b : Rr.blockers) if (b != ci && b >= 0 && (size_t)b < M->conns.size() && M->conns[b].has && !M->connPieces[b].empty()) mv2.push_back(b); std::sort(mv2.begin(), mv2.end()); mv2.erase(std::unique(mv2.begin(), mv2.end()), mv2.end()); if (mv2.empty() || (int)mv2.size() > most || failed.count({ci, mv2})) skip = true; }
            if (skip) { int fs = -1; if (!mlCommit(M, ci, C.net, C.plan, &fs)) M->conns[ci].has = false; continue; }
            double before = was; for (int b : mv2) before += mlPlanLen(M, M->conns[b].plan, worth);
            std::vector<ConnRec> saved; for (int b : mv2) { snap(b); saved.push_back(M->conns[b]); mlRipConn(M, b); }
            bool ok = false; MLOut R2 = mlSearch(M, C.net, C.sp, C.gp, C.tx, C.ty, false, cp2, cap2, 0.f, (int)C.plan.sites.size() + 1); int fs = -1; bool inC = false;
            std::vector<bool> inB(mv2.size(), false); double after = 0;
            if (R2.ok && mlCommit(M, ci, C.net, R2, &fs)) { inC = true; M->conns[ci].plan = R2; after = mlPlanLen(M, R2, worth); ok = true;
                std::vector<int> ord(mv2.size()); for (size_t k = 0; k < ord.size(); k++) ord[k] = (int)k; std::sort(ord.begin(), ord.end(), [&](int a, int b) { return saved[a].air < saved[b].air; });
                for (int k : ord) { ConnRec& S = saved[k]; MLOut Rb = mlSearch(M, S.net, S.sp, S.gp, S.tx, S.ty, false, cp2, cap2, 0.f, (int)S.plan.sites.size() + 1); if (!Rb.ok) { ok = false; break; } int f2 = -1; if (!mlCommit(M, mv2[k], S.net, Rb, &f2)) { ok = false; break; } M->conns[mv2[k]].plan = Rb; inB[k] = true; after += mlPlanLen(M, Rb, worth); } }
            if (ok && after < before - pitch) { kept++; changed++; continue; }
            failed.insert({ci, mv2});
            for (size_t k = mv2.size(); k-- > 0;) if (inB[k]) mlRipConn(M, mv2[k]);
            if (inC) mlRipConn(M, ci);
            for (size_t k = mv2.size(); k-- > 0;) { int f2 = -1; M->conns[mv2[k]] = saved[k]; if (!mlCommit(M, mv2[k], saved[k].net, saved[k].plan, &f2)) M->conns[mv2[k]].has = false; }
            { int f2 = -1; M->conns[ci] = C; if (!mlCommit(M, ci, C.net, C.plan, &f2)) M->conns[ci].has = false; }
        }
        if (!changed) break;
    }
    return cmm_int(kept);
}
// regret(ml, ci, net, [start poly per layer], [goal poly per layer], tx, ty, alpha, maxVias) -> [cost of the best route (-1: none), regret]: Weave's candidate regret (cost of the second distinct
// route, found with the first one's gates made dearer by alpha of its length, less the best); 1e9 when there is only one route
CmmValue Topo_mlRegret(CmmValue self, CmmValue mv, CmmValue civ, CmmValue netv, CmmValue spv, CmmValue gpv, CmmValue txv, CmmValue tyv, CmmValue alv, CmmValue mvv) {
    (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); if (!M || spv.tag != CV_LIST || gpv.tag != CV_LIST) return out;
    int net = (int)I(netv); std::vector<int> sp(M->nl, -1), gp(M->nl, -1);
    for (int l = 0; l < M->nl; l++) { if ((size_t)l < spv.list->len) sp[l] = rawPoly(M->L[l], I(spv.list->items[l])); if ((size_t)l < gpv.list->len) gp[l] = rawPoly(M->L[l], I(gpv.list->items[l])); }
    int ci = (int)I(civ); M->curW = ((size_t)ci < M->connW.size() && M->connW[ci] > 0) ? M->connW[ci] : 0.0; double alpha = F(alv); int mx = (int)I(mvv);
    MLOut R1 = mlSearch(M, net, sp, gp, F(txv), F(tyv), false, 8.f, 30.f, 0.f, mx);
    if (!R1.ok) { cmm_list_add(out, cmm_float(-1.0)); cmm_list_add(out, cmm_float(-1e9)); return out; }
    double len1 = 0; size_t nst = 0; for (auto& pc : R1.pieces) { Topo* T = M->L[pc.layer]; for (size_t i = 0; i + 1 < pc.steps.size(); i++) { const Topo::Edge &a = T->ed[pc.steps[i].e], &b = T->ed[pc.steps[i + 1].e]; len1 += fhypot(a.mx - b.mx, a.my - b.my); } nst += pc.steps.size(); }
    float bump = (float)(alpha * std::max(len1, 1e-6) / std::max<size_t>(nst, 1)); float hw0 = M->histW; M->histW = 1.f;
    for (auto& pc : R1.pieces) for (auto& st : pc.steps) M->hist[pc.layer][st.e] += bump;
    MLOut R2 = mlSearch(M, net, sp, gp, F(txv), F(tyv), false, 8.f, 30.f, 0.f, mx);
    double pen = 0; if (R2.ok) for (auto& pc : R2.pieces) for (auto& st : pc.steps) { bool in = false; for (auto& p1 : R1.pieces) if (p1.layer == pc.layer) for (auto& s1 : p1.steps) if (s1.e == st.e) { in = true; break; } if (in) pen += bump; }
    for (auto& pc : R1.pieces) for (auto& st : pc.steps) M->hist[pc.layer][st.e] -= bump; M->histW = hw0;
    cmm_list_add(out, cmm_float(R1.cost));
    double reg = 1e9; if (R2.ok) { double c2 = R2.cost - pen; bool same = (R2.pieces.size() == R1.pieces.size()); if (same) for (size_t k = 0; k < R1.pieces.size() && same; k++) { if (R1.pieces[k].steps.size() != R2.pieces[k].steps.size()) { same = false; break; } for (size_t i = 0; i < R1.pieces[k].steps.size(); i++) if (R1.pieces[k].steps[i].e != R2.pieces[k].steps[i].e) { same = false; break; } }
        reg = same ? 1e9 : (c2 - R1.cost); }
    cmm_list_add(out, cmm_float(reg)); return out;
}


// ---- Phase 1 API: init(ml, [K, alpha, restarts, seed, regret, lookahead, demand, wD, xMul, sevMul, confMul, presFac]) / add / prep / gen / select / next / place ----
static double p1CurCost(ML* M, Ph1& P, const Cand& cd) { Topo* T = M->L[cd.layer]; int over = 0; for (int e : cd.path.g) if ((double)T->ed[e].order.size() + 1.0 - (double)T->ed[e].cap > 1e-9) over++; return cd.score + P.presFac * over; }
static double p1Regret(ML* M, Ph1& P, int ci) {
    Ph1Conn& C = P.c[ci]; if (!P.regretOrder) return -C.airLen; if (C.cands.empty()) return -1e300;
    std::vector<double> cs; for (auto& cd : C.cands) cs.push_back(p1CurCost(M, P, cd)); std::sort(cs.begin(), cs.end()); if (cs.size() == 1) return 1e300; return cs[1] - cs[0];
}
static void p1Leave(ML* M, int ci) {   // the connection is routed: out of the demand map and the airwire index
    Ph1& P = *M->p1; Ph1Conn& C = P.c[ci]; C.pending = false; double share = 1.0 / (double)std::max<size_t>(1, C.layers.size());
    for (int l : C.layers) { for (int g : C.demandG[l]) P.demand[g] -= (float)share; for (int e : C.air[l].g) { auto& v = P.airIdx[M->edgeOff[l] + e]; auto it = std::find(v.begin(), v.end(), ci); if (it != v.end()) v.erase(it); } }
}
CmmValue Topo_mlP1Init(CmmValue self, CmmValue mv, CmmValue parv) {
    (void)self; ML* M = MLp(mv); if (!M) return cmm_int(0); delete M->p1; M->p1 = new Ph1(); Ph1& P = *M->p1;
    double mulX = 2.0, mulS = 50.0, mulC = 5.0; if (parv.tag == CV_LIST && parv.list->len >= 12) { auto& it = parv.list->items; P.K = (int)I(it[0]); P.alpha = F(it[1]); P.restarts = (int)I(it[2]); P.seed = (unsigned)I(it[3]); P.regretOrder = I(it[4]) != 0; P.lookahead = I(it[5]) != 0; P.demandOn = I(it[6]) != 0; P.wD = F(it[7]); mulX = F(it[8]); mulS = F(it[9]); mulC = F(it[10]); P.presFac = F(it[11]); }
    // the median distance of a pad to its nearest neighbour scales the lookahead weights (topo/costs.py median_pad_pitch)
    { Topo* T = M->L[0]; std::vector<V2> cs; for (auto& Pl : T->polys) { if (Pl.kind != 2 || Pl.net == -2 || Pl.vs.size() < 3) continue; double x = 0, y = 0; for (int v : Pl.vs) { x += T->pt[v].x / 1000.0; y += T->pt[v].y / 1000.0; } cs.push_back(V2{x / Pl.vs.size(), y / Pl.vs.size()}); }
      std::vector<double> nn; for (size_t i = 0; i < cs.size(); i++) { double b = 1e18; for (size_t j = 0; j < cs.size(); j++) if (j != i) b = std::min(b, d2(cs[i], cs[j])); if (b < 1e17) nn.push_back(b); }
      if (nn.size() >= 1) { std::sort(nn.begin(), nn.end()); P.pitch = nn[nn.size() / 2]; if (P.pitch <= 0) P.pitch = 1.0; } }
    P.lamX = mulX * P.pitch; P.lamSev = mulS * P.pitch; P.lamConf = mulC * P.pitch;
    P.demand.assign(M->totalEdges, 0.f); P.airIdx.assign(M->totalEdges, std::vector<int>()); P.users.assign(M->totalEdges, std::vector<int>());
    P.vobs.resize(M->nl); for (int l = 0; l < M->nl; l++) { Topo* T = M->L[l]; P.vobs[l].assign(T->pt.size(), 0); for (size_t v = 0; v < T->pt.size(); v++) P.vobs[l][v] = T->vObs[v] >= 0 ? T->vObs[v] : -3 - (int)v;
        for (auto& Pl : T->polys) if (Pl.kind == 1) for (int v : Pl.vs) P.vobs[l][v] = -2; }
    P.bars.assign(M->nl, Barrier()); P.pools.assign(M->nl, std::vector<GPath>());
    return cmm_int(1);
}
CmmValue Topo_mlP1Add(CmmValue self, CmmValue mv, CmmValue civ, CmmValue netv, CmmValue spv, CmmValue gpv, CmmValue sxv, CmmValue syv, CmmValue txv, CmmValue tyv) {
    (void)self; ML* M = MLp(mv); if (!M || !M->p1 || spv.tag != CV_LIST || gpv.tag != CV_LIST) return cmm_int(0); std::vector<int> sp(M->nl, -1), gp(M->nl, -1);
    for (int l = 0; l < M->nl; l++) { if ((size_t)l < spv.list->len) sp[l] = rawPoly(M->L[l], I(spv.list->items[l])); if ((size_t)l < gpv.list->len) gp[l] = rawPoly(M->L[l], I(gpv.list->items[l])); }
    p1Add(M, (int)I(civ), (int)I(netv), sp, gp, F(sxv), F(syv), F(txv), F(tyv)); return cmm_int(1);
}
CmmValue Topo_mlP1Prep(CmmValue self, CmmValue mv, CmmValue civ) { (void)self; ML* M = MLp(mv); if (!M || !M->p1) return cmm_int(0); double t0 = nowMs(); p1Prep(M, (int)I(civ)); M->p1->msGen += nowMs() - t0; return cmm_int(1); }
CmmValue Topo_mlP1Gen(CmmValue self, CmmValue mv, CmmValue civ) {
    (void)self; ML* M = MLp(mv); if (!M || !M->p1) return cmm_int(0); Ph1& P = *M->p1; double t0 = nowMs();
    if (!P.barBuilt) { for (int l = 0; l < M->nl; l++) p1Barrier(M, P, l, P.bars[l], P.pools[l]); P.barBuilt = true; }
    int ci = (int)I(civ); p1Gen(M, ci, P.bars, P.pools); P.nCand += (long)P.c[ci].cands.size(); P.msGen += nowMs() - t0; return cmm_int((int64_t)P.c[ci].cands.size());
}
CmmValue Topo_mlP1Select(CmmValue self, CmmValue mv) {
    (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); if (!M || !M->p1) return out; Ph1& P = *M->p1; double t0 = nowMs(); double cost = p1Select(M);
    for (size_t ci = 0; ci < P.c.size(); ci++) if (P.c[ci].reg) P.c[ci].regret = p1Regret(M, P, (int)ci);
    P.msSel = nowMs() - t0; cmm_list_add(out, cmm_float(cost)); cmm_list_add(out, cmm_int(P.nCand)); cmm_list_add(out, cmm_float(P.msGen)); cmm_list_add(out, cmm_float(P.msSel)); return out;
}
// the pending connection with the greatest regret (the fewest good ways left), -1 when none
CmmValue Topo_mlP1Next(CmmValue self, CmmValue mv) {
    (void)self; ML* M = MLp(mv); if (!M || !M->p1) return cmm_int(-1); Ph1& P = *M->p1; int best = -1; double br = -1e301;
    for (size_t ci = 0; ci < P.c.size(); ci++) if (P.c[ci].reg && P.c[ci].pending && P.c[ci].regret > br) { br = P.c[ci].regret; best = (int)ci; }
    return cmm_int(best);
}
CmmValue Topo_mlP1Pending(CmmValue self, CmmValue mv, CmmValue civ) { (void)self; ML* M = MLp(mv); int ci = (int)I(civ); return cmm_int((M && M->p1 && ci >= 0 && (size_t)ci < M->p1->c.size() && M->p1->c[ci].reg && M->p1->c[ci].pending) ? 1 : 0); }
CmmValue Topo_mlP1Skip(CmmValue self, CmmValue mv, CmmValue civ) { (void)self; ML* M = MLp(mv); int ci = (int)I(civ); if (M && M->p1 && ci >= 0 && (size_t)ci < M->p1->c.size() && M->p1->c[ci].reg && M->p1->c[ci].pending) p1Leave(M, ci); return cmm_int(1); }
// place the connection: 1. the chosen candidate's gates as a corridor, 2. a wider corridor round it, 3. the unrestricted search (with vias); returns what Topo_mlRoute does
CmmValue Topo_mlP1Place(CmmValue self, CmmValue mv, CmmValue civ, CmmValue maxv) {
    (void)self; ML* M = MLp(mv); int ci = (int)I(civ); if (!M || !M->p1 || ci < 0 || (size_t)ci >= M->p1->c.size()) return cmm_new_list(); Ph1& P = *M->p1; Ph1Conn& C = P.c[ci]; int maxVias = (int)I(maxv);
    CmmValue res = cmm_new_list(); bool done = false; auto ok = [&](CmmValue& r) { return r.tag == CV_LIST && r.list->len > 0 && (I(r.list->items[0]) == 1 || I(r.list->items[0]) == 2); };
    if (!C.cands.empty()) { const Cand& ch = C.cands[C.sel]; M->corr.assign(M->totalEdges, 0); for (int g : ch.gid) M->corr[g] = 1;
        res = mlRouteRun(M, ci, C.net, C.sp, C.gp, C.tx, C.ty, 0, P1_CP, P1_CAP, P1_CW, 0); if (ok(res)) { done = true; P.placedCorr++; }
        if (!done) { for (auto& pc : ch.plan.pieces) { Topo* T = M->L[pc.layer]; for (auto& st : pc.steps) { int t = st.tri; if (t < 0) continue; for (int k = 0; k < 3; k++) { int e = T->teid[t][k]; if (e >= 0) M->corr[M->edgeOff[pc.layer] + e] = 1; int nb = T->tr[t].n[k]; if (nb >= 0 && T->tr[nb].alive) for (int k2 = 0; k2 < 3; k2++) { int e2 = T->teid[nb][k2]; if (e2 >= 0) M->corr[M->edgeOff[pc.layer] + e2] = 1; } } } }
            res = mlRouteRun(M, ci, C.net, C.sp, C.gp, C.tx, C.ty, 0, P1_CP, P1_CAP, P1_CW, 0); if (ok(res)) { done = true; P.placedWide++; } }
        M->corr.clear(); }
    if (!done) { res = mlRouteRun(M, ci, C.net, C.sp, C.gp, C.tx, C.ty, 0, P1_CP, P1_CAP, P1_CW, maxVias); if (ok(res)) P.placedFree++; else P.placeFail++; }
    if (ok(res)) { p1Leave(M, ci);
        if ((size_t)ci < M->conns.size() && M->conns[ci].has) { std::vector<int> g; p1Gids(M, M->conns[ci].plan, g); std::vector<char> seen(P.c.size(), 0);
            for (int x : g) for (int w : P.users[x]) if (!seen[w]) { seen[w] = 1; if (P.c[w].pending) P.c[w].regret = p1Regret(M, P, w); } } }
    else C.pending = false;
    return res;
}
CmmValue Topo_mlP1Stats(CmmValue self, CmmValue mv) {
    (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); if (!M || !M->p1) return out; Ph1& P = *M->p1;
    cmm_list_add(out, cmm_int(P.nCand)); cmm_list_add(out, cmm_float(P.msGen)); cmm_list_add(out, cmm_float(P.msSel)); cmm_list_add(out, cmm_int(P.placedCorr)); cmm_list_add(out, cmm_int(P.placedWide)); cmm_list_add(out, cmm_int(P.placedFree)); cmm_list_add(out, cmm_int(P.placeFail)); cmm_list_add(out, cmm_float(P.pitch)); return out;
}
// ---- Weave's negotiated rip-up and reroute at plan level (plan/ripup.py negotiate): gates may be over-full at a price that rises every round, history builds on the gates that stay over-full ----
struct MLSnap { std::vector<std::vector<Topo::Edge>> ed; std::vector<std::vector<std::vector<Topo::Step>>> wires; std::vector<std::vector<std::array<int,3>>> corner; std::vector<ML::Site> sites; std::vector<ConnRec> conns; std::vector<std::vector<int>> cp, cs; std::vector<int> wn, wc, pl; std::vector<std::vector<int>> act; };
static void mlSnapTake(ML* M, MLSnap& S) { S.ed.clear(); S.wires.clear(); S.corner.clear(); for (int l = 0; l < M->nl; l++) { S.ed.push_back(M->L[l]->ed); S.wires.push_back(M->L[l]->wires); S.corner.push_back(M->L[l]->corner); } S.sites = M->sites; S.conns = M->conns; S.cp = M->connPieces; S.cs = M->connSites; S.wn = M->wireNet; S.wc = M->wireConn; S.pl = M->pieceLayer; S.act = M->actNet; }
static void mlSnapPut(ML* M, const MLSnap& S) { for (int l = 0; l < M->nl; l++) { M->L[l]->ed = S.ed[l]; M->L[l]->wires = S.wires[l]; M->L[l]->corner = S.corner[l]; } M->sites = S.sites; M->conns = S.conns; M->connPieces = S.cp; M->connSites = S.cs; M->wireNet = S.wn; M->wireConn = S.wc; M->pieceLayer = S.pl; M->actNet = S.act; }
// overflow of every gate; fills the connections on over-full gates (count per connection) and returns the total overflow
static int mlOverflow(ML* M, std::map<int, int>* conns) {
    int tot = 0; for (int l = 0; l < M->nl; l++) { Topo* T = M->L[l]; for (size_t e = 0; e < T->ed.size(); e++) { const Topo::Edge& E = T->ed[e]; if (E.nt != 2 || E.owner >= 0) continue; int o = (int)E.order.size() - (int)E.cap; if (o <= 0) continue; tot += o; if (conns) for (int w : E.order) if (M->wireConn[w] >= 0) (*conns)[M->wireConn[w]]++; } }
    return tot;
}
static double mlTotalLen(ML* M, double worth) { double t = 0; for (auto& C : M->conns) if (C.has) t += mlPlanLen(M, C.plan, worth); return t; }
// declare(ml, ci, net, [start poly per layer], [goal poly per layer], tx, ty): the data of a connection that has not been planned (so negotiation can try it)
CmmValue Topo_mlDeclare(CmmValue self, CmmValue mv, CmmValue civ, CmmValue netv, CmmValue spv, CmmValue gpv, CmmValue txv, CmmValue tyv) {
    (void)self; ML* M = MLp(mv); if (!M || spv.tag != CV_LIST || gpv.tag != CV_LIST) return cmm_int(0); int ci = (int)I(civ); if (ci < 0) return cmm_int(0);
    if ((size_t)ci >= M->conns.size()) M->conns.resize(ci + 1); if ((size_t)ci >= M->connPieces.size()) { M->connPieces.resize(ci + 1); M->connSites.resize(ci + 1); }
    ConnRec& C = M->conns[ci]; if (C.has) return cmm_int(1); C.net = (int)I(netv); C.sp.assign(M->nl, -1); C.gp.assign(M->nl, -1);
    for (int l = 0; l < M->nl; l++) { if ((size_t)l < spv.list->len) C.sp[l] = rawPoly(M->L[l], I(spv.list->items[l])); if ((size_t)l < gpv.list->len) C.gp[l] = rawPoly(M->L[l], I(gpv.list->items[l])); }
    C.tx = F(txv); C.ty = F(tyv); double ax = 0, ay = 0; bool f = false; for (int l = 0; l < M->nl && !f; l++) if (C.sp[l] >= 0) for (auto& E : M->L[l]->ed) if (E.owner == C.sp[l] && E.nt == 1) { ax = E.mx; ay = E.my; f = true; break; }
    C.air = fhypot(ax - C.tx, ay - C.ty); C.plan = MLOut(); return cmm_int(f ? 1 : 0);
}
CmmValue Topo_mlHas(CmmValue self, CmmValue mv, CmmValue civ) { (void)self; ML* M = MLp(mv); int ci = (int)I(civ); return cmm_int((M && ci >= 0 && (size_t)ci < M->conns.size() && M->conns[ci].has && !M->connPieces[ci].empty()) ? 1 : 0); }
// negotiate(ml, [presStart, growth, presCap, histInc, maxRounds, stall, quietStall, crossPen, viaCost, maxVias, ms]) -> [rounds, open, overflow after]
CmmValue Topo_mlNegotiate(CmmValue self, CmmValue mv, CmmValue worthv, CmmValue parv) {
    (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); if (!M) return out; double worth = F(worthv);
    double pres0 = 0.5, growth = 1.5, presCap = 100, histInc = 1.0; int maxRounds = 30, stallLim = 8, quietLim = 3; float crossPen = 10.f; double viaN = M->viaCost; int maxVias = 4; double limitMs = 1e12;
    if (parv.tag == CV_LIST && parv.list->len >= 11) { pres0 = F(parv.list->items[0]); growth = F(parv.list->items[1]); presCap = F(parv.list->items[2]); histInc = F(parv.list->items[3]); maxRounds = (int)I(parv.list->items[4]); stallLim = (int)I(parv.list->items[5]); quietLim = (int)I(parv.list->items[6]); crossPen = (float)F(parv.list->items[7]); viaN = F(parv.list->items[8]); maxVias = (int)I(parv.list->items[9]); limitMs = F(parv.list->items[10]); }
    double t0 = nowMs(); double viaWas = M->viaCost; float histWas = M->histW; M->viaCost = viaN; M->histW = 1.f; M->soft = true;
    std::vector<int> fails(M->conns.size() + 1, 0); std::vector<char> dead(M->conns.size() + 1, 0);
    auto wanted = [&](int ci) { const ConnRec& C = M->conns[ci]; return C.net >= 0 || C.has; };
    auto open = [&]() { std::vector<int> o; for (size_t i = 0; i < M->conns.size(); i++) if (wanted((int)i) && !M->conns[i].has && !dead[i]) o.push_back((int)i); return o; };
    auto nOpenAll = [&]() { int n = 0; for (size_t i = 0; i < M->conns.size(); i++) if (wanted((int)i) && !M->conns[i].has) n++; return n; };
    auto place = [&](int ci, bool soft) { ConnRec& C0 = M->conns[ci]; M->soft = soft; M->curW = ((size_t)ci < M->connW.size() && M->connW[ci] > 0) ? M->connW[ci] : 0.0;
        MLOut R = mlSearch(M, C0.net, C0.sp, C0.gp, C0.tx, C0.ty, false, 8.f, (float)(soft ? pres0 : 30.0), 0.f, maxVias); if (!R.ok) return false; int fs = -1;
        if (!mlCommit(M, ci, C0.net, R, &fs)) return false; M->conns[ci].plan = R; M->conns[ci].has = true; return true; };
    MLSnap best; bool haveBest = false; double bestV = 1e18, bestLen = 1e18; double pres = pres0; int rounds = 0, stall = 0; double tr0 = 1e18, tr1 = 1e18; bool first = true;
    // everything not planned is tried first, at the price of an over-full gate
    for (int ci : open()) { if (!place(ci, true)) fails[ci]++; }
    for (;;) {
        std::map<int, int> oc; int over = mlOverflow(M, &oc); std::vector<int> op = open(); double viol = over + (double)nOpenAll(); double len = mlTotalLen(M, worth);
        if (!haveBest || viol < bestV || (viol == bestV && len < bestLen)) { bestV = viol; bestLen = len; mlSnapTake(M, best); haveBest = true; }
        if (first || viol < tr0 || (viol == tr0 && len < tr1)) { tr0 = viol; tr1 = len; stall = 0; first = false; } else stall++;
        if ((over == 0 && op.empty()) || stall >= (over ? stallLim : quietLim) || rounds >= maxRounds || (nowMs() - t0) > limitMs) break;
        rounds++;
        pres = std::min(presCap, pres * growth);
        for (int l = 0; l < M->nl; l++) { Topo* T = M->L[l]; for (size_t e = 0; e < T->ed.size(); e++) { const Topo::Edge& E = T->ed[e]; if (E.nt != 2 || E.owner >= 0) continue; int o = (int)E.order.size() - (int)E.cap; if (o > 0) M->hist[l][e] += (float)(histInc * o); } }
        std::set<int> rip; for (auto& kv : oc) rip.insert(kv.first);
        for (int ci : op) { ConnRec& C = M->conns[ci]; M->soft = false; MLOut r = mlSearch(M, C.net, C.sp, C.gp, C.tx, C.ty, true, crossPen, 0.f, 0.f, maxVias); if (!r.ok) { dead[ci] = 1; continue; } for (int b : r.blockers) if (b != ci && b >= 0 && (size_t)b < M->conns.size() && M->conns[b].has) rip.insert(b); }
        for (int ci : rip) { mlRipConn(M, ci); M->conns[ci].has = false; }
        std::vector<int> todo = open(); std::sort(todo.begin(), todo.end(), [&](int a, int b) { bool ra = rip.count(a) > 0, rb = rip.count(b) > 0; if (ra != rb) return !ra; if (fails[a] != fails[b]) return fails[a] > fails[b]; if (M->conns[a].air != M->conns[b].air) return M->conns[a].air < M->conns[b].air; return a < b; });
        for (int ci : todo) { if (!place(ci, true)) fails[ci]++; if ((nowMs() - t0) > limitMs) break; }
    }
    { std::map<int, int> oc; int over = mlOverflow(M, &oc); std::vector<int> op = open(); double viol = over + (double)nOpenAll(); double len = mlTotalLen(M, worth); if (haveBest && (viol > bestV || (viol == bestV && len > bestLen))) mlSnapPut(M, best); }
    // legalise: no gate over capacity (the worst offender goes first), then what is open goes in where it fits, shortest first
    for (;;) { std::map<int, int> oc; if (mlOverflow(M, &oc) == 0) break; int wc = -1, wn = -1; for (auto& kv : oc) if (kv.second > wn) { wn = kv.second; wc = kv.first; } if (wc < 0) break; mlRipConn(M, wc); M->conns[wc].has = false; }
    M->soft = false;
    for (int pass = 0; pass < 6; pass++) { std::vector<int> op; for (size_t i = 0; i < M->conns.size(); i++) if (wanted((int)i) && !M->conns[i].has) op.push_back((int)i); std::sort(op.begin(), op.end(), [&](int a, int b) { return M->conns[a].air < M->conns[b].air; }); int placed = 0; for (int ci : op) if (place(ci, false)) placed++; if (!placed) break; }
    M->viaCost = viaWas; M->histW = histWas; M->soft = false;
    std::map<int, int> oc; cmm_list_add(out, cmm_int(rounds)); cmm_list_add(out, cmm_int(nOpenAll())); cmm_list_add(out, cmm_int(mlOverflow(M, &oc))); return out;
}

// setAlt(ml, altStarts, altGoals): each a list of [raw poly per layer] (one per alternative end: a pad already joined to the connection's own); [] clears
CmmValue Topo_mlSetAlt(CmmValue self, CmmValue mv, CmmValue sv, CmmValue gv) {
    (void)self; ML* M = MLp(mv); if (!M) return cmm_empty(); mlEnsureAlt(M); for (int l = 0; l < M->nl; l++) { M->altS[l].clear(); M->altG[l].clear(); M->altSi[l].clear(); M->altGi[l].clear(); }
    for (int w = 0; w < 2; w++) { CmmValue v = w ? gv : sv; if (v.tag != CV_LIST) continue;
        for (size_t k = 0; k < v.list->len; k++) { CmmValue row = v.list->items[k]; if (row.tag != CV_LIST) continue;
            for (int l = 0; l < M->nl && (size_t)l < row.list->len; l++) { int64_t raw = I(row.list->items[l]); int pm = rawPoly(M->L[l], raw); if (pm < 0) continue; (w ? M->altG[l] : M->altS[l]).push_back(pm); (w ? M->altGi[l] : M->altSi[l]).push_back((int)k); } } }
    return cmm_empty();
}
// ends(ml, ci) -> [alternative start index (-1: the connection's own pad), alternative goal index]
CmmValue Topo_mlEnds(CmmValue self, CmmValue mv, CmmValue civ) { (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); int ci = (int)I(civ); int a = -1, b = -1; if (M && ci >= 0 && (size_t)ci < M->conns.size()) { a = M->conns[ci].sAlt; b = M->conns[ci].gAlt; } cmm_list_add(out, cmm_int(a)); cmm_list_add(out, cmm_int(b)); return out; }
// trace(ml, ci, piece, sx, sy, gx, gy, w, clr) -> flat [x,y,...] of the taut trace of that piece, or [] when it cannot be drawn
CmmValue Topo_mlTrace(CmmValue self, CmmValue mv, CmmValue civ, CmmValue kv, CmmValue sxv, CmmValue syv, CmmValue gxv, CmmValue gyv, CmmValue wv, CmmValue clrv, CmmValue exv) {
    (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); if (!M) return out; int ci = (int)I(civ); if (ci < 0 || (size_t)ci >= M->conns.size()) return out; std::vector<V2> pts;
    if (!mlTrace(M, ci, (int)I(kv), V2{F(sxv), F(syv)}, V2{F(gxv), F(gyv)}, F(wv), F(clrv), F(exv), M->conns[ci].net, pts)) return out;
    for (auto& q : pts) { cmm_list_add(out, cmm_float(q.x)); cmm_list_add(out, cmm_float(q.y)); } return out;
}
// setDiscs(ml, [x, y, r, ...]) -> the extra discs every following trace keeps out of (an empty list clears them)
CmmValue Topo_mlSetDiscs(CmmValue self, CmmValue mv, CmmValue lv) {
    (void)self; ML* M = MLp(mv); if (!M) return cmm_empty(); M->xd.clear();
    if (lv.tag == CV_LIST) for (int64_t i = 0; i < lv.list->len; i++) M->xd.push_back(F(lv.list->items[i]));
    return cmm_empty();
}
// layerPull(ml, items, rounds) -> [discs of item 0 (x, y, r)*, discs of item 1, ..., [conflicts per round]]
// WeaveEngine 13.2 for the whole board at once: every planned piece (items: ci, piece, sx, sy, ex, ey, w, clr per piece) is pulled taut
// from the topology, the traces of different nets on one layer that come closer than they owe each other are found, and each of the two
// takes a disc at the other's nearest point (what it owes that trace); the layer is pulled again with those discs, up to `rounds` times,
// and the discs of the round with the fewest conflicts are returned. Detail then draws each trace with its discs, so traces drawn one at a
// time agree with their neighbours instead of each being pulled alone against what happens to be drawn before it.
static double segSeg(V2 a, V2 b, V2 c, V2 d, V2* pa, V2* pb) {
    auto cr = [](V2 o, V2 p, V2 q) { return (p.x - o.x) * (q.y - o.y) - (p.y - o.y) * (q.x - o.x); };
    double d1 = cr(a, b, c), d2v = cr(a, b, d), d3 = cr(c, d, a), d4 = cr(c, d, b);
    if (((d1 > 0 && d2v < 0) || (d1 < 0 && d2v > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0))) { double t = d3 / (d3 - d4); V2 x{a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)}; *pa = x; *pb = x; return 0; }
    V2 f; double best = 1e30, dd;
    dd = segDist(c, d, a, &f); if (dd < best) { best = dd; *pa = a; *pb = f; }
    dd = segDist(c, d, b, &f); if (dd < best) { best = dd; *pa = b; *pb = f; }
    dd = segDist(a, b, c, &f); if (dd < best) { best = dd; *pa = f; *pb = c; }
    dd = segDist(a, b, d, &f); if (dd < best) { best = dd; *pa = f; *pb = d; }
    return best;
}
CmmValue Topo_mlLayerPull(CmmValue self, CmmValue mv, CmmValue lv, CmmValue rv) {
    (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); if (!M || lv.tag != CV_LIST) return out;
    struct It { int ci, pk, l, net; V2 s, e; double w, clr; std::vector<double> xd, best; std::vector<V2> pts; };
    std::vector<It> it; int64_t n = lv.list->len / 8;
    for (int64_t i = 0; i < n; i++) { CmmValue* v = lv.list->items + i * 8; It x; x.ci = (int)I(v[0]); x.pk = (int)I(v[1]); x.s = V2{F(v[2]), F(v[3])}; x.e = V2{F(v[4]), F(v[5])}; x.w = F(v[6]); x.clr = F(v[7]);
        x.l = -1; x.net = -1; int pid = x.ci * 8 + x.pk; if (x.ci >= 0 && (size_t)x.ci < M->conns.size() && (size_t)pid < M->pieceLayer.size()) { x.l = M->pieceLayer[pid]; x.net = M->conns[x.ci].net; } it.push_back(x); }
    int rounds = (int)I(rv); if (rounds < 1) rounds = 1; std::vector<double> saved = M->xd; CmmValue stats = cmm_new_list(); int bestC = INT32_MAX;
    std::vector<char> dirty(it.size(), 1);
    for (int r = 0; r <= rounds; r++) {
        for (size_t i = 0; i < it.size(); i++) { if (!dirty[i]) continue; it[i].pts.clear(); if (it[i].l < 0) continue; M->xd = it[i].xd; mlTrace(M, it[i].ci, it[i].pk, it[i].s, it[i].e, it[i].w, it[i].clr, 0.03, it[i].net, it[i].pts); }
        std::fill(dirty.begin(), dirty.end(), 0);
        // grid of segments per layer
        const double cs = 1.0; std::unordered_map<uint64_t, std::vector<std::pair<int, int>>> grid;
        auto key = [&](int l, int gx, int gy) { return ((uint64_t)(uint32_t)l << 48) ^ ((uint64_t)(uint32_t)(gx + 100000) << 24) ^ (uint64_t)(uint32_t)(gy + 100000); };
        double reach = 0; for (auto& x : it) reach = std::max(reach, x.clr + x.w); 
        for (size_t i = 0; i < it.size(); i++) { auto& P = it[i].pts; for (size_t k = 0; k + 1 < P.size(); k++) {
                int gx0 = (int)floor((std::min(P[k].x, P[k + 1].x) - reach) / cs), gx1 = (int)floor((std::max(P[k].x, P[k + 1].x) + reach) / cs);
                int gy0 = (int)floor((std::min(P[k].y, P[k + 1].y) - reach) / cs), gy1 = (int)floor((std::max(P[k].y, P[k + 1].y) + reach) / cs);
                if ((int64_t)(gx1 - gx0 + 1) * (gy1 - gy0 + 1) > 4000) continue;
                for (int gx = gx0; gx <= gx1; gx++) for (int gy = gy0; gy <= gy1; gy++) grid[key(it[i].l, gx, gy)].push_back({(int)i, (int)k}); } }
        std::unordered_set<uint64_t> seen; int conf = 0; std::vector<std::vector<double>> add(it.size());
        for (auto& kv : grid) { auto& v = kv.second; for (size_t a = 0; a < v.size(); a++) for (size_t b = a + 1; b < v.size(); b++) {
                int ia = v[a].first, ib = v[b].first; if (ia == ib) continue; It &A = it[ia], &B = it[ib]; if (A.net == B.net || A.l != B.l) continue;
                int sa = v[a].second, sb = v[b].second; uint64_t pk = ia < ib ? (((uint64_t)ia << 44) ^ ((uint64_t)sa << 30) ^ ((uint64_t)ib << 12) ^ (uint64_t)sb) : (((uint64_t)ib << 44) ^ ((uint64_t)sb << 30) ^ ((uint64_t)ia << 12) ^ (uint64_t)sa);
                if (!seen.insert(pk).second) continue;
                double owe = std::max(A.clr, B.clr) + A.w / 2.0 + B.w / 2.0; V2 pa, pb; double dd = segSeg(A.pts[sa], A.pts[sa + 1], B.pts[sb], B.pts[sb + 1], &pa, &pb);
                if (dd >= owe - 0.002) continue;
                { static int ng = 0; if (getenv("EEDA_LP_DBG") && ng < 3 && dd < 0.01) { ng++; for (int z = 0; z < 2; z++) { It& X = z ? B : A; int pid = X.ci * 8 + X.pk; Topo* TT = M->L[X.l]; const auto& stp = TT->wires[pid];
                        fprintf(stderr, "LPG %c ci %d pk %d net %d wireNet %d gates:", z ? 'B' : 'A', X.ci, X.pk, X.net, M->wireNet[pid]);
                        for (auto& g : stp) { const auto& o = TT->ed[g.e].order; int pos = -1; for (size_t q = 0; q < o.size(); q++) if (o[q] == pid) pos = (int)q; int other = z ? A.ci * 8 + A.pk : B.ci * 8 + B.pk; int opos = -1; for (size_t q = 0; q < o.size(); q++) if (o[q] == other) opos = (int)q;
                            fprintf(stderr, " e%d[%d/%zu%s]", g.e, pos, o.size(), opos >= 0 ? (opos < pos ? " o<" : " o>") : ""); } fprintf(stderr, "\n"); for (size_t q = 0; q < X.pts.size(); q++) if (fabs(X.pts[q].x - pa.x) < 1.5 && fabs(X.pts[q].y - pa.y) < 1.5) fprintf(stderr, "LPP %c %zu %.4f %.4f\n", z ? 'B' : 'A', q, X.pts[q].x, X.pts[q].y); } } }
                { static int nd = 0; static const bool dbg = getenv("EEDA_LP_DBG") != nullptr; if (dbg && nd < 40) { nd++; fprintf(stderr, "LP r%d ci %d/%d net %d/%d l%d d %.3f owe %.3f A %.3f,%.3f-%.3f,%.3f (%zu pts) B %.3f,%.3f-%.3f,%.3f (%zu pts)\n", r, A.ci, B.ci, A.net, B.net, A.l, dd, owe, A.pts[sa].x, A.pts[sa].y, A.pts[sa+1].x, A.pts[sa+1].y, A.pts.size(), B.pts[sb].x, B.pts[sb].y, B.pts[sb+1].x, B.pts[sb+1].y, B.pts.size()); } }
                // not at a shared end point region of the pads: a conflict within a pad's own reach is the pad exit's business
                conf++;
                auto put = [&](It& X, std::vector<double>& xd, V2 c, double rad) { if (d2(c, X.s) < rad + X.w || d2(c, X.e) < rad + X.w) return; for (size_t q = 0; q + 2 < xd.size(); q += 3) if (fhypot(xd[q] - c.x, xd[q + 1] - c.y) < 0.03) { xd[q + 2] = std::max(xd[q + 2], rad); return; } xd.push_back(c.x); xd.push_back(c.y); xd.push_back(rad); };
                put(A, add[ia], pb, owe + 0.01); put(B, add[ib], pa, owe + 0.01); } }
        if (getenv("EEDA_LP_DBG")) { std::set<int> inv; std::set<std::pair<int,int>> prs; for (auto k : seen) {} int big = 0, crossers = 0; for (auto& x : it) if (x.pts.size() > 100) big++;
            for (size_t i = 0; i < it.size(); i++) if (!add[i].empty()) inv.insert((int)i);
            fprintf(stderr, "LPSTAT r%d items %zu inConflict %zu big(>100pts) %d segconf %d\n", r, it.size(), inv.size(), big, conf); (void)crossers; (void)prs; }
        cmm_list_add(stats, cmm_int(conf));
        if (conf < bestC) { bestC = conf; for (auto& x : it) x.best = x.xd; }
        if (conf == 0 || r == rounds) break;
        for (size_t i = 0; i < it.size(); i++) if (!add[i].empty()) { for (size_t q = 0; q + 2 < add[i].size(); q += 3) { bool merged = false; auto& xd = it[i].xd;
                    for (size_t z = 0; z + 2 < xd.size(); z += 3) if (fhypot(xd[z] - add[i][q], xd[z + 1] - add[i][q + 1]) < 0.03) { xd[z + 2] = std::max(xd[z + 2], add[i][q + 2]); merged = true; break; }
                    if (!merged && xd.size() < 3 * 60) { xd.push_back(add[i][q]); xd.push_back(add[i][q + 1]); xd.push_back(add[i][q + 2]); } }
                dirty[i] = 1; }
    }
    M->xd = saved;
    for (auto& x : it) { CmmValue l = cmm_new_list(); for (double v : x.best) cmm_list_add(l, cmm_float(v)); cmm_list_add(out, l); }
    cmm_list_add(out, stats); return out;
}
// check(ml) -> [corner invariant violations, gates over capacity] summed over layers
CmmValue Topo_mlCheck(CmmValue self, CmmValue mv) {
    (void)self; CmmValue out = cmm_new_list(); ML* M = MLp(mv); if (!M) return out; int bad = 0, over = 0;
    for (int l = 0; l < M->nl; l++) { int64_t hnd = -1; for (size_t i = 0; i < g_tp.size(); i++) if (g_tp[i] == M->L[l]) hnd = (int64_t)i; CmmValue r = Topo_checkState(cmm_int(0), cmm_int(hnd)); if (r.tag == CV_LIST && r.list->len >= 2) { bad += (int)I(r.list->items[0]); over += (int)I(r.list->items[1]); } }
    cmm_list_add(out, cmm_int(bad)); cmm_list_add(out, cmm_int(over)); return out;
}
// seed(ml, spacing, margin, edgeMargin): hex grid of via sites in the free space (clear of copper on every layer and of the outline)
CmmValue Topo_mlSeed(CmmValue self, CmmValue mv, CmmValue spv, CmmValue marv, CmmValue edgev) {
    (void)self; ML* M = MLp(mv); if (!M) return cmm_int(0); double sp = F(spv), mar = F(marv), em = F(edgev);
    struct Seg { double ax, ay, bx, by; }; struct PB { double x0, y0, x1, y1; std::vector<Seg> s; };
    std::vector<PB> obs, outl;
    for (int l = 0; l < M->nl; l++) { Topo* T = M->L[l]; for (auto& P : T->raw) { if (P.keep) continue; PB b; b.x0 = b.y0 = 1e18; b.x1 = b.y1 = -1e18; size_t m = P.pts.size();
            for (size_t k = 0; k < m; k++) { const P2 &A = P.pts[k], &B = P.pts[(k + 1) % m]; Seg s{A.x / 1000.0, A.y / 1000.0, B.x / 1000.0, B.y / 1000.0}; b.s.push_back(s); b.x0 = std::min(b.x0, s.ax); b.y0 = std::min(b.y0, s.ay); b.x1 = std::max(b.x1, s.ax); b.y1 = std::max(b.y1, s.ay); }
            if (P.kind == 1) { if (l == 0) outl.push_back(b); } else obs.push_back(b); } }
    if (outl.empty()) return cmm_int(0);
    double X0 = 1e18, Y0 = 1e18, X1 = -1e18, Y1 = -1e18; for (auto& b : outl) { X0 = std::min(X0, b.x0); Y0 = std::min(Y0, b.y0); X1 = std::max(X1, b.x1); Y1 = std::max(Y1, b.y1); }
    auto segd = [](const Seg& s, double px, double py) { double dx = s.bx - s.ax, dy = s.by - s.ay, l2 = dx * dx + dy * dy; double t = l2 > 0 ? ((px - s.ax) * dx + (py - s.ay) * dy) / l2 : 0; t = t < 0 ? 0 : t > 1 ? 1 : t; double ex = s.ax + t * dx - px, ey = s.ay + t * dy - py; return sqrt(ex * ex + ey * ey); };
    auto inside = [](const PB& b, double px, double py) { bool in = false; for (auto& s : b.s) { if ((s.ay > py) != (s.by > py)) { double x = s.ax + (py - s.ay) * (s.bx - s.ax) / (s.by - s.ay); if (px < x) in = !in; } } return in; };
    int n = 0; double rowH = sp * 0.8660254; int row = 0;
    for (double y = Y0 + em; y < Y1 - em; y += rowH, row++) for (double x = X0 + em + ((row & 1) ? sp * 0.5 : 0); x < X1 - em; x += sp) {
        bool ins = false; for (auto& b : outl) if (inside(b, x, y)) ins = !ins; if (!ins) continue; bool bad = false;
        for (auto& b : outl) { for (auto& s : b.s) if (segd(s, x, y) < em) { bad = true; break; } if (bad) break; } if (bad) continue;
        for (auto& b : obs) { if (x < b.x0 - mar || x > b.x1 + mar || y < b.y0 - mar || y > b.y1 + mar) continue; if (inside(b, x, y)) { bad = true; break; } for (auto& s : b.s) if (segd(s, x, y) < mar) { bad = true; break; } if (bad) break; }
        if (bad) continue; Topo_mlAddSite(cmm_int(0), mv, cmm_float(x), cmm_float(y)); n++; }
    return cmm_int(n);
}
}
