// sskernel: the C API over SolveSpace 3.3's surface kernel.
// GPLv3. Derived from SolveSpace, Copyright 2008-2013 Jonathan Westhues and the
// SolveSpace contributors.
#include "ss/solvespace.h"
#include "sskernel.h"

#include <cstdarg>
#include <functional>
#include <map>
#include <mutex>
#include <set>
#include <vector>

namespace SolveSpace {

KernelSettings SS;

// SolveSpace's scratch allocator: zeroed blocks, all freed together.
static std::vector<void *> temporary;
void *Platform::AllocTemporary(size_t size) {
    void *p = calloc(1, size);
    if(!p) throw KernelError("out of memory");
    temporary.push_back(p);
    return p;
}
void Platform::FreeAllTemporary() {
    for(void *p : temporary) free(p);
    temporary.clear();
}
void Platform::DebugPrint(const char *, ...) {}

} // namespace SolveSpace

using namespace SolveSpace;

struct Seg {
    int kind;                    // 0 line, 1 arc, 2 circle
    double x0, y0, x1, y1, cx, cy, r;
    bool ccw;
};

struct sk_profile {
    Vector o, u, v, n;
    std::vector<Seg> segs;
};

struct sk_solid {
    SShell shell;
    bool failed = false;     // SolveSpace's booleanFailed, from this solid's booleans or its operands'
    int  booleanNaked = 0;   // edges SolveSpace's boolean could not join, likewise accumulated
    sk_solid() : shell() {}
    ~sk_solid() { shell.Clear(); }
};

static std::mutex lock;
static thread_local std::string lastError;

// Run one kernel operation: serialised, SolveSpace's assertions turned into
// an error message, scratch memory freed afterwards.
template<class F>
static auto guarded(F f, decltype(f()) failed) -> decltype(f()) {
    std::lock_guard<std::mutex> g(lock);
    lastError.clear();
    SS.nakedEdges.Clear();
    decltype(f()) r = failed;
    try {
        r = f();
    } catch(const KernelError &e) {
        lastError = std::string("kernel: ") + e.what();
    } catch(const std::bad_alloc &) {
        lastError = "out of memory";
    } catch(const std::exception &e) {
        lastError = e.what();
    } catch(...) {
        lastError = "unknown error";
    }
    Platform::FreeAllTemporary();
    return r;
}

static void fail(const char *fmt, ...) {
    char buf[512];
    va_list va;
    va_start(va, fmt);
    vsnprintf(buf, sizeof buf, fmt, va);
    va_end(va);
    throw KernelError(buf);
}

static bool isfin(double x) { return std::isfinite(x); }

static Vector P(sk_profile *p, double x, double y) {
    return p->o.Plus(p->u.ScaledBy(x)).Plus(p->v.ScaledBy(y));
}

// Lines and arcs to Beziers, as SolveSpace's Entity::GenerateBezierCurves does.
static void addArc(sk_profile *p, SBezierList *sbl, double cx, double cy, double r,
                   double thetaa, double dtheta) {
    Vector center = P(p, cx, cy), u = p->u, v = p->v;
    int n = dtheta > (3*PI/2 + 0.01) ? 4 : dtheta > (PI + 0.01) ? 3 : dtheta > (PI/2 + 0.01) ? 2 : 1;
    dtheta /= n;
    for(int i = 0; i < n; i++) {
        double c = cos(thetaa), s = sin(thetaa);
        Vector p0 = center.Plus(u.ScaledBy(r*c)).Plus(v.ScaledBy(r*s)),
               t0 = u.ScaledBy(-r*s).Plus(v.ScaledBy(r*c));
        thetaa += dtheta;
        c = cos(thetaa); s = sin(thetaa);
        Vector p2 = center.Plus(u.ScaledBy(r*c)).Plus(v.ScaledBy(r*s)),
               t2 = u.ScaledBy(-r*s).Plus(v.ScaledBy(r*c));
        Vector p1 = Vector::AtIntersectionOfLines(p0, p0.Plus(t0), p2, p2.Plus(t2), NULL);
        SBezier sb = SBezier::From(p0, p1, p2);
        sb.weight[1] = cos(dtheta/2);
        sbl->l.Add(&sb);
    }
}

static void makeBeziers(sk_profile *p, SBezierList *sbl) {
    for(const Seg &s : p->segs) {
        if(s.kind == 0) {
            SBezier sb = SBezier::From(P(p, s.x0, s.y0), P(p, s.x1, s.y1));
            sbl->l.Add(&sb);
        } else if(s.kind == 2) {
            addArc(p, sbl, s.cx, s.cy, s.r, 0, 2*PI);
        } else {
            // From start to end, anticlockwise; a clockwise arc is the
            // anticlockwise arc from end to start (direction does not matter
            // to the loop assembly).
            double xs = s.x0, ys = s.y0, xe = s.x1, ye = s.y1;
            if(!s.ccw) { swap(xs, xe); swap(ys, ye); }
            double ta = atan2(ys - s.cy, xs - s.cx), tb = atan2(ye - s.cy, xe - s.cx);
            double dt = tb - ta;
            while(dt <= 1e-9) dt += 2*PI;
            if(dt > 2*PI) dt -= 2*PI;
            addArc(p, sbl, s.cx, s.cy, s.r, ta, dt);
        }
    }
}

// Assemble loops, as SolveSpace's Group::AssembleLoops and GenerateLoops do.
struct Loops {
    SBezierLoopSetSet sblss = {};
    SPolygon poly = {};
    ~Loops() { sblss.Clear(); poly.Clear(); }
};

static void assemble(sk_profile *p, Loops *L) {
    if(p->segs.empty()) fail("the profile is empty");
    SBezierList sbl = {};
    makeBeziers(p, &sbl);
    for(SBezier &sb : sbl.l) {
        int i;
        for(i = 1; i <= sb.deg; i++) if(!sb.ctrl[i].Equals(sb.ctrl[0])) break;
        if(i > sb.deg) { sbl.Clear(); fail("zero-length edge at (%.4g, %.4g, %.4g)", CO(sb.ctrl[0])); }
    }
    bool allClosed = false, allCoplanar = false;
    SEdge notClosedAt = {};
    Vector errorAt = {};
    SBezierLoopSet opens = {};
    L->sblss.FindOuterFacesFrom(&sbl, &L->poly, NULL, SS.ChordTolMm(), &allClosed, &notClosedAt,
                                &allCoplanar, &errorAt, &opens);
    sbl.Clear();
    opens.Clear();
    if(!allCoplanar) fail("the profile is not planar near (%.4g, %.4g, %.4g)", CO(errorAt));
    if(!allClosed) fail("the profile is not closed: open between (%.4g, %.4g, %.4g) and (%.4g, %.4g, %.4g)",
                        CO(notClosedAt.a), CO(notClosedAt.b));
    if(L->poly.SelfIntersecting(&errorAt))
        fail("the profile intersects itself near (%.4g, %.4g, %.4g)", CO(errorAt));
    if(L->sblss.l.IsEmpty()) fail("the profile has no closed loops");
}

static sk_solid *finish(sk_solid *s) {
    if(s->shell.IsEmpty()) { delete s; fail("the result is empty"); }
    return s;
}


struct Mesh {
    SMesh m = {};
    ~Mesh() { m.Clear(); }
};

static int strict = 1;

// Quantised vertex key, so that triangles meeting at a vertex agree on it.
struct VKey {
    long long x, y, z;
    bool operator<(const VKey &o) const { return x != o.x ? x < o.x : y != o.y ? y < o.y : z < o.z; }
};
static VKey key(Vector v) { return {llround(v.x * 1e5), llround(v.y * 1e5), llround(v.z * 1e5)}; }

static void checkShell(sk_solid *so, sk_check_result *out) {
    SShell *sh = &so->shell;
    *out = {};
    out->surfaces = sh->surface.n;
    out->curves = sh->curve.n;
    out->boolean_failed = so->failed;
    out->boolean_naked_edges = so->booleanNaked;
    Mesh M;
    sh->TriangulateInto(&M.m);
    out->triangles = M.m.l.n;
    if(M.m.l.n == 0) return;
    SKdNode *root = SKdNode::From(&M.m);
    SEdgeList edges = {};
    bool inters = false, leaks = false;
    root->MakeCertainEdgesInto(&edges, EdgeKind::NAKED_OR_SELF_INTER, /*coplanarIsInter=*/true, &inters, &leaks);
    out->naked_edges = leaks ? edges.l.n : 0;
    out->self_intersecting = inters;
    edges.Clear();

    // Edge use and connected pieces, on the quantised vertices.
    std::map<VKey, int> ids;
    auto id = [&](Vector v) { auto r = ids.emplace(key(v), (int)ids.size()); return r.first->second; };
    std::map<std::pair<int, int>, int> directed;
    std::vector<int> parent;
    std::function<int(int)> find = [&](int i) { while(parent[i] != i) i = parent[i] = parent[parent[i]]; return i; };
    Vector lo = M.m.l[0].a, hi = lo;
    for(STriangle &t : M.m.l) {
        int v[3] = {id(t.a), id(t.b), id(t.c)};
        while((int)parent.size() < (int)ids.size()) parent.push_back((int)parent.size());
        for(int i = 0; i < 3; i++) {
            directed[{v[i], v[(i + 1) % 3]}]++;
            int ra = find(v[i]), rb = find(v[(i + 1) % 3]);
            if(ra != rb) parent[ra] = rb;
        }
        for(Vector p : {t.a, t.b, t.c}) {
            lo = Vector::From(min(lo.x, p.x), min(lo.y, p.y), min(lo.z, p.z));
            hi = Vector::From(max(hi.x, p.x), max(hi.y, p.y), max(hi.z, p.z));
        }
    }
    for(auto &e : directed) {
        if(e.first.first > e.first.second) continue;
        auto r = directed.find({e.first.second, e.first.first});
        int back = r == directed.end() ? 0 : r->second;
        if(e.second != 1 || back != 1) out->nonmanifold_edges++;
    }
    for(auto &e : directed) {   // edges only ever used the other way round
        if(e.first.first < e.first.second) continue;
        if(directed.find({e.first.second, e.first.first}) == directed.end()) out->nonmanifold_edges++;
    }
    for(int i = 0; i < (int)parent.size(); i++) if(find(i) == i) out->components++;
    double bb[6] = {lo.x, lo.y, lo.z, hi.x, hi.y, hi.z};
    memcpy(out->bbox, bb, sizeof bb);
    out->closed = out->naked_edges == 0 && !out->self_intersecting;
}

extern "C" {

// Test hook: trip one of SolveSpace's own assertions, to show it becomes an error.
int sk_debug_assert(void) {
    return guarded([&]() -> int {
        SContour empty = {};
        empty.AnyEdgeMidpoint();   // ssassert(l.n >= 2, "Need two points to find a midpoint")
        return 0;
    }, -1);
}

const char *sk_version(void) { return "sskernel 0.1 (SolveSpace 3.3, 30e1c3ac)"; }
const char *sk_last_error(void) { return lastError.c_str(); }

void sk_set_tolerance(double chord_tol_mm, int max_segments) {
    std::lock_guard<std::mutex> g(lock);
    if(isfin(chord_tol_mm) && chord_tol_mm > 1e-6) SS.chordTolMm = chord_tol_mm;
    if(max_segments >= 4 && max_segments <= 10000) SS.maxSegments = max_segments;
}

sk_profile *sk_profile_new(const double o[3], const double x[3], const double nn[3]) {
    return guarded([&]() -> sk_profile * {
        for(int i = 0; i < 3; i++)
            if(!isfin(o[i]) || !isfin(x[i]) || !isfin(nn[i])) fail("non-finite frame");
        Vector n = Vector::From(nn[0], nn[1], nn[2]), u = Vector::From(x[0], x[1], x[2]);
        if(n.Magnitude() < 1e-9 || u.Magnitude() < 1e-9) fail("zero-length frame vector");
        n = n.WithMagnitude(1);
        u = u.Minus(n.ScaledBy(u.Dot(n)));
        if(u.Magnitude() < 1e-9) fail("x direction is parallel to the normal");
        u = u.WithMagnitude(1);
        sk_profile *p = new sk_profile();
        p->o = Vector::From(o[0], o[1], o[2]);
        p->u = u; p->n = n; p->v = n.Cross(u);
        return p;
    }, (sk_profile *)nullptr);
}

void sk_profile_free(sk_profile *p) { delete p; }

int sk_profile_line(sk_profile *p, double x0, double y0, double x1, double y1) {
    return guarded([&]() -> int {
        if(!p) fail("null profile");
        if(!isfin(x0) || !isfin(y0) || !isfin(x1) || !isfin(y1)) fail("non-finite point");
        if(hypot(x1 - x0, y1 - y0) < LENGTH_EPS) fail("zero-length line");
        p->segs.push_back({0, x0, y0, x1, y1, 0, 0, 0, true});
        return 0;
    }, -1);
}

int sk_profile_arc(sk_profile *p, double cx, double cy, double x0, double y0,
                   double x1, double y1, int ccw) {
    return guarded([&]() -> int {
        if(!p) fail("null profile");
        if(!isfin(cx) || !isfin(cy) || !isfin(x0) || !isfin(y0) || !isfin(x1) || !isfin(y1))
            fail("non-finite point");
        double r0 = hypot(x0 - cx, y0 - cy), r1 = hypot(x1 - cx, y1 - cy);
        if(r0 < LENGTH_EPS) fail("arc of zero radius");
        if(fabs(r0 - r1) > 1e-6 * max(1.0, r0))
            fail("arc ends are at different radii (%.9g and %.9g)", r0, r1);
        if(hypot(x1 - x0, y1 - y0) < LENGTH_EPS) fail("arc with coincident ends: use a circle");
        p->segs.push_back({1, x0, y0, x1, y1, cx, cy, r0, ccw != 0});
        return 0;
    }, -1);
}

int sk_profile_circle(sk_profile *p, double cx, double cy, double r) {
    return guarded([&]() -> int {
        if(!p) fail("null profile");
        if(!isfin(cx) || !isfin(cy) || !isfin(r)) fail("non-finite circle");
        if(r < LENGTH_EPS) fail("circle of zero radius");
        p->segs.push_back({2, 0, 0, 0, 0, cx, cy, r, true});
        return 0;
    }, -1);
}

int sk_profile_check(sk_profile *p) {
    return guarded([&]() -> int {
        if(!p) fail("null profile");
        Loops L;
        assemble(p, &L);
        int n = 0;
        for(SBezierLoopSet &s : L.sblss.l) n += s.l.n;
        return n;
    }, -1);
}

int sk_profile_export_dxf(sk_profile *p, const char *path) {
    return guarded([&]() -> int {
        if(!p || !path) fail("null argument");
        FILE *f = fopen(path, "wb");
        if(!f) fail("cannot write %s", path);
        fprintf(f, "0\nSECTION\n2\nHEADER\n9\n$ACADVER\n1\nAC1009\n9\n$INSUNITS\n70\n4\n0\nENDSEC\n");
        fprintf(f, "0\nSECTION\n2\nENTITIES\n");
        for(const Seg &s : p->segs) {
            if(s.kind == 0) {
                fprintf(f, "0\nLINE\n8\n0\n10\n%.9g\n20\n%.9g\n30\n0\n11\n%.9g\n21\n%.9g\n31\n0\n",
                        s.x0, s.y0, s.x1, s.y1);
            } else if(s.kind == 2) {
                fprintf(f, "0\nCIRCLE\n8\n0\n10\n%.9g\n20\n%.9g\n30\n0\n40\n%.9g\n", s.cx, s.cy, s.r);
            } else {
                double a0 = atan2(s.y0 - s.cy, s.x0 - s.cx) * 180 / PI,
                       a1 = atan2(s.y1 - s.cy, s.x1 - s.cx) * 180 / PI;
                if(!s.ccw) swap(a0, a1);
                fprintf(f, "0\nARC\n8\n0\n10\n%.9g\n20\n%.9g\n30\n0\n40\n%.9g\n50\n%.9g\n51\n%.9g\n",
                        s.cx, s.cy, s.r, a0, a1);
            }
        }
        fprintf(f, "0\nENDSEC\n0\nEOF\n");
        if(fclose(f) != 0) fail("error writing %s", path);
        return 0;
    }, -1);
}

sk_solid *sk_extrude(sk_profile *p, double depth) {
    return guarded([&]() -> sk_solid * {
        if(!p) fail("null profile");
        if(!isfin(depth) || fabs(depth) < LENGTH_EPS) fail("extrusion depth must be non-zero");
        Loops L;
        assemble(p, &L);
        sk_solid *s = new sk_solid();
        Vector t0 = {}, t1 = p->n.ScaledBy(depth);
        RgbaColor c = RgbaColor::From(150, 150, 150);
        try {
            for(SBezierLoopSet &sbls : L.sblss.l) s->shell.MakeFromExtrusionOf(&sbls, t0, t1, c);
        } catch(...) { delete s; throw; }
        return finish(s);
    }, (sk_solid *)nullptr);
}

sk_solid *sk_revolve(sk_profile *p, double ax, double ay, double dx, double dy, double angle_deg) {
    return guarded([&]() -> sk_solid * {
        if(!p) fail("null profile");
        if(!isfin(ax) || !isfin(ay) || !isfin(dx) || !isfin(dy) || !isfin(angle_deg))
            fail("non-finite axis or angle");
        double dl = hypot(dx, dy);
        if(dl < 1e-9) fail("zero axis direction");
        if(fabs(angle_deg) < 1e-6 || fabs(angle_deg) > 360 + 1e-9) fail("angle must be in (0, 360]");
        // Every point of the profile on one side of the axis (touching it is fine).
        Loops L;
        assemble(p, &L);
        double lo = 0, hi = 0;
        for(SContour &sc : L.poly.l) for(SPoint &sp : sc.l) {
            Vector d = sp.p.Minus(P(p, ax, ay));
            double side = (d.Dot(p->u) * dy - d.Dot(p->v) * dx) / dl;
            lo = min(lo, side); hi = max(hi, side);
        }
        if(lo < -1e-6 && hi > 1e-6) fail("the profile crosses the axis of revolution");
        Vector pt = P(p, ax, ay), axis = p->u.ScaledBy(dx).Plus(p->v.ScaledBy(dy)).WithMagnitude(1);
        sk_solid *s = new sk_solid();
        RgbaColor c = RgbaColor::From(150, 150, 150);
        try {
            for(SBezierLoopSet &sbls : L.sblss.l) {
                if(fabs(angle_deg) >= 360 - 1e-9)
                    s->shell.MakeFromRevolutionOf(&sbls, pt, axis, c, NULL);
                else
                    s->shell.MakeFromHelicalRevolutionOf(&sbls, pt, axis, c, NULL, 0.0,
                                                         angle_deg * PI / 180, 0.0, 0.0);
            }
        } catch(...) { delete s; throw; }
        return finish(s);
    }, (sk_solid *)nullptr);
}

static sk_solid *boolean(sk_solid *a, sk_solid *b, int how) {
    return guarded([&]() -> sk_solid * {
        if(!a || !b) fail("null solid");
        // The boolean writes scratch data into its operands; work on copies so
        // the caller's solids stay as they were.
        SShell ca = {}, cb = {};
        ca.MakeFromCopyOf(&a->shell);
        cb.MakeFromCopyOf(&b->shell);
        sk_solid *s = new sk_solid();
        try {
            if(how == 0)      s->shell.MakeFromUnionOf(&ca, &cb);
            else if(how == 1) s->shell.MakeFromDifferenceOf(&ca, &cb);
            else              s->shell.MakeFromIntersectionOf(&ca, &cb);
        } catch(...) { ca.Clear(); cb.Clear(); delete s; throw; }
        ca.Clear(); cb.Clear();
        s->failed = s->shell.booleanFailed || a->failed || b->failed;
        s->booleanNaked = SS.nakedEdges.l.n + a->booleanNaked + b->booleanNaked;
        bool anyTrim = false;
        for(SSurface &ss : s->shell.surface) if(!ss.trim.IsEmpty()) anyTrim = true;
        if(!anyTrim) s->shell.Clear();   // nothing left: make it plainly empty
        if(strict >= 1 && (s->failed || s->booleanNaked > 0)) {
            int n = s->booleanNaked; bool f = s->failed;
            delete s;
            fail("boolean failed (SolveSpace: %s%d edges left unjoined)", f ? "a trim loop did not close, " : "", n);
        }
        if(strict >= 2 && !s->shell.IsEmpty()) {
            sk_check_result c;
            checkShell(s, &c);
            if(c.triangles > 0 && !c.closed) {
                delete s;
                fail("boolean result not watertight: %d naked mesh edges%s", c.naked_edges,
                     c.self_intersecting ? ", self-intersecting" : "");
            }
        }
        return s;   // an empty result is valid (e.g. a difference that removes everything)
    }, (sk_solid *)nullptr);
}

void sk_set_strict(int level) {
    std::lock_guard<std::mutex> g(lock);
    strict = level < 0 ? 0 : level > 2 ? 2 : level;
}

sk_solid *sk_union(sk_solid *a, sk_solid *b)        { return boolean(a, b, 0); }
sk_solid *sk_difference(sk_solid *a, sk_solid *b)   { return boolean(a, b, 1); }
sk_solid *sk_intersection(sk_solid *a, sk_solid *b) { return boolean(a, b, 2); }

sk_solid *sk_translate(sk_solid *a, double dx, double dy, double dz) {
    return guarded([&]() -> sk_solid * {
        if(!a) fail("null solid");
        if(!isfin(dx) || !isfin(dy) || !isfin(dz)) fail("non-finite translation");
        sk_solid *s = new sk_solid();
        s->shell.MakeFromTransformationOf(&a->shell, Vector::From(dx, dy, dz), Quaternion::IDENTITY, 1.0);
        s->failed = a->failed;
        s->booleanNaked = a->booleanNaked;
        return s;
    }, (sk_solid *)nullptr);
}

/* Whittle: an extrusion along any vector (SolveSpace's skewed extrude group: the shell is
 * MakeFromExtrusionOf(loops, 0, t) with t not along the normal). t must not lie in the plane. */
sk_solid *sk_extrude_vec(sk_profile *p, double tx, double ty, double tz) {
    return guarded([&]() -> sk_solid * {
        if(!p) fail("null profile");
        if(!isfin(tx) || !isfin(ty) || !isfin(tz)) fail("non-finite extrusion vector");
        Vector t1 = Vector::From(tx, ty, tz);
        if(fabs(t1.Dot(p->n)) < LENGTH_EPS) fail("extrusion vector lies in the sketch plane");
        Loops L;
        assemble(p, &L);
        sk_solid *s = new sk_solid();
        Vector t0 = {};
        RgbaColor c = RgbaColor::From(150, 150, 150);
        try {
            for(SBezierLoopSet &sbls : L.sblss.l) s->shell.MakeFromExtrusionOf(&sbls, t0, t1, c);
        } catch(...) { delete s; throw; }
        return finish(s);
    }, (sk_solid *)nullptr);
}

/* Whittle: a rigid placement, as a SolveSpace linked group's: p' = q.Rotate(p) + t,
 * q = (w, x, y, z), normalised here. (Group::GenerateShellAndMesh, Type::LINKED.) */
sk_solid *sk_transform(sk_solid *a, const double t[3], const double q[4]) {
    return guarded([&]() -> sk_solid * {
        if(!a) fail("null solid");
        for(int i = 0; i < 3; i++) if(!isfin(t[i])) fail("non-finite translation");
        for(int i = 0; i < 4; i++) if(!isfin(q[i])) fail("non-finite quaternion");
        Quaternion qq = Quaternion::From(q[0], q[1], q[2], q[3]);
        double m = qq.Magnitude();
        if(m < 1e-9) fail("zero quaternion");
        qq = qq.ScaledBy(1.0 / m);
        sk_solid *s = new sk_solid();
        s->shell.MakeFromTransformationOf(&a->shell, Vector::From(t[0], t[1], t[2]), qq, 1.0);
        s->failed = a->failed;
        s->booleanNaked = a->booleanNaked;
        return s;
    }, (sk_solid *)nullptr);
}

void sk_solid_free(sk_solid *s) { delete s; }


int sk_volume(sk_solid *s, double *volume) {
    return guarded([&]() -> int {
        if(!s || !volume) fail("null argument");
        Mesh M;
        s->shell.TriangulateInto(&M.m);
        *volume = M.m.CalculateVolume();
        return 0;
    }, -1);
}

int sk_check(sk_solid *s, sk_check_result *out) {
    return guarded([&]() -> int {
        if(!s || !out) fail("null argument");
        checkShell(s, out);
        return 0;
    }, -1);
}

int sk_export_step(sk_solid *s, const char *path) {
    return guarded([&]() -> int {
        if(!s || !path) fail("null argument");
        bool anyTrim = false;
        for(SSurface &ss : s->shell.surface) if(!ss.trim.IsEmpty()) anyTrim = true;
        if(!anyTrim) fail("the solid is empty");
        FILE *f = fopen(path, "wb");
        if(!f) fail("cannot write %s", path);
        StepFileWriter w = {};
        try {
            w.ExportSurfacesTo(&s->shell, f);
        } catch(...) { fclose(f); throw; }
        if(fclose(f) != 0) fail("error writing %s", path);
        return 0;
    }, -1);
}

// Binary STL, as SolveSpaceUI::ExportMeshAsStlTo writes it.
int sk_export_stl(sk_solid *s, const char *path) {
    return guarded([&]() -> int {
        if(!s || !path) fail("null argument");
        Mesh M;
        s->shell.TriangulateInto(&M.m);
        if(M.m.IsEmpty()) fail("the solid is empty");
        FILE *f = fopen(path, "wb");
        if(!f) fail("cannot write %s", path);
        char hdr[80] = "sskernel STL";
        fwrite(hdr, 1, 80, f);
        uint32_t n = M.m.l.n;
        fwrite(&n, 4, 1, f);
        for(STriangle &tr : M.m.l) {
            Vector nv = tr.Normal().WithMagnitude(1);
            float w[12] = {(float)nv.x, (float)nv.y, (float)nv.z,
                           (float)tr.a.x, (float)tr.a.y, (float)tr.a.z,
                           (float)tr.b.x, (float)tr.b.y, (float)tr.b.z,
                           (float)tr.c.x, (float)tr.c.y, (float)tr.c.z};
            fwrite(w, 4, 12, f);
            uint16_t attr = 0;
            fwrite(&attr, 2, 1, f);
        }
        if(fclose(f) != 0) fail("error writing %s", path);
        return 0;
    }, -1);
}

static int surfaceIndex(SShell *sh, hSSurface h) {
    for(int i = 0; i < sh->surface.n; i++) if(sh->surface[i].h == h) return i;
    return -1;
}

int sk_faces(sk_solid *s, sk_face *out, int max) {
    return guarded([&]() -> int {
        if(!s) fail("null solid");
        SShell *sh = &s->shell;
        if(!out) return sh->surface.n;
        int n = 0;
        for(int i = 0; i < sh->surface.n && n < max; i++) {
            SSurface *ss = &sh->surface[i];
            sk_face f = {};
            Mesh M;
            ss->TriangulateInto(sh, &M.m);
            Vector nsum = {}, csum = {};
            double area = 0;
            for(STriangle &t : M.m.l) {
                Vector cr = t.b.Minus(t.a).Cross(t.c.Minus(t.a));
                double a = cr.Magnitude() / 2;
                nsum = nsum.Plus(cr);
                csum = csum.Plus(t.a.Plus(t.b).Plus(t.c).ScaledBy(a / 3));
                area += a;
            }
            f.triangles = M.m.l.n;
            f.area = area;
            Vector c = area > 0 ? csum.ScaledBy(1 / area) : ss->PointAt(0.5, 0.5);
            Vector nn = nsum.Magnitude() > 1e-12 ? nsum.WithMagnitude(1) : ss->NormalAt(0.5, 0.5).WithMagnitude(1);
            // Planar: a bilinear patch whose four corners lie in one plane.
            if(ss->degm == 1 && ss->degn == 1) {
                Vector p0 = ss->ctrl[0][0], n0 = ss->NormalAt(0.5, 0.5).WithMagnitude(1);
                bool flat = true;
                for(int a = 0; a <= 1; a++) for(int b = 0; b <= 1; b++)
                    if(fabs(ss->ctrl[a][b].Minus(p0).Dot(n0)) > LENGTH_EPS) flat = false;
                if(flat) {
                    f.planar = 1;
                    nn = n0.Dot(nn) < 0 ? n0.ScaledBy(-1) : n0;
                    c = c.Minus(nn.ScaledBy(c.Minus(p0).Dot(nn)));   // exactly in the plane
                }
            }
            Vector ax, ce, st, fi; double r;
            if(!f.planar && ss->IsCylinder(&ax, &ce, &r, &st, &fi)) {
                f.cylinder = 1;
                ax = ax.WithMagnitude(1);
                f.axis[0] = ax.x; f.axis[1] = ax.y; f.axis[2] = ax.z;
                f.center[0] = ce.x; f.center[1] = ce.y; f.center[2] = ce.z;
                f.radius = r;
            }
            f.normal[0] = nn.x; f.normal[1] = nn.y; f.normal[2] = nn.z;
            f.point[0] = c.x; f.point[1] = c.y; f.point[2] = c.z;
            out[n++] = f;
        }
        return n;
    }, -1);
}

int sk_mesh(sk_solid *s, double **xyz, int **face) {
    return guarded([&]() -> int {
        if(!s || !xyz || !face) fail("null argument");
        SShell *sh = &s->shell;
        std::vector<double> P;
        std::vector<int> F;
        for(int i = 0; i < sh->surface.n; i++) {
            Mesh M;
            sh->surface[i].TriangulateInto(sh, &M.m);
            for(STriangle &t : M.m.l) {
                for(Vector v : {t.a, t.b, t.c}) { P.push_back(v.x); P.push_back(v.y); P.push_back(v.z); }
                F.push_back(i);
            }
        }
        *xyz = (double *)malloc(sizeof(double) * (P.size() + 1));
        *face = (int *)malloc(sizeof(int) * (F.size() + 1));
        if(!*xyz || !*face) { free(*xyz); free(*face); fail("out of memory"); }
        memcpy(*xyz, P.data(), sizeof(double) * P.size());
        memcpy(*face, F.data(), sizeof(int) * F.size());
        return (int)F.size();
    }, -1);
}

int sk_edges(sk_solid *s, double **xyz, int **info) {
    return guarded([&]() -> int {
        if(!s || !xyz || !info) fail("null argument");
        SShell *sh = &s->shell;
        std::vector<double> P;
        std::vector<int> I;
        std::set<std::pair<VKey, VKey>> seen;
        for(int i = 0; i < sh->surface.n; i++) {
            SSurface *ss = &sh->surface[i];
            for(STrimBy &stb : ss->trim) {
                SCurve *sc = sh->curve.FindByIdNoOops(stb.curve);
                if(!sc) continue;
                SEdgeList sel = {};
                ss->MakeTrimEdgesInto(&sel, SSurface::MakeAs::XYZ, sc, &stb);
                int fa = surfaceIndex(sh, sc->surfA), fb = surfaceIndex(sh, sc->surfB);
                int other = fa == i ? fb : fa;
                // Sharp or smooth: the two surfaces' normals at the middle of this trim.
                int sharp = 1;
                if(sel.l.n > 0 && fa >= 0 && fb >= 0) {
                    SEdge &mid = sel.l[sel.l.n / 2];
                    Vector m = mid.a.Plus(mid.b).ScaledBy(0.5);
                    SSurface *A = &sh->surface[fa], *B = &sh->surface[fb];
                    Point2d ua, ub;
                    A->ClosestPointTo(m, &ua, false);
                    B->ClosestPointTo(m, &ub, false);
                    Vector na = A->NormalAt(ua).WithMagnitude(1), nb = B->NormalAt(ub).WithMagnitude(1);
                    if(fabs(na.Dot(nb)) > cos(1.0 * PI / 180)) sharp = 0;
                }
                for(SEdge &e : sel.l) {
                    VKey ka = key(e.a), kb = key(e.b);
                    auto k = ka < kb ? std::make_pair(ka, kb) : std::make_pair(kb, ka);
                    if(!seen.insert(k).second) continue;
                    for(Vector v : {e.a, e.b}) { P.push_back(v.x); P.push_back(v.y); P.push_back(v.z); }
                    I.push_back(i); I.push_back(other); I.push_back(sharp);
                }
                sel.Clear();
            }
        }
        size_t n = I.size() / 3;
        *xyz = (double *)malloc(sizeof(double) * (P.size() + 1));
        *info = (int *)malloc(sizeof(int) * (I.size() + 1));
        if(!*xyz || !*info) { free(*xyz); free(*info); fail("out of memory"); }
        memcpy(*xyz, P.data(), sizeof(double) * P.size());
        memcpy(*info, I.data(), sizeof(int) * I.size());
        return (int)n;
    }, -1);
}

void sk_free(void *p) { free(p); }

} // extern "C"
