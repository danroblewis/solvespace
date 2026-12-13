/* sskernel: SolveSpace 3.3's NURBS surface kernel as a small C library.
 *
 * GPLv3, like SolveSpace (see COPYING.txt). Derived from SolveSpace,
 * Copyright 2008-2013 Jonathan Westhues and the SolveSpace contributors.
 *
 * Every function that can fail returns NULL or a negative number and leaves a
 * message for sk_last_error(). An internal assertion in SolveSpace's code
 * becomes such an error; it never aborts the process. The library has one
 * internal state (chord tolerance, scratch memory), guarded by a mutex, so
 * calls from several threads are serialised.
 */
#ifndef SSKERNEL_H
#define SSKERNEL_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct sk_profile sk_profile;
typedef struct sk_solid sk_solid;

const char *sk_version(void);
const char *sk_last_error(void);

/* Chord tolerance (mm) used when curves are cut into segments: for the
 * booleans' intersection curves, the mesh, STL and the volume. Default 0.1,
 * SolveSpace's default. Max segments per curve, default 64. */
void sk_set_tolerance(double chord_tol_mm, int max_segments);

/* A planar profile on a workplane. The workplane is a 3D frame: origin, the
 * direction of its x axis, and its normal (y = normal x xdir). Coordinates of
 * segments are 2D in that frame. Loops may be given in any order and either
 * direction; outer loops and holes are found by nesting, as SolveSpace does. */
sk_profile *sk_profile_new(const double origin[3], const double xdir[3], const double normal[3]);
void sk_profile_free(sk_profile *p);
int sk_profile_line(sk_profile *p, double x0, double y0, double x1, double y1);
/* An arc about (cx, cy) from (x0, y0) to (x1, y1), anticlockwise if ccw != 0. */
int sk_profile_arc(sk_profile *p, double cx, double cy, double x0, double y0,
                   double x1, double y1, int ccw);
int sk_profile_circle(sk_profile *p, double cx, double cy, double r);
/* Check the profile closes into loops, is not self-intersecting, has no
 * zero-length edges. Returns the number of loops, or -1. */
int sk_profile_check(sk_profile *p);
/* DXF R12 (LINE, ARC, CIRCLE) of the profile in its own 2D coordinates. */
int sk_profile_export_dxf(sk_profile *p, const char *path);

/* Extrude along the workplane normal by depth (negative: the other way). */
sk_solid *sk_extrude(sk_profile *p, double depth);
/* Revolve about an axis in the workplane through (ax, ay) along (dx, dy), by
 * angle_deg (360 for a full turn). The profile must lie on one side. */
sk_solid *sk_revolve(sk_profile *p, double ax, double ay, double dx, double dy, double angle_deg);

/* Booleans. Strictness: 0 returns whatever SolveSpace made; 1 (the default)
 * returns an error when SolveSpace itself noticed the boolean failed (its
 * booleanFailed flag, or edges it could not join); 2 also when the result's
 * mesh is not watertight (stricter, but with false alarms on coincident
 * faces). An empty result is not an error. */
void sk_set_strict(int strict);
sk_solid *sk_union(sk_solid *a, sk_solid *b);
sk_solid *sk_difference(sk_solid *a, sk_solid *b);
sk_solid *sk_intersection(sk_solid *a, sk_solid *b);
sk_solid *sk_translate(sk_solid *a, double dx, double dy, double dz);
/* Whittle: extrude along any vector t (not in the plane): SolveSpace's skewed extrusion. */
sk_solid *sk_extrude_vec(sk_profile *p, double tx, double ty, double tz);
/* Whittle: rotate by the quaternion q = (w, x, y, z) (normalised), then translate by t. */
sk_solid *sk_transform(sk_solid *a, const double t[3], const double q[4]);
void sk_solid_free(sk_solid *s);

/* Volume of the triangulated solid at the current chord tolerance (curved
 * faces are approximated, so the result is a little low for convex curves). */
int sk_volume(sk_solid *s, double *volume);

typedef struct {
    int surfaces, curves, triangles;
    int boolean_failed;   /* SolveSpace's own flag: a trim loop did not close (in this or an earlier boolean) */
    int boolean_naked_edges; /* edges SolveSpace's booleans could not join, so far */
    int naked_edges;      /* mesh edges used by only one triangle (not watertight) */
    int self_intersecting;/* mesh triangles cross each other */
    int nonmanifold_edges;/* edges not shared by exactly two triangles, one each way (touching solids) */
    int components;       /* separate pieces (lumps) in the result */
    int closed;           /* the mesh is watertight: not empty, no naked edges, not self-intersecting */
    double bbox[6];       /* xmin ymin zmin xmax ymax zmax of the mesh */
} sk_check_result;
int sk_check(sk_solid *s, sk_check_result *out);

int sk_export_step(sk_solid *s, const char *path);
int sk_export_stl(sk_solid *s, const char *path);

/* The faces of a solid: one per SolveSpace surface, in the shell's order.
 * normal is outward (from the face's own triangles); point is the centroid of
 * the face's area. A planar face is a plane exactly; a cylinder reports its
 * axis, a point on it and its radius. Returns the number of faces written (at
 * most max), or -1. With out == NULL it returns the number of faces. */
typedef struct {
    int    planar;
    int    cylinder;
    double normal[3];
    double point[3];
    double area;
    int    triangles;
    double axis[3], center[3], radius;   /* cylinder only */
} sk_face;
int sk_faces(sk_solid *s, sk_face *out, int max);

/* The solid's triangles, for drawing: 9 doubles per triangle (a, b, c, in
 * outward order) and the index of the face it belongs to. The arrays are
 * allocated by the library; free them with sk_free. Returns the number of
 * triangles, or -1. */
int sk_mesh(sk_solid *s, double **xyz, int **face);

/* The solid's edges, for drawing: the trim curves of its faces as line
 * segments, each once. 6 doubles per segment (a, b) and 3 ints: the two faces
 * it lies between, and whether the edge is sharp (1) or a smooth, tangent
 * seam (0), judged from the two surfaces' normals at the trim's middle.
 * Returns the number of segments, or -1. Free the arrays with sk_free. */
int sk_edges(sk_solid *s, double **xyz, int **info);

void sk_free(void *p);

#ifdef __cplusplus
}
#endif
#endif
