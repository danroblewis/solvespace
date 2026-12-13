//-----------------------------------------------------------------------------
// sskernel: a stand-in for SolveSpace 3.3's src/solvespace.h.
//
// SolveSpace's own header pulls in the whole program: the sketch, the
// constraint solver, the expression system, fonts, the renderer, the GUI and
// the platform layer, plus Eigen. The surface code needs very little of that:
// the containers and vector maths (dsc.h, util.h), the polygon/mesh types
// (polygon.h), the NURBS types (srf/surface.h), and a handful of fields from
// the global SolveSpaceUI object (chord tolerance, segment limit, export
// scale, and a debug list of naked edges). This header gives it exactly that
// and nothing else.
//
// Derived from SolveSpace, Copyright 2008-2013 Jonathan Westhues and the
// SolveSpace contributors; GPLv3 (see ../COPYING.txt).
//-----------------------------------------------------------------------------
#ifndef SOLVESPACE_H
#define SOLVESPACE_H

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>

#include "dsc.h"
#include "polygon.h"
#include "srf/surface.h"

namespace SolveSpace {

using std::min;
using std::max;
using std::swap;
using std::fabs;

// Every ssassert() and Error() in the kernel throws this instead of aborting.
class KernelError : public std::runtime_error {
public:
    explicit KernelError(const std::string &what) : std::runtime_error(what) {}
};

namespace Platform {
    void *AllocTemporary(size_t size);
    void FreeAllTemporary();
}

// The parts of SolveSpaceUI the surface code reads. One instance, internal to
// the library; the C API sets it from each call's arguments.
class KernelSettings {
public:
    double   chordTolMm      = 0.1;    // SolveSpace's default chord tolerance
    int      maxSegments     = 64;
    double   exportScale     = 1.0;
    SEdgeList nakedEdges     = {};     // filled by the booleans when they find trouble

    double ChordTolMm()       { return chordTolMm; }
    double ExportChordTolMm() { return chordTolMm / exportScale; }
    int    GetMaxSegments()   { return maxSegments; }
};
extern KernelSettings SS;

class StepFileWriter {
public:
    bool HasCartesianPointAnAlias(int number, Vector v, int vertex,
                                  bool *vertex_has_alias = nullptr);
    int InsertPoint(int number);
    int InsertVertex(int number);
    bool HasBSplineCurveAnAlias(int number, std::vector<int> points);
    int InsertCurve(int number);
    bool HasEdgeCurveAnAlias(int number, int prevFinish, int thisFinish, int curveId,
                        bool *flip = nullptr);
    int InsertEdgeCurve(int number);
    bool HasOrientedEdgeAnAlias(int number, int edgeCurveId, bool flip);
    int InsertOrientedEdge(int number);
    void ExportSurfacesTo(SShell *shell, FILE *out);   // was: (const Platform::Path &)
    void WriteHeader();
    void WriteProductHeader();
    int ExportCurve(SBezier *sb);
    int ExportCurveLoop(SBezierLoop *loop, bool inner);
    void ExportSurface(SSurface *ss, SBezierList *sbl);
    void WriteWireframe();
    void WriteFooter();

    List<int> curves;
    List<int> advancedFaces;
    FILE *f;
    int id;

    typedef struct {
        int reference;
        std::vector<int> aliases;
    } alias_t;
    typedef struct {
        alias_t alias;
        alias_t vertexAlias;
        Vector v;
    } pointAliases_t;
    typedef struct {
        alias_t alias;
        std::vector<int> memberPoints;
        RgbaColor color;
    } curveAliases_t;
    typedef struct {
        alias_t alias;
        int prevFinish;
        int thisFinish;
        int curveId;
        RgbaColor color;
    } edgeCurveAliases_t;
    typedef struct {
        alias_t alias;
        int edgeCurveId;
        bool flip;
    } orientedEdgeAliases_t;

    std::vector<pointAliases_t> pointAliases;
    std::vector<edgeCurveAliases_t> edgeCurveAliases;
    std::vector<curveAliases_t> curveAliases;
    std::vector<orientedEdgeAliases_t> orientedEdgeAliases;
    bool exportParts = true;
    RgbaColor currentColor;
};

} // namespace SolveSpace

#endif
