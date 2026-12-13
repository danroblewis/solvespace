// tsolve: SolveSpace 3.3's constraint solver as one stateless C call (tsolve.h).
// GPLv3. Derived from SolveSpace's src/slvs/lib.cpp, Copyright 2008-2013
// Jonathan Westhues and the SolveSpace contributors.
//
// This file is compiled with -DSolveSpace=SlvsSolver, so the solver's copy of
// SolveSpace's containers and maths does not collide with the kernel's copy in
// the same library.
#include <algorithm>
#include <cmath>
#include <mutex>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include "solvespace.h"
#include "tsolve.h"

namespace SolveSpace {

Sketch SK = {};

void Platform::FatalError(const std::string &message) {
    throw std::runtime_error(message);
}

void Group::GenerateEquations(IdList<Equation,hEquation> *) {}

// The scratch arena for expressions: zeroed blocks, all freed together.
namespace Platform {
static std::vector<void *> temporary;
void *AllocTemporary(size_t size) {
    void *p = calloc(1, size);
    if(!p) throw std::bad_alloc();
    temporary.push_back(p);
    return p;
}
void FreeAllTemporary() {
    for(void *p : temporary) free(p);
    temporary.clear();
}
void DebugPrint(const char *, ...) {}
} // namespace Platform

} // namespace SolveSpace

using namespace SolveSpace;

namespace SolveSpace { extern int TrammelFreeMethod; }

static System SYS;
static std::mutex lock;
static thread_local std::string lastError;

static void fail(const std::string &m) { throw std::runtime_error(m); }

static ConstraintBase::Type ctype(int type) {
    switch(type) {
case SLVS_C_POINTS_COINCIDENT:   return ConstraintBase::Type::POINTS_COINCIDENT;
case SLVS_C_PT_PT_DISTANCE:      return ConstraintBase::Type::PT_PT_DISTANCE;
case SLVS_C_PT_PLANE_DISTANCE:   return ConstraintBase::Type::PT_PLANE_DISTANCE;
case SLVS_C_PT_LINE_DISTANCE:    return ConstraintBase::Type::PT_LINE_DISTANCE;
case SLVS_C_PT_FACE_DISTANCE:    return ConstraintBase::Type::PT_FACE_DISTANCE;
case SLVS_C_PT_IN_PLANE:         return ConstraintBase::Type::PT_IN_PLANE;
case SLVS_C_PT_ON_LINE:          return ConstraintBase::Type::PT_ON_LINE;
case SLVS_C_PT_ON_FACE:          return ConstraintBase::Type::PT_ON_FACE;
case SLVS_C_EQUAL_LENGTH_LINES:  return ConstraintBase::Type::EQUAL_LENGTH_LINES;
case SLVS_C_LENGTH_RATIO:        return ConstraintBase::Type::LENGTH_RATIO;
case SLVS_C_ARC_ARC_LEN_RATIO:   return ConstraintBase::Type::ARC_ARC_LEN_RATIO;
case SLVS_C_ARC_LINE_LEN_RATIO:  return ConstraintBase::Type::ARC_LINE_LEN_RATIO;
case SLVS_C_EQ_LEN_PT_LINE_D:    return ConstraintBase::Type::EQ_LEN_PT_LINE_D;
case SLVS_C_EQ_PT_LN_DISTANCES:  return ConstraintBase::Type::EQ_PT_LN_DISTANCES;
case SLVS_C_EQUAL_ANGLE:         return ConstraintBase::Type::EQUAL_ANGLE;
case SLVS_C_EQUAL_LINE_ARC_LEN:  return ConstraintBase::Type::EQUAL_LINE_ARC_LEN;
case SLVS_C_LENGTH_DIFFERENCE:   return ConstraintBase::Type::LENGTH_DIFFERENCE;
case SLVS_C_ARC_ARC_DIFFERENCE:  return ConstraintBase::Type::ARC_ARC_DIFFERENCE;
case SLVS_C_ARC_LINE_DIFFERENCE: return ConstraintBase::Type::ARC_LINE_DIFFERENCE;
case SLVS_C_SYMMETRIC:           return ConstraintBase::Type::SYMMETRIC;
case SLVS_C_SYMMETRIC_HORIZ:     return ConstraintBase::Type::SYMMETRIC_HORIZ;
case SLVS_C_SYMMETRIC_VERT:      return ConstraintBase::Type::SYMMETRIC_VERT;
case SLVS_C_SYMMETRIC_LINE:      return ConstraintBase::Type::SYMMETRIC_LINE;
case SLVS_C_AT_MIDPOINT:         return ConstraintBase::Type::AT_MIDPOINT;
case SLVS_C_HORIZONTAL:          return ConstraintBase::Type::HORIZONTAL;
case SLVS_C_VERTICAL:            return ConstraintBase::Type::VERTICAL;
case SLVS_C_DIAMETER:            return ConstraintBase::Type::DIAMETER;
case SLVS_C_PT_ON_CIRCLE:        return ConstraintBase::Type::PT_ON_CIRCLE;
case SLVS_C_SAME_ORIENTATION:    return ConstraintBase::Type::SAME_ORIENTATION;
case SLVS_C_ANGLE:               return ConstraintBase::Type::ANGLE;
case SLVS_C_PARALLEL:            return ConstraintBase::Type::PARALLEL;
case SLVS_C_PERPENDICULAR:       return ConstraintBase::Type::PERPENDICULAR;
case SLVS_C_ARC_LINE_TANGENT:    return ConstraintBase::Type::ARC_LINE_TANGENT;
case SLVS_C_CUBIC_LINE_TANGENT:  return ConstraintBase::Type::CUBIC_LINE_TANGENT;
case SLVS_C_EQUAL_RADIUS:        return ConstraintBase::Type::EQUAL_RADIUS;
case SLVS_C_PROJ_PT_DISTANCE:    return ConstraintBase::Type::PROJ_PT_DISTANCE;
case SLVS_C_WHERE_DRAGGED:       return ConstraintBase::Type::WHERE_DRAGGED;
case SLVS_C_CURVE_CURVE_TANGENT: return ConstraintBase::Type::CURVE_CURVE_TANGENT;
default: fail("unknown constraint type " + std::to_string(type));
    }
    return ConstraintBase::Type::COMMENT;
}

static EntityBase::Type etype(int type) {
    switch(type) {
case SLVS_E_POINT_IN_3D:        return EntityBase::Type::POINT_IN_3D;
case SLVS_E_POINT_IN_2D:        return EntityBase::Type::POINT_IN_2D;
case SLVS_E_NORMAL_IN_3D:       return EntityBase::Type::NORMAL_IN_3D;
case SLVS_E_NORMAL_IN_2D:       return EntityBase::Type::NORMAL_IN_2D;
case SLVS_E_DISTANCE:           return EntityBase::Type::DISTANCE;
case SLVS_E_WORKPLANE:          return EntityBase::Type::WORKPLANE;
case SLVS_E_LINE_SEGMENT:       return EntityBase::Type::LINE_SEGMENT;
case SLVS_E_CUBIC:              return EntityBase::Type::CUBIC;
case SLVS_E_CIRCLE:             return EntityBase::Type::CIRCLE;
case SLVS_E_ARC_OF_CIRCLE:      return EntityBase::Type::ARC_OF_CIRCLE;
default: fail("unknown entity type " + std::to_string(type));
    }
    return EntityBase::Type::POINT_IN_3D;
}

// As libslvs: a dimension's own parameter starts at its current value where it can.
static bool canInitiallySatisfy(const ConstraintBase &c) {
    switch(c.type) {
    case ConstraintBase::Type::CUBIC_LINE_TANGENT:
    case ConstraintBase::Type::PARALLEL:
        return c.workplane != EntityBase::FREE_IN_3D;
    case ConstraintBase::Type::AT_MIDPOINT:
        return c.ptA == EntityBase::NO_ENTITY;
    case ConstraintBase::Type::POINTS_COINCIDENT:
    case ConstraintBase::Type::PT_ON_LINE:
    case ConstraintBase::Type::SYMMETRIC:
    case ConstraintBase::Type::SYMMETRIC_HORIZ:
    case ConstraintBase::Type::SYMMETRIC_VERT:
    case ConstraintBase::Type::SYMMETRIC_LINE:
    case ConstraintBase::Type::SAME_ORIENTATION:
    case ConstraintBase::Type::WHERE_DRAGGED:
    case ConstraintBase::Type::COMMENT:
        return false;
    default:
        return true;
    }
}

// The checks libslvs leaves to an abort(): every handle unique and non-zero,
// every reference to an entity or parameter that exists and is of the right kind.
static void validate(const Slvs_System *s) {
    if(s->params < 0 || s->entities < 0 || s->constraints < 0 || s->ndragged < 0) fail("negative count");
    if((s->params && !s->param) || (s->entities && !s->entity) || (s->constraints && !s->constraint) ||
       (s->ndragged && !s->dragged))
        fail("null array");
    std::set<uint32_t> ps, cs;
    std::unordered_map<uint32_t, int> es;
    for(int i = 0; i < s->params; i++) {
        const Slvs_Param &p = s->param[i];
        if(p.h == 0) fail("parameter handle 0");
        if(p.h >= 0x80000000u) fail("parameter handle too large (constraints use the top half)");
        if(!ps.insert(p.h).second) fail("parameter handle " + std::to_string(p.h) + " is not unique");
        if(!std::isfinite(p.val)) fail("parameter " + std::to_string(p.h) + " is not finite");
    }
    for(int i = 0; i < s->entities; i++) {
        const Slvs_Entity &e = s->entity[i];
        if(e.h == 0) fail("entity handle 0");
        etype(e.type);
        if(!es.emplace(e.h, e.type).second) fail("entity handle " + std::to_string(e.h) + " is not unique");
    }
    auto kind = [&](uint32_t h) { auto it = es.find(h); return it == es.end() ? 0 : it->second; };
    auto isPoint = [&](uint32_t h) { int k = kind(h); return k == SLVS_E_POINT_IN_2D || k == SLVS_E_POINT_IN_3D; };
    auto isNormal = [&](uint32_t h) { int k = kind(h); return k == SLVS_E_NORMAL_IN_2D || k == SLVS_E_NORMAL_IN_3D; };
    for(int i = 0; i < s->entities; i++) {
        const Slvs_Entity &e = s->entity[i];
        std::string who = "entity " + std::to_string(e.h);
        int np = 0, npt = 0;
        bool wantNormal = false, wantDist = false, needWp = false;
        switch(e.type) {
            case SLVS_E_POINT_IN_3D: np = 3; break;
            case SLVS_E_POINT_IN_2D: np = 2; needWp = true; break;
            case SLVS_E_NORMAL_IN_3D: np = 4; break;
            case SLVS_E_NORMAL_IN_2D: needWp = true; break;
            case SLVS_E_DISTANCE: np = 1; break;
            case SLVS_E_WORKPLANE: npt = 1; wantNormal = true; break;
            case SLVS_E_LINE_SEGMENT: npt = 2; break;
            case SLVS_E_CUBIC: npt = 4; break;
            case SLVS_E_CIRCLE: npt = 1; wantNormal = true; wantDist = true; break;
            case SLVS_E_ARC_OF_CIRCLE: npt = 3; wantNormal = true; needWp = true; break;
        }
        for(int k = 0; k < np; k++)
            if(!ps.count(e.param[k])) fail(who + ": parameter " + std::to_string(e.param[k]) + " does not exist");
        for(int k = 0; k < npt; k++) {
            if(!isPoint(e.point[k])) fail(who + ": point " + std::to_string(k) + " is not a point");
            if(e.point[k] == e.h) fail(who + " refers to itself");
        }
        if(wantNormal && !isNormal(e.normal)) fail(who + ": normal is not a normal");
        if(wantDist && kind(e.distance) != SLVS_E_DISTANCE) fail(who + ": radius is not a distance");
        if(e.wrkpl != 0 && kind(e.wrkpl) != SLVS_E_WORKPLANE) fail(who + ": workplane is not a workplane");
        if(needWp && e.wrkpl == 0) fail(who + " needs a workplane");
        if(e.type == SLVS_E_CIRCLE && e.wrkpl == 0 && kind(e.normal) == SLVS_E_NORMAL_IN_2D)
            fail(who + ": a circle in 3D needs a 3D normal");
        // A 2D entity's points must be 2D in the same workplane, and a 3D one's 3D.
        if(e.type == SLVS_E_LINE_SEGMENT || e.type == SLVS_E_CUBIC || e.type == SLVS_E_ARC_OF_CIRCLE ||
           e.type == SLVS_E_CIRCLE) {
            for(int k = 0; k < npt; k++) {
                const Slvs_Entity *pe = nullptr;
                for(int j = 0; j < s->entities; j++) if(s->entity[j].h == e.point[k]) { pe = &s->entity[j]; break; }
                if(e.wrkpl != 0 && pe->type == SLVS_E_POINT_IN_2D && pe->wrkpl != e.wrkpl)
                    fail(who + ": point " + std::to_string(pe->h) + " is in another workplane");
            }
        }
    }
    for(int i = 0; i < s->constraints; i++) {
        const Slvs_Constraint &c = s->constraint[i];
        std::string who = "constraint " + std::to_string(c.h);
        if(c.h == 0) fail("constraint handle 0");
        if(!cs.insert(c.h).second) fail(who + " is not unique");
        ctype(c.type);
        if(!std::isfinite(c.valA)) fail(who + ": value is not finite");
        if(c.wrkpl != 0 && kind(c.wrkpl) != SLVS_E_WORKPLANE) fail(who + ": workplane is not a workplane");
        for(uint32_t h : {c.ptA, c.ptB})
            if(h != 0 && !isPoint(h)) fail(who + ": " + std::to_string(h) + " is not a point");
        for(uint32_t h : {c.entityA, c.entityB, c.entityC, c.entityD})
            if(h != 0 && !kind(h)) fail(who + ": entity " + std::to_string(h) + " does not exist");
    }
    for(int i = 0; i < s->ndragged; i++)
        if(s->dragged[i] && !ps.count(s->dragged[i])) fail("dragged parameter " + std::to_string(s->dragged[i]) + " does not exist");
}

static void clearAll() {
    SYS.Clear();
    SK.param.Clear();
    SK.entity.Clear();
    SK.constraint.Clear();
}

extern "C" {

const char *ts_version(void) { return "tsolve 0.1 (SolveSpace 3.3, 30e1c3ac)"; }
const char *ts_last_error(void) { return lastError.c_str(); }

int ts_solve(Slvs_System *ssys, Slvs_hGroup shg, ts_options *opt) {
    std::lock_guard<std::mutex> g_(lock);
    lastError.clear();
    try {
        if(!ssys) fail("null system");
        validate(ssys);
        if(ssys->failed && ssys->faileds < 0) fail("negative faileds");
        clearAll();
        int i;
        for(i = 0; i < ssys->params; i++) {
            Slvs_Param *sp = &(ssys->param[i]);
            Param p = {};
            p.h.v = sp->h;
            p.val = sp->val;
            SK.param.Add(&p);
            if(sp->group == shg) SYS.param.Add(&p);
        }
        for(i = 0; i < ssys->entities; i++) {
            Slvs_Entity *se = &(ssys->entity[i]);
            EntityBase e = {};
            e.type = etype(se->type);
            e.h.v = se->h;
            e.group.v = se->group;
            e.workplane.v = se->wrkpl;
            for(int k = 0; k < 4; k++) { e.point[k].v = se->point[k]; e.param[k].v = se->param[k]; }
            e.normal.v = se->normal;
            e.distance.v = se->distance;
            SK.entity.Add(&e);
        }
        ParamList params = {};
        for(i = 0; i < ssys->constraints; i++) {
            Slvs_Constraint *sc = &(ssys->constraint[i]);
            ConstraintBase c = {};
            c.type = ctype(sc->type);
            c.h.v = sc->h;
            c.group.v = sc->group;
            c.workplane.v = sc->wrkpl;
            c.valA = sc->valA;
            c.ptA.v = sc->ptA;
            c.ptB.v = sc->ptB;
            c.entityA.v = sc->entityA;
            c.entityB.v = sc->entityB;
            c.entityC.v = sc->entityC;
            c.entityD.v = sc->entityD;
            c.other = sc->other != 0;
            c.other2 = sc->other2 != 0;
            c.Generate(&params);
            if(!params.IsEmpty()) {
                for(Param &p : params) {
                    p.h = SK.param.AddAndAssignId(&p);
                    c.valP = p.h;
                    SYS.param.Add(&p);
                }
                params.Clear();
                if(canInitiallySatisfy(c)) c.ModifyToSatisfy();
            }
            SK.constraint.Add(&c);
        }
        for(i = 0; i < ssys->ndragged; i++) {
            if(ssys->dragged[i]) SYS.dragged.insert(hParam{ssys->dragged[i]});
        }

        Group g = {};
        g.h.v = shg;
        g.solved.findToFixTimeout = (opt && opt->find_bad_timeout_ms > 0) ? opt->find_bad_timeout_ms : 2000;
        List<hConstraint> bad = {};
        bool findFree = opt && opt->find_free;
        TrammelFreeMethod = (opt && opt->find_free == 2) ? 2 : 1;
        SolveResult how = SYS.Solve(&g, &(ssys->dof), &bad, ssys->calculateFaileds != 0, findFree);
        switch(how) {
            case SolveResult::OKAY:                     ssys->result = SLVS_RESULT_OKAY; break;
            case SolveResult::DIDNT_CONVERGE:           ssys->result = SLVS_RESULT_DIDNT_CONVERGE; break;
            case SolveResult::REDUNDANT_DIDNT_CONVERGE: ssys->result = SLVS_RESULT_INCONSISTENT; break;
            case SolveResult::REDUNDANT_OKAY:           ssys->result = SLVS_RESULT_REDUNDANT_OKAY; break;
            case SolveResult::TOO_MANY_UNKNOWNS:        ssys->result = SLVS_RESULT_TOO_MANY_UNKNOWNS; break;
        }
        for(i = 0; i < ssys->params; i++) {
            Slvs_Param *sp = &(ssys->param[i]);
            Param *p = SK.GetParam(hParam{sp->h});
            sp->val = p->val;
            if(opt && opt->param_free) opt->param_free[i] = (findFree && p->free) ? 1 : 0;
        }
        if(opt) opt->bad_timed_out = g.solved.timeout ? 1 : 0;
        if(ssys->failed) {
            for(i = 0; i < ssys->faileds && i < bad.n; i++) ssys->failed[i] = bad[i].v;
            ssys->faileds = bad.n;
        }
        bad.Clear();
        clearAll();
        Platform::FreeAllTemporary();
        return 0;
    } catch(const std::bad_alloc &) {
        lastError = "out of memory";
    } catch(const std::exception &e) {
        lastError = e.what();
    } catch(...) {
        lastError = "unknown error";
    }
    try { clearAll(); } catch(...) {}
    Platform::FreeAllTemporary();
    return -1;
}

} // extern "C"
