/* tsolve: SolveSpace 3.3's constraint solver as a stateless C call, for Trammel.
 *
 * GPLv3, like SolveSpace (see ../COPYING). Derived from SolveSpace's
 * src/slvs/lib.cpp, Copyright 2008-2013 Jonathan Westhues and the SolveSpace
 * contributors.
 *
 * The sketch is passed in SolveSpace's own library structures (slvs.h:
 * Slvs_Param, Slvs_Entity, Slvs_Constraint, Slvs_System). Each call builds the
 * system, solves it and forgets it, so there is no state between calls and an
 * entity can never be "added twice". What libslvs lacks and the desktop
 * program has is exported here too:
 *
 *  - dragging: the dragged parameters (sys->dragged) are weighted as the
 *    desktop program weights the point under the mouse, so the point moves
 *    as asked and the rest of the sketch follows;
 *  - which parameters are still free (the desktop's "show degrees of
 *    freedom"), in param_free[] when find_free is set;
 *  - redundant and conflicting constraints, told apart: result
 *    SLVS_RESULT_REDUNDANT_OKAY means the bad constraints are redundant but
 *    consistent, SLVS_RESULT_INCONSISTENT that they conflict.
 *
 * Every SolveSpace assertion becomes an error: ts_solve returns -1 and
 * ts_last_error() says what went wrong. Handles, types and references are
 * checked before SolveSpace sees them.
 */
#ifndef TSOLVE_H
#define TSOLVE_H

#include "slvs.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int    find_free;        /* mark which parameters are still free: 1 from one QR of the Jacobian (fast), 2 by
                                SolveSpace's own loop (a rank test per parameter; slow, for checking) */
    int    find_bad_timeout_ms; /* time allowed to find the bad constraints; 0 means 2000 */
    unsigned char *param_free;  /* out, length sys->params: 1 where the parameter is free */
    int    bad_timed_out;    /* out: the search for bad constraints ran out of time */
} ts_options;

const char *ts_version(void);
const char *ts_last_error(void);

/* Solve the parameters of group hg. sys is SolveSpace's own Slvs_System:
 * params, entities, constraints, dragged, calculateFaileds and failed[] (of
 * length faileds >= constraints) in; param values, result, dof, faileds out.
 * opt may be NULL. Returns 0, or -1 on an error (the sketch is not changed). */
int ts_solve(Slvs_System *sys, Slvs_hGroup hg, ts_options *opt);

#ifdef __cplusplus
}
#endif
#endif
