#define MAGNET_PASS ExactCurvilinearBendPass
#define INTEGRATOR_6

#include "drift_exactbend.h"
#include "kick_curvilinear.h"
#include "curved_dipole.h"

#define INTEGRATOR(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const, bdiff) \
    if (num_int_steps == 0) { \
        drift_block(rt, nb, slength, irho); \
    } \
    else { \
        integrator(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const, bdiff); \
    }

#define CHECK_NSTEPS \
    int ForceSplit = atGetOptionalLong(ElemData,"ForceSplit",0); check_error(); \
    int nsteps = ForceSplit ? NumIntSteps : 0; \
    for (int i=MaxOrder; i>=0; i--) { \
        if ((PolynomA[i] != 0.0) || (PolynomB[i] != 0.0)) { \
            if (NumIntSteps == 0) { \
                atError("NumIntSteps == 0 not allowed with multipoles"); check_error(); \
            } \
            nsteps = NumIntSteps; \
            break; \
        } \
    } \
    NumIntSteps=nsteps;

#include "magnet_template.h"
