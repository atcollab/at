#define MAGNET_PASS ExactRectBendPass
#define INTEGRATOR_6

#include "drift_exactstrbend.h"
#include "kick_exactkn.h"
#include "straight_dipole.h"

#define INTEGRATOR(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const, invbetagamma2, bdiff) \
    if (num_int_steps == 0) { \
        drift_block(rt, nb, slength, irho); \
    } \
    else { \
        integrator(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const, invbetagamma2, bdiff); \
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
