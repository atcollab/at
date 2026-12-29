/*  Tracking engine ATPASS for Accelerator Toolbox 1.3    */

#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <mex.h>
#include "atelem.c"
#include "atpass.h"
#include "atrandom.c"
#include "default_parameters.h"
#include "atvelocity.h"

/* Get ready for R2018a C matrix API */
#ifndef mxGetDoubles
#define mxGetDoubles mxGetPr
#define mxSetDoubles mxSetPr
typedef double mwDouble;
#endif

/* state buffers for RNGs */
static pcg32_random_t common_state = COMMON_PCG32_INITIALIZER;
static pcg32_random_t thread_state = THREAD_PCG32_INITIALIZER;

static struct LibraryListElement *LibraryList = NULL;

static double getdouble(const mxArray *input, int index)
{
    if (!(mxIsDouble(input) && mxIsScalar(input)))
        mexErrMsgIdAndTxt("Atpass:WrongParameter","Argument %d must be a scalar double", index);
    return mxGetScalar(input);
}

static double getoptionaldoubleprop(const mxArray *obj, const char *fieldname, double default_value)
{
    const mxArray *field=mxGetProperty(obj, 0, fieldname);
    return (field) ? mxGetScalar(field) : default_value;
}

static void getparticle(const mxArray *part, double *rest_energy, double *charge, int index)
{
    if (mxIsClass(part, "atparticle")) {  /* OK */
        *rest_energy = getoptionaldoubleprop(part, "rest_energy", 0.0);
        *charge = getoptionaldoubleprop(part, "charge", -1.0);
    }
    else {                              /* particle is not a Particle object */
        mexErrMsgIdAndTxt("Atpass:WrongParameter","Argument %d must be an 'atparticle' object", index);
    }
}

/* Input arguments */

#define ELEMENT 0
#define RIN 1
#define ENERGY 2
#define PARTICLE 3
#define CELL_LENGTH 4
#define S_POS 5

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    struct parameters param;
    double orbit[6];
    int num_particles = 1;

    if (nrhs != 6)  mexErrMsgIdAndTxt("Atpass:ArgNumber", "Needs 6 arguments");
    const mxArray *mxElem = prhs[ELEMENT];
    const mxArray *OrbitData = prhs[1];
    if (mxGetM(OrbitData) * mxGetN(OrbitData) != 6)
        mexErrMsgIdAndTxt("Atpass:WrongParameter", "Argument %n must be a 6 x 1 matrix", RIN);
    const double *drin = mxGetDoubles(OrbitData);
    const mxArray *mxPassMethod = mxGetField(mxElem, 0, "PassMethod");
    if (!mxPassMethod)
        mexErrMsgIdAndTxt("Atpass:MissingPassMethod","Required field 'PassMethod' was not found in the element data structure");
    if (!mxIsChar(mxPassMethod))
        mexErrMsgIdAndTxt("Atpass:WrongPassMethod","'PassMethod' field must be a string");
    const mxArray *mxLength = mxGetField(mxElem, 0, "Length");
    double length = (mxLength) ? getdouble(mxLength, 0) : 0.0;
    struct LibraryListElement *LibraryListPtr = pass_method(&LibraryList, (mxArray *)mxPassMethod, 0);
    track_function integrator = LibraryListPtr->TrackHandle;
    plhs[0] = mxCreateDoubleMatrix(6, 6, mxREAL);
    double *bdiff = mxGetDoubles(plhs[0]);

    default_parameters(&param, 0.0, &common_state, &thread_state);
    param.bdiff = bdiff;
    getparticle(prhs[PARTICLE], &param.rest_energy, &param.charge, PARTICLE);
    param.mass_ratio = atMassRatio(param.rest_energy);
    param.RingLength = getdouble(prhs[CELL_LENGTH], CELL_LENGTH);
    double energy = getdouble(prhs[ENERGY], ENERGY);
    energy_parameters(&param, energy);
    param.s_coord = getdouble(prhs[S_POS], S_POS);

    for (int i = 0; i < 36; i++)
        bdiff[i] = 0.0;
    for (int i = 0; i < 6; i++)
        orbit[i] = drin[i];

    atVelocityShift(orbit, num_particles, 0.5*length, param.invbetagamma2);
    struct elem *elemdata = (*integrator)(mxElem, NULL, orbit, num_particles, &param);
    atVelocityShift(orbit, num_particles, 0.5*length, param.invbetagamma2);
    mxFree(elemdata);
}
