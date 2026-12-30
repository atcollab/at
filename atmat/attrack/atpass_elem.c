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
#endif

/* state buffers for RNGs */
static pcg32_random_t common_state = COMMON_PCG32_INITIALIZER;
static pcg32_random_t thread_state = THREAD_PCG32_INITIALIZER;

static struct LibraryListElement *LibraryList = NULL;

static double getdouble(const mxArray *input)
{
    if (!(mxIsDouble(input) && mxIsScalar(input)))
        mexErrMsgIdAndTxt("Atpass:WrongParameter","Element length must be a scalar double");
    return mxGetScalar(input);
}

/* Input arguments */
#define ELEMENT prhs[0]
#define INITCOORDS prhs[1]
#define RINGPROPERTIES prhs[2]


void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    struct parameters param_struct;
    struct parameters *param = &param_struct;

    if (nrhs != 3)  mexErrMsgIdAndTxt("Atpass:ArgNumber", "Needs 3 arguments");
    if (mxGetM(INITCOORDS) != 6)
        mexErrMsgIdAndTxt("AT:WrongArg", "Second argument must be a 6 x N matrix");
    int num_particles = mxGetN(INITCOORDS);
    default_parameters(param, 0.0, &common_state, &thread_state);
    run_parameters(param, RINGPROPERTIES);
    energy_parameters(param, param->energy);

    const mxArray *mxPassMethod = mxGetField(ELEMENT, 0, "PassMethod");
    if (!mxPassMethod)
        mexErrMsgIdAndTxt("Atpass:MissingPassMethod","Required field 'PassMethod' was not found in the element data structure");
    if (!mxIsChar(mxPassMethod))
        mexErrMsgIdAndTxt("Atpass:WrongPassMethod","'PassMethod' field must be a string");
    struct LibraryListElement *LibraryListPtr = pass_method(&LibraryList, (mxArray *)mxPassMethod, 0);

    const mxArray *mxLength = mxGetField(ELEMENT, 0, "Length");
    double length = (mxLength) ? getdouble(mxLength) : 0.0;

    track_function integrator = LibraryListPtr->TrackHandle;
    double *bdiff = NULL;
    plhs[0] = mxDuplicateArray(INITCOORDS);
    double *r_in = mxGetDoubles(plhs[0]);
    if (nrhs >= 2) {
        plhs[1] = mxCreateDoubleMatrix(6, 6, mxREAL);
        bdiff = mxGetDoubles(plhs[1]);
        for (int i = 0; i < 36; i++)
            bdiff[i] = 0.0;
    }
    param->bdiff = bdiff;

    atVelocityShift(r_in, num_particles, 0.5*length, param->invbetagamma2);
    struct elem *elemdata = (*integrator)(ELEMENT, NULL, r_in, num_particles, param);
    atVelocityShift(r_in, num_particles, 0.5*length, param->invbetagamma2);
    mxFree(elemdata);
}
