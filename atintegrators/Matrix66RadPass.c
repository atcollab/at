#include "atelem.c"
#include "atlalib.c"

struct elem
{
    double *M66;
    /* optional fields */
    double *M6;
    double *R1;
    double *R2;
    double *T1;
    double *T2;
};

void Matrix66RadPass(double *r, const double *M66, const double *M6,
        const double *T1, const double *T2,
        const double *R1, const double *R2, int num_particles)
{
    /* Combine all the steps into one affine map r -> A*r + b, computed once:
       A = R2*M66*R1,  b = R2*(M66*R1*T1 + M6) + T2 */
    double A[36], b[6];
    int i;
    for (i=0; i<36; i++) A[i] = (R1 != NULL) ? R1[i] : M66[i];
    if (R1 != NULL) ATmultmm(M66, A);
    if (R2 != NULL) ATmultmm(R2, A);
    for (i=0; i<6; i++) b[i] = (T1 != NULL) ? T1[i] : 0.0;
    if (R1 != NULL) ATmultmv(b, R1);
    ATmultmv(b, M66);
    if (M6 != NULL) ATaddvv(b, M6);
    if (R2 != NULL) ATmultmv(b, R2);
    if (T2 != NULL) ATaddvv(b, T2);

    for (int c = 0; c<num_particles; c++) {	/*Loop over particles  */
        double *r6 = r+c*6;
        if (!atIsNaN(r6[0])) {
            ATmultmv(r6, A);
            ATaddvv(r6, b);
        }
    }
}

#if defined(MATLAB_MEX_FILE) || defined(PYAT)
ExportMode struct elem *trackFunction(const atElem *ElemData,struct elem *Elem,
        double *r_in, int num_particles, struct parameters *Param)
{
    if (!Elem) {
        double *M66=atGetOptionalDoubleArray(ElemData,"M66Rad"); check_error();
        if (M66 == NULL) M66=atGetDoubleArray(ElemData,"M66"); check_error();
        /*optional fields*/
        double *M6 =atGetOptionalDoubleArray(ElemData,"M6Rad"); check_error();
        if (M6 == NULL) M6=atGetOptionalDoubleArray(ElemData,"M6"); check_error();
        double *R1=atGetOptionalDoubleArray(ElemData,"R1"); check_error();
        double *R2=atGetOptionalDoubleArray(ElemData,"R2"); check_error();
        double *T1=atGetOptionalDoubleArray(ElemData,"T1Rad"); check_error();
        if (T1 == NULL) T1 = atGetOptionalDoubleArray(ElemData,"T1"); check_error();
        double *T2=atGetOptionalDoubleArray(ElemData,"T2Rad"); check_error();
        if (T2 == NULL) T2 = atGetOptionalDoubleArray(ElemData,"T2"); check_error();
        Elem = (struct elem*)atMalloc(sizeof(struct elem));
        Elem->M66=M66;
        /*optional fields*/
        Elem->M6=M6;
        Elem->R1=R1;
        Elem->R2=R2;
        Elem->T1=T1;
        Elem->T2=T2;
        }   
    Matrix66RadPass(r_in, Elem->M66, Elem->M6, Elem->T1, Elem->T2, Elem->R1, Elem->R2, num_particles);
    return Elem;
}
MODULE_DEF(Matrix66RadPass)        /* Dummy module initialisation */

#endif /*defined(MATLAB_MEX_FILE) || defined(PYAT)*/

#if defined(MATLAB_MEX_FILE)
void mexFunction(	int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    if (nrhs >= 2) {
        double *r_in;
        const mxArray *ElemData = prhs[0];
        int num_particles = mxGetN(prhs[1]);
        double *M66=atGetOptionalDoubleArray(ElemData,"M66Rad"); check_error();
        if (M66 == NULL) M66=atGetDoubleArray(ElemData,"M66"); check_error();
        /*optional fields*/
        double *M6 =atGetOptionalDoubleArray(ElemData,"M6Rad"); check_error();
        if (M6 == NULL) M6=atGetOptionalDoubleArray(ElemData,"M6"); check_error();
        double *R1=atGetOptionalDoubleArray(ElemData,"R1"); check_error();
        double *R2=atGetOptionalDoubleArray(ElemData,"R2"); check_error();
        double *T1=atGetOptionalDoubleArray(ElemData,"T1Rad"); check_error();
        if (T1 == NULL) T1 = atGetOptionalDoubleArray(ElemData,"T1"); check_error();
        double *T2=atGetOptionalDoubleArray(ElemData,"T2Rad"); check_error();
        if (T2 == NULL) T2 = atGetOptionalDoubleArray(ElemData,"T2"); check_error();
        
        /* ALLOCATE memory for the output array of the same size as the input  */
        plhs[0] = mxDuplicateArray(prhs[1]);
        r_in = mxGetDoubles(plhs[0]);
        Matrix66RadPass(r_in, M66, M6, T1, T2, R1, R2, num_particles);
    }
    else if (nrhs == 0) {
        /* list of required fields */
        plhs[0] = mxCreateCellMatrix(1,1);
        mxSetCell(plhs[0],0,mxCreateString("M66"));
        if (nlhs>1) {
            /* list of optional fields */
            plhs[1] = mxCreateCellMatrix(7,1);
            mxSetCell(plhs[1], 0,mxCreateString("M66Rad"));
            mxSetCell(plhs[1], 1,mxCreateString("M6"));
            mxSetCell(plhs[1], 2,mxCreateString("M6Rad"));
            mxSetCell(plhs[1], 3,mxCreateString("T1Rad"));
            mxSetCell(plhs[1], 4,mxCreateString("T2Rad"));
            mxSetCell(plhs[1], 5,mxCreateString("R1"));
            mxSetCell(plhs[1], 6,mxCreateString("R2"));
        }
    }
    else {
        mexErrMsgIdAndTxt("AT:WrongArg","Needs 0 or 2 arguments");
    }
}
#endif /*MATLAB_MEX_FILE*/
