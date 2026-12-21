/*
 * Exact corrector map corresponding to elegant's EKICKER element
 * (src/exactCorrector.c), first ported to AT by Ihar Lobach.
 *
 * Portions of the algorithm and formulas are based on Elegant source code:
 *   https://github.com/rtsoliday/elegant
 *
 * Elegant is copyright (c) 2002 University of Chicago. See
 * doc/licenseFiles/ElegantLicense.txt for the Elegant license terms.
 */

#include "atelem.c"
#include "atlalib.c"

struct elem
{
    double Length;
    double Scaling;
    double *R1;
    double *R2;
    double *T1;
    double *T2;
    double *RApertures;
    double *EApertures;
    double *KickAngle;
};

static void uniform_field_map(double *r6, double L, double irho)
/* Exact motion in a uniform vertical field of curvature irho in a straight frame (Forest 12.39) */
{
    double dp1 = 1.0 + r6[delta_];
    double px = r6[px_];
    double py = r6[py_];
    double pz = sqrt(dp1*dp1 - px*px - py*py);
    double px_out = px - irho*L;
    double pz_out = sqrt(dp1*dp1 - px_out*px_out - py*py);
    double px_sum_ratio = (px + px_out) / (pz + pz_out);
    double sin_term = px*px_sum_ratio + pz;
    double cos_term = pz*pz_out + px*px_out;
    double arc = (irho == 0.0) ? L*sin_term/cos_term : atan2(irho*L*sin_term, cos_term)/irho;
    r6[x_] += L*px_sum_ratio;
    r6[px_] = px_out;
    r6[y_] += py*arc;
    r6[ct_] += dp1*arc - L;
}

static void rotate_transverse(double *r6, double cos_tilt, double sin_tilt)
/* Rotation of the transverse coordinates and momenta */
{
    double x = r6[x_], px = r6[px_];
    r6[x_] = x*cos_tilt + r6[y_]*sin_tilt;
    r6[y_] = -x*sin_tilt + r6[y_]*cos_tilt;
    r6[px_] = px*cos_tilt + r6[py_]*sin_tilt;
    r6[py_] = -px*sin_tilt + r6[py_]*cos_tilt;
}

void ExactCorrectorPass(double *r, double hkick, double vkick, double le,
        double *T1, double *T2, double *R1, double *R2,
        double *RApertures, double *EApertures,
        double scaling, int num_particles)
{
    double tan_h = tan(hkick);
    double tan_v = tan(vkick);
    double tan_total = sqrt(tan_h*tan_h + tan_v*tan_v);
    double sin_total = tan_total / sqrt(1.0 + tan_total*tan_total);
    double cos_tilt = (tan_total > 0.0) ? tan_h/tan_total : 1.0;
    double sin_tilt = (tan_total > 0.0) ? tan_v/tan_total : 0.0;
    double irho = (le != 0.0) ? -sin_total/le : 0.0;

    #pragma omp parallel for if (num_particles > OMP_PARTICLE_THRESHOLD) default(none) \
    shared(r,num_particles,le,irho,sin_total,cos_tilt,sin_tilt,T1,T2,R1,R2,EApertures,RApertures,scaling)
    for (int c = 0; c<num_particles; c++) {
        double *r6 = r + 6*c;
        if (!atIsNaN(r6[0])) {
            if (scaling != 1.0) ATChangePRef(r6, scaling);
            if (T1) ATaddvv(r6,T1);
            if (R1) ATmultmv(r6,R1);
            if (RApertures) checkiflostRectangularAp(r6,RApertures);
            if (EApertures) checkiflostEllipticalAp(r6,EApertures);
            if (le == 0.0) {
                r6[px_] += sin_total*cos_tilt;
                r6[py_] += sin_total*sin_tilt;
            }
            else {
                rotate_transverse(r6, cos_tilt, sin_tilt);
                uniform_field_map(r6, le, irho);
                rotate_transverse(r6, cos_tilt, -sin_tilt);
            }
            if (RApertures) checkiflostRectangularAp(r6,RApertures);
            if (EApertures) checkiflostEllipticalAp(r6,EApertures);
            if (R2) ATmultmv(r6,R2);
            if (T2) ATaddvv(r6,T2);
            if (scaling != 1.0) ATChangePRef(r6, 1.0/scaling);
        }
    }
}

#if defined(MATLAB_MEX_FILE) || defined(PYAT)
ExportMode struct elem *trackFunction(const atElem *ElemData,struct elem *Elem,
        double *r_in, int num_particles, struct parameters *Param)
{
    if (!Elem) {
        double Length=atGetDouble(ElemData,"Length"); check_error();
        double *KickAngle=atGetDoubleArray(ElemData,"KickAngle"); check_error();
        double Scaling=atGetOptionalDouble(ElemData,"FieldScaling",1.0); check_error();
        double *R1=atGetOptionalDoubleArray(ElemData,"R1"); check_error();
        double *R2=atGetOptionalDoubleArray(ElemData,"R2"); check_error();
        double *T1=atGetOptionalDoubleArray(ElemData,"T1"); check_error();
        double *T2=atGetOptionalDoubleArray(ElemData,"T2"); check_error();
        double *EApertures=atGetOptionalDoubleArray(ElemData,"EApertures"); check_error();
        double *RApertures=atGetOptionalDoubleArray(ElemData,"RApertures"); check_error();

        Elem = (struct elem*)atMalloc(sizeof(struct elem));
        Elem->Length=Length;
        Elem->KickAngle=KickAngle;
        Elem->Scaling=Scaling;
        Elem->R1=R1;
        Elem->R2=R2;
        Elem->T1=T1;
        Elem->T2=T2;
        Elem->EApertures=EApertures;
        Elem->RApertures=RApertures;
    }
    ExactCorrectorPass(r_in, Elem->KickAngle[0], Elem->KickAngle[1], Elem->Length,
            Elem->T1, Elem->T2, Elem->R1, Elem->R2,
            Elem->RApertures, Elem->EApertures,
            Elem->Scaling, num_particles);
    return Elem;
}

MODULE_DEF(ExactCorrectorPass)
#endif /*defined(MATLAB_MEX_FILE) || defined(PYAT)*/

#ifdef MATLAB_MEX_FILE
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    if (nrhs >= 2) {
        const mxArray *ElemData = prhs[0];
        int num_particles = mxGetN(prhs[1]);
        if (mxGetM(prhs[1]) != 6) mexErrMsgTxt("Second argument must be a 6 x N matrix");

        double Length=atGetDouble(ElemData,"Length"); check_error();
        double *KickAngle=atGetDoubleArray(ElemData,"KickAngle"); check_error();
        double Scaling=atGetOptionalDouble(ElemData,"FieldScaling",1.0); check_error();
        double *R1=atGetOptionalDoubleArray(ElemData,"R1"); check_error();
        double *R2=atGetOptionalDoubleArray(ElemData,"R2"); check_error();
        double *T1=atGetOptionalDoubleArray(ElemData,"T1"); check_error();
        double *T2=atGetOptionalDoubleArray(ElemData,"T2"); check_error();
        double *EApertures=atGetOptionalDoubleArray(ElemData,"EApertures"); check_error();
        double *RApertures=atGetOptionalDoubleArray(ElemData,"RApertures"); check_error();

        plhs[0] = mxDuplicateArray(prhs[1]);
        double *r_in = mxGetDoubles(plhs[0]);
        ExactCorrectorPass(r_in, KickAngle[0], KickAngle[1], Length,
            T1, T2, R1, R2, RApertures, EApertures,
            Scaling, num_particles);
    } else if (nrhs == 0) {
        plhs[0] = mxCreateCellMatrix(2,1);
        mxSetCell(plhs[0],0,mxCreateString("Length"));
        mxSetCell(plhs[0],1,mxCreateString("KickAngle"));
        if (nlhs>1) {
            plhs[1] = mxCreateCellMatrix(7,1);
            mxSetCell(plhs[1],0,mxCreateString("T1"));
            mxSetCell(plhs[1],1,mxCreateString("T2"));
            mxSetCell(plhs[1],2,mxCreateString("R1"));
            mxSetCell(plhs[1],3,mxCreateString("R2"));
            mxSetCell(plhs[1],4,mxCreateString("RApertures"));
            mxSetCell(plhs[1],5,mxCreateString("EApertures"));
            mxSetCell(plhs[1],6,mxCreateString("FieldScaling"));
        }
    }
    else {
        mexErrMsgIdAndTxt("AT:WrongArg","Needs 0 or 2 arguments");
    }
}
#endif /* MATLAB_MEX_FILE */
