#include "atconstants.h"
#include "atelem.c"
#include "atlalib.c"
#include "atvelocity.h"
#include "integrators.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef CHECK_NSTEPS
#define CHECK_NSTEPS \
    if (NumIntSteps <= 0) { \
        atError("NumIntSteps must be positive"); check_error(); \
    }
#endif

#ifndef FIX_LENGTH
#define FIX_LENGTH(length)
#endif

#ifndef KICK_A
#define KICK_A A
#define KICK_B B
#define KICK_ORDER max_order
#endif

struct elem
{
    double Length;
    double *PolynomA;
    double *PolynomB;
    int MaxOrder;
    int NumIntSteps;
    double BendingAngle;
    double EntranceAngle;
    double ExitAngle;
    /* Optional fields */
    double Energy;
    double Scaling;
    int FringeBendEntrance;
    int FringeBendExit;
    double gK_entrance;
    double gK_exit;
    int FringeQuadEntrance;
    int FringeQuadExit;
    double *fringeIntM0;
    double *fringeIntP0;
    double *R1;
    double *R2;
    double *T1;
    double *T2;
    double *RApertures;
    double *EApertures;
#ifdef STRAIGHT_DIPOLE
    double X0ref;
    double RefDZ;
#endif /*STRAIGHT_DIPOLE*/
#ifdef DIPOLE_EDGES
    double FullGap;
    double H1;
    double H2;
#endif /*DIPOLE_EDGES*/
#ifdef CURVILINEAR
    int ExpansionOrder;
    double FieldX[CURVILINEAR_SIZE];
    double FieldY[CURVILINEAR_SIZE];
#endif /*CURVILINEAR*/
};

static int default_nb_kicks(double l, double h, double *polya, double *polyb)
{
//    return 42;
    return (KICKS_PER_STEP == 7) ? 42 : 30;
}

static void magnet(double *r, double le, double bending_angle,
    double *A, double *B,
    int max_order, int num_int_steps,
    double entrance_angle, double exit_angle,
    int FringeBendEntrance, int FringeBendExit,
    double gK_entrance, double gK_exit,
    int FringeQuadEntrance, int FringeQuadExit,
    double *fringeIntM0,  /* I0m/K1, I1m/K1, I2m/K1, I3m/K1, Lambda2m/K1 */
    double *fringeIntP0,  /* I0p/K1, I1p/K1, I2p/K1, I3p/K1, Lambda2p/K1 */
    double *T1, double *T2,
    double *R1, double *R2,
    double *RApertures, double *EApertures,
    double scaling,
#if defined(STRAIGHT_DIPOLE)
    double x0ref,
    double refdz,
#endif
#if defined(DIPOLE_EDGES)
    double full_gap,
    double h1,
    double h2,
#endif
#if defined(CURVILINEAR)
    const double *field_x,
    const double *field_y,
    int expansion_order,
#endif
#if defined(RADIATION)
    double gamma0,
    double invbetagamma2,
    double mass_ratio,
    double charge2,
    double *bdiff,
#endif
#if defined(QUANTUM)
    double gamma0,
    double invbetagamma2,
    double mass_ratio,
    double charge2,
    pcg32_random_t *rng,
#endif
    int num_particles
)
{
    double irho = bending_angle / le;

    #if defined(RADIATION) || defined(QUANTUM)
    /* Inside the element, momenta are relative to scaling*P0 */
    if (scaling != 1.0) {
        gamma0 = sqrt(1.0 + scaling*scaling*(gamma0*gamma0 - 1.0));
        invbetagamma2 /= scaling*scaling;
    }
    double betagamma0 = gamma0/sqrt(1.0 + invbetagamma2);
    #endif
    #ifdef RADIATION
    double rad_const = RAD_CONST*charge2*mass_ratio*pow(betagamma0, 3);
    double diff_const = DIF_CONST*charge2*mass_ratio*mass_ratio*pow(betagamma0, 5);
    #else
    const double rad_const = 0.0;
    const double diff_const = 0.0;
    double *const bdiff = NULL;
    #ifndef QUANTUM
    const double invbetagamma2 = 0.0;
    #endif
    #endif

    #ifdef STRAIGHT_DIPOLE
    double phi2 = 0.5 * bending_angle;
    double phi_entrance = phi2-entrance_angle;
    double phi_exit = phi2-exit_angle;
    double LR = fabs(phi2) < 1.e-10 ? le : le *sin(phi2) / phi2;
    double SL = (num_int_steps > 0) ? LR/num_int_steps : LR;
    #else
    double refdz = 0.0;
    double SL = (num_int_steps > 0) ? le/num_int_steps : le;
    #endif /*STRAIGHT_DIPOLE*/

    double B1 = (max_order >= 1) ? B[1] : 0.0;
    int chunk = num_particles;

    #if defined(_OPENMP) && !defined(NO_OMP)
    if (num_particles > OMP_PARTICLE_THRESHOLD)
        chunk = (num_particles - 1) / omp_get_max_threads() + 1;
    #endif

    #ifndef NO_OMP
    #pragma omp parallel for if (num_particles > OMP_PARTICLE_THRESHOLD) default(shared)
    #endif
    for (int c0 = 0; c0 < num_particles; c0 += chunk) {
        int cend = (c0 + chunk < num_particles) ? c0 + chunk : num_particles;
        int idx[PARTICLE_BLOCK];        /* Indices of the particles in the block */
        AT_ALIGNED double rt[6*PARTICLE_BLOCK]; /* Transposed block of coordinates, aligned for AVX-512 */
        int nb = 0;                     /* Number of particles in the block */

        for (int c = c0; c < cend; c++) { /* Loop over particles */
            if (!atIsNaN(r[6*c])) {
                double *r6 = r + 6*c;
                /* Check for change of reference momentum */
                if (scaling != 1.0) ATChangePRef(r6, scaling);

                /*  misalignment at entrance  */
                if (T1) ATaddvv(r6,T1);
                if (R1) ATmultmv(r6,R1);

                /* Check physical apertures at the entrance of the magnet */
                if (RApertures) checkiflostRectangularAp(r6,RApertures);
                if (EApertures) checkiflostEllipticalAp(r6,EApertures);

                /* Entry face */
                MAGNET_ENTRY

                store_particle(rt, nb, r6);
                idx[nb++] = c;
            }

            if ((nb == PARTICLE_BLOCK) || ((c == cend-1) && (nb > 0))) {

                /* Integrator */
                INTEGRATOR(rt, nb, num_int_steps, SL, irho, KICK_A, KICK_B, KICK_ORDER, rad_const, diff_const, bdiff);

                for (int ib = 0; ib < nb; ib++) {
                    double *r6 = r + 6*idx[ib];
                    load_particle(r6, rt, ib);

                    /* Compensate for absolute path length if necessary */
                    FIX_LENGTH(le+refdz);

                    /* Exit face*/
                    MAGNET_EXIT

                    /* Check physical apertures at the exit of the magnet */
                    if (RApertures) checkiflostRectangularAp(r6, RApertures);
                    if (EApertures) checkiflostEllipticalAp(r6, EApertures);

                    /* Misalignment at exit */
                    if (R2) ATmultmv(r6,R2);
                    if (T2) ATaddvv(r6,T2);

                    /* Check for change of reference momentum */
                    if (scaling != 1.0) ATChangePRef(r6, 1.0/scaling);

                    #ifdef DIFFUSION
                    /* The diffusion matrix goes through the exit transformations */
                    if (bdiff) {
                        if (R2) ATsandwichmmt(R2, bdiff);
                        if (scaling != 1.0) {   /* Jacobian of ATChangePRef(r6, 1/scaling) */
                            const int pidx[3] = {px_, py_, delta_};
                            for (int k = 0; k < 3; k++)
                                for (int m = 0; m < 6; m++) {
                                    bdiff[pidx[k] + 6*m] *= scaling;
                                    bdiff[m + 6*pidx[k]] *= scaling;
                                }
                        }
                    }
                    #endif
                }
                nb = 0;
            }
        }
    }
}

#if defined(MATLAB_MEX_FILE) || defined(PYAT)
ExportMode struct elem *trackFunction(const atElem *ElemData,struct elem *Elem,
        double *r_in, int num_particles, struct parameters *Param)
{
    if (!Elem) {
        double Length=atGetDouble(ElemData,"Length"); check_error();
        double *PolynomA=atGetDoubleArray(ElemData,"PolynomA"); check_error();
        double *PolynomB=atGetDoubleArray(ElemData,"PolynomB"); check_error();
        int MaxOrder=atGetLong(ElemData,"MaxOrder"); check_error();
        MAGNET_ARGUMENTS
        /*optional fields*/
        #if defined(RADIATION) || defined(QUANTUM)
        double Energy = atEnergy(Param->energy, atGetOptionalDouble(ElemData,"Energy", Param->energy)); check_error();
        #else
        double Energy=0.0;
        #endif
        int NumIntSteps=atGetOptionalLong(ElemData,"NumIntSteps", 0); check_error();
        if (NumIntSteps == 0) {
            int def_nb_k = default_nb_kicks(Length, 0.0, PolynomA, PolynomB);
            div_t dvt = div(def_nb_k-1, KICKS_PER_STEP);
            NumIntSteps = dvt.quot + 1;
        }
        double Scaling=atGetOptionalDouble(ElemData,"FieldScaling",1.0); check_error();
        int FringeQuadEntrance=atGetOptionalLong(ElemData,"FringeQuadEntrance",0); check_error(); \
        int FringeQuadExit=atGetOptionalLong(ElemData,"FringeQuadExit",0); check_error();
        double *fringeIntM0=atGetOptionalDoubleArray(ElemData,"fringeIntM0"); check_error();
        double *fringeIntP0=atGetOptionalDoubleArray(ElemData,"fringeIntP0"); check_error();
        double *R1=atGetOptionalDoubleArray(ElemData,"R1"); check_error();
        double *R2=atGetOptionalDoubleArray(ElemData,"R2"); check_error();
        double *T1=atGetOptionalDoubleArray(ElemData,"T1"); check_error();
        double *T2=atGetOptionalDoubleArray(ElemData,"T2"); check_error();
        double *EApertures=atGetOptionalDoubleArray(ElemData,"EApertures"); check_error();
        double *RApertures=atGetOptionalDoubleArray(ElemData,"RApertures"); check_error();
        CHECK_NSTEPS

        Elem = (struct elem*)atMalloc(sizeof(struct elem));
        Elem->Length=Length;
        Elem->PolynomA=PolynomA;
        Elem->PolynomB=PolynomB;
        Elem->MaxOrder=MaxOrder;
        Elem->NumIntSteps=NumIntSteps;
        MAGNET_ITEMS
        #ifdef CURVILINEAR
        curvilinear_field(Elem->FieldX, Elem->FieldY, &Elem->ExpansionOrder, Elem->BendingAngle/Length, PolynomA, PolynomB, MaxOrder);
        #endif
        /*optional fields*/
        Elem->Energy=Energy;
        Elem->Scaling=Scaling;
        Elem->FringeQuadEntrance=FringeQuadEntrance; \
        Elem->FringeQuadExit=FringeQuadExit; \
        Elem->fringeIntM0=fringeIntM0; \
        Elem->fringeIntP0=fringeIntP0; \
        Elem->R1=R1;
        Elem->R2=R2;
        Elem->T1=T1;
        Elem->T2=T2;
        Elem->EApertures=EApertures;
        Elem->RApertures=RApertures;
    }
    #if defined(RADIATION) || defined(QUANTUM)
    double gamma0 = atGamma(Param->energy, Elem->Energy, Param->rest_energy); check_error();
    double invbetagamma2 = atInvBetaGamma2(atEnergy(Param->energy, Elem->Energy), Param->rest_energy);
    double mass_ratio = atMassRatio(Param->rest_energy);
    double charge2 = Param->charge*Param->charge;
    #ifdef DIFFUSION
    double *bdiff = Param->bdiff;
    #elif defined RADIATION
    double *bdiff = NULL;
    #endif
    #endif
    if ((num_particles > 0) && (r_in) && (Elem->Length != 0.0)) {
        magnet(r_in, Elem->Length, Elem->BendingAngle,
                Elem->PolynomA, Elem->PolynomB,
                Elem->MaxOrder, Elem->NumIntSteps, Elem->EntranceAngle, Elem->ExitAngle,
                Elem->FringeBendEntrance,Elem->FringeBendExit,
                Elem->gK_entrance, Elem->gK_exit,
                Elem->FringeQuadEntrance, Elem->FringeQuadExit,
                Elem->fringeIntM0, Elem->fringeIntP0,
                Elem->T1, Elem->T2, Elem->R1, Elem->R2,
                Elem->RApertures, Elem->EApertures,
                Elem->Scaling,
#if defined(STRAIGHT_DIPOLE)
                Elem->X0ref,
                Elem->RefDZ,
#endif /* STRAIGHT_DIPOLE */
#if defined(DIPOLE_EDGES)
                Elem->FullGap,
                Elem->H1,
                Elem->H2,
#endif /* DIPOLE_EDGES */
#if defined(CURVILINEAR)
                Elem->FieldX,
                Elem->FieldY,
                Elem->ExpansionOrder,
#endif /* CURVILINEAR */
#if defined(RADIATION)
                gamma0,
                invbetagamma2,
                mass_ratio,
                charge2,
                bdiff,
#endif /* RADIATION */
#if defined(QUANTUM)
                gamma0,
                invbetagamma2,
                mass_ratio,
                charge2,
                Param->thread_rng,
#endif /* QUANTUM */
                num_particles);
    }
    return Elem;
}

MODULE_DEF(MAGNET_PASS)        /* Dummy module initialisation */

#endif /*defined(MATLAB_MEX_FILE) || defined(PYAT)*/

#if defined(MATLAB_MEX_FILE)
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    if (nrhs >= 2) {
        double *r_in;
        const mxArray *ElemData = prhs[0];
        int num_particles = mxGetN(prhs[1]);
        if (mxGetM(prhs[1]) != 6) mexErrMsgTxt("Second argument must be a 6 x N matrix");

        double Length=atGetDouble(ElemData,"Length"); check_error();
        double *PolynomA=atGetDoubleArray(ElemData,"PolynomA"); check_error();
        double *PolynomB=atGetDoubleArray(ElemData,"PolynomB"); check_error();
        int MaxOrder=atGetLong(ElemData,"MaxOrder"); check_error();
        MAGNET_ARGUMENTS
        /*optional fields*/
        int NumIntSteps=atGetOptionalLong(ElemData,"NumIntSteps", 0); check_error();
        if (NumIntSteps == 0) {
            int def_nb_k = default_nb_kicks(Length, 0.0, PolynomA, PolynomB);
            div_t dvt = div(def_nb_k-1, KICKS_PER_STEP);
            NumIntSteps = dvt.quot + 1;
        }
        double Scaling=atGetOptionalDouble(ElemData,"FieldScaling",1.0); check_error();
        int FringeQuadEntrance=atGetOptionalLong(ElemData,"FringeQuadEntrance",0); check_error(); \
        int FringeQuadExit=atGetOptionalLong(ElemData,"FringeQuadExit",0); check_error();
        double *fringeIntM0=atGetOptionalDoubleArray(ElemData,"fringeIntM0"); check_error();
        double *fringeIntP0=atGetOptionalDoubleArray(ElemData,"fringeIntP0"); check_error();
        double *R1=atGetOptionalDoubleArray(ElemData,"R1"); check_error();
        double *R2=atGetOptionalDoubleArray(ElemData,"R2"); check_error();
        double *T1=atGetOptionalDoubleArray(ElemData,"T1"); check_error();
        double *T2=atGetOptionalDoubleArray(ElemData,"T2"); check_error();
        double *EApertures=atGetOptionalDoubleArray(ElemData,"EApertures"); check_error();
        double *RApertures=atGetOptionalDoubleArray(ElemData,"RApertures"); check_error();
        CHECK_NSTEPS
        MAGNET_MEX_ITEMS
        #ifdef CURVILINEAR
        double FieldX[CURVILINEAR_SIZE], FieldY[CURVILINEAR_SIZE];
        int ExpansionOrder;
        curvilinear_field(FieldX, FieldY, &ExpansionOrder, BendingAngle/Length, PolynomA, PolynomB, MaxOrder);
        #endif

        /* ALLOCATE memory for the output array of the same size as the input  */
        plhs[0] = mxDuplicateArray(prhs[1]);
        r_in = mxGetDoubles(plhs[0]);

        #if defined(RADIATION) || defined(QUANTUM)
        double Energy=atGetOptionalDouble(ElemData,"Energy",0.0); check_error();
        double rest_energy = 0.0;
        double charge = -1.0;
        if (nrhs > 2) atProperties(prhs[2], &Energy, &rest_energy, &charge);
        double gamma0 = atGamma(Energy, Energy, rest_energy);
        double invbetagamma2 = atInvBetaGamma2(Energy, rest_energy);
        double mass_ratio = atMassRatio(rest_energy);
        double charge2 = charge*charge;
        #endif

        magnet(r_in, Length, BendingAngle, PolynomA, PolynomB,
            MaxOrder, NumIntSteps, EntranceAngle, ExitAngle,
            FringeBendEntrance, FringeBendExit,
            gK_entrance, gK_exit,
            FringeQuadEntrance, FringeQuadExit,
            fringeIntM0, fringeIntP0,
            T1, T2, R1, R2, RApertures, EApertures,
            Scaling,
        #if defined(STRAIGHT_DIPOLE)
            X0ref,
            RefDZ,
        #endif
        #if defined(DIPOLE_EDGES)
            FullGap,
            H1,
            H2,
        #endif
        #if defined(CURVILINEAR)
            FieldX,
            FieldY,
            ExpansionOrder,
        #endif
        #if defined(RADIATION)
            gamma0,
            invbetagamma2,
            mass_ratio,
            charge2,
            NULL,
        #endif
        #if defined(QUANTUM)
            gamma0,
            invbetagamma2,
            mass_ratio,
            charge2,
            &pcg32_global,
        #endif
            num_particles);
    } else if (nrhs == 0) {
        /* list of required fields */
        int i0 = 0;
        plhs[0] = mxCreateCellMatrix(4+N_REQUIRED, 1);
        mxSetCell(plhs[0], i0++, mxCreateString("Length"));
        mxSetCell(plhs[0], i0++, mxCreateString("PolynomA"));
        mxSetCell(plhs[0], i0++, mxCreateString("PolynomB"));
        mxSetCell(plhs[0], i0++, mxCreateString("MaxOrder"));
        for (int i=0; i<N_REQUIRED; i++)
            mxSetCell(plhs[0], i0++, mxCreateString(required[i]));
        if (nlhs>1) {    /* list of optional fields */
            int i1 = 0;
            plhs[1] = mxCreateCellMatrix(12+N_OPTIONAL, 1);
            for (int i=0; i<N_OPTIONAL; i++)
                mxSetCell(plhs[1], i1++, mxCreateString(optional[i]));
            mxSetCell(plhs[1], i1++, mxCreateString("NumIntSteps"));
            mxSetCell(plhs[1], i1++, mxCreateString("FringeQuadEntrance"));
            mxSetCell(plhs[1], i1++, mxCreateString("FringeQuadExit"));
            mxSetCell(plhs[1], i1++, mxCreateString("fringeIntM0"));
            mxSetCell(plhs[1], i1++, mxCreateString("fringeIntP0"));
            mxSetCell(plhs[1], i1++, mxCreateString("T1"));
            mxSetCell(plhs[1], i1++, mxCreateString("T2"));
            mxSetCell(plhs[1], i1++, mxCreateString("R1"));
            mxSetCell(plhs[1], i1++, mxCreateString("R2"));
            mxSetCell(plhs[1], i1++, mxCreateString("RApertures"));
            mxSetCell(plhs[1], i1++, mxCreateString("EApertures"));
            mxSetCell(plhs[1], i1++, mxCreateString("FieldScaling"));
        }
    }
    else {
        mexErrMsgIdAndTxt("AT:WrongArg","Needs 0 or 2 arguments");
    }
}
#endif /* MATLAB_MEX_FILE */
