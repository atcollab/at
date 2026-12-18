/* CrabCavityPass.c
   for Accelerator Toolbox 
   Xiaobiao Huang, created 11/1/2016
*/

#include "atelem.c"
#include "atlalib.c"
#include "atrandom.c"
#include "drift_expanded.h"
#include "atvelocity.h"

struct elem
{
    double Length;
    double Vx;
    double Vy;
    double Frequency;
    double Energy;
    double HarmNumber;
    double TimeLag;
    double PhaseLag;
    double SigPhi;
    double SigVV;
};

static void relativistic_kick(double *r_in, double nvx, double nvy, double k, double phi, double invbetagamma2)
{
    double momentum = 1.0 + r_in[4];
    double betarel_ratio = sqrt((1.0 + invbetagamma2/(momentum*momentum))/(1.0 + invbetagamma2));
    double omega_t = k*r_in[5]*betarel_ratio + phi;
    double cos_ot = cos(omega_t);
    double sin_ot = sin(omega_t);
    double ddpp = -(nvy*r_in[2]+nvx*r_in[0])*k*cos_ot/momentum;

    r_in[1] += nvx*sin_ot;
    r_in[3] += nvy*sin_ot;
    r_in[4] += ddpp;
}

void CrabCavityPass(
    double *r_in,
    double le,
    double nvx,
    double nvy,
    double freq,
    double h,
    double lag,
    double philag,
    int nturn,
    double T0,
    double s,
    double invbetagamma2,
    int num_particles)
{
    double phitot;
    double betarel0 = 1.0/sqrt(1.0 + invbetagamma2);
    double k = TWOPI*freq/(betarel0*C0);
    nvx /= betarel0;
    nvy /= betarel0;

    phitot = TWOPI*(freq*T0 - h)*nturn - k*lag - philag;

    if (le == 0.0) {
        #pragma omp parallel for if (num_particles > OMP_PARTICLE_THRESHOLD) \
            default(none) shared(r_in, num_particles, nvx, nvy, k, phitot, invbetagamma2)
        for (int c = 0; c < num_particles; c++) {
            double *r6 = r_in+c*6;
            if (!atIsNaN(r6[0]))
                /* Transverse kick */
                relativistic_kick(r6, nvx, nvy, k, phitot, invbetagamma2);
        }
    }
    else {
        double halflength = le/2;
        #pragma omp parallel for if (num_particles > OMP_PARTICLE_THRESHOLD) \
            default(none) shared(r_in, num_particles, nvx, nvy, k, phitot, halflength, invbetagamma2)
        for (int c = 0; c < num_particles; c++) {
            double *r6 = r_in+c*6;
            if (!atIsNaN(r6[0]))  {
                /* Propagate through a drift equal to half cavity length */
                DRIFT(r6, halflength, 0.0, NULL);
                /* Transverse kick */
                relativistic_kick(r6, nvx, nvy, k, phitot, invbetagamma2);
                /* Propagate through a drift equal to half cavity length */
                DRIFT(r6, halflength, 0.0, NULL);
            }
        }
    }
}

#if defined(MATLAB_MEX_FILE) || defined(PYAT)
ExportMode struct elem *trackFunction(const atElem *ElemData,struct elem *Elem,
			      double *r_in, int num_particles, struct parameters *Param)
{
    double PhaseLag, SigPhi, SigVV;

    if (!Elem) {
        double Length, Frequency, *Voltages, Energy, HarmNumber, TimeLag;
		Length = atGetDouble(ElemData,"Length"); check_error();
		Voltages = atGetDoubleArray(ElemData,"Voltages"); check_error();
		Frequency = atGetDouble(ElemData,"Frequency"); check_error();
		/* Optional fields */
		Energy = atGetOptionalDouble(ElemData,"Energy",Param->energy); check_error();
        HarmNumber=atGetOptionalLong(ElemData,"HarmNumber", round(Frequency*Param->T0)); check_error();
        TimeLag=atGetOptionalDouble(ElemData,"TimeLag",0.0); check_error();
        PhaseLag=atGetOptionalDouble(ElemData,"PhaseLag",0.0); check_error();
		SigPhi = atGetOptionalDouble(ElemData,"SigPhi",0.0); check_error();
		SigVV = atGetOptionalDouble(ElemData,"SigVV",0.0); check_error();

        /* Check energy */
        Energy = atEnergy(Param->energy, Energy); check_error();

        Elem = (struct elem*)atMalloc(sizeof(struct elem));
        Elem->Length=Length;
        Elem->Vx=Voltages[0];
        Elem->Vy=Voltages[1];
        Elem->Energy=Energy;
        Elem->Frequency=Frequency;
        Elem->HarmNumber=HarmNumber;
        Elem->TimeLag=TimeLag;
        Elem->PhaseLag=PhaseLag;
        Elem->SigPhi=SigPhi;
        Elem->SigVV=SigVV;
    }
    if (num_particles > 0) {
        double PhaseLag=Elem->PhaseLag;
        double SigPhi=Elem->SigPhi;
        double SigVV=Elem->SigVV;
        double energy = atEnergy(Param->energy, Elem->Energy);
        double invbetagamma2 = atInvBetaGamma2(energy, Param->rest_energy);
        double nvx = -Param->charge*Elem->Vx/energy;
        double nvy = -Param->charge*Elem->Vy/energy;

        if (SigPhi > 0.0)
            PhaseLag += atrandn_r(Param->common_rng, 0.0, SigPhi);
        if (SigVV > 0.0) {
            nvx *= atrandn_r(Param->common_rng, 1.0, SigVV);
            nvy *= atrandn_r(Param->common_rng, 1.0, SigVV);
        }

        CrabCavityPass(r_in, Elem->Length, nvx, nvy, Elem->Frequency, Elem->HarmNumber,
        Elem->TimeLag, PhaseLag, Param->nturn, Param->T0, Param->s_coord, invbetagamma2, num_particles);
    }
    return Elem;
}

MODULE_DEF(CrabCavityPass)        /* Dummy module initialisation */

#endif /*defined(MATLAB_MEX_FILE) || defined(PYAT)*/

#if defined(MATLAB_MEX_FILE)
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    if (nrhs >= 2) {
        double nvx, nvy;
        double *r_in;
        double rest_energy = 0.0;
        double charge = -1.0;
        const mxArray *ElemData = prhs[0];
        int num_particles = mxGetN(prhs[1]);
        double Length=atGetDouble(ElemData,"Length");
		double *Voltages = atGetDoubleArray(ElemData,"Voltages"); check_error();
		double Frequency = atGetDouble(ElemData,"Frequency"); check_error();
		/* Optional fields */
		double Energy = atGetOptionalDouble(ElemData,"Energy",0.0); check_error();
        double HarmNumber=atGetOptionalLong(ElemData,"HarmNumber", 0); check_error();
		double TimeLag = atGetOptionalDouble(ElemData,"TimeLag",0.0); check_error();
		double PhaseLag = atGetOptionalDouble(ElemData,"PhaseLag",0.0); check_error();
        if (nrhs > 2) atProperties(prhs[2], &Energy, &rest_energy, &charge);

        if (mxGetM(prhs[1]) != 6) mexErrMsgIdAndTxt("AT:WrongArg","Second argument must be a 6 x N matrix");
        /* ALLOCATE memory for the output array of the same size as the input  */
        plhs[0] = mxDuplicateArray(prhs[1]);
        r_in = mxGetDoubles(plhs[0]);
        double invbetagamma2 = atInvBetaGamma2(Energy, rest_energy);
        nvx = -charge*Voltages[0] / Energy;
        nvy = -charge*Voltages[1] / Energy;
	    CrabCavityPass(r_in, Length, nvx, nvy, Frequency, HarmNumber, TimeLag, PhaseLag,
	        0, 0.0, 0.0, invbetagamma2, num_particles);
    }
    else if (nrhs == 0) {
	    plhs[0] = mxCreateCellMatrix(3,1);
	    mxSetCell(plhs[0],0,mxCreateString("Length"));
	    mxSetCell(plhs[0],1,mxCreateString("Voltages"));
	    mxSetCell(plhs[0],2,mxCreateString("Frequency"));
	    if (nlhs > 1) { /* optional fields */
	        plhs[1] = mxCreateCellMatrix(6,1);
    	    mxSetCell(plhs[0],0,mxCreateString("Energy"));
    	    mxSetCell(plhs[0],1,mxCreateString("HarmNumber"));
            mxSetCell(plhs[1],2,mxCreateString("TimeLag"));
            mxSetCell(plhs[1],3,mxCreateString("PhaseLag"));
			mxSetCell(plhs[1],4,mxCreateString("SigPhi"));
			mxSetCell(plhs[1],5,mxCreateString("SigVV"));
	    }
    }
    else {
      mexErrMsgIdAndTxt("AT:WrongArg","Needs 0 or 2 arguments");
    }
}
#endif /* MATLAB_MEX_FILE */
