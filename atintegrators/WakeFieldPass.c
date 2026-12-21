#include "atelem.c"
#include "atenergy.h"
#include "atimplib.c"
#include <math.h>
#include <float.h>
/*
 * Wake pass method by Simon White.  
 * User may contact simon.white@esrf.fr for questions and comments.
 */

struct elem
{
  int nslice;
  int nelem;
  int nturns;
  double normfact[3];
  double *waketableT;
  double *waketableDX;
  double *waketableDY;
  double *waketableQX;
  double *waketableQY;
  double *waketableZ;
  double *waketableCX;
  double *waketableCY;
  double *turnhistory;
  double *z_cuts;
  double *T1;
  double *T2;
  double wake_beta;
};


void WakeFieldPass(double *r_in,int num_particles,double circumference,int nbunch,
                   double *bunch_spos,double *bunch_charges,double *fillpattern,
                   int harmonic_number,double wakefact,double history_shift,
                   double frame_scale,double charge_to_current,struct elem *Elem) {
    /*
     * r_in - 6-by-N matrix of initial conditions reshaped into
     * 1-d array of 6*N elements
     */   
    long nslice = Elem->nslice;
    long nelem = Elem->nelem;
    long nturns = Elem->nturns;
    double normfact[3] = {Elem->normfact[0]*wakefact, Elem->normfact[1]*wakefact, Elem->normfact[2]*wakefact};
    double *waketableT = Elem->waketableT;
    double *waketableDX = Elem->waketableDX;
    double *waketableDY = Elem->waketableDY;
    double *waketableQX = Elem->waketableQX;
    double *waketableQY = Elem->waketableQY;
    double *waketableCX = Elem->waketableCX;
    double *waketableCY = Elem->waketableCY;
    double *waketableZ = Elem->waketableZ;
    double *turnhistory = Elem->turnhistory;
    double *z_cuts = Elem->z_cuts;    
    double *T1 = Elem->T1;
    double *T2 = Elem->T2;

    
    size_t sz = 7*nslice*nbunch*sizeof(double) + num_particles*sizeof(int);

    int *pslice;
    double *kx;
    double *ky;
    double *kx2;
    double *ky2;
    double *kz;
    double *kcx;
    double *kcy;

    void *buffer = atMalloc(sz);
    double *dptr = (double *) buffer;
    int *iptr;

    kx = dptr; dptr += nslice*nbunch;
    ky = dptr; dptr += nslice*nbunch;
    kx2 = dptr; dptr += nslice*nbunch;
    ky2 = dptr; dptr += nslice*nbunch;
    kz = dptr; dptr += nslice*nbunch;
    kcx = dptr; dptr += nslice*nbunch;
    kcy = dptr; dptr += nslice*nbunch;

    iptr = (int *) dptr;
    pslice = iptr; iptr += num_particles;

    if (T1) apply_all_Tarr(r_in, num_particles, T1);
    
    /*slices beam and compute kick*/
    rotate_table_history(nturns,nslice*nbunch,turnhistory,history_shift);
    slice_bunch(r_in,num_particles,nslice,nturns,nbunch,bunch_spos,bunch_charges,
                turnhistory,pslice,z_cuts,fillpattern,harmonic_number,circumference,
                frame_scale,charge_to_current);
    compute_kicks(nslice*nbunch,nturns,nelem,turnhistory,waketableT,waketableDX,
                  waketableDY,waketableQX,waketableQY,waketableZ,waketableCX,waketableCY,
                  normfact,kx,ky,kx2,ky2,kz,kcx,kcy);
    
    /*apply kicks*/
    /* OpenMP not efficient. Too much shared data ?
    #pragma omp parallel for if (num_particles > OMP_PARTICLE_THRESHOLD) default(none) \
    shared(r_in,num_particles,pslice,kx,kx2,ky,ky2,kz) private(c)
    */
    for (int c=0; c<num_particles; c++) {
        double *r6 = r_in+c*6;
        int islice=pslice[c];
        
       
        if (!atIsNaN(r6[0])) {
            r6[4] += kz[islice];
            r6[1] += kx[islice]+r6[0]*kx2[islice]+kcx[islice];
            r6[3] += ky[islice]+r6[2]*ky2[islice]+kcy[islice];
        }
        
    }
    
    if (T2) apply_all_Tarr(r_in, num_particles, T2);
    atFree(buffer);
}


#if defined(MATLAB_MEX_FILE) || defined(PYAT)
ExportMode struct elem *trackFunction(const atElem *ElemData,struct elem *Elem,
        double *r_in, int num_particles, struct parameters *Param)
{
    if (!Elem) {
        long nslice,nelem,nturns;
        double *T1, *T2 ;
        double *normfact;
        double *waketableT;
        double *waketableDX;
        double *waketableDY;
        double *waketableQX;
        double *waketableQY;
        double *waketableZ;
        double *waketableCX;
        double *waketableCY;
        double *turnhistory;
        double *z_cuts;
        int i;

        nslice=atGetLong(ElemData,"_nslice"); check_error();
        nelem=atGetLong(ElemData,"_nelem"); check_error();
        nturns=atGetLong(ElemData,"_nturns"); check_error();
        waketableT=atGetDoubleArray(ElemData,"_wakeT"); check_error();
        turnhistory=atGetDoubleArray(ElemData,"_turnhistory"); check_error();
        normfact=atGetDoubleArray(ElemData,"NormFact"); check_error();
        /*optional attributes*/
        waketableDX=atGetOptionalDoubleArray(ElemData,"_wakeDX"); check_error();
        waketableDY=atGetOptionalDoubleArray(ElemData,"_wakeDY"); check_error();
        waketableQX=atGetOptionalDoubleArray(ElemData,"_wakeQX"); check_error();
        waketableQY=atGetOptionalDoubleArray(ElemData,"_wakeQY"); check_error();
        waketableCX=atGetOptionalDoubleArray(ElemData,"_wakeCX"); check_error();
        waketableCY=atGetOptionalDoubleArray(ElemData,"_wakeCY"); check_error();        
        waketableZ=atGetOptionalDoubleArray(ElemData,"_wakeZ"); check_error();
        z_cuts=atGetOptionalDoubleArray(ElemData,"ZCuts"); check_error();
        
        T1=atGetOptionalDoubleArray(ElemData,"T1"); check_error();
        T2=atGetOptionalDoubleArray(ElemData,"T2"); check_error();
        double wake_beta=atGetOptionalDouble(ElemData,"_wake_beta",0.0); check_error();

        int dimsth[] = {Param->nbunch*nslice*nturns, 4};
        atCheckArrayDims(ElemData,"_turnhistory", 2, dimsth); check_error();
        
        Elem = (struct elem*)atMalloc(sizeof(struct elem));
        Elem->nslice=nslice;
        Elem->nelem=nelem;
        Elem->nturns=nturns;
        for(i=0;i<3;i++){
           Elem->normfact[i]=normfact[i];
        }
        Elem->waketableT=waketableT;
        Elem->waketableDX=waketableDX;
        Elem->waketableDY=waketableDY;
        Elem->waketableQX=waketableQX;
        Elem->waketableQY=waketableQY;
        Elem->waketableZ=waketableZ;
        Elem->waketableCX=waketableCX;
        Elem->waketableCY=waketableCY;
        Elem->turnhistory=turnhistory;
        Elem->z_cuts=z_cuts;
        Elem->T1=T1;
        Elem->T2=T2;
        Elem->wake_beta=wake_beta;
    }
    if(num_particles<Param->nbunch){
        atError("Number of particles has to be greater or equal to the number of bunches."); check_error();
    }else if (num_particles%Param->nbunch!=0){
        atWarning("Number of particles not a multiple of the number of bunches: uneven bunch load."); check_error();
    }
    double energy = atEnergy(Param->energy, 0.0); check_error();
    double beta = atBeta(energy, Param->rest_energy);
    double frame_beta = (Elem->wake_beta > 0.0) ? Elem->wake_beta : beta;
    double charge_to_current = (Param->RingLength > 0.0) ? frame_beta*C0/Param->RingLength : 0.0;
    WakeFieldPass(r_in,num_particles,Param->RingLength,Param->nbunch,Param->bunch_spos,
                  Param->bunch_charges,Param->fillpattern,Param->harmonic_number,
                  atDeltaFromEnergyGain(-fabs(Param->charge)*Param->RingLength/(frame_beta*C0), energy, Param->rest_energy),
                  atTimeSincePreviousPass(Param)*frame_beta*C0,frame_beta/beta,charge_to_current,Elem);
    return Elem;
}

MODULE_DEF(WakeFieldPass)        /* Dummy module initialisation */

#endif /*defined(MATLAB_MEX_FILE) || defined(PYAT)*/


#ifdef MATLAB_MEX_FILE

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    if (nrhs >= 2) {
        double *r_in;
        const mxArray *ElemData = prhs[0];
        int num_particles = mxGetN(prhs[1]);
        int i;
        struct elem El, *Elem=&El;

        double *T1, *T2;
        long nslice,nelem,nturns;
        double wakefact;
        double *normfact;
        double *waketableT;
        double *waketableDX;
        double *waketableDY;
        double *waketableQX;
        double *waketableQY;
        double *waketableZ;
        double *waketableCX;
        double *waketableCY;
        double *turnhistory;
        double *z_cuts;

        
        nslice=atGetLong(ElemData,"_nslice"); check_error();
        nelem=atGetLong(ElemData,"_nelem"); check_error();
        nturns=atGetLong(ElemData,"_nturns"); check_error();
        wakefact=atGetOptionalDouble(ElemData,"_wakefact",0.0); check_error();
        waketableT=atGetDoubleArray(ElemData,"_wakeT"); check_error();
        turnhistory=atGetDoubleArray(ElemData,"_turnhistory"); check_error();
        normfact=atGetDoubleArray(ElemData,"NormFact"); check_error();
        /*optional attributes*/
        waketableDX=atGetOptionalDoubleArray(ElemData,"_wakeDX"); check_error();
        waketableDY=atGetOptionalDoubleArray(ElemData,"_wakeDY"); check_error();
        waketableQX=atGetOptionalDoubleArray(ElemData,"_wakeQX"); check_error();
        waketableQY=atGetOptionalDoubleArray(ElemData,"_wakeQY"); check_error();
        waketableZ=atGetOptionalDoubleArray(ElemData,"_wakeZ"); check_error();
        waketableCX=atGetOptionalDoubleArray(ElemData,"_wakeCX"); check_error();
        waketableCY=atGetOptionalDoubleArray(ElemData,"_wakeCY"); check_error();

        z_cuts=atGetOptionalDoubleArray(ElemData,"ZCuts"); check_error();
        T1=atGetOptionalDoubleArray(ElemData,"T1"); check_error();
        T2=atGetOptionalDoubleArray(ElemData,"T2"); check_error();

        
        Elem->nslice=nslice;
        Elem->nelem=nelem;
        Elem->nturns=nturns;
        for(i=0;i<3;i++){
           Elem->normfact[i]=normfact[i];
        }
        Elem->waketableT=waketableT;
        Elem->waketableDX=waketableDX;
        Elem->waketableDY=waketableDY;
        Elem->waketableQX=waketableQX;
        Elem->waketableQY=waketableQY;
        Elem->waketableCX=waketableCX;
        Elem->waketableCY=waketableCY;
        Elem->waketableZ=waketableZ;
        Elem->turnhistory=turnhistory;
        Elem->z_cuts=z_cuts;
        Elem->T1=T1;
        Elem->T2=T2;

        
        if (mxGetM(prhs[1]) != 6) mexErrMsgIdAndTxt("AT:WrongArg","Second argument must be a 6 x N matrix: particle array");
        /* ALLOCATE memory for the output array of the same size as the input  */
        plhs[0] = mxDuplicateArray(prhs[1]);
        r_in = mxGetDoubles(plhs[0]);
        double *bspos = malloc(sizeof(double));
        double *bcurr = malloc(sizeof(double));
        bspos[0] = 0.0;
        bcurr[0] = 0.0;
        double fillp = 1.0;
        WakeFieldPass(r_in,num_particles, 1, 1, bspos, bcurr, &fillp, 1, wakefact, 1.0, 1.0, 1.0, Elem);
        free(bspos);
        free(bcurr);
    }
    else if (nrhs == 0) {
        /* list of required fields */
        plhs[0] = mxCreateCellMatrix(6,1);
        mxSetCell(plhs[0],0,mxCreateString("_nelem"));
        mxSetCell(plhs[0],1,mxCreateString("_nslice"));
        mxSetCell(plhs[0],2,mxCreateString("_nturns"));
        mxSetCell(plhs[0],3,mxCreateString("_wakeT"));
        mxSetCell(plhs[0],4,mxCreateString("_turnhistory"));
        mxSetCell(plhs[0],5,mxCreateString("NormFact"));

        if (nlhs>1) {
            /* list of optional fields */
            plhs[1] = mxCreateCellMatrix(11,1);
            mxSetCell(plhs[1],0,mxCreateString("_wakeDX"));
            mxSetCell(plhs[1],1,mxCreateString("_wakeDY"));
            mxSetCell(plhs[1],2,mxCreateString("_wakeQX"));
            mxSetCell(plhs[1],3,mxCreateString("_wakeQY"));
            mxSetCell(plhs[1],4,mxCreateString("_wakeZ"));
            mxSetCell(plhs[1],5,mxCreateString("_wakeCX"));
            mxSetCell(plhs[1],6,mxCreateString("_wakeCY"));
            mxSetCell(plhs[1],7,mxCreateString("ZCuts"));
            mxSetCell(plhs[1],8,mxCreateString("T1"));
            mxSetCell(plhs[1],9,mxCreateString("T2"));
            mxSetCell(plhs[1],10,mxCreateString("_wakefact"));
    
        }
    }
    else {
        mexErrMsgIdAndTxt("AT:WrongArg","Needs 2 or 0 arguments");
    }
}
#endif
