#include "atelem.c"
#include "atimplib.c"
#include "attrackfunc.c"

#if defined(PYAT)
#define CALLER_VELOCITY_SHIFT 1
#else
#define CALLER_VELOCITY_SHIFT 0
#endif

struct elem
{
    double Length;
    double Voltage;
    double Energy;
    double Frequency;
    double HarmNumber;
    double TimeLag;
    double PhaseLag;
    int NumIntSteps;
    double Eta;
    double BetaWave;
    int EdgeFocusing;
    int ChangeReference;
    int NumWakeKicks;
    int FieldMapPoints;
    double *FieldMapRe;
    double *FieldMapIm;
    int nslice;
    int nelem;
    double *waketableT;
    double *waketableDX;
    double *waketableDY;
    double *waketableZ;
    double *turnhistory;
    double *z_cuts;
};

struct rfparams
{
    double charge;
    double voltage;
    double gradient;
    double frequency;
    double timelag;
    double phaselag;
    double turn_delay;
    double halfstep;
    double eta;
    double beta_wave;
    int nsteps;
    int edge_focusing;
    int caller_velocity_shift;
    int map_points;
    const double *map_re;
    const double *map_im;
    double *energy;
    double *invbetagamma2;
    double *field_re;
    double *field_im;
    double *boundary_re;
    double *boundary_im;
};

static double reference_momentum(const struct rfparams *rf, int position)
{
    return rf->energy[position]/sqrt(1.0 + rf->invbetagamma2[position]);
}

static double particle_phase(const double *r6, const struct rfparams *rf, int position, double *betarel)
{
    double invbetagamma2 = rf->invbetagamma2[position];
    double p_in = 1.0 + r6[4];
    *betarel = p_in/sqrt(p_in*p_in + invbetagamma2);
    double arrival_time = (r6[5]/(*betarel) - rf->timelag*sqrt(1.0 + invbetagamma2))/C0;
    return TWOPI*rf->frequency*(arrival_time + rf->turn_delay) - rf->phaselag;
}

static void interpolate_map(const struct rfparams *rf, double length, double position, double *field_re,
                            double *field_im)
{
    double map_index = position*(rf->map_points - 1)/length;
    int index = (int)floor(map_index);
    if (index < 0) index = 0;
    if (index > rf->map_points - 2) index = rf->map_points - 2;
    double weight = map_index - index;
    *field_re = (1.0 - weight)*rf->map_re[index] + weight*rf->map_re[index + 1];
    *field_im = (1.0 - weight)*rf->map_im[index] + weight*rf->map_im[index + 1];
}

static void transverse_kick(double *r6, double strength, double betarel, double field_change,
                            double field_change_slope, double omega)
{
    double r2 = r6[0]*r6[0] + r6[2]*r6[2];
    r6[1] -= strength*field_change*r6[0];
    r6[3] -= strength*field_change*r6[2];
    r6[4] += strength*field_change_slope*omega*r2/(2.0*betarel*C0);
}

static void edge_kick(double *r6, const struct rfparams *rf, double side, int position, int boundary)
{
    double betarel;
    double phase = particle_phase(r6, rf, position, &betarel);
    double field_re = rf->boundary_re[boundary];
    double field_im = rf->boundary_im[boundary];
    double field_sin = field_re*sin(phase) + field_im*cos(phase);
    double field_cos = field_re*cos(phase) - field_im*sin(phase);
    double strength = side*rf->charge*rf->voltage/(2.0*betarel*reference_momentum(rf, position));
    transverse_kick(r6, strength, betarel, field_sin, field_cos, TWOPI*rf->frequency);
}

static void field_kick(double *r6, const struct rfparams *rf, int position, int step, double side)
{
    double betarel;
    double phase = particle_phase(r6, rf, position, &betarel);
    double p = 1.0 + r6[4];
    double omega = TWOPI*rf->frequency;
    int boundary = (side < 0.0) ? step : step + 1;
    double inv_beta_reference = sqrt(1.0 + rf->invbetagamma2[position]);
    double boundary_phase = phase + side*omega*rf->halfstep*(1.0/betarel - inv_beta_reference)/C0;
    double centre_sin = rf->field_re[step]*sin(phase) + rf->field_im[step]*cos(phase);
    double centre_cos = rf->field_re[step]*cos(phase) - rf->field_im[step]*sin(phase);
    double boundary_sin = rf->boundary_re[boundary]*sin(boundary_phase) + rf->boundary_im[boundary]*cos(boundary_phase);
    double boundary_cos = rf->boundary_re[boundary]*cos(boundary_phase) - rf->boundary_im[boundary]*sin(boundary_phase);
    double body_factor = omega*rf->halfstep*betarel*rf->invbetagamma2[position]/(p*p*C0);
    double field_change = side*(boundary_sin - centre_sin) - body_factor*centre_cos;
    double field_change_slope = side*(boundary_cos - centre_cos) + body_factor*centre_sin;
    double strength = rf->charge*rf->voltage/(2.0*betarel*reference_momentum(rf, position));
    transverse_kick(r6, strength, betarel, field_change, field_change_slope, omega);
}

static void ponderomotive_kick(double *r6, const struct rfparams *rf, int position)
{
    double p = 1.0 + r6[4];
    double p0c = reference_momentum(rf, position);
    double charge_gradient = rf->charge*rf->gradient;
    double strength = rf->eta*charge_gradient*charge_gradient*rf->halfstep/(8.0*p0c*p0c*p);
    double r2 = r6[0]*r6[0] + r6[2]*r6[2];
    r6[1] -= strength*r6[0];
    r6[3] -= strength*r6[2];
    r6[5] += strength*r2/(2.0*p);
}

static void step_kick(double *r6, const struct rfparams *rf, int step)
{
    double energy = rf->energy[step];
    double energy_next = rf->energy[step + 1];
    double invbetagamma2 = rf->invbetagamma2[step];
    double field_amplitude = hypot(rf->field_re[step], rf->field_im[step]);
    double field_phase = atan2(rf->field_im[step], rf->field_re[step]);
    ponderomotive_kick(r6, rf, step);
    field_kick(r6, rf, step, step, -1.0);
    rf_kick(r6, 2.0*rf->halfstep*rf->charge*rf->voltage*field_amplitude/energy, rf->frequency, rf->timelag,
            rf->phaselag - field_phase, rf->turn_delay, invbetagamma2,
            1.0/sqrt(1.0 + invbetagamma2));
    if (energy_next != energy)
        ATChangePRef(r6, reference_momentum(rf, step + 1)/reference_momentum(rf, step));
    field_kick(r6, rf, step + 1, step, 1.0);
    ponderomotive_kick(r6, rf, step + 1);
}

static void track_section(double *r6, const struct rfparams *rf, int first_halfstep, int last_halfstep)
{
    for (int halfstep = first_halfstep; halfstep < last_halfstep; halfstep++) {
        if (halfstep % 2 == 1) step_kick(r6, rf, halfstep/2);
        DRIFT(r6, rf->halfstep, 0.0, NULL);
        atVelocityShift(r6, 1, rf->halfstep, rf->invbetagamma2[(halfstep + 1)/2]);
    }
}

static void structure_wake(double *r_in, int num_particles, double circumference, int nbunch,
                           double *bunch_spos, double *bunch_currents, double energy,
                           double invbetagamma2, double charge, struct elem *Elem)
{
    int nslice = Elem->nslice;
    double wakefact = -fabs(charge)*circumference*pow(1.0 + invbetagamma2, 1.5)/(C0*energy*Elem->NumWakeKicks);
    double normfact[3] = {wakefact, wakefact, wakefact};
    int nkicks = nslice*nbunch;
    size_t sz = 7*nkicks*sizeof(double) + num_particles*sizeof(int);
    void *buffer = atMalloc(sz);
    double *kx = (double *) buffer;
    double *ky = kx + nkicks;
    double *kz = ky + nkicks;
    double *unused_kicks = kz + nkicks;
    int *pslice = (int *) (unused_kicks + 4*nkicks);

    rotate_table_history(1, nkicks, Elem->turnhistory, circumference);
    slice_bunch(r_in, num_particles, nslice, 1, nbunch, bunch_spos, bunch_currents,
                Elem->turnhistory, pslice, Elem->z_cuts);
    compute_kicks(nkicks, 1, Elem->nelem, Elem->turnhistory, Elem->waketableT,
                  Elem->waketableDX, Elem->waketableDY, NULL, NULL, Elem->waketableZ, NULL, NULL,
                  normfact, kx, ky, unused_kicks, unused_kicks + nkicks, kz,
                  unused_kicks + 2*nkicks, unused_kicks + 3*nkicks);
    for (int c = 0; c < num_particles; c++) {
        double *r6 = r_in + c*6;
        int islice = pslice[c];
        if (!atIsNaN(r6[0])) {
            r6[4] += kz[islice];
            r6[1] += kx[islice];
            r6[3] += ky[islice];
        }
    }
    atFree(buffer);
}

static void track_particles(double *r_in, int num_particles, const struct rfparams *rf,
                            int first_halfstep, int last_halfstep, int entrance, int exit)
{
    double halflength = rf->halfstep*rf->nsteps;
    int nsteps = rf->nsteps;
    for (int c = 0; c < num_particles; c++) {
        double *r6 = r_in + c*6;
        if (!atIsNaN(r6[0])) {
            if (entrance) {
                if (rf->caller_velocity_shift)
                    atVelocityShift(r6, 1, -halflength, rf->invbetagamma2[0]);
                if (rf->edge_focusing) edge_kick(r6, rf, 1.0, 0, 0);
            }
            track_section(r6, rf, first_halfstep, last_halfstep);
            if (exit) {
                if (rf->edge_focusing) edge_kick(r6, rf, -1.0, nsteps, nsteps);
                if (rf->caller_velocity_shift)
                    atVelocityShift(r6, 1, -halflength, rf->invbetagamma2[nsteps]);
            }
        }
    }
}

static void reference_field(const struct rfparams *rf, double length, double position, double time,
                            double wave_time, double *field_re, double *field_im)
{
    double field_cos, field_sin;
    double omega = TWOPI*rf->frequency;
    if (rf->map_re) {
        interpolate_map(rf, length, position, &field_cos, &field_sin);
        *field_re = field_cos*cos(omega*time) - field_sin*sin(omega*time);
        *field_im = field_cos*sin(omega*time) + field_sin*cos(omega*time);
    }
    else {
        *field_re = cos(omega*(time - wave_time))/length;
        *field_im = sin(omega*(time - wave_time))/length;
    }
}

static void reference_trajectory(struct rfparams *rf, double length, double energy, double rest_energy,
                                 int change_reference)
{
    double length_step = 2.0*rf->halfstep;
    double time = 0.0;
    double wave_time = 0.0;
    reference_field(rf, length, 0.0, 0.0, 0.0, rf->boundary_re, rf->boundary_im);
    for (int step = 0; step <= rf->nsteps; step++) {
        double invbetagamma2 = atInvBetaGamma2(energy, rest_energy);
        double inv_beta = sqrt(1.0 + invbetagamma2);
        rf->energy[step] = energy;
        rf->invbetagamma2[step] = invbetagamma2;
        if (step == rf->nsteps) break;
        time += rf->halfstep*inv_beta/C0;
        wave_time += rf->halfstep*((rf->beta_wave > 0.0) ? 1.0/rf->beta_wave : inv_beta)/C0;
        reference_field(rf, length, (step + 0.5)*length_step, time, wave_time, rf->field_re + step,
                        rf->field_im + step);
        if (change_reference) {
            double phase = TWOPI*rf->frequency*(rf->turn_delay - rf->timelag*inv_beta/C0) - rf->phaselag;
            energy += length_step*rf->charge*rf->voltage*(rf->field_re[step]*sin(phase)
                                                          + rf->field_im[step]*cos(phase));
        }
        double inv_beta_next = sqrt(1.0 + atInvBetaGamma2(energy, rest_energy));
        time += rf->halfstep*inv_beta_next/C0;
        wave_time += rf->halfstep*((rf->beta_wave > 0.0) ? 1.0/rf->beta_wave : inv_beta_next)/C0;
        reference_field(rf, length, (step + 1)*length_step, time, wave_time, rf->boundary_re + step + 1,
                        rf->boundary_im + step + 1);
    }
}

double AccelStructurePass(double *r_in, int num_particles, struct elem *Elem, double energy,
                          double rest_energy, double charge, int caller_velocity_shift, int nturn,
                          double T0, double circumference, int nbunch, double *bunch_spos,
                          double *bunch_currents)
{
    int nsteps = Elem->NumIntSteps;
    struct rfparams rf;
    rf.charge = charge;
    rf.voltage = Elem->Voltage;
    rf.gradient = Elem->Voltage/Elem->Length;
    rf.frequency = Elem->Frequency;
    rf.timelag = Elem->TimeLag;
    rf.phaselag = Elem->PhaseLag;
    rf.turn_delay = -(Elem->HarmNumber/Elem->Frequency - T0)*nturn;
    rf.halfstep = 0.5*Elem->Length/nsteps;
    rf.eta = Elem->Eta;
    rf.beta_wave = Elem->BetaWave;
    rf.nsteps = nsteps;
    rf.edge_focusing = Elem->EdgeFocusing;
    rf.caller_velocity_shift = caller_velocity_shift;
    rf.map_points = Elem->FieldMapPoints;
    rf.map_re = Elem->FieldMapRe;
    rf.map_im = Elem->FieldMapIm;
    if (rf.map_re) rf.eta = 0.0;
    double *buffer = atMalloc((4*(nsteps + 1) + 2*nsteps)*sizeof(double));
    rf.energy = buffer;
    rf.invbetagamma2 = buffer + nsteps + 1;
    rf.boundary_re = buffer + 2*(nsteps + 1);
    rf.boundary_im = buffer + 3*(nsteps + 1);
    rf.field_re = buffer + 4*(nsteps + 1);
    rf.field_im = rf.field_re + nsteps;
    reference_trajectory(&rf, Elem->Length, energy, rest_energy, Elem->ChangeReference);
    int nwake = Elem->waketableT ? Elem->NumWakeKicks : 0;
    int first_halfstep = 0;
    for (int wake = 0; wake < nwake; wake++) {
        int wake_halfstep = ((2*wake + 1)*nsteps)/nwake;
        track_particles(r_in, num_particles, &rf, first_halfstep, wake_halfstep, wake == 0, 0);
        structure_wake(r_in, num_particles, circumference, nbunch, bunch_spos, bunch_currents,
                       rf.energy[wake_halfstep/2], rf.invbetagamma2[wake_halfstep/2], charge, Elem);
        first_halfstep = wake_halfstep;
    }
    track_particles(r_in, num_particles, &rf, first_halfstep, 2*nsteps, nwake == 0, 1);
    double energy_exit = rf.energy[nsteps];
    atFree(buffer);
    return energy_exit;
}

#if defined(MATLAB_MEX_FILE) || defined(PYAT)
ExportMode struct elem *trackFunction(const atElem *ElemData, struct elem *Elem,
                                      double *r_in, int num_particles, struct parameters *Param)
{
    if (!Elem) {
        double Length, Voltage, Energy, Frequency, TimeLag, PhaseLag, Eta, BetaWave;
        long NumIntSteps, EdgeFocusing, ChangeReference, NumWakeKicks, nslice = 0, nelem = 0;
        double *waketableT, *waketableDX, *waketableDY, *waketableZ, *turnhistory = NULL, *z_cuts;
        double *FieldMapRe, *FieldMapIm = NULL;
        int map_rows, map_columns, FieldMapPoints = 0;
        Length=atGetDouble(ElemData,"Length"); check_error();
        Voltage=atGetDouble(ElemData,"Voltage"); check_error();
        Frequency=atGetDouble(ElemData,"Frequency"); check_error();
        Energy=atGetOptionalDouble(ElemData,"Energy",Param->energy); check_error();
        TimeLag=atGetOptionalDouble(ElemData,"TimeLag",0.0); check_error();
        PhaseLag=atGetOptionalDouble(ElemData,"PhaseLag",0.0); check_error();
        NumIntSteps=atGetOptionalLong(ElemData,"NumIntSteps",50); check_error();
        Eta=atGetOptionalDouble(ElemData,"Eta",0.0); check_error();
        BetaWave=atGetOptionalDouble(ElemData,"BetaWave",1.0); check_error();
        EdgeFocusing=atGetOptionalLong(ElemData,"EdgeFocusing",1); check_error();
        ChangeReference=atGetOptionalLong(ElemData,"ChangeReference",1); check_error();
        NumWakeKicks=atGetOptionalLong(ElemData,"NumWakeKicks",1); check_error();
        waketableT=atGetOptionalDoubleArray(ElemData,"_wakeT"); check_error();
        waketableDX=atGetOptionalDoubleArray(ElemData,"_wakeDX"); check_error();
        waketableDY=atGetOptionalDoubleArray(ElemData,"_wakeDY"); check_error();
        waketableZ=atGetOptionalDoubleArray(ElemData,"_wakeZ"); check_error();
        z_cuts=atGetOptionalDoubleArray(ElemData,"ZCuts"); check_error();
        FieldMapRe=atGetOptionalDoubleArraySz(ElemData,"FieldMapRe",&map_rows,&map_columns); check_error();
        if (FieldMapRe) {
            FieldMapPoints = (map_columns > 0) ? map_rows*map_columns : map_rows;
            FieldMapIm=atGetDoubleArray(ElemData,"FieldMapIm"); check_error();
            if (FieldMapPoints < 2) {
                atError("FieldMapRe needs at least 2 points");
                check_error();
            }
        }
        if (waketableT) {
            nslice=atGetLong(ElemData,"_nslice"); check_error();
            nelem=atGetLong(ElemData,"_nelem"); check_error();
            turnhistory=atGetDoubleArray(ElemData,"_turnhistory"); check_error();
            int dimsth[] = {Param->nbunch*nslice, 4};
            atCheckArrayDims(ElemData,"_turnhistory", 2, dimsth); check_error();
        }
        Elem = (struct elem*)atMalloc(sizeof(struct elem));
        Elem->Length=Length;
        Elem->Voltage=Voltage;
        Elem->Energy=Energy;
        Elem->Frequency=Frequency;
        Elem->HarmNumber=round(Frequency*Param->T0);
        Elem->TimeLag=TimeLag;
        Elem->PhaseLag=PhaseLag;
        Elem->NumIntSteps=NumIntSteps;
        Elem->Eta=Eta;
        Elem->BetaWave=BetaWave;
        Elem->EdgeFocusing=EdgeFocusing;
        Elem->ChangeReference=ChangeReference;
        Elem->NumWakeKicks=NumWakeKicks;
        Elem->FieldMapPoints=FieldMapPoints;
        Elem->FieldMapRe=FieldMapRe;
        Elem->FieldMapIm=FieldMapIm;
        Elem->nslice=nslice;
        Elem->nelem=nelem;
        Elem->waketableT=waketableT;
        Elem->waketableDX=waketableDX;
        Elem->waketableDY=waketableDY;
        Elem->waketableZ=waketableZ;
        Elem->turnhistory=turnhistory;
        Elem->z_cuts=z_cuts;
    }
    double energy = atEnergy(Param->energy, Elem->Energy); check_error();
    Param->energy = AccelStructurePass(r_in, num_particles, Elem, energy, Param->rest_energy,
                                       Param->charge, CALLER_VELOCITY_SHIFT, Param->nturn, Param->T0,
                                       Param->RingLength, Param->nbunch, Param->bunch_spos,
                                       Param->bunch_currents);
    return Elem;
}

MODULE_DEF(AccelStructurePass)

#endif

#if defined(MATLAB_MEX_FILE)

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    if (nrhs >= 2) {
        double rest_energy = 0.0;
        double charge = -1.0;
        const mxArray *ElemData = prhs[0];
        int num_particles = mxGetN(prhs[1]);
        struct elem El;
        El.Length=atGetDouble(ElemData,"Length");
        El.Voltage=atGetDouble(ElemData,"Voltage");
        El.Frequency=atGetDouble(ElemData,"Frequency");
        El.Energy=atGetOptionalDouble(ElemData,"Energy",0.0);
        El.TimeLag=atGetOptionalDouble(ElemData,"TimeLag",0.0);
        El.PhaseLag=atGetOptionalDouble(ElemData,"PhaseLag",0.0);
        El.NumIntSteps=atGetOptionalLong(ElemData,"NumIntSteps",50);
        El.Eta=atGetOptionalDouble(ElemData,"Eta",0.0);
        El.BetaWave=atGetOptionalDouble(ElemData,"BetaWave",1.0);
        El.EdgeFocusing=atGetOptionalLong(ElemData,"EdgeFocusing",1);
        El.ChangeReference=atGetOptionalLong(ElemData,"ChangeReference",1);
        El.HarmNumber=1.0;
        El.waketableT=NULL;
        int map_rows, map_columns;
        El.FieldMapRe=atGetOptionalDoubleArraySz(ElemData,"FieldMapRe",&map_rows,&map_columns);
        El.FieldMapPoints=map_rows*map_columns;
        El.FieldMapIm=El.FieldMapRe ? atGetDoubleArray(ElemData,"FieldMapIm") : NULL;
        if (nrhs > 2) atProperties(prhs[2], &El.Energy, &rest_energy, &charge);
        if (mxGetM(prhs[1]) != 6) mexErrMsgIdAndTxt("AT:WrongArg","Second argument must be a 6 x N matrix");
        plhs[0] = mxDuplicateArray(prhs[1]);
        AccelStructurePass(mxGetDoubles(plhs[0]), num_particles, &El, El.Energy, rest_energy, charge, 0, 0,
                           1.0/El.Frequency, C0/El.Frequency, 1, NULL, NULL);
    }
    else if (nrhs == 0) {
        plhs[0] = mxCreateCellMatrix(4,1);
        mxSetCell(plhs[0],0,mxCreateString("Length"));
        mxSetCell(plhs[0],1,mxCreateString("Voltage"));
        mxSetCell(plhs[0],2,mxCreateString("Energy"));
        mxSetCell(plhs[0],3,mxCreateString("Frequency"));
        if (nlhs>1) {
            plhs[1] = mxCreateCellMatrix(9,1);
            mxSetCell(plhs[1],0,mxCreateString("TimeLag"));
            mxSetCell(plhs[1],1,mxCreateString("PhaseLag"));
            mxSetCell(plhs[1],2,mxCreateString("NumIntSteps"));
            mxSetCell(plhs[1],3,mxCreateString("Eta"));
            mxSetCell(plhs[1],4,mxCreateString("BetaWave"));
            mxSetCell(plhs[1],5,mxCreateString("EdgeFocusing"));
            mxSetCell(plhs[1],6,mxCreateString("ChangeReference"));
            mxSetCell(plhs[1],7,mxCreateString("FieldMapRe"));
            mxSetCell(plhs[1],8,mxCreateString("FieldMapIm"));
        }
    }
    else {
        mexErrMsgIdAndTxt("AT:WrongArg","Needs 0 or 2 arguments");
    }
}
#endif
