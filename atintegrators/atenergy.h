#ifndef ATENERGY_H
#define ATENERGY_H

#include <math.h>
#include "attypes.h"
#include "atconstants.h"
#include "atvelocity.h"

static double atRevolutionPeriod(double ring_length, double energy, double rest_energy)
/*  Revolution period of the reference particle [s] */
{
    return ring_length/(atBeta(energy, rest_energy)*C0);
}

static double atTimeSincePreviousPass(struct parameters *Param)
/*  Time elapsed since the reference particle passed the present location on the previous turn [s] */
{
    double fraction = (Param->RingLength > 0.0) ? Param->s_coord/Param->RingLength : 0.0;
    return Param->previous_T0 + fraction*(Param->T0 - Param->previous_T0);
}

static void atSetReference(struct parameters *Param, double *r_in, int num_particles,
                           double new_energy)
{
    int c;
    double ratio = Param->energy/new_energy*sqrt((1.0 + atInvBetaGamma2(new_energy, Param->rest_energy))
                                                 /(1.0 + atInvBetaGamma2(Param->energy, Param->rest_energy)));
    if (new_energy != Param->energy) {
        #pragma omp parallel for if (num_particles > OMP_PARTICLE_THRESHOLD*10) default(none) \
        shared(r_in,num_particles,ratio) private(c)
        for (c = 0; c < num_particles; c++) {
            double *r6 = r_in+c*6;
            if (!isnan(r6[0])) {
                r6[1] *= ratio;
                r6[3] *= ratio;
                r6[4] = ratio*r6[4] + (ratio - 1.0);
            }
        }
    }
    Param->energy = new_energy;
    Param->previous_T0 = Param->T0;
    Param->T0 = atRevolutionPeriod(Param->RingLength, new_energy, Param->rest_energy);
    Param->ramp_time_offset += Param->nturn*(Param->previous_T0 - Param->T0);
}

#endif
