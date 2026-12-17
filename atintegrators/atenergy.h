#ifndef ATENERGY_H
#define ATENERGY_H

#include <math.h>
#include "attypes.h"
#include "atvelocity.h"

static void atChangeReference(double *r_in, int num_particles,
                              double energy, double new_energy, double rest_energy)
{
    int c;
    double ratio;
    if (new_energy == energy) return;
    ratio = energy/new_energy*sqrt((1.0 + atInvBetaGamma2(new_energy, rest_energy))
                                   /(1.0 + atInvBetaGamma2(energy, rest_energy)));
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

static void atSetReference(struct parameters *Param, double *r_in, int num_particles,
                           double new_energy)
{
    atChangeReference(r_in, num_particles, Param->energy, new_energy, Param->rest_energy);
    Param->energy = new_energy;
}

#endif
