#ifndef DEFAULT_PARAMETERS_H
#define DEFAULT_PARAMETERS_H

#include <math.h>
#include "atrandom.h"
#include "attypes.h"

static void default_parameters(struct parameters *param, double default_energy, pcg32_random_t *common_rng, pcg32_random_t *thread_rng)
/* Fill the param structure with default values */
{
    static double default_bunch_spos[1] = {0.0};
    static double default_bunch_currents[1] = {0.0};
    static double default_fillpattern[1] = {1.0};

    param->nturn = 0;
    param->num_turns = 0;
    param->RingLength = 0.0;
    param->T0 = 0.0;
    param->s_coord = 0.0;
    param->energy = default_energy;
    param->rest_energy = 0.0;
    param->mass_ratio = 1.0;
    param->charge = -1.0;
    param->gamma0 = 0.0;
    param->beta0 = 1.0;
    param->invbetagamma2 = 0.0;
    param->beam_current = 0.0;
    param->nbunch = 1;
    param->bunch_spos = default_bunch_spos;
    param->bunch_currents = default_bunch_currents;
    param->common_rng=common_rng;
    param->thread_rng=thread_rng;
    param->bdiff = NULL;
    param->fillpattern = default_fillpattern;
    param->harmonic_number = 1;
}

void energy_parameters(struct parameters *param, double energy)
{
    double rest_energy = param->rest_energy;
    double invbetagamma2 = atInvBetaGamma2(energy, rest_energy);
    param->energy = energy;
    param->gamma0 = atGamma(energy, energy, rest_energy);
    param->beta0 = 1.0 / sqrt(1.0 + invbetagamma2);
    param->invbetagamma2 = invbetagamma2;
    param->T0 = param->RingLength / param->beta0 / C0;
}

#endif /* DEFAULT_PARAMETERS_H */