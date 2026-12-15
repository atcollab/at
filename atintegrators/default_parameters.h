#include "attypes.h"

static void default_parameters(struct parameters *param, double default_energy, pcg32_random_t *common_rng, pcg32_random_t *thread_rng)
/* Fill the param structure with default values */
{
    static double zeros[1] = {0.0};

    param->nturn = 0;
    param->num_turns = 0;
    param->RingLength = 0.0;
    param->T0 = 0.0;
    param->s_coord = 0.0;
    param->energy = default_energy;
    param->rest_energy = 0.0;
    param->mass_ratio = 1.0;
    param->charge = -1.0;
    param->invbetagamma2 = 0.0;
    param->beam_current = 0.0;
    param->nbunch = 1;
    param->bunch_spos = zeros;
    param->bunch_currents = zeros;
    param->common_rng=common_rng;
    param->thread_rng=thread_rng;
    param->bdiff = NULL;
    param->fillpattern = zeros;
    param->harmonic_number = 1;
}
