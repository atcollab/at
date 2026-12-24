#ifndef ATTYPES_H
#define ATTYPES_H

#include "atrandom.h"

#ifndef OMP_PARTICLE_THRESHOLD
#define OMP_PARTICLE_THRESHOLD (10)
#endif

struct elem;

struct parameters
{
  uint32_t nturn;
  uint32_t num_turns;
  double RingLength;
  double T0;
  double s_coord;
  double energy;
  double rest_energy;
  double mass_ratio;
  double charge;
  double gamma0;
  double beta0;
  double invbetagamma2;
  double beam_current;
  int nbunch;
  double *bunch_spos;
  double *bunch_currents;
  pcg32_random_t *common_rng;
  pcg32_random_t *thread_rng;
  double *bdiff;
  double *fillpattern;
  int harmonic_number;
};

#endif /*ATTYPES_H*/
