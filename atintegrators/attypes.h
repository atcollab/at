#ifndef ATTYPES_H
#define ATTYPES_H

#ifndef OMP_PARTICLE_THRESHOLD
#define OMP_PARTICLE_THRESHOLD (10)
#endif

struct elem;

struct parameters
{
  unsigned long long nturn;
  unsigned long long num_turns;
  double RingLength;
  double T0;
  double s_coord;
  double energy;
  double rest_energy;
  double mass_ratio;
  double charge;
  double invbetagamma2;
  double beam_current;
  int nbunch;
  double *bunch_spos;
  double *bunch_currents;
  struct pcg_state_setseq_64 *common_rng;
  struct pcg_state_setseq_64 *thread_rng;
  double *bdiff;
  double *fillpattern;
  int harmonic_number;
};

#endif /*ATTYPES_H*/
