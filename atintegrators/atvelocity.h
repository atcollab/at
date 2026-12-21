#ifndef ATVELOCITY_H
#define ATVELOCITY_H

#include <math.h>

/*  Non-relativistic tracking

    The 6th coordinate is ct = betarel*c*dt, canonically conjugate to dp = dP/P0,
    where betarel is the velocity of the particle. It reduces to the path
    lengthening for ultra-relativistic particles.

    Integrators compute only the geometric path lengthening. In an element of
    length L where dp is constant, the time of flight adds L*(1 - betarel/betarel0).
    It is applied by the tracking loop in two halves, at the entrance and at
    the exit of each element, which is exact for drift-kick-drift cavities.

    The velocity enters through invbetagamma2 = 1/(betarel0*gamma0)^2, which is 0 for
    ultra-relativistic particles (rest_energy = 0). Then
    betarel0 = 1/sqrt(1+invbetagamma2) and E/P0c = sqrt((1+dp)^2 + invbetagamma2).
*/

static double atInvBetaGamma2(double energy, double rest_energy)
/*  1/(betarel0*gamma0)^2 = m^2/((E-m)(E+m)), 0 for ultra-relativistic particles
    even if the energy is not defined
*/
{
    if (rest_energy == 0.0) return 0.0;
    return rest_energy*rest_energy/((energy - rest_energy)*(energy + rest_energy));
}

static double atBeta(double energy, double rest_energy)
/*  Reference velocity betarel0, 1 for ultra-relativistic particles */
{
    return 1.0/sqrt(1.0 + atInvBetaGamma2(energy, rest_energy));
}

static double atDeltaFromEnergyGain(double energy_gain, double energy, double rest_energy)
/*  Change of dp = dP/P0 for an energy gain [eV]: energy_gain/(betarel0^2*energy) */
{
    return energy_gain*(1.0 + atInvBetaGamma2(energy, rest_energy))/energy;
}

static void atVelocityShift(double *r_in, int num_particles, double halflength, double invbetagamma2)
/*  Add halflength*(1 - betarel/betarel0) to ct, computed as
    -invbetagamma2*dp*(2+dp)/(energy*(energy+(1+dp)/betarel0))
    with energy = sqrt((1+dp)^2 + invbetagamma2) to avoid cancellation
*/
{
    int c;
    double inv_betarel0 = sqrt(1.0 + invbetagamma2);
    if ((invbetagamma2 == 0.0) || (halflength == 0.0)) return;
    #pragma omp parallel for if (num_particles > OMP_PARTICLE_THRESHOLD*10) default(none) \
    shared(r_in,num_particles,halflength,invbetagamma2,inv_betarel0) private(c)
    for (c = 0; c < num_particles; c++) {
        double *r6 = r_in+c*6;
        double momentum = 1.0 + r6[4];
        double energy = sqrt(momentum*momentum + invbetagamma2);
        r6[5] -= halflength*invbetagamma2*r6[4]*(1.0 + momentum)/(energy*(energy + momentum*inv_betarel0));
    }
}

#endif /*ATVELOCITY_H*/
