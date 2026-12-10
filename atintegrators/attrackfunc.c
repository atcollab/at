#include <math.h>
#include "atelem.c"
#include "atvelocity.h"
#include "drift_expanded.h"

static void rf_kick(double *r6, double norm_voltage, double frequency, double time_lag,
                    double phase_lag, double turn_delay, double invbetagamma2, double betarel0)
/*  Exact energy gain: with E/P0c = sqrt((1+dp)^2 + invbetagamma2), the energy gain
    normalised to P0c is norm_voltage/betarel0. ct = betarel*c*dt is rescaled to keep the time
    continuous, and p_out-p_in is computed without cancellation. For invbetagamma2 = 0
    this reduces to the ultra-relativistic kick.
*/
{
    double p_in = 1.0 + r6[4];
    double energy_in = sqrt(p_in*p_in + invbetagamma2);
    double betarel_in = p_in/energy_in;
    double arrival_time = (r6[5]/betarel_in - time_lag/betarel0)/C0;
    double energy_gain = norm_voltage/betarel0*sin(TWOPI*frequency*(arrival_time + turn_delay) - phase_lag);
    double energy_out = energy_in + energy_gain;
    double p_out = sqrt(energy_out*energy_out - invbetagamma2);
    double betarel_out = p_out/energy_out;
    r6[4] += energy_gain*((energy_out + energy_in)/(p_out + p_in));
    r6[5] *= betarel_out/betarel_in;
}

void trackRFCavity(double *r_in, double le, double nv, double freq, double h, double lag, double philag,
                  int nturn, double T0, double invbetagamma2, int num_particles)
/* le - physical length
   nv - charge times peak voltage (V) normalized to the design enegy (eV)
   invbetagamma2 - 1/(betarel0*gamma0)^2 of the reference particle, 0 for ultra-relativistic tracking
   r is a 6-by-N matrix of initial conditions reshaped into
   1-d array of 6*N elements
*/
{
    double turn_delay = -(h/freq-T0)*nturn;
    double betarel0 = 1.0/sqrt(1.0 + invbetagamma2);

    /* If nv is 0 and length is 0, then skip this whole loop (good for passive rf cavities
        anyway if there is a cavity length, we have to loop through the particles
    */

    if (le == 0) {
        if (nv != 0) {
            for (int c = 0; c<num_particles; c++) {
                double *r6 = r_in+c*6;
                if(!atIsNaN(r6[0]))
                    rf_kick(r6, nv, freq, lag, philag, turn_delay, invbetagamma2, betarel0);
            }
        }
    }
    else {
        double halflength = le/2;
        for (int c = 0;c<num_particles;c++) {
            double *r6 = r_in+c*6;
            if(!atIsNaN(r6[0]))  {
                /* Propagate through a drift equal to half cavity length */
                DRIFT(r6, halflength, 0.0, NULL);
                /* Longitudinal momentum kick */
                if(nv!=0.0)
                    rf_kick(r6, nv, freq, lag, philag, turn_delay, invbetagamma2, betarel0);
                /* Propagate through a drift equal to half cavity length */
                DRIFT(r6, halflength, 0.0, NULL);
            }
        }
    }
}
