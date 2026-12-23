#include "atelem.c"
/***********************************************************************
Expansion of the magnetic field in AT:

                      max_order
                      ----
                      \                       n
 (B + iB  )/ B rho  =  >   (iA  + B ) (x + iy)
   y    x             /       n    n
                      ----
                      n=0

 A,B: i=0 ... max_order
 [0] - dipole, [1] - quadrupole, [2] - sextupole ...
 units for A,B[i] = 1/[m]^(i+1)
*************************************************************************/

#ifdef DIFFUSION
#error "kick_E2 does not compute the diffusion matrix"
#endif

#ifdef RADIATION
#define SQR(X) ((X)*(X))

static double B2perp(double bx, double by, double irho, double x, double xpr, double y, double ypr)
/* Calculates sqr(|B x e|), where e is a unit vector in the direction of velocity */
{
    double xh1 = SQR(1.0 + x*irho);
    double v_norm2 = (xh1 + SQR(xpr) + SQR(ypr));

	/* components of the velocity vector:
	   ex = xpr;
	   ey = ypr;
	   ez = (1+x*irho);

	   sqr(|B x e|) = sqr(|B|) * sqr(|e|) - sqr(B.e)
	*/

    return((xh1*SQR(by) + xh1*SQR(bx) + SQR(bx*ypr - by*xpr)) / v_norm2) ;
}

#define KICK(r6, A, B, max_order, length, irho, rad_const, diff_const, bdiff) \
    kick(r6, A, B, max_order, length, irho, rad_const, diff_const, invbetagamma2, bdiff)

static ForceInline void kick(double *r6, const double *A, const double *B, int max_order,
                 double L, double irho, double rad_const, double diff_const,
                 double invbetagamma2, double *bdiff)
#else

#define KICK(r6, A, B, max_order, length, irho, rad_const, diff_const, bdiff) \
    kick(r6, A, B, max_order, length, irho)

static ForceInline void kick(double *r6, const double *A, const double *B, int max_order,
                 double L, double irho)
#endif /* RADIATION */
{
/* clang-format off */
/*****************************************************************************
(1) PolynomA is neglected.
(2) The vector potential is expanded up to 4th order of x and y.
(3) Coefficients in PolynomB higher than 4th order is treated as if they are on straight geometry.
(4) The Hamiltonian is H2 = - h x delta - (1+h x)As/Brho-B0 x/Brho
*/
/* clang-format on */
    double ReSum = B[max_order];
    double ImSum = A[max_order];
    double ReSumTemp;
    double x = r6[0];
    double y = r6[2];

    double K1 = (max_order >= 1) ? B[1] : 0.0;
    double K2 = (max_order >= 2) ? B[2] : 0.0;

    /* recursively calculate the local transverse magnetic field */
    for (int i = max_order - 1; i >= 0; i--) {
        ReSumTemp = ReSum*x - ImSum*y + B[i];
        ImSum = ImSum*x + ReSum*y + A[i];
        ReSum = ReSumTemp;
    }
    #ifdef CURVATURE_IN_B0
    ReSum += irho;
    #endif

    #ifdef RADIATION
    /* see Iselin Part. Accel. 1985  */
    ImSum += irho*(K1*irho-K2)*y*y*y/6.0;
    ReSum += -K1*irho*y*y/2.0 + irho*(K1*irho-K2)*x*y*y/2.0;

    double half_length = 0.5 * L;
    double transverse_kick_x = ReSum + irho*(irho*x + K1*(x*x-0.5*y*y) + K2*(x*x*x-4.0/3.0*x*y*y));
    double transverse_kick_y = ImSum + irho*(K1*x*y + 4.0/3.0*K2*x*x*y + (irho/6.0*K1-K2/3.0)*y*y*y);

    double dp1 = 1.0 + r6[4];
    double p_norm = 1.0 / dp1;

    /* calculate angles from momenta */
    double xpr = r6[1] * p_norm;
    double ypr = r6[3] * p_norm;

    #ifdef CURVATURE_IN_B0
    double B2P = B2perp(ImSum, ReSum, irho, x, xpr, y ,ypr);
    #else
    double B2P = B2perp(ImSum, ReSum + irho, irho, x, xpr, y ,ypr);
    #endif
    double path_length = L * (1.0 + x*irho + (SQR(xpr) + SQR(ypr)) / 2.0);
    double factor = path_length * (SQR(dp1) + invbetagamma2);
    double momentum_loss = rad_const * B2P * factor * (1.0 - rad_const * B2P * path_length * dp1);

    r6[1] -= half_length * (transverse_kick_x - irho*r6[4]);
    r6[3] += half_length * transverse_kick_y;

    /* Momentum loss */
    double momentum_ratio = 1.0 - momentum_loss * p_norm;
    r6[4] -= momentum_loss;
    r6[1] *= momentum_ratio;
    r6[3] *= momentum_ratio;

    r6[1] -= half_length * (transverse_kick_x - irho*r6[4]);
    r6[3] += half_length * transverse_kick_y;
    #else
    /* Multipole kick */
    r6[1] -= L * (ReSum - irho*r6[4] + irho*(irho*x + K1*(x*x-0.5*y*y) + K2*(x*x*x-4.0/3.0*x*y*y)));
    r6[3] += L * (ImSum + irho*(K1*x*y + 4.0/3.0*K2*x*x*y + (irho/6.0*K1-K2/3.0)*y*y*y)) ;
    #endif /* RADIATION */
    r6[5] += L * irho*x; /* pathlength */
}
