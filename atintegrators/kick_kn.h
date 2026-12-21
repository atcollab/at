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

#ifdef RADIATION
#include "diff_thinkick.c"

static double B2perp(double bx, double by, double x, double xpr, double y, double ypr)
/* Calculates sqr(|B x e|), where e is a unit vector in the direction of velocity */
{
	/* components of the velocity vector:
	   ex = xpr;
	   ey = ypr;
	   ez = 1

	   sqr(|B x e|) = sqr(|B|) * sqr(|e|) - sqr(B.e)
	*/
    double v_norm2 = (1.0+ SQR(xpr) + SQR(ypr));

	return (SQR(by) + SQR(bx) + SQR(bx*ypr - by*xpr)) / v_norm2 ;
}

#define KICK(r6, A, B, max_order, length, irho, rad_const, diff_const, bdiff) \
    kick(r6, A, B, max_order, length, irho, rad_const, diff_const, invbetagamma2, bdiff)

static ForceInline void kick(double *r6, const double *A, const double *B, int max_order,
                 double L, double irho, double rad_const, double diff_const,
                 double invbetagamma2, double *bdiff)

#elif defined CURVATURE_IN_B0

#define KICK(r6, A, B, max_order, length, irho, rad_const, diff_const, bdiff) \
    kick(r6, A, B, max_order, length, irho)

static ForceInline void kick(double *r6, const double *A, const double *B, int max_order,
                 double L, double irho)
#else

#define KICK(r6, A, B, max_order, length, irho, rad_const, diff_const, bdiff) \
    kick(r6, A, B, max_order, length)

static ForceInline void kick(double *r6, const double *A, const double *B, int max_order,
                 double L)
#endif /* RADIATION */
{
/* clang-format off */
/*****************************************************************************
Calculate multipole kick in a straight element
 IMPORTANT !!!
 The reference coordinate system is straight but the field expansion may still
 contain dipole terms: A[0], B[0]

The kick is given by

           e L
theta  = - --- B
     x     p    y
            0

         e L
theta  = --- B
     y    p   x
           0

******************************************************************************/
/* clang-format on */
    double ReSum = B[max_order];
    double ImSum = A[max_order];
    double ReSumTemp;
    double x = r6[0];
    double y = r6[2];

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
    double dp1 = 1.0 + r6[4];
    double p_norm = 1.0 / dp1;

    /* calculate angles from momenta */
    double xpr = r6[1] * p_norm;
    double ypr = r6[3] * p_norm;

    #ifdef CURVATURE_IN_B0
    double B2P = B2perp(ImSum, ReSum, x, xpr, y ,ypr);
    #else
    double B2P = B2perp(ImSum, ReSum + irho, x, xpr, y ,ypr);
    #endif
    double half_length = 0.5 * L;
    double path_length = L * (1.0 + (SQR(xpr) + SQR(ypr)) / 2.0);
    double factor = path_length * (SQR(dp1) + invbetagamma2);
    double momentum_loss = rad_const * B2P * factor * (1.0 - rad_const * B2P * path_length * dp1);

    r6[1] -= half_length * ReSum;
    r6[3] += half_length * ImSum;

    #ifdef DIFFUSION
    /* Propagation of the diffusion matrix */
    if (bdiff) {
        thinkickM(r6, A, B, max_order, half_length, 0.0, bdiff);
        thinkickB(r6, ReSum, ImSum, diff_const, B2P, factor, invbetagamma2, bdiff);
        thinkickM(r6, A, B, max_order, half_length, 0.0, bdiff);
    }
    #endif /*DIFFUSION*/

    /* Momentum loss */
    double momentum_ratio = 1.0 - momentum_loss * p_norm;
    r6[4] -= momentum_loss;
    r6[1] *= momentum_ratio;
    r6[3] *= momentum_ratio;

    r6[1] -= half_length * ReSum;
    r6[3] += half_length * ImSum;
    #else
    /* Multipole kick */
    r6[1] -= L * ReSum;
    r6[3] += L * ImSum;
    #endif /* RADIATION */
}
