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
#error "kick_k1h_kn does not compute the diffusion matrix"
#endif

#ifdef RADIATION

static double B2perp(double bx, double by, double irho, double x, double xpr, double y, double ypr)
/* Calculates sqr(|B x e|), where e is a unit vector in the direction of velocity */
{
    /* components of the velocity vector
       ex = xpr;
       ey = ypr;
       ez = (1 + x*irho) * sqrt(1 - xpr^2 - ypr^2);

	   sqr(|B x e|) = sqr(|B|) * sqr(|e|) - sqr(B.e)
    */
    double nrm = SQR(1.0 + x*irho);
    double v_norm2 = nrm + SQR(xpr)*(1.0-nrm) + SQR(ypr)*(1.0-nrm);

    return SQR(bx) + SQR(by) - SQR(bx*xpr + by*ypr) / v_norm2;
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
Calculate multipole kick in a curved element (bending magnet)
The reference coordinate system  has the curvature given by the inverse
(design) radius irho.
IMPORTANT !!!
The magnetic field Bo that provides this curvature MUST NOT be included in the dipole term
PolynomB[1](MATLAB notation)(C: B[0] in this function) of the By field expansion

The kick is given by
                            2   2
           e L       L K1 (x - y /2)
theta  = - --- B  + -----------------,
     x     p    y          rho
            0

         e L       L K1 x y
theta  = --- B  + ----------
     y    p   x      rho
           0

******************************************************************************/
/* clang-format on */
    double ReSum = B[max_order];
    double ImSum = A[max_order];
    double ReSumTemp;
    double x = r6[0];
    double y = r6[2];
    double B1 = (max_order >= 1) ? B[1] : 0.0;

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
    double B2P = B2perp(ImSum, ReSum, irho, x, xpr, y ,ypr);
    #else
    double B2P = B2perp(ImSum, ReSum + irho, irho, x, xpr, y ,ypr);
    #endif
    double path_length = L * (1.0 + x*irho) / sqrt(1.0 - xpr*xpr - ypr*ypr);
    double factor = path_length * (SQR(dp1) + invbetagamma2);
    double momentum_loss = rad_const * B2P * factor * (1.0 - rad_const * B2P * path_length * dp1);
    double half_length = 0.5 * L;
    double transverse_kick_x = ReSum + irho*(B[0]*x + B1*(x*x-0.5*y*y));
    double transverse_kick_y = ImSum + irho*B1*x*y;

    r6[1] -= half_length * transverse_kick_x;
    r6[3] += half_length * transverse_kick_y;

    /* Momentum loss */
    double momentum_ratio = 1.0 - momentum_loss * p_norm;
    r6[4] -= momentum_loss;
    r6[1] *= momentum_ratio;
    r6[3] *= momentum_ratio;

    r6[1] -= half_length * transverse_kick_x;
    r6[3] += half_length * transverse_kick_y;
    #else
    /* Multipole kick */
    r6[1] -= L * (ReSum + irho*(B[0]*x + B1*(x*x-0.5*y*y)));
    r6[3] += L * (ImSum + irho*B1*x*y);
    #endif /* RADIATION */
}
