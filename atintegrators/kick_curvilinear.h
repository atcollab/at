#include "atelem.c"
/***********************************************************************
Multipole kick in a curved element with the field expanded in the
curvilinear frame of curvature h = irho (Maxwell equations solved with
the metric factor 1 + h x, as in elegant's CSBEND):

    By = sum_j Y_j(x) y^j,  Bx = sum_j X_j(x) y^j,
    Y_0 = sum_n PolynomB[n] x^n,  X_0 = sum_n PolynomA[n] x^n,
    (j+1) X_{j+1} = dY_j/dx,
    (j+1) Y_{j+1} = -(dX_j/dx + h X_j / (1 + h x)),

truncated at total order max(n_max + 2, 4), at most CURVILINEAR_MAX_ORDER.
The reference curvature field is not included in PolynomB[0].
Without PolynomA, By is even and Bx odd in y: the expansion order is stored
negative when PolynomA is nonzero and only the nonzero rows are summed otherwise.

First ported to AT by Ihar Lobach.

Portions of the algorithm and formulas are based on Elegant source code:
  https://github.com/rtsoliday/elegant

Elegant is copyright (c) 2002 University of Chicago. See
doc/licenseFiles/ElegantLicense.txt for the Elegant license terms.
*************************************************************************/

#ifdef DIFFUSION
#error "kick_curvilinear does not compute the diffusion matrix"
#endif

#define CURVILINEAR
#define CURVILINEAR_MAX_ORDER 12
#define CURVILINEAR_STRIDE (CURVILINEAR_MAX_ORDER + 1)
#define CURVILINEAR_SIZE (CURVILINEAR_STRIDE * CURVILINEAR_STRIDE)

#define KICK_A field_x
#define KICK_B field_y
#define KICK_ORDER expansion_order

static void curvilinear_field(double *field_x, double *field_y, int *expansion_order, double irho,
                              const double *A, const double *B, int max_order)
/* Coefficients [j*CURVILINEAR_STRIDE + i] of x^i y^j of the curvilinear Bx and By */
{
    int top_order = 0;
    int skew = 0;
    for (int n = 0; n <= max_order; n++) {
        if ((A[n] != 0.0) || (B[n] != 0.0)) top_order = n;
        if (A[n] != 0.0) skew = 1;
    }
    int order = (top_order + 2 < 4) ? 4 : top_order + 2;
    if (order > CURVILINEAR_MAX_ORDER) order = CURVILINEAR_MAX_ORDER;

    for (int k = 0; k < CURVILINEAR_SIZE; k++) field_x[k] = field_y[k] = 0.0;
    for (int n = 0; (n <= max_order) && (n <= order); n++) {
        field_x[n] = A[n];
        field_y[n] = B[n];
    }
    for (int j = 0; j < order; j++) {
        const double *x_j = field_x + j*CURVILINEAR_STRIDE;
        const double *y_j = field_y + j*CURVILINEAR_STRIDE;
        double *x_next = field_x + (j+1)*CURVILINEAR_STRIDE;
        double *y_next = field_y + (j+1)*CURVILINEAR_STRIDE;
        for (int i = 0; i < order - j; i++) {
            double curvature_term = 0.0;
            double h_power = irho;
            for (int k = 0; k <= i; k++) {
                curvature_term += h_power * x_j[i-k];
                h_power *= -irho;
            }
            x_next[i] = (i+1) * y_j[i+1] / (j+1);
            y_next[i] = -((i+1) * x_j[i+1] + curvature_term) / (j+1);
        }
    }
    *expansion_order = skew ? -order : order;
}

static ForceInline double curvilinear_sum(const double *field, int order, int first_row, double x, double y2)
/* Sum over the rows j = first_row, first_row + 2, ... of the field polynomial, in powers of y^2 */
{
    double sum = 0.0;
    for (int j = order - ((order - first_row) & 1); j >= first_row; j -= 2) {
        const double *f_j = field + j*CURVILINEAR_STRIDE;
        double sum_x = 0.0;
        for (int i = order - j; i >= 0; i--)
            sum_x = sum_x*x + f_j[i];
        sum = sum*y2 + sum_x;
    }
    return sum;
}

#ifdef RADIATION

static double B2perp(double bx, double by, double irho, double x, double xpr, double y, double ypr)
/* Calculates sqr(|B x e|), where e is a unit vector in the direction of velocity */
{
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
    double x = r6[0];
    double y = r6[2];
    double y2 = y*y;
    int order = abs(max_order);
    double by = curvilinear_sum(B, order, 0, x, y2);
    double bx = y * curvilinear_sum(A, order, 1, x, y2);
    if (max_order < 0) {
        by += y * curvilinear_sum(B, order, 1, x, y2);
        bx += curvilinear_sum(A, order, 0, x, y2);
    }
    double metric = 1.0 + x*irho;

    #ifdef RADIATION
    double dp1 = 1.0 + r6[4];
    double p_norm = 1.0 / dp1;
    double xpr = r6[1] * p_norm;
    double ypr = r6[3] * p_norm;
    double B2P = B2perp(bx, by + irho, irho, x, xpr, y, ypr);
    double factor = L * metric / sqrt(1.0 - xpr*xpr - ypr*ypr) * (SQR(dp1) + invbetagamma2);

    r6[4] -= rad_const * B2P * factor;

    dp1 = 1.0 + r6[4];
    r6[1] = xpr * dp1;
    r6[3] = ypr * dp1;
    #endif /* RADIATION */

    r6[1] -= L * metric * by;
    r6[3] += L * metric * bx;
}
