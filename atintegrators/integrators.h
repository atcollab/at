#ifdef QUANTUM
#include "quantum_diffusion.h"
#endif /*QUANTUM*/

#include <stddef.h>
#include <string.h>

#define YD1 3.922568052387799819591407413100e-01
#define YD2 5.100434119184584780271052295575e-01
#define YD3 -4.710533854097565531482416645304e-01
#define YD4 6.875316825251809316199569366290e-02

#define YK1 7.845136104775599639182814826199e-01
#define YK2 2.355732133593569921359289764951e-01
#define YK3 -1.177679984178870098432412305556e+00
#define YK4 1.315186320683906284756403692882e+00

#ifndef DRIFT
#define DRIFT drift
#endif

#ifndef KICK
#define KICK kick
#endif

#ifndef INTEGRATOR
#define INTEGRATOR integrator
#endif

#ifndef PARTICLE_BLOCK
#define PARTICLE_BLOCK 64
#endif

#if defined(_MSC_VER)
#define AT_RESTRICT __restrict
#else
#define AT_RESTRICT restrict
#endif

/* Alignment of particle blocks: 64 bytes = one AVX-512 register = one cache line */
#define AT_BLOCK_ALIGN 64

#if defined(_MSC_VER)
#define AT_ALIGNED __declspec(align(AT_BLOCK_ALIGN))
#define AT_ASSUME_ALIGNED(p) (p)
#else
#define AT_ALIGNED __attribute__((aligned(AT_BLOCK_ALIGN)))
#define AT_ASSUME_ALIGNED(p) __builtin_assume_aligned((p), AT_BLOCK_ALIGN)
#endif

/* Declare a dummy array and check for required memory alignment at compile time */
typedef char at_check_particle_block[((PARTICLE_BLOCK * sizeof(double)) % AT_BLOCK_ALIGN == 0) ? 1 : -1];

#if defined(INTEGRATOR_4)
#define KICKS_PER_STEP 3
#elif defined(INTEGRATOR_6)
#define KICKS_PER_STEP 7
#endif

struct at_steps {
    double drift[KICKS_PER_STEP + 1];
    double kick[KICKS_PER_STEP];
};

static struct at_steps integrator_steps(double sl)
{
#if defined(INTEGRATOR_4)
    struct at_steps st = {{DRIFT1*sl, DRIFT2*sl, DRIFT2*sl, DRIFT1*sl},
                          {KICK1*sl, KICK2*sl, KICK1*sl}};
#else
    struct at_steps st = {{YD1*sl, YD2*sl, YD3*sl, YD4*sl, YD4*sl, YD3*sl, YD2*sl, YD1*sl},
                          {YK1*sl, YK2*sl, YK3*sl, YK4*sl, YK3*sl, YK2*sl, YK1*sl}};
#endif
    return st;
}

static ForceInline void load_particle(double *r6, const double *AT_RESTRICT rt, ptrdiff_t c)
{
    for (ptrdiff_t k = 0; k < 6; k++) r6[k] = rt[k*PARTICLE_BLOCK + c];
}

static ForceInline void store_particle(double *AT_RESTRICT rt, ptrdiff_t c, const double *r6)
{
    for (ptrdiff_t k = 0; k < 6; k++) rt[k*PARTICLE_BLOCK + c] = r6[k];
}

static ForceInline void slice_particle(double *r6, const struct at_steps *st, const double *A, const double *B,
    int max_order, double irho, double rad_const, double diff_const, double invbetagamma2, double *bdiff)
{
    DRIFT(r6, st->drift[0], irho, bdiff);
    KICK(r6, A, B, max_order, st->kick[0], irho, rad_const, diff_const, invbetagamma2, bdiff);
    DRIFT(r6, st->drift[1], irho, bdiff);
    KICK(r6, A, B, max_order, st->kick[1], irho, rad_const, diff_const, invbetagamma2, bdiff);
    DRIFT(r6, st->drift[2], irho, bdiff);
    KICK(r6, A, B, max_order, st->kick[2], irho, rad_const, diff_const, invbetagamma2, bdiff);
#if defined(INTEGRATOR_6)
    DRIFT(r6, st->drift[3], irho, bdiff);
    KICK(r6, A, B, max_order, st->kick[3], irho, rad_const, diff_const, invbetagamma2, bdiff);
    DRIFT(r6, st->drift[4], irho, bdiff);
    KICK(r6, A, B, max_order, st->kick[4], irho, rad_const, diff_const, invbetagamma2, bdiff);
    DRIFT(r6, st->drift[5], irho, bdiff);
    KICK(r6, A, B, max_order, st->kick[5], irho, rad_const, diff_const, invbetagamma2, bdiff);
    DRIFT(r6, st->drift[6], irho, bdiff);
    KICK(r6, A, B, max_order, st->kick[6], irho, rad_const, diff_const, invbetagamma2, bdiff);
#endif
    DRIFT(r6, st->drift[KICKS_PER_STEP], irho, bdiff);
}

static void drift_block(double *AT_RESTRICT rt, ptrdiff_t nb, double L, double irho)
{
    rt = AT_ASSUME_ALIGNED(rt);
    for (ptrdiff_t c = 0; c < nb; c++) {
        double r6[6];
        load_particle(r6, rt, c);
        DRIFT(r6, L, irho, NULL);
        store_particle(rt, c, r6);
    }
}

static ForceInline void kick_block(double *AT_RESTRICT rt, ptrdiff_t nb, const double *AT_RESTRICT A,
    const double *AT_RESTRICT B, int max_order, double L, double irho, double rad_const, double diff_const,
    double invbetagamma2)
{
    for (ptrdiff_t c = 0; c < nb; c++) {
        double r6[6];
        load_particle(r6, rt, c);
        KICK(r6, A, B, max_order, L, irho, rad_const, diff_const, invbetagamma2, NULL);
        store_particle(rt, c, r6);
    }
}

static void kick_block_dispatch(double *AT_RESTRICT rt, ptrdiff_t nb, const double *AT_RESTRICT A,
    const double *AT_RESTRICT B, int max_order, double L, double irho, double rad_const, double diff_const,
    double invbetagamma2)
{
    rt = AT_ASSUME_ALIGNED(rt);
    switch (max_order) {
    case 0: kick_block(rt, nb, A, B, 0, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 1: kick_block(rt, nb, A, B, 1, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 2: kick_block(rt, nb, A, B, 2, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 3: kick_block(rt, nb, A, B, 3, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 4: kick_block(rt, nb, A, B, 4, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 5: kick_block(rt, nb, A, B, 5, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 6: kick_block(rt, nb, A, B, 6, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 7: kick_block(rt, nb, A, B, 7, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 8: kick_block(rt, nb, A, B, 8, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 9: kick_block(rt, nb, A, B, 9, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 10: kick_block(rt, nb, A, B, 10, L, irho, rad_const, diff_const, invbetagamma2); break;
    case 11: kick_block(rt, nb, A, B, 11, L, irho, rad_const, diff_const, invbetagamma2); break;
    default: kick_block(rt, nb, A, B, max_order, L, irho, rad_const, diff_const, invbetagamma2);
    }
}

static void slice_block(double *AT_RESTRICT rt, ptrdiff_t nb, const struct at_steps *st, const double *A,
    const double *B, int max_order, double irho, double rad_const, double diff_const, double invbetagamma2)
{
    for (int i = 0; i < KICKS_PER_STEP; i++) {
        drift_block(rt, nb, st->drift[i], irho);
        kick_block_dispatch(rt, nb, A, B, max_order, st->kick[i], irho, rad_const, diff_const, invbetagamma2);
    }
    drift_block(rt, nb, st->drift[KICKS_PER_STEP], irho);
}

#ifdef QUANTUM

#define integrator_particle(rt, nb, num_int_steps, st, irho, A, B, max_order, rad_const, diff_const, invbetagamma2, bdiff) \
    for (ptrdiff_t ib = 0; ib < nb; ib++) { \
        double r6[6]; \
        load_particle(r6, rt, ib); \
        for (int m = 0; m < num_int_steps; m++) { \
            double r_start[6]; \
            memcpy(r_start, r6, sizeof r_start); \
            slice_particle(r6, st, A, B, max_order, irho, rad_const, diff_const, invbetagamma2, bdiff); \
            photon_emission(r_start, r6, SL, irho, betagamma0, invbetagamma2, mass_ratio, charge2, rng); \
        } \
        store_particle(rt, ib, r6); \
    }

#define integrator_block(rt, nb, num_int_steps, st, irho, A, B, max_order, rad_const, diff_const, invbetagamma2) \
    for (int m = 0; m < num_int_steps; m++) { \
        double r0[6*PARTICLE_BLOCK]; \
        memcpy(r0, rt, sizeof r0); \
        slice_block(rt, nb, st, A, B, max_order, irho, rad_const, diff_const, invbetagamma2); \
        for (ptrdiff_t ib = 0; ib < nb; ib++) { \
            double r_start[6], r6[6]; \
            load_particle(r_start, r0, ib); \
            load_particle(r6, rt, ib); \
            photon_emission(r_start, r6, SL, irho, betagamma0, invbetagamma2, mass_ratio, charge2, rng); \
            store_particle(rt, ib, r6); \
        } \
    }

#else

static void integrate_particle(double *AT_RESTRICT rt, ptrdiff_t c, int num_int_steps, const struct at_steps *st,
    const double *A, const double *B, int max_order, double irho, double rad_const, double diff_const,
    double invbetagamma2, double *bdiff)
{
    double r6[6];
    load_particle(r6, rt, c);
    for (int m = 0; m < num_int_steps; m++)
        slice_particle(r6, st, A, B, max_order, irho, rad_const, diff_const, invbetagamma2, bdiff);
    store_particle(rt, c, r6);
}

#define integrator_particle(rt, nb, num_int_steps, st, irho, A, B, max_order, rad_const, diff_const, invbetagamma2, bdiff) \
    for (ptrdiff_t ib = 0; ib < nb; ib++) \
        integrate_particle(rt, ib, num_int_steps, st, A, B, max_order, irho, rad_const, diff_const, invbetagamma2, bdiff);

#define integrator_block(rt, nb, num_int_steps, st, irho, A, B, max_order, rad_const, diff_const, invbetagamma2) \
    for (int m = 0; m < num_int_steps; m++) \
        slice_block(rt, nb, st, A, B, max_order, irho, rad_const, diff_const, invbetagamma2);

#endif /*QUANTUM*/

#define integrator(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const, invbetagamma2, bdiff) \
    { \
        const struct at_steps steps_ = integrator_steps(slength); \
        if ((nb == 1) || bdiff) { \
            integrator_particle(rt, nb, num_int_steps, &steps_, irho, A, B, max_order, rad_const, diff_const, invbetagamma2, bdiff) \
        } \
        else { \
            integrator_block(rt, nb, num_int_steps, &steps_, irho, A, B, max_order, rad_const, diff_const, invbetagamma2) \
        } \
    }
