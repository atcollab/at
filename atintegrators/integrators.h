#ifdef QUANTUM
#include "quantum_diffusion.h"
#endif /*QUANTUM*/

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

/* INTEGRATOR_PREFIX and INTEGRATOR_SUFFIX are executed for each particle before
   and after each slice. In the block integrator, the prefix sees a constant copy
   of the coordinates at the beginning of the slice and must not modify them, the
   suffix may modify the coordinates. A custom INTEGRATOR macro must have the
   signature of integrator(rt, nb, ...) defined below. */
#ifndef INTEGRATOR_PREFIX
#define INTEGRATOR_PREFIX
#endif

#ifndef INTEGRATOR_SUFFIX
#define INTEGRATOR_SUFFIX
#endif

#ifndef INTEGRATOR
#define INTEGRATOR integrator
#endif

#ifndef PARTICLE_BLOCK
#define PARTICLE_BLOCK 64
#endif

/* Inside the integrator, the coordinates of a block of particles are stored
   transposed (structure of arrays): coordinate k of particle c is
   rt[k*PARTICLE_BLOCK + c]. Each particle is copied into a local r6[6] array
   so that the DRIFT and KICK kernels are unchanged. Once inlined, r6 is kept
   in registers and the loop over particles accesses contiguous memory, which
   allows its vectorisation. */

/* Explicitly unrolled, so that r6 is kept in registers even at -O2 */
#define LOAD_PARTICLE(rt, c) \
    double r6[6]; \
    r6[0] = (rt)[c]; \
    r6[1] = ((rt) + PARTICLE_BLOCK)[c]; \
    r6[2] = ((rt) + 2*PARTICLE_BLOCK)[c]; \
    r6[3] = ((rt) + 3*PARTICLE_BLOCK)[c]; \
    r6[4] = ((rt) + 4*PARTICLE_BLOCK)[c]; \
    r6[5] = ((rt) + 5*PARTICLE_BLOCK)[c];

#define STORE_PARTICLE(rt, c) \
    (rt)[c] = r6[0]; \
    ((rt) + PARTICLE_BLOCK)[c] = r6[1]; \
    ((rt) + 2*PARTICLE_BLOCK)[c] = r6[2]; \
    ((rt) + 3*PARTICLE_BLOCK)[c] = r6[3]; \
    ((rt) + 4*PARTICLE_BLOCK)[c] = r6[4]; \
    ((rt) + 5*PARTICLE_BLOCK)[c] = r6[5];

/* The block contains only alive particles: no test needed */
#define PARTICLE_LOOP(rt, nb, ...) \
    for (int c = 0; c < nb; c++) { \
        LOAD_PARTICLE(rt, c) \
        __VA_ARGS__; \
        STORE_PARTICLE(rt, c) \
    }

#define SINGLE_PARTICLE(rt, nb, ...) __VA_ARGS__

#define KICK_PARTICLE(rt, nb, A, B, max_order, L, irho, rad_const, diff_const, bdiff) \
    KICK(r6, A, B, max_order, L, irho, rad_const, diff_const, bdiff)

#ifdef RADIATION
#define KICK_BLOCK(rt, nb, A, B, max_order, L, irho, rad_const, diff_const, bdiff) \
    kick_fn(rt, nb, A, B, max_order, L, irho, rad_const, diff_const)
#else
#define KICK_BLOCK(rt, nb, A, B, max_order, L, irho, rad_const, diff_const, bdiff) \
    kick_fn(rt, nb, A, B, max_order, L, irho, 0.0, 0.0)
#endif

#if defined(_MSC_VER)
#define AT_RESTRICT __restrict
#else
#define AT_RESTRICT restrict
#endif

#define DEFINE_KICK_BLOCK(name, order) \
static void name(double *AT_RESTRICT rt, int nb, const double *AT_RESTRICT A, const double *AT_RESTRICT B, \
    int max_order, double L, double irho, double rad_const, double diff_const) \
{ \
    PARTICLE_LOOP(rt, nb, KICK(r6, A, B, order, L, irho, rad_const, diff_const, NULL)) \
}

DEFINE_KICK_BLOCK(kick_block_0, 0)
DEFINE_KICK_BLOCK(kick_block_1, 1)
DEFINE_KICK_BLOCK(kick_block_2, 2)
DEFINE_KICK_BLOCK(kick_block_3, 3)
DEFINE_KICK_BLOCK(kick_block_4, 4)
DEFINE_KICK_BLOCK(kick_block_5, 5)
DEFINE_KICK_BLOCK(kick_block_6, 6)
DEFINE_KICK_BLOCK(kick_block_7, 7)
DEFINE_KICK_BLOCK(kick_block_8, 8)
DEFINE_KICK_BLOCK(kick_block_9, 9)
DEFINE_KICK_BLOCK(kick_block_10, 10)
DEFINE_KICK_BLOCK(kick_block_11, 11)
DEFINE_KICK_BLOCK(kick_block_n, max_order)

typedef void (*kick_block_fn)(double *, int, const double *, const double *, int, double, double, double, double);

#if defined(INTEGRATOR_4)

#define KICKS_PER_STEP 3

#define INTEGRATOR_STEPS(sl) \
    double ID1 = DRIFT1 * sl; \
    double ID2 = DRIFT2 * sl; \
    double IK1 = KICK1 * sl; \
    double IK2 = KICK2 * sl;

#define integrator_slice(STEP, KSTEP, rt, nb, irho, A, B, max_order, rad_const, diff_const, bdiff) \
        STEP(rt, nb, DRIFT(r6, ID1, irho, bdiff)); \
        KSTEP(rt, nb, A, B, max_order, IK1, irho, rad_const, diff_const, bdiff); \
        STEP(rt, nb, DRIFT(r6, ID2, irho, bdiff)); \
        KSTEP(rt, nb, A, B, max_order, IK2, irho, rad_const, diff_const, bdiff); \
        STEP(rt, nb, DRIFT(r6, ID2, irho, bdiff)); \
        KSTEP(rt, nb, A, B, max_order, IK1, irho, rad_const, diff_const, bdiff); \
        STEP(rt, nb, DRIFT(r6, ID1, irho, bdiff));

#elif defined(INTEGRATOR_6)

#define KICKS_PER_STEP 7

#define INTEGRATOR_STEPS(sl) \
    double ID1 = YD1 * sl; \
    double ID2 = YD2 * sl; \
    double ID3 = YD3 * sl; \
    double ID4 = YD4 * sl; \
    double IK1 = YK1 * sl; \
    double IK2 = YK2 * sl; \
    double IK3 = YK3 * sl; \
    double IK4 = YK4 * sl;

#define integrator_slice(STEP, KSTEP, rt, nb, irho, A, B, max_order, rad_const, diff_const, bdiff) \
        STEP(rt, nb, DRIFT(r6, ID1, irho, bdiff)); \
        KSTEP(rt, nb, A, B, max_order, IK1, irho, rad_const, diff_const, bdiff); \
        STEP(rt, nb, DRIFT(r6, ID2, irho, bdiff)); \
        KSTEP(rt, nb, A, B, max_order, IK2, irho, rad_const, diff_const, bdiff); \
        STEP(rt, nb, DRIFT(r6, ID3, irho, bdiff)); \
        KSTEP(rt, nb, A, B, max_order, IK3, irho, rad_const, diff_const, bdiff); \
        STEP(rt, nb, DRIFT(r6, ID4, irho, bdiff)); \
        KSTEP(rt, nb, A, B, max_order, IK4, irho, rad_const, diff_const, bdiff); \
        STEP(rt, nb, DRIFT(r6, ID4, irho, bdiff)); \
        KSTEP(rt, nb, A, B, max_order, IK3, irho, rad_const, diff_const, bdiff); \
        STEP(rt, nb, DRIFT(r6, ID3, irho, bdiff)); \
        KSTEP(rt, nb, A, B, max_order, IK2, irho, rad_const, diff_const, bdiff); \
        STEP(rt, nb, DRIFT(r6, ID2, irho, bdiff)); \
        KSTEP(rt, nb, A, B, max_order, IK1, irho, rad_const, diff_const, bdiff); \
        STEP(rt, nb, DRIFT(r6, ID1, irho, bdiff));

#endif /*INTEGRATOR_4*/

/* Particle by particle. The block contains only alive particles, so that
   lost ones do not contaminate the diffusion matrix nor consume random numbers */
#define integrator_particle(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const, bdiff) \
    for (int c = 0; c < nb; c++) { \
        LOAD_PARTICLE(rt, c) \
        for (int m = 0; m < num_int_steps; m++) { /* Loop over slices */ \
            INTEGRATOR_PREFIX; \
            integrator_slice(SINGLE_PARTICLE, KICK_PARTICLE, rt, nb, irho, A, B, max_order, rad_const, diff_const, bdiff) \
            INTEGRATOR_SUFFIX; \
        } \
        STORE_PARTICLE(rt, c) \
    }

/* Slice by slice on a block of particles: no diffusion matrix */
#define integrator_block_n(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const) \
    for (int m = 0; m < num_int_steps; m++) { /* Loop over slices */ \
        double r0[6*PARTICLE_BLOCK]; \
        for (int k = 0; k < 6; k++) \
            for (int c = 0; c < nb; c++) r0[k*PARTICLE_BLOCK + c] = rt[k*PARTICLE_BLOCK + c]; \
        integrator_slice(PARTICLE_LOOP, KICK_BLOCK, rt, nb, irho, A, B, max_order, rad_const, diff_const, NULL) \
        for (int c = 0; c < nb; c++) { \
            const double r0c[6] = {r0[c], r0[PARTICLE_BLOCK + c], r0[2*PARTICLE_BLOCK + c], \
                r0[3*PARTICLE_BLOCK + c], r0[4*PARTICLE_BLOCK + c], r0[5*PARTICLE_BLOCK + c]}; \
            const double *r6 = r0c; \
            (void)r6; \
            INTEGRATOR_PREFIX; \
            { \
                LOAD_PARTICLE(rt, c) \
                INTEGRATOR_SUFFIX; \
                STORE_PARTICLE(rt, c) \
            } \
        } \
    }

/* Dispatch on max_order: the kick of a block is done by a function compiled
   for a constant max_order (0 to 11), so that the multipole loop in the
   inlined KICK is fully unrolled, which allows the vectorisation of the loop
   over particles. Higher orders use the generic, non-vectorised, loop. */
#define integrator_block(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const) \
    { \
        static const kick_block_fn kick_blocks[] = {kick_block_0, kick_block_1, kick_block_2, kick_block_3, \
            kick_block_4, kick_block_5, kick_block_6, kick_block_7, kick_block_8, kick_block_9, \
            kick_block_10, kick_block_11}; \
        kick_block_fn kick_fn = (max_order < 12) ? kick_blocks[max_order] : kick_block_n; \
        integrator_block_n(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const) \
    }

#define integrator(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const, bdiff) \
    if ((nb == 1) || bdiff) { \
        integrator_particle(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const, bdiff) \
    } \
    else { \
        integrator_block(rt, nb, num_int_steps, slength, irho, A, B, max_order, rad_const, diff_const) \
    }
