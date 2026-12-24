#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include "catpass.h"
#include <math.h>
#include <float.h>
#include "atvelocity.h"
#include "atrandom.c"
#include "atthreading.h"
#include "tracking_loop.h"
#ifdef _OPENMP
#include <string.h>
#include <omp.h>
#endif /*_OPENMP*/

static void checkiflost(double *drin, unsigned long np, unsigned long num_elem, uint32_t num_turn,
        uint32_t *lossTurn, uint32_t *lossElem, bool *lost, double *lossCoords)
{
    for (unsigned long c=0; c<np; c++) {/* Loop over particles */
        if (!lost[c]) {  /* No change if already marked */
            double *r6 = drin+c*6;
            for (int n=0; n<6; n++) {
                if (!isfinite(r6[n]) || ((fabs(r6[n])>LIMIT_AMPLITUDE)&&n<5)) {
                    if (lossTurn) {
                        lost[c] = 1;
                        lossTurn[c] = num_turn;
                        lossElem[c] = num_elem;
                        memcpy(lossCoords+6*c,r6,6*sizeof(double));
                    }
                    r6[0] = NAN;
                    r6[1] = 0;
                    r6[2] = 0;
                    r6[3] = 0;
                    r6[4] = 0;
                    r6[5] = 0;
                    break;
                }
            }
        }
    }
}

static PyObject *python_integrator(PyObject *pyIntegrator, PyArrayObject *rin, PyObject *element, PyObject *kwargs)
{
    AT_ALLOW_C_API_DEF
    AT_ALLOW_C_API
    PyObject *res = PyObject_CallFunctionObjArgs(pyIntegrator, rin, element, NULL);
    AT_DISABLE_C_API
    return res;
}

PyObject *line_pass(PyObject *self, PyObject *args, PyObject *kwargs) {
    static char *kwlist[] = {
        "", "", "nturns", "refpts", "energy", "particle", "bunch_spos",
        "turn", "keep_counter", "seed", "rank", "omp_num_threads", "losses",
        "start_elem", "end_elem", NULL
    };
    PyObject *pyLossTurn = NULL;
    PyObject *pyLossElem = NULL;
    PyObject *pyLost = NULL;
    PyObject *pyLossCoords = NULL;
    uint32_t *lossTurn = NULL;
    uint32_t *lossElem = NULL;
    bool *lost = NULL;
    double *lossCoords = NULL;
    uint32_t *refpts = NULL;
    unsigned long num_refpts = 0;
    npy_intp outdims[4];
    npy_intp pdims[1];
    int status;
    #ifdef _OPENMP
    int maxthreads;
    #endif /*_OPENMP*/

    /* thread random generator */
    pcg32_random_t common_rng;
    pcg32_random_t thread_rng;

    /* Integrator arguments */
    struct parameters param;

    /* Positional arguments */
    PyObject *capsule = NULL;       /* O! */
    PyArrayObject *rin = NULL;      /* O! */
    unsigned long num_turns = 1;    /* k */
    /* Keyword arguments */
    PyArrayObject *refs=NULL;       /* O! */
    PyObject *pyEnergy = NULL;      /* O! */
    PyObject *pyParticle = NULL;    /* O! */
    PyArrayObject *pyBunchSpos = NULL;  /* O! */
    unsigned long counter = 0;      /* k */
    int keep_counter = 0;           /* p */
    unsigned long long seed = 0;    /* K */
    int rank = 0;                   /* i */
    int omp_num_threads = 0;        /* i */
    int losses = 0;                 /* p */
    unsigned long start_elem = 0;   /* k */
    unsigned long end_elem = 0;     /* k */

    at_state *module_data = (at_state *)PyModule_GetState(self);
    if (module_data == NULL) return NULL;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O!O!|kO!$O!O!O!kpKiipkk", kwlist,
        &PyCapsule_Type, &capsule, &PyArray_Type, &rin, &num_turns, &PyArray_Type, &refs,
        &PyFloat_Type, &pyEnergy, module_data->particle_type, &pyParticle,
        &PyArray_Type, &pyBunchSpos,
        &counter, &keep_counter,
        &seed, &rank, &omp_num_threads, &losses,
        &start_elem, &end_elem)) return NULL;

    lat_state *lattice_data  = (lat_state *)PyCapsule_GetPointer(capsule, CAPSULE_NAME);
    if (lattice_data == NULL) return NULL;

    /* initialise the local random generators */
    pcg32_srandom_r(&common_rng, seed, AT_RNG_INC);
    pcg32_srandom_r(&thread_rng, seed, rank);

    /* Initialize parameters */
    param = lattice_data->params;
    if (!keep_counter) param.nturn = counter;
    param.num_turns = num_turns;
    param.common_rng = &common_rng;
    param.thread_rng = &thread_rng;
    run_parameters(&param, pyParticle, pyEnergy, pyBunchSpos);

    unsigned long num_elements = lattice_data->num_elements;

    if (PyArray_DIM(rin,0) != 6) {
        return PyErr_Format(PyExc_ValueError, "rin is not 6D");
    }
    if (PyArray_TYPE(rin) != NPY_DOUBLE) {
        return PyErr_Format(PyExc_ValueError, "rin is not a double array");
    }
    if ((PyArray_FLAGS(rin) & NPY_ARRAY_FARRAY_RO) != NPY_ARRAY_FARRAY_RO) {
        return PyErr_Format(PyExc_ValueError, "rin is not Fortran-aligned");
    }
    double *drin = PyArray_DATA(rin);
    uint32_t num_particles = (PyArray_SIZE(rin)/6);
//     atPrintf("rank: %d, n_part: %d, n_turns: %d, next_turn: %d, %g, %g\n", rank, num_particles,
//         num_turns, param.nturn, atrandd_r(&common_rng), atrandd_r(&thread_rng));
    if (refs) {
        if (PyArray_TYPE(refs) != NPY_UINT32) {
            return PyErr_Format(PyExc_ValueError, "refpts is not a uint32 array");
        }
        refpts = PyArray_DATA(refs);
        num_refpts = PyArray_SIZE(refs);
    }
    pdims[0] = num_particles;
    outdims[0] = 6;
    outdims[1] = num_particles;
    outdims[2] = num_refpts;
    outdims[3] = num_turns;

    #ifdef _OPENMP
    if ((omp_num_threads > 0) && (num_particles > OMP_PARTICLE_THRESHOLD)) {
        int nthreads = omp_get_num_procs();
        int maxthreads = omp_get_max_threads();
        if (omp_num_threads < nthreads) nthreads = omp_num_threads;
        if (num_particles < nthreads) nthreads = num_particles;
        omp_set_num_threads(nthreads);
    }
    #endif /*_OPENMP*/

    /* Check for partial turn tracking */
    if (end_elem == 0) end_elem = num_elements;
    if (num_elements != 0) {
        if (start_elem >= num_elements) {
            char errMsg[120];
            snprintf(errMsg,sizeof(errMsg),"start_elem out of range, %lu not in [0..%lu]", start_elem, num_elements-1);
            return PyErr_Format(PyExc_ValueError, errMsg);
        }
        if (end_elem > num_elements) {
            char errMsg[120];
            snprintf(errMsg,sizeof(errMsg),"end_elem out of range, %lu not in [0..%lu]", end_elem, num_elements);
            return PyErr_Format(PyExc_ValueError, errMsg);
        }
        if (start_elem > end_elem) {
            return PyErr_Format(PyExc_ValueError, "end_elem must be greater that start_elem");
        }
        if ((end_elem!=num_elements) && (num_turns!=1)) {
            return PyErr_Format(PyExc_ValueError, "partial turn tracking not ending at the end of the ring requires nturns=1");
        }
    } else {
        start_elem = 0;
        end_elem = 0;
    }

    /* Memory allocation for outputs */
    PyObject *rout = PyArray_EMPTY(4, outdims, NPY_DOUBLE, 1);
    double *drout = PyArray_DATA((PyArrayObject *)rout);

    /* Memory allocation for loss information */
    pyLost = PyArray_ZEROS(1, pdims, NPY_BOOL, 1);
    lost = PyArray_DATA((PyArrayObject *)pyLost);
    if (losses) {
        pyLossTurn = PyArray_ZEROS(1, pdims, NPY_UINT32, 1);
        pyLossElem = PyArray_ZEROS(1, pdims, NPY_UINT32, 1);
        pyLossCoords = PyArray_ZEROS(2, outdims, NPY_DOUBLE, 1);
        lossTurn = PyArray_DATA((PyArrayObject *)pyLossTurn);
        lossElem = PyArray_DATA((PyArrayObject *)pyLossElem);
        lossCoords = PyArray_DATA((PyArrayObject *)pyLossCoords);
    }

    AT_BEGIN_ALLOW_THREADS
    status = tracking_loop(rin, drin, drout, num_particles, lattice_data, start_elem, end_elem,
        &param, refpts, num_refpts, lossTurn, lossElem, lost, lossCoords);
    AT_END_ALLOW_THREADS

    #ifdef _OPENMP
    if ((omp_num_threads > 0) && (num_particles > OMP_PARTICLE_THRESHOLD)) {
        omp_set_num_threads(maxthreads);
    }
    #endif /*_OPENMP*/

    if (status) {
        if (losses) {
            PyObject *tout = PyTuple_New(2);
            PyObject *dict = PyDict_New();
            PyDict_SetItemString(dict,(char *)"islost",(PyObject *)pyLost);
            PyDict_SetItemString(dict,(char *)"turn",(PyObject *)pyLossTurn);
            PyDict_SetItemString(dict,(char *)"elem",(PyObject *)pyLossElem);
            PyDict_SetItemString(dict,(char *)"coord",(PyObject *)pyLossCoords);
            PyTuple_SetItem(tout, 0, rout);
            PyTuple_SetItem(tout, 1, dict);
            Py_DECREF(pyLost);
            Py_DECREF(pyLossTurn);
            Py_DECREF(pyLossElem);
            Py_DECREF(pyLossCoords);
            return tout;
        } else {
            Py_DECREF(pyLost);
            return rout;
        }
    }
    else {
        Py_XDECREF(rout);
        Py_XDECREF(pyLost);
        Py_XDECREF(pyLossTurn);
        Py_XDECREF(pyLossElem);
        Py_XDECREF(pyLossCoords);
        return NULL;
    }
}
