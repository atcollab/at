#ifdef MATLAB_MEX_FILE
#define NPY_ALLOW_C_API_DEF
#define NPY_ALLOW_C_API
#define NPY_DISABLE_C_API
#endif /* MATLAB_MEX_FILE */

#define LIMIT_AMPLITUDE		1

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

static int tracking_loop(
    PyArrayObject *rin,
    double *drin,
    double *drout,
    unsigned long num_particles,
    lat_state *lattice_data,
    unsigned long start_elem,
    unsigned long end_elem,
    struct parameters *param,
    uint32_t *refpts,
    unsigned long num_refpts,
    uint32_t *lossTurn,
    uint32_t *lossElem,
    bool *lost,
    double *lossCoords
)
{
    uint32_t num_turns = param->num_turns;
    uint32_t np6 = num_particles*6;

    for (uint32_t turn = 0; turn < num_turns; turn++) {
        PyObject **element = lattice_data->element_list;
        double *elem_length = lattice_data->elemlength_list;
        track_function *integrator = lattice_data->integrator_list;
        PyObject **pyintegrator = lattice_data->pyintegrator_list;
/*      PyObject **kwargs = lattice_data->kwargs_list; */
        struct elem **elemdata = lattice_data->elemdata_list;
        double s_coord = 0.0;
        uint32_t nextrefindex = 0;
        uint32_t nextref= (nextrefindex<num_refpts) ? refpts[nextrefindex++] : INT_MAX;
/*      Update energy-related parameters when ramping */
//      energy_parameters(param, new_energy);

        /* Update pointers and s_coord when start_elem is not 0 */
        for (unsigned long elem_index = 0; elem_index < start_elem; elem_index++ ) {
            if (elem_index == nextref) {
                drout += np6; /*  shift the location to write to in the output array */
                nextref = (nextrefindex<num_refpts) ? refpts[nextrefindex++] : INT_MAX;
            }
            s_coord += *elem_length++;
            element++;
            integrator++;
            pyintegrator++;
            elemdata++;
        }

        for (unsigned long elem_index = start_elem; elem_index < end_elem; elem_index++) {
            param->s_coord = s_coord;
            if (elem_index == nextref) {
                memcpy(drout, drin, np6*sizeof(double));
                drout += np6; /*  shift the location to write to in the output array */
                nextref = (nextrefindex<num_refpts) ? refpts[nextrefindex++] : INT_MAX;
            }
            /* non-relativistic time of flight, entrance half */
            atVelocityShift(drin, num_particles, 0.5*(*elem_length), param->invbetagamma2);
            /* the actual integrator call */
            if (*pyintegrator) {
                NPY_ALLOW_C_API_DEF
                NPY_ALLOW_C_API
                PyObject *res = PyObject_CallFunctionObjArgs(*pyintegrator, rin, *element, NULL);
                NPY_DISABLE_C_API
                if (!res) return 0;       /* trackFunction failed */
                Py_DECREF(res);
            }
            else {
                *elemdata = (*integrator)(*element, *elemdata, drin, num_particles, param);
                if (!*elemdata) return 0; /* trackFunction failed */
            }
           /* non-relativistic time of flight, exit half */
            atVelocityShift(drin, num_particles, 0.5*(*elem_length), param->invbetagamma2);
            checkiflost(drin, num_particles, elem_index, param->nturn, lossTurn, lossElem, lost, lossCoords);
            s_coord += *elem_length++;
            element++;
            integrator++;
            pyintegrator++;
            elemdata++;
        }
        /* the last element in the ring */
        if (nextref == end_elem) {
            memcpy(drout, drin, np6*sizeof(double));
            drout += np6; /*  shift the location to write to in the output array */
        }
        param->nturn++;
        start_elem = 0;
    }
    return 1;
}
