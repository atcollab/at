/*
 * The file to be included by 'new-style' integrators that support both
 * Matlab and Python.
 */
#ifndef ATELEM_C
#define ATELEM_C

#include "atcommon.h"
#include "attypes.h"
#include "atconstants.h"
#include "atthreading.h"

/*----------------------------------------------------*/
/*            For the integrator code                 */
/*----------------------------------------------------*/

#if defined(MATLAB_MEX_FILE)

#include <string.h>
#define atIsFinite mxIsFinite
#define atIsNaN mxIsNaN
#define atGetNaN mxGetNaN
#define atGetInf mxGetInf
#define atFree mxFree

static void *atMalloc(size_t size)
{
    void *ptr = mxMalloc(size);
    mexMakeMemoryPersistent(ptr);
    return ptr;
}

static void *atCalloc(size_t count, size_t size)
{
    void *ptr = mxCalloc(count, size);
    mexMakeMemoryPersistent(ptr);
    return ptr;
}

#else /* !defined(MATLAB_MEX_FILE) */

#define atIsFinite isfinite
#define atIsNaN isnan
#define atGetNaN() (NAN)
#define atGetInf() (INFINITY)
#define atMalloc malloc
#define atCalloc calloc
#define atFree free

#endif /* MATLAB_MEX_FILE */

#define SQR(X) ((X)*(X))

/* AT coordinates */

#ifndef __cplusplus
#define x_ 0
#define px_ 1
#define y_ 2
#define py_ 3
#define delta_ 4
#define ct_ 5
#endif /*__cplusplus */

/*----------------------------------------------------*/
/*            For the Matlab interface                */
/*----------------------------------------------------*/

#if defined(MATLAB_MEX_FILE)

typedef mxArray atElem;
#define check_error()
#define atError(...) mexErrMsgIdAndTxt("AT:PassError", __VA_ARGS__)
#define atWarning(...) mexWarnMsgIdAndTxt("AT:PassWarning", __VA_ARGS__)
#define atPrintf(...) mexPrintf(__VA_ARGS__)
#include "ringproperties.c"

static double atEnergy(double ringenergy, double elemenergy)
{
    if (ringenergy > 0.0)
        return ringenergy;
    else
        if (elemenergy > 0.0)
            return elemenergy;
        else {
            atError("Energy must be positive. Check lattice or passmethod parameters.");
            return 0.0;   /* Never reached but makes the compiler happy */
        }
}

static mxArray *get_field(const mxArray *pm, const char *fieldname)
{
   mxArray *field;
   if (fieldname[0] == '_') {   /* replace leading '-' by trailing '_' */
      size_t n=strlen(fieldname);
      char *buffer=strcpy((char *)malloc(n+1),fieldname+1);
      buffer[n-1]='_';
      buffer[n]='\0';
      field = mxGetField(pm,0,buffer);
      free(buffer);
   }
   else {
      field = mxGetField(pm,0,fieldname);
   }
   return field;
}

static long atGetLong(const mxArray *ElemData, const char *fieldname)
{
    mxArray *field=get_field(ElemData,fieldname);
    if (!field) mexErrMsgIdAndTxt("AT:WrongArg", "The required attribute %s is missing.", fieldname);
    return (long)mxGetScalar(field);
}

static double atGetDouble(const mxArray *ElemData, const char *fieldname)
{
    mxArray *field=get_field(ElemData,fieldname);
    if (!field) mexErrMsgIdAndTxt("AT:WrongArg", "The required attribute %s is missing.", fieldname);
    return mxGetScalar(field);
}

static long atGetOptionalLong(const mxArray *ElemData, const char *fieldname, long default_value)
{
    mxArray *field=get_field(ElemData,fieldname);
    return (field) ? (long)mxGetScalar(field) : default_value;
}

static double atGetOptionalDouble(const mxArray *ElemData, const char *fieldname, double default_value)
{
    mxArray *field=get_field(ElemData,fieldname);
    return (field) ? mxGetScalar(field) : default_value;
}

static void atCheckArrayDims(const mxArray *ElemData, char *fieldname, int ndim, int *dims)
{
    const mwSize *dptr, *dlim;
    int i;
    mwSize nd;

    mxArray *field=get_field(ElemData,fieldname);
    if (!field)
        mexErrMsgIdAndTxt("AT:WrongArg", "The required attribute %s is missing.", fieldname);
    nd=mxGetNumberOfDimensions(field);
    if (nd != ndim)
        mexErrMsgIdAndTxt("AT:WrongArg", "%s should have %d dimensions instead of %d.", fieldname, ndim, nd);
    dptr = mxGetDimensions(field);
    for (i=0; i < ndim; i++){
        if (dptr[i] != dims[i]){
            mexErrMsgIdAndTxt("AT:WrongArg", "%s dimension %d has size %d instead of %d", fieldname, i, dptr[i], dims[i]);
        }
    }
}

static double* atGetOptionalDoubleArraySz(const mxArray *ElemData, const char *fieldname, int *msz, int *nsz)
{
    double *ptr = NULL;
    mxArray *field=get_field(ElemData,fieldname);
    if (field) {
        *msz = mxGetM(field);
        *nsz = mxGetN(field);
        ptr = mxGetDoubles(field);
    }
    return ptr;
}

static double* atGetDoubleArraySz(const mxArray *ElemData, const char *fieldname, int *msz, int *nsz)
{
    double *ptr = atGetOptionalDoubleArraySz(ElemData, fieldname, msz, nsz);
    if (!ptr) mexErrMsgIdAndTxt("AT:WrongArg", "The required attribute %s is missing.", fieldname);
    return ptr;
}

static double* atGetDoubleArray(const mxArray *ElemData, const char *fieldname)
{
    int msz, nsz;
    return atGetDoubleArraySz(ElemData, fieldname, &msz, &nsz);
}

static double* atGetOptionalDoubleArray(const mxArray *ElemData, const char *fieldname)
{
    int msz, nsz;
    return atGetOptionalDoubleArraySz(ElemData, fieldname, &msz, &nsz);
}

static long* atGetOptionalLongArraySz(const mxArray *ElemData, const char *fieldname, int *msz, int *nsz)
{
    long *ptr = NULL;
    mxArray *field=get_field(ElemData,fieldname);
    if (field) {
        *msz = mxGetM(field);
        *nsz = mxGetN(field);
        ptr = (long *) mxGetInt32s(field);
    }
    return ptr;
}

static long *atGetLongArraySz(const mxArray *ElemData, const char *fieldname, int *msz, int *nsz)
{
    long *ptr = atGetOptionalLongArraySz(ElemData, fieldname, msz, nsz);
    if (!ptr) mexErrMsgIdAndTxt("AT:WrongArg", "The required attribute %s is missing.", fieldname);
    return ptr;
}

static long *atGetLongArray(const mxArray *ElemData, const char *fieldname)
{
    int msz, nsz;
    return atGetLongArraySz(ElemData, fieldname, &msz, &nsz);
}

static long* atGetOptionalLongArray(const mxArray *ElemData, const char *fieldname)
{
    int msz, nsz;
    return atGetOptionalLongArraySz(ElemData, fieldname, &msz, &nsz);
}

#endif /* MATLAB_MEX_FILE */

/*----------------------------------------------------*/
/*            For the Python interface                */
/*----------------------------------------------------*/

#if defined(PYAT)

typedef PyObject atElem;

static PyObject *error_occurred()
{
    AT_ALLOW_C_API_DEF
    AT_ALLOW_C_API
    PyObject *result = PyErr_Occurred();
    AT_DISABLE_C_API
    return result;
}
#define check_error() if (error_occurred()) return NULL

/* atError must be followed by a call to check_error() in the main trackFunction */
static void atError(const char *format, ...)
{
    AT_ALLOW_C_API_DEF
    va_list args;
    va_start(args, format);
    AT_ALLOW_C_API
    PyErr_FormatV(PyExc_ValueError, format, args);
    AT_DISABLE_C_API
    va_end(args);
}

#define atWarning(...) PyErr_WarnFormat(PyExc_RuntimeWarning, 0, __VA_ARGS__)

static void atPrintf(const char *format, ...)
{
    char buffer[1000];
    AT_ALLOW_C_API_DEF
    va_list args;
    va_start(args, format);
    vsnprintf(buffer, sizeof(buffer), format, args);
    AT_ALLOW_C_API
    PySys_WriteStdout("%s", buffer);
    AT_DISABLE_C_API
    va_end(args);
}
// #define atPrintf(...) PySys_WriteStdout(__VA_ARGS__)

static int array_imported = 0;

static double atEnergy(double ringenergy, double elemenergy)
{
    if (ringenergy > 0.0)
        return ringenergy;
    else {
        atError("Energy must be positive. Check lattice or set the track() keyword argument.");
        return 0.0;
    }       
}

static int init_numpy(void)
{
    #ifndef NO_IMPORT_ARRAY
    return PyArray_ImportNumPyAPI();
    #else
    return 0;
    #endif /* NO_IMPORT_ARRAY */
}

static long atGetLong(const PyObject *element, const char *name)
{
    const PyObject *attr = PyObject_GetAttrString((PyObject *)element, name);
    if (!attr) return 0L;
    long l = PyLong_AsLong((PyObject *)attr);
    Py_DECREF(attr);
    return l;
}

static double atGetDouble(const PyObject *element, const char *name)
{
    const PyObject *attr = PyObject_GetAttrString((PyObject *)element, name);
    if (!attr) return 0.0;
    double d = PyFloat_AsDouble((PyObject *)attr);
    Py_DECREF(attr);
    return d;
}

static long atGetOptionalLong(const PyObject *element, const char *name, long default_value)
{
    long l = atGetLong(element, name);
    if (PyErr_Occurred()) {
        PyErr_Clear();
        l = default_value;
    }
    return l;
}

static double atGetOptionalDouble(const PyObject *element, const char *name, double default_value)
{
    double d = atGetDouble(element, name);
    if (PyErr_Occurred()) {
        PyErr_Clear();
        d = default_value;
    }
    return d;
}

static void atCheckArrayDims(const PyObject *element, char *name, int ndim, int *dims)
{
    char errmessage[120];
    PyArrayObject *array = (PyArrayObject *) PyObject_GetAttrString((PyObject *)element, name);
    if (!array_imported) {
        init_numpy();
        array_imported = 1;
    }
    if (array == NULL) {
        snprintf(errmessage, 120, "The required attribute %s is missing.", name);
        PyErr_SetString(PyExc_RuntimeError, errmessage);
    }
    int ndima = PyArray_NDIM(array);
    npy_intp *dimsa = PyArray_SHAPE(array);
    Py_DECREF(array);

    if (ndima != ndim) {
        snprintf(errmessage, 120, "The attribute %s should have %d dimensions instead of %d.", name, ndim, ndima);
        PyErr_SetString(PyExc_RuntimeError, errmessage);
    }
    for (int i=0; i<ndim; i++) {
        if (dims[i] != dimsa[i]) {
            snprintf(errmessage, 120, "The attribute %s dimension %d has the wrong size: %zd/%d.", name, i, dimsa[i], dims[i]);
            PyErr_SetString(PyExc_RuntimeError, errmessage);
        }
    }
}


static void *atGetArrayData(PyArrayObject *array, char *name, int atype, int *msz, int *nsz)
{
    char errmessage[120];
    int ndims;
    npy_intp *dims;
    if (!array_imported) {
        init_numpy();
        array_imported = 1;
    }
    Py_DECREF(array);
    if (!PyArray_Check(array)) {
        snprintf(errmessage, 120, "The attribute %s is not an array.", name);
        PyErr_SetString(PyExc_RuntimeError, errmessage);
        return NULL;
    }
    if (PyArray_TYPE(array) != atype) {
        snprintf(errmessage, 120, "The attribute %s is not a double/long array.", name);
        PyErr_SetString(PyExc_RuntimeError, errmessage);
        return NULL;
    }
    if ((PyArray_FLAGS(array) & NPY_ARRAY_FARRAY_RO) != NPY_ARRAY_FARRAY_RO) {
        snprintf(errmessage, 120, "The attribute %s is not Fortran-aligned.", name);
        PyErr_SetString(PyExc_RuntimeError, errmessage);
        return NULL;
    }
    ndims = PyArray_NDIM(array);
    dims = PyArray_SHAPE(array);
    *nsz = (ndims >= 2) ? (int)dims[1] : 0;
    *msz = (ndims >= 1) ? (int)dims[0] : 0;

    return  PyArray_DATA(array);
    
}


static double *atGetDoubleArraySz(const PyObject *element, char *name, int *msz, int *nsz)
{
    PyArrayObject *array = (PyArrayObject *) PyObject_GetAttrString((PyObject *)element, name);
    if (array == NULL) {
        *msz=0;
        *nsz=0;
        return NULL;
    }
    return (double *) atGetArrayData(array, name, NPY_DOUBLE, msz, nsz);
}

static double *atGetDoubleArray(const PyObject *element, char *name)
{
    int msz, nsz;
    return atGetDoubleArraySz(element, name, &msz, &nsz);
}

static double *atGetOptionalDoubleArraySz(const PyObject *element, char *name, int *msz, int *nsz)
{
    PyArrayObject *array = (PyArrayObject *) PyObject_GetAttrString((PyObject *)element, name);
    if (array == NULL) {
        PyErr_Clear();
        *msz=0;
        *nsz=0;
        return NULL;
    }
    return (double *) atGetArrayData(array, name, NPY_DOUBLE, msz, nsz);
}

static double *atGetOptionalDoubleArray(const PyObject *element, char *name)
{
    int msz, nsz;
    return atGetOptionalDoubleArraySz(element, name, &msz, &nsz);
}

static long *atGetLongArraySz(const PyObject *element, char *name, int *msz, int *nsz)
{
    PyArrayObject *array = (PyArrayObject *) PyObject_GetAttrString((PyObject *)element, name);
    if (array == NULL) {
        *msz=0;
        *nsz=0;
        return NULL;
    }
    return (long *) atGetArrayData(array, name, NPY_LONG, msz, nsz);
}

static long *atGetLongArray(const PyObject *element, char *name)
{
    int msz, nsz;
    return atGetLongArraySz(element, name, &msz, &nsz);
}

static long *atGetOptionalLongArraySz(const PyObject *element, char *name, int *msz, int *nsz)
{
    PyArrayObject *array = (PyArrayObject *) PyObject_GetAttrString((PyObject *)element, name);
    if (array == NULL) {
        PyErr_Clear();
        *msz=0;
        *nsz=0;
        return NULL;
    }
    return (long *) atGetArrayData(array, name, NPY_LONG, msz, nsz);
}

static long *atGetOptionalLongArray(const PyObject *element, char *name)
{
    int msz, nsz;
    return atGetOptionalLongArraySz(element, name, &msz, &nsz);
}


#endif /* defined(PYAT) */

#if defined(PYAT) || defined(MATLAB_MEX_FILE)

#ifdef __cplusplus
#define C_LINK extern "C"
#else
#define C_LINK
#endif

static double atGamma(double ringenergy, double elemenergy, double rest_energy)
{
    double energy = atEnergy(ringenergy, elemenergy);
    if (rest_energy == 0.0)
        return energy / __E0;
    else
        return energy / rest_energy;
}

static double atMassRatio(double rest_energy)
/* electron mass / particle mass, 1 for ultra-relativistic particles */
{
    if (rest_energy == 0.0)
        return 1.0;
    else
        return __E0 / rest_energy;
}

static double atInvBetaGamma2(double energy, double rest_energy)
/*  1/(beta0*gamma0)^2 = m^2/((E-m)(E+m)), 0 for ultra-relativistic particles
    even if the energy is not defined
*/
{
    if (rest_energy == 0.0) return 0.0;
    return rest_energy*rest_energy/((energy - rest_energy)*(energy + rest_energy));
}

C_LINK ExportMode struct elem *trackFunction(const atElem *ElemData, struct elem *Elem, double *r_in,
                                      int num_particles, struct parameters *Param);

#endif /* defined(PYAT) || defined(MATLAB_MEX_FILE) */

#endif /*ATELEM_C*/
