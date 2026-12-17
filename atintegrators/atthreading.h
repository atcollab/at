#ifndef ATTHREADING_H
#define ATTHREADING_H

#if defined(MATLAB_MEX_FILE)

#define AT_BEGIN_ALLOW_THREADS
#define AT_END_ALLOW_THREADS
#define AT_ALLOW_C_API_DEF
#define AT_ALLOW_C_API
#define AT_DISABLE_C_API

#endif /* MATLAB_MEX_FILE */

#if defined(PYAT)

#define AT_BEGIN_ALLOW_THREADS Py_BEGIN_ALLOW_THREADS
#define AT_END_ALLOW_THREADS Py_END_ALLOW_THREADS
#define AT_ALLOW_C_API_DEF PyGILState_STATE __save__;
#define AT_ALLOW_C_API __save__ = PyGILState_Ensure();
#define AT_DISABLE_C_API PyGILState_Release(__save__);

#endif /* PYAT */

#endif /* ATTHREADING_H*/