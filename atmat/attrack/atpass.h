#ifndef ATPASS_H
#define ATPASS_H

#include <mex.h>

#if defined(PCWIN) || defined(PCWIN64)
#include <windows.h>
#define LIBRARYHANDLETYPE HINSTANCE
#define FREELIBFCN(libfilename) FreeLibrary((libfilename))
#define LOADLIBFCN(libfilename) LoadLibrary((libfilename))
#define GETPASSFCN(libfilename) GetProcAddress((libfilename),"passFunction")
#define GETTRACKFCN(libfilename) GetProcAddress((libfilename),"trackFunction")

#else
#include <dlfcn.h>
#define LIBRARYHANDLETYPE void*
#define FREELIBFCN(libfilename) dlclose(libfilename)
#define LOADLIBFCN(libfilename) dlopen((libfilename),RTLD_LAZY)
#define GETPASSFCN(libfilename) dlsym((libfilename),"passFunction")
#define GETTRACKFCN(libfilename) dlsym((libfilename),"trackFunction")

#endif

/* Old-style pass method */
typedef int*(*pass_function)(mxArray*, int*, double*, int, int);
/* Pass method */
typedef struct elem*(*track_function)(const mxArray*, struct elem*, double*, int, struct parameters*);

/* Passmethod descriptor */
struct LibraryListElement {
    const char *MethodName;
    LIBRARYHANDLETYPE LibraryHandle;
    pass_function PassHandle;
    track_function TrackHandle;
    struct LibraryListElement *Next;
};

struct LibraryListElement* SearchLibraryList(struct LibraryListElement *head, const char *method_name);
struct LibraryListElement* pass_method(struct LibraryListElement **LibraryList, mxArray *mxPassMethod, int nelem);

void run_parameters(struct parameters *param, const mxArray *ring_properties);
void lattice_parameters(struct parameters *param, const mxArray *ring_properties);
#endif /* ATPASS_H */
