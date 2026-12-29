#include <string.h>
#include "attypes.h"
#include "atelem.c"
#include "atpass.h"

struct LibraryListElement* SearchLibraryList(struct LibraryListElement *head, const char *method_name)
{
    /* recusively search the list to check if the library containing method_name is
     * already loaded. If it is - return the pointer to the list element. If not -
     * return NULL */
    if (head)
        return (strcmp(head->MethodName, method_name)==0) ? head :
            SearchLibraryList(head->Next, method_name);
    else
        return NULL;
}

struct LibraryListElement* pass_method(struct LibraryListElement **LibraryList, mxArray *mxPassMethod, int nelem)
{
    const char *fn_name = mxArrayToString(mxPassMethod);
    struct LibraryListElement *LibraryListPtr = SearchLibraryList(*LibraryList, fn_name);

    if (!LibraryListPtr) {
        int tempint;
        mxArray *mxExist, *mxWhich;
        const char *LibraryFileName;
        mexCallMATLAB(1,&mxExist,1,&mxPassMethod,"exist");
        tempint = (int)mxGetScalar(mxExist);
        mxDestroyArray(mxExist);
        LibraryListPtr = (struct LibraryListElement*)mxMalloc(sizeof(struct LibraryListElement));
        LibraryListPtr->MethodName = fn_name;
        switch (tempint) {
            case 2: /* m-file on the search path */
                LibraryListPtr->LibraryHandle = NULL;
                LibraryListPtr->PassHandle = NULL;
                LibraryListPtr->TrackHandle = NULL;
                break;
            case 3: /* mex-file not on the search path */
                mexCallMATLAB(1,&mxWhich,1,&mxPassMethod,"which");
                LibraryFileName=mxArrayToString(mxWhich);
                mxDestroyArray(mxWhich);

                LibraryListPtr->LibraryHandle = LOADLIBFCN(LibraryFileName);
                LibraryListPtr->PassHandle = (pass_function)GETPASSFCN(LibraryListPtr->LibraryHandle);
                LibraryListPtr->TrackHandle = (track_function)GETTRACKFCN(LibraryListPtr->LibraryHandle);
                if ((LibraryListPtr->PassHandle == NULL) && (LibraryListPtr->TrackHandle == NULL)) {
                    FREELIBFCN(LibraryListPtr->LibraryHandle);
                    mexErrMsgIdAndTxt("Atpass:UnknownLibrary",
                            "Element # %d: Library file: %s, No passFunction or trackFunction available",
                            nelem, LibraryFileName);
                }
                mxFree((void *)LibraryFileName);
                break;
            default:
                mexErrMsgIdAndTxt("Atpass:UnknownPassMethod",
                        "Element #%d: PassMethod '%s' is not on MATLAB search path",
                        nelem, LibraryListPtr->MethodName);
        }
        mexMakeMemoryPersistent(LibraryListPtr);
        mexMakeMemoryPersistent((void *)LibraryListPtr->MethodName);
        LibraryListPtr->Next = *LibraryList;
        *LibraryList = LibraryListPtr;
    }
    else {
        mxFree((void *)fn_name);
    }
    return LibraryListPtr;
}

void run_parameters(struct parameters *param, const mxArray *ring_properties)
{
    atProperties(ring_properties, &param->energy, &param->rest_energy, &param->charge);
    param->mass_ratio = atMassRatio(param->rest_energy);
}

void lattice_parameters(struct parameters *param, const mxArray *ring_properties)
{
    run_parameters(param, ring_properties);
    const mxArray *harm = mxGetField(ring_properties, 0, "HarmNumber");
    if (harm) {
        param->harmonic_number = mxGetScalar(harm);
    }
 }
