#include "trustfast.h"
#include <R_ext/Rdynload.h>

static const R_CallMethodDef entries[] = {
    {"C_trust_compat", (DL_FUNC) &C_trust_compat, 12},
    {"C_trust_fast", (DL_FUNC) &C_trust_fast, 10},
    {"C_zero", (DL_FUNC) &C_zero, 5},
    {"C_step", (DL_FUNC) &C_step, 3},
    {NULL, NULL, 0}
};

void R_init_trustFast(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, entries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
