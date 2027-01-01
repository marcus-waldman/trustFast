#include <R.h>
#include <Rinternals.h>
/* overhead of n callbacks: new parameter vector, call fn(par), read "value" and "gradient" by name */
SEXP cb(SEXP fn, SEXP par, SEXP n_, SEXP rho){ int n=asInteger(n_), p=LENGTH(par); double acc=0;
 for(int i=0;i<n;i++){ SEXP x=PROTECT(allocVector(REALSXP,p)); memcpy(REAL(x),REAL(par),p*sizeof(double));
  SEXP call=PROTECT(lang2(fn,x)); SEXP out=PROTECT(eval(call,rho)); SEXP nm=getAttrib(out,R_NamesSymbol);
  for(int j=0;j<LENGTH(out);j++){ if(!strcmp(CHAR(STRING_ELT(nm,j)),"value")) acc+=asReal(VECTOR_ELT(out,j)); }
  UNPROTECT(3);} return ScalarReal(acc); }
