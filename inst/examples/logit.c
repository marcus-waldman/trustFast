/* Example for the guide, vignette("trustFast"): logistic regression with the
   penalty sum(b^2)/2. X and y must be of type double. Compile with
   PKG_LIBS='$(BLAS_LIBS) $(FLIBS)' R CMD SHLIB logit.c */
#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/BLAS.h>
#ifndef FCONE
# define FCONE
#endif

/* Value, gradient, and the square roots of the weights in the Hessian */
SEXP logit_fn(SEXP b, SEXP X, SEXP y)
{
    const int n = nrows(X), p = ncols(X), one = 1;
    const double d1 = 1.0, d0 = 0.0;
    const char *names[] = { "value", "gradient", "rw", "" };
    SEXP ans = PROTECT(mkNamed(VECSXP, names));
    SEXP g = SET_VECTOR_ELT(ans, 1, allocVector(REALSXP, p));
    SEXP rw = SET_VECTOR_ELT(ans, 2, allocVector(REALSXP, n));
    double *eta = (double *) R_alloc(n, sizeof(double)), value = 0.0;

    F77_CALL(dgemv)("N", &n, &p, &d1, REAL(X), &n, REAL(b), &one,
                    &d0, eta, &one FCONE);
    for (int i = 0; i < n; i++) {
        const double pr = plogis(eta[i], 0.0, 1.0, 1, 0);
        value += log1pexp(eta[i]) - REAL(y)[i] * eta[i];
        REAL(rw)[i] = sqrt(pr * (1.0 - pr));
        eta[i] = pr - REAL(y)[i];
    }
    F77_CALL(dgemv)("T", &n, &p, &d1, REAL(X), &n, eta, &one,
                    &d0, REAL(g), &one FCONE);
    for (int j = 0; j < p; j++) {
        value += REAL(b)[j] * REAL(b)[j] / 2.0;
        REAL(g)[j] += REAL(b)[j];
    }
    SET_VECTOR_ELT(ans, 0, ScalarReal(value));
    UNPROTECT(1);
    return ans;
}

/* Hessian, lower triangle only, added up over blocks of rows */
#define BLOCK 256

SEXP logit_hess(SEXP X, SEXP rw)
{
    const int n = nrows(X), p = ncols(X), ldz = BLOCK;
    const double d1 = 1.0;
    const double *x = REAL(X), *w = REAL(rw);
    SEXP H = PROTECT(allocMatrix(REALSXP, p, p));
    double *h = REAL(H);
    double *Z = (double *) R_alloc((size_t) BLOCK * p, sizeof(double));

    for (size_t k = 0; k < (size_t) p * p; k++) h[k] = 0.0;
    for (int from = 0; from < n; from += BLOCK) {
        const int m = n - from < BLOCK ? n - from : BLOCK;
        for (int j = 0; j < p; j++) {
            const double *xj = x + (size_t) j * n + from;
            double *zj = Z + (size_t) j * BLOCK;
            for (int i = 0; i < m; i++) zj[i] = xj[i] * w[from + i];
        }
        F77_CALL(dsyrk)("L", "T", &p, &m, &d1, Z, &ldz, &d1, h, &p
                        FCONE FCONE);
    }
    for (int j = 0; j < p; j++) h[j + (size_t) j * p] += 1.0;
    UNPROTECT(1);
    return H;
}
