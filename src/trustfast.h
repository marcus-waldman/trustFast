#ifndef TRUSTFAST_H
#define TRUSTFAST_H

#ifndef USE_FC_LEN_T
# define USE_FC_LEN_T
#endif
#include <float.h>
#include <limits.h>
#include <math.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
# define FCONE
#endif

/* Types of step. The first four are those of trust; R/compat.R has their names. */
enum { TF_NEWTON = 1, TF_EASY_EASY, TF_HARD_EASY, TF_HARD_HARD,
       TF_NEWTON_CHOL, TF_BOUNDARY_CHOL };

/* Return codes of the step functions */
enum { TF_OK = 0, TF_NAN = -1, TF_NOROOT = 1 };

/* Eigenvalue method: decomposition of B, eigenvalues in decreasing order */
typedef struct {
    int p, lwork, liwork;
    double *val, *vec;          /* eigenvalues, eigenvectors by column */
    double *gq;                 /* t(vec) %*% g */
    double *w;                  /* p numbers, scratch */
    double *a;                  /* p x p, scratch */
    double *work;
    int *iwork, *isuppz;
} tf_eig;

/* Everything one trust region problem needs, kept while the point stays */
typedef struct {
    int p;
    int chol;                   /* 0 not tried, 1 exists, -1 does not */
    int eig;                    /* 0 not done, 1 done */
    double *L0, *L;             /* factors of B and of B + lambda I */
    double *sn;                 /* Newton step */
    double nn;                  /* its length; negative if not usable */
    double *q, *bs;             /* scratch; B s */
    tf_eig e;
} tf_work;

typedef struct {
    double lambda, norm, pred;  /* pred: predicted change, g's + s'Bs/2 */
    int type, nfact;
    int fallback;               /* was the eigenvalue method used? */
} tf_stepinfo;

/* linalg.c */
size_t tf_square(int p);
void tf_matvec(int p, const double *A, const double *x, double *y);
double tf_norm(int p, const double *x);
double tf_length(int p, const double *x);
double tf_maxabs(int p, const double *x);
void tf_eig_alloc(tf_eig *e, int p);
void tf_eig_decompose(tf_eig *e, const double *B, const double *g);

/* root.c */
double tf_zero(double (*f)(double, void *), void *data, double a, double b,
               double fa, double fb, double t, int maxit, int *ok);

/* step.c */
int tf_eig_step(tf_eig *e, double r, double tol, int port, double *s, double *lambda,
                int *type);
void tf_work_alloc(tf_work *w, int p);
void tf_work_reset(tf_work *w);
int tf_cholesky(tf_work *w, const double *B);
double tf_curvature(tf_work *w, const double *B, const double *s);
int tf_step(tf_work *w, const double *B, const double *g, double r, double *s,
            tf_stepinfo *info);

/* entries for R */
SEXP C_trust_compat(SEXP fn0, SEXP fn1, SEXP par, SEXP shape, SEXP rinit, SEXP rmax,
                    SEXP parscale, SEXP iters, SEXP fterm, SEXP mterm,
                    SEXP minimize, SEXP blather);
SEXP C_trust_fast(SEXP env, SEXP par, SEXP rinit, SEXP rmax, SEXP parscale,
                  SEXP iterlim, SEXP minimize, SEXP gterm, SEXP with_out, SEXP trace);
SEXP C_zero(SEXP f, SEXP lower, SEXP upper, SEXP tol, SEXP maxit);
SEXP C_step(SEXP B, SEXP g, SEXP radius);

#endif
