#include "trustfast.h"

size_t tf_square(int p)
{
    return (size_t) p * (size_t) p;
}

/* y = A x with the full matrix, as %*% of R does it: BLAS when everything is
   finite, plain loops in long double otherwise. */
void tf_matvec(int p, const double *A, const double *x, double *y)
{
    const int one = 1;
    const double d1 = 1.0, d0 = 0.0;
    const size_t P = (size_t) p;
    int finite = 1;

    for (size_t i = 0; i < P && finite; i++) finite = R_FINITE(x[i]);
    if (finite) {
        F77_CALL(dgemv)("N", &p, &p, &d1, A, &p, x, &one, &d0, y, &one FCONE);
        return;
    }
    for (size_t i = 0; i < P; i++) {
        long double sum = 0.0;
        for (size_t j = 0; j < P; j++) sum += (long double) A[i + j * P] * x[j];
        y[i] = (double) sum;
    }
}

/* sqrt(sum(x^2)), accumulated like sum() of R */
double tf_norm(int p, const double *x)
{
    long double sum = 0.0;
    for (int i = 0; i < p; i++) sum += x[i] * x[i];
    return sqrt((double) sum);
}

/* The same number, but correct also where squares overflow or vanish */
double tf_length(int p, const double *x)
{
    long double sum = 0.0;
    for (int i = 0; i < p; i++) sum += x[i] * x[i];
    if ((sum > 1e-280 && sum < 1e300) || ISNAN((double) sum)) return sqrt((double) sum);

    const double m = tf_maxabs(p, x);
    if (m == 0.0 || !R_FINITE(m)) return m;
    sum = 0.0;
    for (int i = 0; i < p; i++) {
        const double u = x[i] / m;
        sum += u * u;
    }
    return m * sqrt((double) sum);
}

double tf_maxabs(int p, const double *x)
{
    double m = 0.0;
    for (int i = 0; i < p; i++) {
        const double a = fabs(x[i]);
        if (a > m) m = a;
    }
    return m;
}

static void dsyevr(tf_eig *e, int *m, double *wk, int lwork, int *iwk, int liwork)
{
    const double zero = 0.0;
    const int izero = 0;
    int info = 0, p = e->p;

    F77_CALL(dsyevr)("V", "A", "L", &p, e->a, &p, &zero, &zero, &izero, &izero,
                     &zero, m, e->w, e->vec, &p, e->isuppz, wk, &lwork, iwk,
                     &liwork, &info FCONE FCONE FCONE);
    if (info != 0) error("error code %d from LAPACK routine 'dsyevr'", info);
}

void tf_eig_alloc(tf_eig *e, int p)
{
    const size_t P = (size_t) p, PP = tf_square(p);
    double wk;
    int iwk, m;

    e->p = p;
    e->val = (double *) R_alloc(P, sizeof(double));
    e->gq = (double *) R_alloc(P, sizeof(double));
    e->w = (double *) R_alloc(P, sizeof(double));
    e->vec = (double *) R_alloc(PP, sizeof(double));
    e->a = (double *) R_alloc(PP, sizeof(double));
    e->isuppz = (int *) R_alloc(2 * P, sizeof(int));
    dsyevr(e, &m, &wk, -1, &iwk, -1);
    e->lwork = (int) wk;
    e->liwork = iwk;
    e->work = (double *) R_alloc((size_t) e->lwork, sizeof(double));
    e->iwork = (int *) R_alloc((size_t) e->liwork, sizeof(int));
}

/* The same LAPACK call as eigen(B, symmetric = TRUE), on the lower triangle.
   B and g must be finite. */
void tf_eig_decompose(tf_eig *e, const double *B, const double *g)
{
    const int p = e->p;
    const size_t P = (size_t) p;
    int m;

    memcpy(e->a, B, tf_square(p) * sizeof(double));
    dsyevr(e, &m, e->work, e->lwork, e->iwork, e->liwork);
    if (m != p) error("LAPACK routine 'dsyevr' found %d of %d eigenvalues", m, p);

    for (size_t i = 0; i < P; i++) e->val[i] = e->w[P - 1 - i];
    for (size_t j = 0; j < P / 2; j++) {
        double *x = e->vec + j * P, *y = e->vec + (P - 1 - j) * P;
        for (size_t i = 0; i < P; i++) {
            const double t = x[i];
            x[i] = y[i];
            y[i] = t;
        }
    }
    /* The transpose is formed, as in t(vectors) %*% g: whether an element of
       gq is exactly zero decides between the easy and the hard case, and the
       BLAS may round the product with "T" differently. */
    for (size_t j = 0; j < P; j++)
        for (size_t i = 0; i < P; i++) e->a[j + i * P] = e->vec[i + j * P];
    tf_matvec(p, e->a, g, e->gq);
}
