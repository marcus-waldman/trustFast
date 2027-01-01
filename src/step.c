#include "trustfast.h"

/* ---- the eigenvalue method, ported from trust 0.1-9 (C. J. Geyer) ---- */

typedef struct {
    int p;
    const double *gq, *beta;
    double c1, c2, r;
} secular;

/* 1 / length of the step - 1 / r, as a function of lambda + smallest eigenvalue */
static double fred(double beep, void *data)
{
    const secular *z = (const secular *) data;
    long double sum = 0.0;

    if (beep == 0.0)
        return z->c2 > 0.0 ? -1.0 / z->r : sqrt(1.0 / z->c1) - 1.0 / z->r;
    for (int i = 0; i < z->p; i++) {
        const double u = z->gq[i] / (z->beta[i] + beep);
        sum += u * u;
    }
    const double v = sqrt(1.0 / (double) sum) - 1.0 / z->r;
    return v > DBL_MAX ? DBL_MAX : v;
}

/* ptry = -vectors %*% w */
static void back(const tf_eig *e, const double *w, double *s)
{
    tf_matvec(e->p, e->vec, w, s);
    for (int i = 0; i < e->p; i++) s[i] = -s[i];
}

/* Step for the decomposition in e and the radius r. tol is the tolerance of
   the root search in the sense of uniroot. Returns TF_NAN where a comparison
   in trust would be one with NaN, TF_NOROOT if the root search did not end
   (the step is then that of the last point). */
int tf_eig_step(tf_eig *e, double r, double tol, double *s, double *lambda, int *type)
{
    const int p = e->p;
    double *w = e->w, *beta = e->a;     /* both free after the decomposition */
    const double *val = e->val, *gq = e->gq;
    const double lmin = val[p - 1];
    int ok = 1;

    if (lmin > 0.0) {
        for (int i = 0; i < p; i++) w[i] = gq[i] / val[i];
        back(e, w, s);
        const double n = tf_norm(p, s);
        if (ISNAN(n) || ISNAN(r)) return TF_NAN;
        if (n <= r) {
            *type = TF_NEWTON;
            *lambda = 0.0;
            return TF_OK;
        }
    }

    long double s1 = 0.0, s2 = 0.0, s3 = 0.0;
    int imin = -1;
    for (int i = 0; i < p; i++) {
        beta[i] = val[i] - lmin;
        s3 += gq[i] * gq[i];
        if (beta[i] == 0.0) {
            if (imin < 0) imin = i;
            s2 += gq[i] * gq[i];
        } else {
            const double u = gq[i] / beta[i];
            s1 += u * u;
        }
    }
    const double c1 = (double) s1, c2 = (double) s2, c3 = (double) s3;
    if (ISNAN(c1) || ISNAN(c2) || ISNAN(c3) || ISNAN(r)) return TF_NAN;

    if (c2 > 0.0 || c1 > r * r) {
        secular z = { p, gq, beta, c1, c2, r };
        const double dn = sqrt(c2) / r, up = sqrt(c3) / r;
        const double fup = fred(up, &z);
        double root;
        *type = c2 == 0.0 ? TF_HARD_EASY : TF_EASY_EASY;
        if (ISNAN(fup)) return TF_NAN;
        if (fup <= 0.0) {
            root = up;
        } else {
            const double fdn = fred(dn, &z);
            if (ISNAN(fdn)) return TF_NAN;
            root = fdn >= 0.0 ? dn
                : tf_zero(fred, &z, dn, up, fdn, fup, tol / 2.0, 1000, &ok);
        }
        for (int i = 0; i < p; i++) w[i] = gq[i] / (beta[i] + root);
        back(e, w, s);
        *lambda = root - lmin;
    } else {
        *type = TF_HARD_HARD;
        for (int i = 0; i < p; i++) w[i] = beta[i] == 0.0 ? 0.0 : gq[i] / beta[i];
        back(e, w, s);
        long double sum = 0.0;
        for (int i = 0; i < p; i++) sum += s[i] * s[i];
        const double u = sqrt(r * r - (double) sum);
        if (ISNAN(u)) return TF_NAN;
        if (u > 0.0) {
            const double *v = e->vec + (size_t) imin * (size_t) p;
            for (int i = 0; i < p; i++) s[i] += u * v[i];
        }
        *lambda = -lmin;
    }
    return ok ? TF_OK : TF_NOROOT;
}
