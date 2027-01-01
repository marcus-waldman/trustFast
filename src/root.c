#include "trustfast.h"

/* A zero of f between a and b, where fa = f(a) and fb = f(b) differ in sign.
   Written from the Algol procedure "zero" in R. P. Brent, Algorithms for
   Minimization without Derivatives, Prentice-Hall 1973, chapter 4.

   b is the best point so far, a the one before it, and the zero lies between
   b and c. The result is within 4 * DBL_EPSILON * |b| + 2 * t of a zero.
   *ok is 0 if maxit evaluations were not enough. */
double tf_zero(double (*f)(double, void *), void *data, double a, double b,
               double fa, double fb, double t, int maxit, int *ok)
{
    double c = a, fc = fa, d = b - a, e = d;

    *ok = 1;
    for (int it = 0; ; it++) {
        if (fabs(fc) < fabs(fb)) {
            a = b; b = c; c = a;
            fa = fb; fb = fc; fc = fa;
        }
        const double tol = 2.0 * DBL_EPSILON * fabs(b) + t;
        const double m = 0.5 * (c - b);
        if (fabs(m) <= tol || fb == 0.0) return b;
        if (it >= maxit) {
            *ok = 0;
            return b;
        }
        if (fabs(e) < tol || fabs(fa) <= fabs(fb)) {
            d = e = m;                          /* bisection */
        } else {
            double p, q, s = fb / fa;
            if (a == c) {                       /* linear interpolation */
                p = 2.0 * m * s;
                q = 1.0 - s;
            } else {                            /* inverse quadratic */
                const double u = fa / fc, v = fb / fc;
                p = s * (2.0 * m * u * (u - v) - (b - a) * (v - 1.0));
                q = (u - 1.0) * (v - 1.0) * (s - 1.0);
            }
            if (p > 0.0) q = -q; else p = -p;
            s = e;
            e = d;
            if (2.0 * p < 3.0 * m * q - fabs(tol * q) && p < fabs(0.5 * s * q))
                d = p / q;
            else
                d = e = m;
        }
        a = b;
        fa = fb;
        b += fabs(d) > tol ? d : (m > 0.0 ? tol : -tol);
        fb = f(b, data);
        if ((fb > 0.0) == (fc > 0.0)) {
            c = a;
            fc = fa;
            d = e = b - a;
        }
    }
}

typedef struct { SEXP call, env; } rfun;

static double call_r(double x, void *data)
{
    rfun *f = (rfun *) data;
    SETCADR(f->call, ScalarReal(x));
    SEXP v = PROTECT(eval(f->call, f->env));
    const double y = asReal(v);
    UNPROTECT(1);
    return y;
}

/* For the tests: root, and whether it was reached */
SEXP C_zero(SEXP f, SEXP lower, SEXP upper, SEXP tol, SEXP maxit)
{
    const double a = asReal(lower), b = asReal(upper);
    int ok;
    SEXP ans = PROTECT(allocVector(REALSXP, 2));
    rfun rf = { PROTECT(lang2(f, R_NilValue)), R_GlobalEnv };
    const double fa = call_r(a, &rf), fb = call_r(b, &rf);

    REAL(ans)[0] = tf_zero(call_r, &rf, a, b, fa, fb, asReal(tol) / 2.0,
                           asInteger(maxit), &ok);
    REAL(ans)[1] = ok;
    UNPROTECT(2);
    return ans;
}
