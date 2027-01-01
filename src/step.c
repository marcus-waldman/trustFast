#include "trustfast.h"

/* ---- the eigenvalue method, ported from trust 0.1-9 (C. J. Geyer) ---- */

typedef struct {
    int p;
    const double *gq, *beta, *val;
    double c1, c2, r;           /* c1: 1 / length of gq / beta where beta > 0;
                                   c2: length of gq where beta = 0 */
    int port;
    double *u;                  /* p numbers, scratch; not with port */
} secular;

/* gq[i] / (beta[i] + beep), where beta[i] = val[i] - smallest eigenvalue, also if
   beta[i] overflows (not with port). Numbers are halved only then: the small ones
   stay exact. */
static double quotient(const double *gq, const double *beta, const double *val, int p,
                       int i, double beep, int port)
{
    const double d = beta[i] + beep;
    if (port || d <= DBL_MAX) return gq[i] / d;
    return 0.5 * gq[i] / (0.5 * val[i] - 0.5 * val[p - 1] + 0.5 * beep);
}

/* 1 / length of a vector with the sum of squares given. Where squares overflow
   or vanish, trust_fast computes the length from x; trust_compat does as trust. */
static double inverse(double sum, int port, int p, const double *x)
{
    if (port || (sum > 1e-280 && sum < 1e300)) return sqrt(1.0 / sum);
    return 1.0 / tf_length(p, x);
}

/* 1 / length of the step - 1 / r, as a function of lambda + smallest eigenvalue */
static double fred(double beep, void *data)
{
    const secular *z = (const secular *) data;
    long double sum = 0.0;

    if (beep == 0.0)
        return z->c2 > 0.0 ? -1.0 / z->r : z->c1 - 1.0 / z->r;
    for (int i = 0; i < z->p; i++) {
        const double u = quotient(z->gq, z->beta, z->val, z->p, i, beep, z->port);
        sum += u * u;
        if (!z->port) z->u[i] = u;
    }
    const double v = inverse((double) sum, z->port, z->p, z->u) - 1.0 / z->r;
    return v > DBL_MAX ? DBL_MAX : v;
}

/* ptry = -vectors %*% w */
static void back(const tf_eig *e, const double *w, double *s)
{
    tf_matvec(e->p, e->vec, w, s);
    for (int i = 0; i < e->p; i++) s[i] = -s[i];
}

/* Step for the decomposition in e and the radius r. tol is the tolerance of
   the root search, half of that of uniroot. Between the two hard cases rounding
   can give 0/0 or the root of a negative number: with port the result is then
   NaN, as in trust, otherwise the limit, which is a good step. Returns TF_NAN where a comparison
   in trust would be one with NaN, TF_NOROOT if the root search did not end
   (the step is then that of the last point). */
int tf_eig_step(tf_eig *e, double r, double tol, int port, double *s, double *lambda,
                int *type)
{
    const int p = e->p;
    double *w = e->w, *beta = e->a;     /* both free after the decomposition */
    const double *val = e->val, *gq = e->gq;
    const double lmin = val[p - 1];
    int ok = 1;

    if (lmin > 0.0) {
        for (int i = 0; i < p; i++) w[i] = gq[i] / val[i];
        back(e, w, s);
        const double n = port ? tf_norm(p, s) : tf_length(p, s);
        if (ISNAN(r) || (port && ISNAN(n))) return TF_NAN;
        /* without port, NaN means that an element of w is infinite: not inside r */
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
            const double u = quotient(gq, beta, val, p, i, 0.0, port);
            s1 += u * u;
        }
    }
    const double c1 = (double) s1, c2 = (double) s2, c3 = (double) s3;
    if (ISNAN(c1) || ISNAN(c2) || ISNAN(c3) || ISNAN(r)) return TF_NAN;

    /* lengths, and is the one without the lowest eigenvectors above r? */
    double n1inv = sqrt(1.0 / c1), n2 = sqrt(c2), n3 = sqrt(c3);
    int far = c1 > r * r;
    if (!port) {
        for (int i = 0; i < p; i++) w[i] = beta[i] == 0.0 ? 0.0 : quotient(gq, beta, val, p, i, 0.0, port);
        const double n1 = tf_length(p, w);
        n1inv = inverse(c1, 0, p, w);
        if (!(c1 > 1e-280 && c1 < 1e300)) far = n1 > r;
        for (int i = 0; i < p; i++) w[i] = beta[i] == 0.0 ? gq[i] : 0.0;
        n2 = tf_length(p, w);
        n3 = tf_length(p, gq);
    }

    if (n2 > 0.0 || far) {
        secular z = { p, gq, beta, val, n1inv, n2, r, port, w };
        double dn = n2 / r, up = n3 / r;
        if (!port) {
            dn = fmin(dn, DBL_MAX);
            up = fmin(up, DBL_MAX);
        }
        const double fup = fred(up, &z);
        double root;
        *type = n2 == 0.0 ? TF_HARD_EASY : TF_EASY_EASY;
        if (ISNAN(fup)) return TF_NAN;
        if (!port && up == DBL_MAX && fup < 0.0) return TF_NAN;    /* above any number */
        if (fup <= 0.0) {
            root = up;
        } else {
            const double fdn = fred(dn, &z);
            if (ISNAN(fdn)) return TF_NAN;
            root = fdn >= 0.0 ? dn
                : tf_zero(fred, &z, dn, up, fdn, fup, tol, 1000, &ok);
        }
        for (int i = 0; i < p; i++) 
            w[i] = !port && gq[i] == 0.0 ? 0.0 : quotient(gq, beta, val, p, i, root, port);
        back(e, w, s);
        *lambda = root - lmin;
    } else {
        *type = TF_HARD_HARD;
        for (int i = 0; i < p; i++) w[i] = beta[i] == 0.0 ? 0.0 : quotient(gq, beta, val, p, i, 0.0, port);
        back(e, w, s);
        long double sum = 0.0;
        for (int i = 0; i < p; i++) sum += s[i] * s[i];
        const double left = r * r - (double) sum;
        double u = sqrt(!port && left < 0.0 ? 0.0 : left);
        if (!port && !(r * r > 1e-280 && r * r < 1e300)) {
            const double q = tf_length(p, s) / r;
            u = q < 1.0 ? r * sqrt((1.0 - q) * (1.0 + q)) : 0.0;
        }
        if (ISNAN(u)) return TF_NAN;
        if (u > 0.0) {
            const double *v = e->vec + (size_t) imin * (size_t) p;
            for (int i = 0; i < p; i++) s[i] += u * v[i];
        }
        *lambda = -lmin;
    }
    return ok ? TF_OK : TF_NOROOT;
}

/* ---- the step of trust_fast: Cholesky, and the above where that fails ---- */

/* Limits of the specification, section 5 */
#define LENGTH_TOL 1e-3         /* boundary step: length, relative to r */
#define RESIDUAL_TOL 1e-6       /* (B + lambda I)s + g, relative to g */
#define MAX_FACTOR 20           /* factorizations for one boundary step */

void tf_work_alloc(tf_work *w, int p)
{
    const size_t P = (size_t) p, PP = tf_square(p);

    w->p = p;
    w->L0 = (double *) R_alloc(PP, sizeof(double));
    w->L = (double *) R_alloc(PP, sizeof(double));
    w->sn = (double *) R_alloc(P, sizeof(double));
    w->q = (double *) R_alloc(P, sizeof(double));
    w->bs = (double *) R_alloc(P, sizeof(double));
    tf_eig_alloc(&w->e, p);
    tf_work_reset(w);
}

/* To be called whenever B or g changes */
void tf_work_reset(tf_work *w)
{
    w->chol = w->eig = 0;
    w->nn = -1.0;
}

/* L = Cholesky factor of B + lambda I; 1 if it exists */
static int factor(int p, const double *B, double lambda, double *L)
{
    int info;

    memcpy(L, B, tf_square(p) * sizeof(double));
    for (size_t i = 0; i < (size_t) p; i++) L[i * ((size_t) p + 1)] += lambda;
    F77_CALL(dpotrf)("L", &p, L, &p, &info FCONE);
    if (info < 0) error("error code %d from LAPACK routine 'dpotrf'", info);
    return info == 0;
}

/* s = -(L L')^-1 g; returns its length */
static double solve(int p, const double *L, const double *g, double *s)
{
    const int one = 1;
    int info;

    for (int i = 0; i < p; i++) s[i] = -g[i];
    F77_CALL(dpotrs)("L", &p, &one, L, &p, s, &p, &info FCONE);
    if (info != 0) error("error code %d from LAPACK routine 'dpotrs'", info);
    return F77_CALL(dnrm2)(&p, s, &one);
}

/* bs = B s, from the lower triangle */
static void multiply(tf_work *w, const double *B, const double *s)
{
    const int one = 1;
    const double d1 = 1.0, d0 = 0.0;

    F77_CALL(dsymv)("L", &w->p, &d1, B, &w->p, s, &one, &d0, w->bs, &one FCONE);
}

/* s'Bs */
double tf_curvature(tf_work *w, const double *B, const double *s)
{
    double sum = 0.0;
    multiply(w, B, s);
    for (int i = 0; i < w->p; i++) sum += s[i] * w->bs[i];
    return sum;
}

/* Does s solve (B + lambda I)s = -g? Leaves B s in w->bs. */
static int solves(tf_work *w, const double *B, const double *g, const double *s,
                  double lambda)
{
    const double limit = RESIDUAL_TOL * tf_maxabs(w->p, g);

    multiply(w, B, s);
    for (int i = 0; i < w->p; i++)
        if (!(fabs(w->bs[i] + lambda * s[i] + g[i]) <= limit)) return 0;
    return 1;
}

/* Is B positive definite? Factorizes it at most once for each point. */
int tf_cholesky(tf_work *w, const double *B)
{
    if (w->chol == 0) w->chol = factor(w->p, B, 0.0, w->L0) ? 1 : -1;
    return w->chol == 1;
}

static void predict(tf_work *w, const double *g, const double *s, tf_stepinfo *info)
{
    double sum = 0.0;
    for (int i = 0; i < w->p; i++) sum += s[i] * (g[i] + 0.5 * w->bs[i]);
    info->pred = sum;
}

/* Newton's method on 1/length - 1/r (More and Sorensen), from lambda = 0,
   where the length is above r. From there lambda rises towards the solution. */
static int boundary(tf_work *w, const double *B, const double *g, double r,
                    double *s, tf_stepinfo *info)
{
    const int p = w->p, one = 1;
    const double *L = w->L0;
    double lambda = 0.0, n = w->nn;

    memcpy(s, w->sn, (size_t) p * sizeof(double));
    while (fabs(n - r) > LENGTH_TOL * r) {
        if (info->nfact >= MAX_FACTOR) return 0;
        memcpy(w->q, s, (size_t) p * sizeof(double));
        F77_CALL(dtrsv)("L", "N", "N", &p, L, &p, w->q, &one FCONE FCONE FCONE);
        const double u = n / F77_CALL(dnrm2)(&p, w->q, &one);
        lambda += u * u * ((n - r) / r);
        if (!R_FINITE(lambda) || lambda < 0.0) return 0;
        info->nfact++;
        if (!factor(p, B, lambda, w->L)) return 0;
        L = w->L;
        n = solve(p, L, g, s);
        if (!R_FINITE(n)) return 0;
    }
    info->lambda = lambda;
    info->norm = n;
    info->type = TF_BOUNDARY_CHOL;
    return solves(w, B, g, s, lambda);
}

/* Minimizes g's + s'Bs/2 for length of s <= r. B is read in the lower triangle
   only; B and g must be finite, r > 0. Returns TF_NAN if there is no usable
   step. info->nfact counts the Cholesky factorizations used, with the one of B. */
int tf_step(tf_work *w, const double *B, const double *g, double r, double *s,
            tf_stepinfo *info)
{
    const int p = w->p;

    info->nfact = 1;
    info->fallback = 0;
    if (tf_cholesky(w, B)) {
        if (w->nn < 0.0) {
            w->nn = solve(p, w->L0, g, w->sn);
            if (!R_FINITE(w->nn)) w->nn = R_PosInf;
        }
        if (w->nn <= r) {
            if (solves(w, B, g, w->sn, 0.0)) {
                memcpy(s, w->sn, (size_t) p * sizeof(double));
                info->lambda = 0.0;
                info->norm = w->nn;
                info->type = TF_NEWTON_CHOL;
                predict(w, g, s, info);
                return TF_OK;
            }
        } else if (R_FINITE(w->nn) && boundary(w, B, g, r, s, info)) {
            predict(w, g, s, info);
            return TF_OK;
        }
    }

    info->fallback = 1;
    if (!w->eig) {
        tf_eig_decompose(&w->e, B, g);
        w->eig = 1;
    }
    /* The root search goes on to rounding level here: the tolerance is the smallest
       number there is. The one that trust uses is absolute and can be larger than
       lambda itself. TF_NOROOT is no error: the last point is a good one, and the
       length is checked below. */
    if (tf_eig_step(&w->e, r, ldexp(1.0, -1074), 0, s, &info->lambda, &info->type) == TF_NAN)
        return TF_NAN;
    if (!R_FINITE(info->lambda)) return TF_NAN;
    if (info->lambda < 0.0) info->lambda = 0.0;
    info->norm = tf_length(p, s);
    if (info->norm > (1.0 + LENGTH_TOL) * r && R_FINITE(info->norm)) {
        /* lambda has too few digits, near the smallest numbers */
        for (int i = 0; i < p; i++) s[i] *= r / info->norm;
        info->norm = tf_length(p, s);
    }
    multiply(w, B, s);
    predict(w, g, s, info);
    return R_FINITE(info->norm) && R_FINITE(info->pred) ? TF_OK : TF_NAN;
}

/* For the tests: the steps for one or more radii in turn at the same point.
   A matrix of steps, lambda, type, number of factorizations, predicted change. */
SEXP C_step(SEXP B, SEXP g, SEXP radius)
{
    if (TYPEOF(B) != REALSXP || TYPEOF(g) != REALSXP || TYPEOF(radius) != REALSXP ||
        LENGTH(g) < 1 || !isMatrix(B) || nrows(B) != LENGTH(g) || ncols(B) != LENGTH(g))
        error("wrong arguments");
    const int p = LENGTH(g), k = LENGTH(radius);
    const char *names[] = { "step", "lambda", "type", "nfact", "pred", "" };
    SEXP ans = PROTECT(mkNamed(VECSXP, names));
    tf_work w;
    tf_stepinfo info = { 0 };

    SET_VECTOR_ELT(ans, 0, allocMatrix(REALSXP, p, k));
    for (int i = 1; i < 5; i++) SET_VECTOR_ELT(ans, i, allocVector(REALSXP, k));
    tf_work_alloc(&w, p);
    for (int i = 0; i < k; i++) {
        if (tf_step(&w, REAL(B), REAL(g), REAL(radius)[i],
                    REAL(VECTOR_ELT(ans, 0)) + (size_t) i * (size_t) p, &info) != TF_OK)
            error("no usable step");
        REAL(VECTOR_ELT(ans, 1))[i] = info.lambda;
        REAL(VECTOR_ELT(ans, 2))[i] = info.type;
        REAL(VECTOR_ELT(ans, 3))[i] = info.nfact;
        REAL(VECTOR_ELT(ans, 4))[i] = info.pred;
    }
    UNPROTECT(1);
    return ans;
}
