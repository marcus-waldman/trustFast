#include "trustfast.h"

/* trust_fast: specification, section 5 */

enum { ST_CONVERGED = 1, ST_ITERLIM, ST_NOPROGRESS, ST_NOTFINITE };

/* Changes of the value up to ROUNDING * max(1, |value|) may be rounding error:
   the gradient then decides. Up to EXACT * |value| they certainly are, and the
   search ends after STALLS rejected steps of that size in a row. */
#define ROUNDING 1e-12
#define EXACT (10.0 * DBL_EPSILON)
#define STALLS 10

typedef struct {
    int p, sign;                /* sign: 1 minimize, -1 maximize */
    int nfn, nhess, with_out;
    const double *ps;           /* parscale, or NULL */
    SEXP env, shape;            /* shape: numeric, attributes of par */
} problem;

/* One point: parameters, and what fn returned there */
typedef struct {
    double *x, *g;              /* g: as the solver sees it, scaled and signed */
    double f;                   /* signed; +Inf if the point cannot be used */
    SEXP out;                   /* the list fn returned */
    PROTECT_INDEX index;
} point;

static SEXP get(SEXP list, const char *name)
{
    SEXP names = getAttrib(list, R_NamesSymbol);
    if (TYPEOF(names) != STRSXP) return R_NilValue;
    for (R_xlen_t i = 0; i < XLENGTH(list); i++)
        if (strcmp(CHAR(STRING_ELT(names, i)), name) == 0) return VECTOR_ELT(list, i);
    return R_NilValue;
}

static int is_number(SEXP x)
{
    return (TYPEOF(x) == REALSXP || TYPEOF(x) == INTSXP) && isNumeric(x);
}

static double number_at(SEXP x, size_t i)
{
    if (TYPEOF(x) == REALSXP) return REAL(x)[i];
    return INTEGER(x)[i] == NA_INTEGER ? NA_REAL : (double) INTEGER(x)[i];
}

/* A new vector for each call, so that a function may keep its argument */
static SEXP new_par(const problem *pr, const double *x)
{
    SEXP v = duplicate(pr->shape);
    memcpy(REAL(v), x, (size_t) pr->p * sizeof(double));
    return v;
}

/* Calls fn at pt->x and fills in the rest of pt. Returns 0 if value and
   gradient are not all finite; pt->f is then +Inf, or -Inf if the value is
   infinitely good. */
static int call_fn(problem *pr, point *pt)
{
    SEXP x = PROTECT(new_par(pr, pt->x));
    SEXP call = PROTECT(lang2(install("fn"), x));
    SEXP out = eval(call, pr->env);
    REPROTECT(pt->out = out, pt->index);
    UNPROTECT(2);
    pr->nfn++;

    if (TYPEOF(out) != VECSXP) error("'fn' must return a list with 'value' and 'gradient'");
    SEXP v = get(out, "value");
    if (!is_number(v) && !(TYPEOF(v) == LGLSXP && XLENGTH(v) == 1 && LOGICAL(v)[0] == NA_LOGICAL))
        error("'fn' must return a list with a numeric element 'value'");
    if (XLENGTH(v) != 1) error("'value' from 'fn' must have length 1, not %lld",
                               (long long) XLENGTH(v));
    double f = asReal(v);
    pt->f = R_PosInf;
    if (ISNAN(f)) return 0;
    f *= pr->sign;
    pt->f = f;
    if (!R_FINITE(f)) return 0;

    SEXP g = get(out, "gradient");
    if (!is_number(g)) error("'fn' must return a list with a numeric element 'gradient'");
    if (XLENGTH(g) != pr->p) error("'gradient' from 'fn' must have length %d, not %lld",
                                   pr->p, (long long) XLENGTH(g));
    for (size_t i = 0; i < (size_t) pr->p; i++) {
        double u = pr->sign * number_at(g, i);
        if (pr->ps) u /= pr->ps[i];
        if (!R_FINITE(u)) {
            pt->f = R_PosInf;
            return 0;
        }
        pt->g[i] = u;
    }
    return 1;
}

/* Calls hess at pt and puts the lower triangle into B, scaled and signed.
   Returns what hess returned. */
static SEXP call_hess(problem *pr, const point *pt, double *B)
{
    const size_t P = (size_t) pr->p;
    SEXP x = PROTECT(new_par(pr, pt->x));
    SEXP call = PROTECT(pr->with_out ? lang3(install("hess"), x, pt->out)
                                     : lang2(install("hess"), x));
    if (pr->with_out) SET_TAG(CDDR(call), install("out"));
    SEXP H = PROTECT(eval(call, pr->env));
    pr->nhess++;

    if (!is_number(H)) error("'hess' must return a numeric matrix");
    if (XLENGTH(H) != (R_xlen_t) (P * P) ||
        (isMatrix(H) ? (nrows(H) != pr->p || ncols(H) != pr->p) : pr->p != 1))
        error("'hess' must return a %d by %d matrix", pr->p, pr->p);
    for (size_t j = 0; j < P; j++) {
        for (size_t i = 0; i < j; i++) B[i + j * P] = 0.0;
        for (size_t i = j; i < P; i++) {
            double u = pr->sign * number_at(H, i + j * P);
            if (pr->ps) u = u / pr->ps[i] / pr->ps[j];
            if (!R_FINITE(u))
                error("the Hessian from 'hess' is not finite in row %d, column %d",
                      (int) i + 1, (int) j + 1);
            B[i + j * P] = u;
        }
    }
    UNPROTECT(3);
    return H;
}

/* No direction of negative curvature, up to rounding? */
static int curvature_ok(tf_work *w, const double *B, const double *g)
{
    const int p = w->p;

    if (tf_cholesky(w, B)) return 1;
    if (!w->eig) {
        tf_eig_decompose(&w->e, B, g);
        w->eig = 1;
    }
    const double low = w->e.val[p - 1], high = w->e.val[0];
    return low >= -p * DBL_EPSILON * fmax(fabs(low), fabs(high));
}

/* For a step whose change of the value is lost in rounding: accept it? The
   change then comes from the gradients at both ends, s'(g0 + g1)/2, which is
   exact for a quadratic. The length of the gradient must fall as well, unless
   the step leads away from a saddle point. It falls in every step for a convex
   quadratic; its largest element need not. Sets *ratio to actual / predicted. */
static int accept_by_gradient(tf_work *w, const double *B, const double *g0,
                              const double *g1, const double *s, double pred,
                              double *ratio)
{
    const int p = w->p, one = 1;
    double sum = 0.0;

    for (int i = 0; i < p; i++) sum += s[i] * (0.5 * g0[i] + 0.5 * g1[i]);
    *ratio = pred < 0.0 ? sum / pred : R_NegInf;
    const int down = F77_CALL(dnrm2)(&p, g1, &one) < F77_CALL(dnrm2)(&p, g0, &one);
    return *ratio >= 0.25 && (down || !curvature_ok(w, B, g0));
}

/* par: numeric; its attributes go to every argument of fn and hess. parscale:
   numeric or NULL. env holds the functions under the names fn and hess. */
SEXP C_trust_fast(SEXP env, SEXP par, SEXP rinit, SEXP rmax_, SEXP parscale,
                  SEXP iterlim_, SEXP minimize, SEXP gterm_, SEXP with_out, SEXP trace_)
{
    const int p = LENGTH(par), iterlim = asInteger(iterlim_), trace = asLogical(trace_);
    const double rmax = asReal(rmax_), gterm = asReal(gterm_);
    const size_t P = (size_t) p;
    double r = asReal(rinit);
    problem pr = { p, asLogical(minimize) ? 1 : -1, 0, 0, asLogical(with_out),
                   parscale == R_NilValue ? NULL : REAL(parscale), env, par };

    /* All memory, once */
    tf_work w;
    tf_stepinfo info = { 0 };
    point a, b, *cur = &a, *trial = &b;
    double *s = (double *) R_alloc(P, sizeof(double));
    double *B = (double *) R_alloc(tf_square(p), sizeof(double));
    a.x = (double *) R_alloc(P, sizeof(double));
    a.g = (double *) R_alloc(P, sizeof(double));
    b.x = (double *) R_alloc(P, sizeof(double));
    b.g = (double *) R_alloc(P, sizeof(double));
    tf_work_alloc(&w, p);

    PROTECT_INDEX ih;
    SEXP H = R_NilValue;
    PROTECT_WITH_INDEX(a.out = R_NilValue, &a.index);
    PROTECT_WITH_INDEX(b.out = R_NilValue, &b.index);
    PROTECT_WITH_INDEX(H, &ih);

    int status = 0, iter = 0, last_boundary = 0, nfallback = 0, stalls = 0;
    double last_length = 0.0, gmax = 0.0;

    memcpy(cur->x, REAL(par), P * sizeof(double));
    if (!call_fn(&pr, cur)) {
        status = ST_NOTFINITE;
    } else {
        REPROTECT(H = call_hess(&pr, cur, B), ih);
        gmax = tf_maxabs(p, cur->g);
        if (trace) {
            Rprintf("%5s %16s %10s %10s %10s  %s\n", "iter", "value", "gradient",
                    "radius", "length", "step");
            Rprintf("%5d %16.9g %10.3g %10.3g\n", 0, pr.sign * cur->f, gmax, r);
        }
    }

    while (status == 0) {
        R_CheckUserInterrupt();
        if (gmax <= gterm && curvature_ok(&w, B, cur->g)) {
            status = ST_CONVERGED;
            break;
        }
        if (iter >= iterlim) {
            status = ST_ITERLIM;
            break;
        }
        iter++;
        const int code = tf_step(&w, B, cur->g, r, s, &info);
        nfallback += info.fallback;
        if (code != TF_OK) {
            status = ST_NOPROGRESS;
            break;
        }
        for (size_t i = 0; i < P; i++)
            trial->x[i] = cur->x[i] + (pr.ps ? s[i] / pr.ps[i] : s[i]);

        const int usable = call_fn(&pr, trial);
        if (trial->f == R_NegInf)
            error("'fn' returned an infinite value: the function has no %s",
                  pr.sign == 1 ? "minimum" : "maximum");

        const int interior = info.type == TF_NEWTON || info.type == TF_NEWTON_CHOL;
        const double used = r;
        int accept = 0;
        double newmax = 0.0;
        if (usable) {
            const double change = trial->f - cur->f;
            const double small = ROUNDING * fmax(1.0, fabs(cur->f));
            newmax = tf_maxabs(p, trial->g);
            const double size = fmax(fabs(change), fabs(info.pred));
            double ratio = info.pred < 0.0 ? change / info.pred : R_NegInf;
            accept = ratio >= 0.25;
            if (!accept && size <= small) {
                accept = accept_by_gradient(&w, B, cur->g, trial->g, s, info.pred, &ratio);
                if (!accept && size <= EXACT * fabs(cur->f) && ++stalls >= STALLS)
                    status = ST_NOPROGRESS;
            }
            if (accept && ratio > 0.75 && !interior) r = fmin(2.0 * r, rmax);
        }
        if (trace)
            Rprintf("%5d %16.9g %10.3g %10.3g %10.3g  %s%s\n", iter, pr.sign * trial->f,
                    newmax, used, info.norm, interior ? "Newton" : "boundary",
                    accept ? "" : ", rejected");
        if (status) break;

        if (accept) {
            point *t = cur; cur = trial; trial = t;
            gmax = newmax;
            last_length = info.norm;
            last_boundary = !interior || info.norm >= used;
            stalls = 0;
            REPROTECT(H = call_hess(&pr, cur, B), ih);
            tf_work_reset(&w);
        } else {
            double n = 0.0;
            for (size_t i = 0; i < P; i++) {
                const double u = pr.ps ? cur->x[i] * pr.ps[i] : cur->x[i];
                n = hypot(n, u);
            }
            r = info.norm / 4.0;
            if (!(r > 4.0 * DBL_EPSILON * fmax(1.0, n))) status = ST_NOPROGRESS;
        }
    }

    const char *names[] = { "par", "value", "gradient", "hessian", "status", "iterations",
                            "radius", "n_fn", "n_hess", "n_fallback", "chol_ok",
                            "step_length", "step_boundary", "" };
    SEXP ans = PROTECT(mkNamed(VECSXP, names));
    SET_VECTOR_ELT(ans, 0, new_par(&pr, cur->x));
    SET_VECTOR_ELT(ans, 1, ScalarReal(asReal(get(cur->out, "value"))));
    SET_VECTOR_ELT(ans, 2, get(cur->out, "gradient"));
    SET_VECTOR_ELT(ans, 3, H);
    SET_VECTOR_ELT(ans, 4, ScalarInteger(status));
    SET_VECTOR_ELT(ans, 5, ScalarInteger(iter));
    SET_VECTOR_ELT(ans, 6, ScalarReal(r));
    SET_VECTOR_ELT(ans, 7, ScalarInteger(pr.nfn));
    SET_VECTOR_ELT(ans, 8, ScalarInteger(pr.nhess));
    SET_VECTOR_ELT(ans, 9, ScalarInteger(nfallback));
    /* B is the Hessian at cur here; factorized before, except at the iteration limit */
    SET_VECTOR_ELT(ans, 10, ScalarLogical(status == ST_NOTFINITE ? NA_LOGICAL
                                                                 : tf_cholesky(&w, B)));
    SET_VECTOR_ELT(ans, 11, ScalarReal(last_length));
    SET_VECTOR_ELT(ans, 12, ScalarLogical(last_boundary));
    UNPROTECT(4);
    return ans;
}
