#include "trustfast.h"

/* trust_fast: specification, section 5 */

enum { ST_CONVERGED = 1, ST_ITERLIM, ST_NOPROGRESS, ST_NOTFINITE };

/* Changes of the value up to ROUNDING * max(1, |value|) may be rounding error,
   for example in a sum of many terms that cancel: the gradient then decides. Up to
   EXACT * max(1, |value|) they are to be expected in any function. */
#define ROUNDING 1e-12
#define EXACT (10.0 * DBL_EPSILON)
#define MAX_BLIND 20            /* see accept_by_gradient */
#define MAX_SAME 100
#define ZIGZAG 3                /* steps to and fro before the radius shrinks */
#define EQUAL 1e-6              /* relative; gradients taken as the same */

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

/* Progress of the gradient while the value may hide the changes */
typedef struct {
    double low;                 /* smallest length of the gradient since the last
                                   change of the value above rounding level */
    int blind, same;            /* steps accepted since then without a new low:
                                   the gradient changed, stayed the same */
    double best;                /* lowest value so far */
} progress;

/* For a step whose change of the value may be lost in rounding: accept it, by
   the gradients g0 and g1 at its ends? Yes in two cases.
   (1) s'g1 <= pred / 4: the function still falls at the end of the step. For a
   convex function s'g1 is an upper bound of the change, so that the step is as
   good as one accepted by the value. The length of the gradient must fall too, or
   the gradient stay the same, unless B has negative curvature. With B positive
   semidefinite this is true for every step that is short enough.
   With negative curvature, and in (2), nothing proves that the function falls: the
   value must then not rise visibly (by more than EXACT above the lowest one, flat). A rise above s'g1
   does not count, unless there is negative curvature: it is impossible for a convex
   function, and so rounding error or noise.
   (2) The length of the gradient reaches a new low, and the change s'(g0 + g1)/2,
   exact for a quadratic, is at least a quarter of the predicted one. This is for
   Newton steps, where s'g1 is near 0.
   Steps without a new low are limited in number, so that the search cannot go
   round in circles, or follow a gradient that is all rounding error for ever.
   s must be the difference of the two points as they are stored, not the step
   that was asked for: where rounding takes parts of it away, the slope along the
   other one says nothing. The predicted change is the one for s.
   Sets *ratio to the change from the gradients / predicted. */
static int accept_by_gradient(tf_work *w, const double *B, const double *g0,
                              const double *g1, const double *s, double change, int flat, progress *pg, double *ratio)
{
    const int p = w->p;
    double start = 0.0, end = 0.0, moved = 0.0;

    *ratio = R_NegInf;
    for (int i = 0; i < p; i++) {
        start += s[i] * g0[i];
        end += s[i] * g1[i];
        moved = fmax(moved, fabs(g1[i] - g0[i]));
    }
    const double pred = start + 0.5 * tf_curvature(w, B, s);
    if (!(pred < 0.0)) return 0;
    *ratio = (0.5 * start + 0.5 * end) / pred;
    const double n = tf_length(p, g1);
    const int falls = end <= 0.25 * pred;
    const int convex = curvature_ok(w, B, g0);
    if (!flat && !(convex && change > end)) return 0;
    if (!falls) return n < pg->low && *ratio >= 0.25;
    if (moved <= EQUAL * tf_maxabs(p, g0)) {
        if (flat ? pg->same >= MAX_SAME : pg->blind >= MAX_BLIND) return 0;
        if (flat) pg->same++; else pg->blind++;
        return 1;
    }
    if (n < pg->low) return 1;
    if (pg->blind >= MAX_BLIND) return 0;
    if (!convex) pg->low = n;                      /* it has to rise here */
    else if (!(n < tf_length(p, g0))) return 0;
    pg->blind++;
    return 1;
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
    double *before = (double *) R_alloc(P, sizeof(double));
    memset(before, 0, P * sizeof(double));
    tf_work_alloc(&w, p);

    PROTECT_INDEX ih;
    SEXP H = R_NilValue;
    PROTECT_WITH_INDEX(a.out = R_NilValue, &a.index);
    PROTECT_WITH_INDEX(b.out = R_NilValue, &b.index);
    PROTECT_WITH_INDEX(H, &ih);

    int status = 0, iter = 0, last_boundary = 0, nfallback = 0, turns = 0;
    double last_length = 0.0, gmax = 0.0;
    progress pg = { 0.0, 0, 0, 0.0 };

    memcpy(cur->x, REAL(par), P * sizeof(double));
    if (!call_fn(&pr, cur)) {
        status = ST_NOTFINITE;
    } else {
        REPROTECT(H = call_hess(&pr, cur, B), ih);
        gmax = tf_maxabs(p, cur->g);
        pg.low = tf_length(p, cur->g);
        pg.best = cur->f;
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
        int moves = 0;
        for (size_t i = 0; i < P; i++) {
            trial->x[i] = cur->x[i] + (pr.ps ? s[i] / pr.ps[i] : s[i]);
            if (trial->x[i] != cur->x[i]) moves = 1;
        }
        if (!moves) {                   /* too short for the numbers in x */
            status = ST_NOPROGRESS;
            break;
        }

        const int usable = call_fn(&pr, trial);
        if (trial->f == R_NegInf)
            error("'fn' returned an infinite value: the function has no %s",
                  pr.sign == 1 ? "minimum" : "maximum");

        const int interior = info.type == TF_NEWTON || info.type == TF_NEWTON_CHOL;
        const double used = r;
        int accept = 0, hidden = 0;     /* hidden: change at rounding level */
        double newmax = 0.0;
        if (usable) {
            const double change = trial->f - cur->f;
            const double small = ROUNDING * fmax(1.0, fabs(cur->f));
            newmax = tf_maxabs(p, trial->g);
            const double size = fmax(fabs(change), fabs(info.pred));
            hidden = size <= small;
            double ratio = info.pred < 0.0 ? change / info.pred : R_NegInf;
            accept = ratio >= 0.25;
            /* a value more than that above the best one has really risen */
            if (!accept && hidden && trial->f <= pg.best + small) {
                for (size_t i = 0; i < P; i++) {
                    s[i] = trial->x[i] - cur->x[i];
                    if (pr.ps) s[i] *= pr.ps[i];
                }
                accept = accept_by_gradient(&w, B, cur->g, trial->g, s, change,
                                            trial->f - pg.best
                                            <= EXACT * fmax(1.0, fabs(cur->f)),
                                            &pg, &ratio);
            }
            if (accept) {
                const double n = tf_length(p, trial->g);
                pg.best = fmin(pg.best, trial->f);
                if (size > small) pg.same = 0;
                if (n < pg.low || size > small) {
                    pg.low = n;
                    pg.blind = 0;
                }
            }
            if (accept && ratio > 0.75 && !interior) r = fmin(2.0 * r, rmax);
        }
        if (trace)
            Rprintf("%5d %16.9g %10.3g %10.3g %10.3g  %s%s\n", iter, pr.sign * trial->f,
                    newmax, used, info.norm, interior ? "Newton" : "boundary",
                    accept ? "" : ", rejected");

        if (accept) {
            point *t = cur; cur = trial; trial = t;
            gmax = newmax;
            last_length = info.norm;
            last_boundary = !interior || info.norm >= used;
            /* Steps to and fro at the same radius: a narrow direction is crossed
               again and again, and the others hardly move. A shorter radius lets
               the narrow one settle. Only at rounding level: elsewhere such steps
               can be good ones, and a shorter radius the start of a slow drift. */
            double turn = 0.0;
            for (size_t i = 0; i < P; i++) {
                turn += s[i] * before[i];
                before[i] = s[i];
            }
            turns = hidden && !interior && r == used && turn < 0.0 ? turns + 1 : 0;
            if (turns >= ZIGZAG) {
                r = info.norm / 4.0;
                turns = 0;
            }
            REPROTECT(H = call_hess(&pr, cur, B), ih);
            tf_work_reset(&w);
        } else {
            /* No lower limit for the radius, and none for rejected steps in a row:
               neither shows that shorter steps are useless. Steps too short to
               change x end the search above. */
            turns = 0;
            r = info.norm / 4.0;
            if (!(r > 0.0)) status = ST_NOPROGRESS;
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
