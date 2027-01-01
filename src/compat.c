#include "trustfast.h"

/* The function trust of the R package trust 0.1-9 by Charles J. Geyer, in C.
   Decisions, their order and the messages are those of the original. */

#define NAN_COMPARISON "missing value where TRUE/FALSE needed"

/* list$name with the partial matching of R */
static SEXP element(SEXP list, const char *name)
{
    SEXP names = getAttrib(list, R_NamesSymbol), part = R_NilValue;
    const size_t k = strlen(name);
    int found = 0;

    if (TYPEOF(list) != VECSXP || TYPEOF(names) != STRSXP) return R_NilValue;
    for (R_xlen_t i = 0; i < XLENGTH(list); i++) {
        const char *s = CHAR(STRING_ELT(names, i));
        if (strncmp(s, name, k) != 0) continue;
        if (s[k] == '\0') return VECTOR_ELT(list, i);
        part = VECTOR_ELT(list, i);
        found++;
    }
    return found == 1 ? part : R_NilValue;
}

static int is_numeric(SEXP x)   /* is.numeric() */
{
    return (TYPEOF(x) == REALSXP || TYPEOF(x) == INTSXP) && isNumeric(x);
}

static int copy_finite(SEXP x, double *to)
{
    const R_xlen_t n = XLENGTH(x);
    int finite = 1;

    if (TYPEOF(x) == INTSXP) {
        const int *v = INTEGER(x);
        for (R_xlen_t i = 0; i < n; i++) {
            if (v[i] == NA_INTEGER) finite = 0;
            to[i] = v[i];
        }
    } else {
        const double *v = REAL(x);
        for (R_xlen_t i = 0; i < n; i++) {
            if (!R_FINITE(v[i])) finite = 0;
            to[i] = v[i];
        }
    }
    return finite;
}

/* check.objfun.output; also copies gradient and Hessian if the value is finite */
static double check(SEXP out, int minimize, int d, double *g, double *B)
{
    if (!isNewList(out) || out == R_NilValue) error("objfun returned object that is not a list");
    SEXP foo = element(out, "value");
    if (foo == R_NilValue)
        error("objfun returned list that does not have a component 'value'");
    if (!is_numeric(foo)) error("objfun returned value that is not numeric");
    if (XLENGTH(foo) != 1) error("objfun returned value that is not scalar");
    const double f = asReal(foo);
    if (ISNAN(f)) error("objfun returned value that is NA or NaN");
    if (minimize && f == R_NegInf) error("objfun returned -Inf value in minimization");
    if (!minimize && f == R_PosInf) error("objfun returned +Inf value in maximization");
    if (!R_FINITE(f)) return f;

    SEXP bar = element(out, "gradient");
    if (bar == R_NilValue)
        error("objfun returned list without component 'gradient' when value is finite");
    if (!is_numeric(bar)) error("objfun returned gradient that is not numeric");
    if (XLENGTH(bar) != d)
        error("objfun returned gradient that is not vector of length %d", d);
    if (!copy_finite(bar, g)) error("objfun returned gradient not having all elements finite");

    SEXP baz = element(out, "hessian");
    if (baz == R_NilValue)
        error("objfun returned list without component 'hessian' when value is finite");
    if (!is_numeric(baz)) error("objfun returned hessian that is not numeric");
    if (!isMatrix(baz)) error("objfun returned hessian that is not matrix");
    if (nrows(baz) != d || ncols(baz) != d)
        error("objfun returned hessian that is not %d by %d matrix", d, d);
    if (!copy_finite(baz, B)) error("objfun returned hessian not having all elements finite");
    return f;
}

/* The path, kept only with blather. Grows by doubling, because iterlim may be
   far larger than the number of steps. */
enum { B_VAL, B_VALTRY, B_ACCEPT, B_R, B_RHO, B_PRED, B_NORM, B_TYPE, B_SCALARS };
typedef struct {
    int on, cap, d;
    double *x[B_SCALARS], *par, *try;
} path;

static double *grow(double *old, size_t used, size_t size)
{
    double *x = (double *) R_alloc(size, sizeof(double));
    if (used) memcpy(x, old, used * sizeof(double));
    return x;
}

static void path_room(path *b, int n)
{
    if (!b->on || n <= b->cap) return;
    const int cap = b->cap == 0 ? 32 : (b->cap > INT_MAX / 2 ? INT_MAX : 2 * b->cap);
    const size_t used = (size_t) b->cap, d = (size_t) b->d;
    for (int k = 0; k < B_SCALARS; k++) b->x[k] = grow(b->x[k], used, (size_t) cap);
    b->par = grow(b->par, used * d, (size_t) cap * d);
    b->try = grow(b->try, used * d, (size_t) cap * d);
    b->cap = cap;
}

static SEXP path_vector(const double *x, int n)
{
    SEXP v = allocVector(REALSXP, n);
    if (n) memcpy(REAL(v), x, (size_t) n * sizeof(double));
    return v;
}

static SEXP path_matrix(const double *x, int n, int d)
{
    SEXP v = allocMatrix(REALSXP, n, d);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < d; j++)
            REAL(v)[i + (size_t) j * (size_t) n] = x[(size_t) i * (size_t) d + (size_t) j];
    return v;
}

/* fn0(par) and fn1(par) call the objective at the start and at the end, and at
   a trial point; both return the error object of try() after an error.
   shape: a numeric vector with the attributes of a trial point.
   iters: 1:iterlim. Returns the pieces from which trust_compat builds its
   value: status (0 usual, 1 error in the first call, 2 error at a trial
   point, 3 error in the last call), out, argument, converged, iterations,
   path. */
SEXP C_trust_compat(SEXP fn0, SEXP fn1, SEXP par, SEXP shape, SEXP rinit, SEXP rmax_,
                    SEXP parscale, SEXP iters, SEXP fterm_, SEXP mterm_,
                    SEXP minimize_, SEXP blather)
{
    const int d = LENGTH(par), minimize = asLogical(minimize_);
    const int rescale = parscale != R_NilValue;
    const int no_rmax = rmax_ == R_NilValue;  /* an error only when needed */
    const double rmax = no_rmax ? NA_REAL : asReal(rmax_), fterm = asReal(fterm_), mterm = asReal(mterm_);
    const double *ps = rescale ? REAL(parscale) : NULL;
    const size_t P = (size_t) d;
    double r = asReal(rinit);

    if (d < 1) error("parinit has no elements");
    if (minimize == NA_LOGICAL) error(NAN_COMPARISON);

    PROTECT_INDEX iout, itheta, itry;
    SEXP out, theta, try = R_NilValue, call;
    PROTECT_WITH_INDEX(theta = par, &itheta);
    PROTECT_WITH_INDEX(try, &itry);
    call = PROTECT(lang2(fn0, theta));
    PROTECT_WITH_INDEX(out = eval(call, R_GlobalEnv), &iout);

    const char *names[] = { "status", "out", "argument", "converged", "iterations",
                            "path", "" };
    SEXP ans = PROTECT(mkNamed(VECSXP, names));
    int status = 0, iiter = 0, terminate = 0, nblather = 0;
    path b = { asLogical(blather) == TRUE, 0, d, { NULL }, NULL, NULL };

    if (inherits(out, "try-error")) {
        status = 1;
        goto done;
    }

    double *x = (double *) R_alloc(P, sizeof(double));
    double *g = (double *) R_alloc(P, sizeof(double));
    double *gtry = (double *) R_alloc(P, sizeof(double));
    double *s = (double *) R_alloc(P, sizeof(double));
    double *bs = (double *) R_alloc(P, sizeof(double));
    double *B = (double *) R_alloc(tf_square(d), sizeof(double));
    double *Btry = (double *) R_alloc(tf_square(d), sizeof(double));
    tf_eig e;
    tf_eig_alloc(&e, d);

    double raw = check(out, minimize, d, gtry, Btry), rawsave = raw, f = 0.0;
    if (!R_FINITE(raw)) error("parinit not feasible");
    copy_finite(theta, x);

    int accept = 1;             /* is the current point a new one? */
    const R_xlen_t n = XLENGTH(iters);
    for (R_xlen_t it = 0; it < n; it++) {
        R_CheckUserInterrupt();
        iiter = TYPEOF(iters) == INTSXP ? INTEGER_ELT(iters, it) : (int) REAL_ELT(iters, it);
        path_room(&b, nblather + 1);
        if (b.on) {
            memcpy(b.par + (size_t) nblather * P, x, P * sizeof(double));
            b.x[B_R][nblather] = r;
            b.x[B_VAL][nblather] = accept ? raw : rawsave;
        }
        if (accept) {
            double *t = B; B = Btry; Btry = t;
            t = g; g = gtry; gtry = t;
            f = rawsave = raw;
            if (rescale) {
                for (size_t j = 0; j < P; j++) {
                    for (size_t i = 0; i < P; i++) B[i + j * P] /= ps[i] * ps[j];
                    g[j] /= ps[j];
                }
            }
            if (!minimize) {
                for (size_t i = 0; i < P * P; i++) B[i] = -B[i];
                for (size_t i = 0; i < P; i++) g[i] = -g[i];
                f = -f;
            }
            for (size_t i = 0; i < P * P; i++)
                if (!R_FINITE(B[i])) error("infinite or missing values in 'x'");
            tf_eig_decompose(&e, B, g);
        }

        double lambda;
        int type;
        const int code = tf_eig_step(&e, r, pow(DBL_EPSILON, 0.25) / 2.0, 1, s, &lambda, &type);
        if (code == TF_NAN) error(NAN_COMPARISON);
        if (code == TF_NOROOT) warning("_NOT_ converged in %d iterations", 1000);

        tf_matvec(d, B, s, bs);
        long double sum = 0.0;
        for (size_t i = 0; i < P; i++) sum += s[i] * (g[i] + bs[i] / 2);
        const double preddiff = (double) sum;

        REPROTECT(try = duplicate(shape), itry);
        for (size_t i = 0; i < P; i++)
            REAL(try)[i] = rescale ? x[i] + s[i] / ps[i] : x[i] + s[i];
        /* a copy of the numbers, in case the objective writes into its argument */
        double *xt = e.w;
        memcpy(xt, REAL(try), P * sizeof(double));

        SETCAR(call, fn1);
        SETCADR(call, try);
        REPROTECT(out = eval(call, R_GlobalEnv), iout);
        if (inherits(out, "try-error")) {
            status = 2;
            break;
        }
        raw = check(out, minimize, d, gtry, Btry);
        const double ftry = minimize ? raw : -raw;
        double rho = (ftry - f) / preddiff;
        if (ftry < R_PosInf) {
            const double a = fabs(ftry - f), m = fabs(preddiff);
            terminate = a < fterm || m < mterm;
            if (!terminate && (ISNAN(a) || ISNAN(m) || ISNAN(fterm) || ISNAN(mterm)))
                error(NAN_COMPARISON);
        } else {
            terminate = 0;
            rho = R_NegInf;
        }
        int move = 0;
        if (terminate) {
            /* without a decrease, accept keeps its value, as in trust */
            if (ftry < f) accept = move = 1;
        } else {
            if (ISNAN(rho)) error(NAN_COMPARISON);
            if (rho < 0.25) {
                accept = 0;
                r = r / 4;
            } else {
                accept = move = 1;
                if (rho > 0.75 && type != TF_NEWTON) {
                    if (no_rmax) error("argument \"rmax\" is missing, with no default");
                    r = 2 * r < rmax ? 2 * r : rmax;
                }
            }
        }
        if (b.on) {
            memcpy(b.try + (size_t) nblather * P, xt, P * sizeof(double));
            b.x[B_VALTRY][nblather] = raw;
            b.x[B_ACCEPT][nblather] = accept;
            b.x[B_PRED][nblather] = preddiff;
            b.x[B_NORM][nblather] = tf_norm(d, s);
            b.x[B_TYPE][nblather] = type;
            b.x[B_RHO][nblather] = rho;
        }
        nblather++;
        if (move) {
            memcpy(x, xt, P * sizeof(double));
            REPROTECT(theta = try, itheta);
        }
        if (terminate) break;
    }

    if (status == 2) {
        REPROTECT(theta = try, itheta);
    } else {
        SETCAR(call, fn0);
        SETCADR(call, theta);
        REPROTECT(out = eval(call, R_GlobalEnv), iout);
        if (inherits(out, "try-error")) status = 3;
        else check(out, minimize, d, gtry, Btry);
    }

    if (b.on) {
        const char *bn[] = { "argpath", "argtry", "steptype", "accept", "r", "rho",
                             "valpath", "valtry", "preddiff", "stepnorm", "" };
        /* an error at a trial point leaves the first part of its row */
        const int nt = nblather, np = nblather + (status == 2);
        SEXP v = PROTECT(mkNamed(VECSXP, bn));
        SET_VECTOR_ELT(v, 0, path_matrix(b.par, np, d));
        SET_VECTOR_ELT(v, 1, path_matrix(b.try, nt, d));
        SET_VECTOR_ELT(v, 2, path_vector(b.x[B_TYPE], nt));
        SET_VECTOR_ELT(v, 3, path_vector(b.x[B_ACCEPT], nt));
        SET_VECTOR_ELT(v, 4, path_vector(b.x[B_R], np));
        SET_VECTOR_ELT(v, 5, path_vector(b.x[B_RHO], nt));
        SET_VECTOR_ELT(v, 6, path_vector(b.x[B_VAL], np));
        SET_VECTOR_ELT(v, 7, path_vector(b.x[B_VALTRY], nt));
        SET_VECTOR_ELT(v, 8, path_vector(b.x[B_PRED], nt));
        SET_VECTOR_ELT(v, 9, path_vector(b.x[B_NORM], nt));
        SET_VECTOR_ELT(ans, 5, v);
        UNPROTECT(1);
    }

done:
    SET_VECTOR_ELT(ans, 0, ScalarInteger(status));
    SET_VECTOR_ELT(ans, 1, out);
    SET_VECTOR_ELT(ans, 2, theta);
    SET_VECTOR_ELT(ans, 3, ScalarLogical(terminate));
    SET_VECTOR_ELT(ans, 4, ScalarInteger(iiter));
    UNPROTECT(5);
    return ans;
}
