# trustFast

Local optimization of a function with known gradient and Hessian, by a trust
region method written in C. It starts from the R package
[trust](https://CRAN.R-project.org/package=trust) 0.1-9 by Charles J. Geyer.

| Function | Use it for |
|---|---|
| `trust_fast()` | New code. Value and gradient are separate from the Hessian, which is asked for only at the start and at accepted points |
| `trust_compat()` | Existing code that calls `trust::trust()`. Same arguments, value, stopping rules and sequence of steps |

The package contains no objective functions; you supply your own. It needs
nothing but R when running.

## Documentation

- [Guide (PDF)](docs/trustFast-guide.pdf): worked examples, how to read the result, an
  objective in C, and how the method works. With the package built from source
  including vignettes, also `vignette("trustFast")`.
- [Reference manual (PDF)](docs/trustFast-manual.pdf): the help pages, also
  `?trust_fast` and `?trust_compat` in R.

## Install

A C compiler is needed. From R, with the package `remotes`:

```r
remotes::install_github("marcus-waldman/trustFast")
```

or from a clone of this folder:

```bash
R CMD INSTALL .
```

## Use

A logistic regression with a small penalty. `fn` returns value and gradient, and
whatever else `hess` can use again, here the fitted probabilities:

```r
library(trustFast)
set.seed(1)
X <- cbind(1, matrix(rnorm(400), 100))
y <- rbinom(100, 1, plogis(X[, 2]))

fn <- function(b) {
  eta <- drop(X %*% b)
  pr <- plogis(eta)
  list(value = sum(log1p(exp(eta)) - y * eta) + sum(b^2) / 2,
       gradient = drop(crossprod(X, pr - y)) + b,
       pr = pr)
}
hess <- function(b, out) crossprod(X * sqrt(out$pr * (1 - out$pr))) + diag(5)

o <- trust_fast(fn, hess, rep(0, 5), rinit = 1, rmax = 100)
o$status   # "converged"
o$par
```

- **Check `status`.** Only `"converged"` means that the gradient is within `gterm`
  and the Hessian has no negative eigenvalue beyond rounding. The others are
  `"iteration limit"`, `"no further progress"` and `"not finite at the start"`.
- **"converged" does not prove that a minimum exists.** Where none exists, the
  gradient can still become small while the parameters grow. A long last step
  (`step_length`) is the usual sign, on the boundary of the trust region or not.
- **Failed Cholesky factorizations** do no harm: the step then comes from the
  eigenvalue method. `n_fallback` counts such steps, and `chol_ok` tells whether
  the Hessian at the end has a factorization. For a nearly singular Hessian look at
  its eigenvalues; `chol_ok` can be `TRUE` there.
- **Only the lower triangle of the Hessian is read.**
- **A series of similar problems:** start from the last result, with
  `par = last$par` and `rinit = max(last$radius, r0)`, where `r0` is the radius you
  would use without it. After `"no further progress"` the radius can be as small
  as rounding error, and a solve that starts from it ends at once.
- **An objective in C:** call it with `.Call` inside `fn` and `hess`. The guide has a
  complete example, [inst/examples/logit.c](inst/examples/logit.c).

## Coming from `trust`

Without other changes, replace `trust(` by `trust_compat(`. To gain the most, move
to `trust_fast`:

| `trust` | `trust_fast` |
|---|---|
| `objfun` returns `value`, `gradient`, `hessian` | `fn` returns `value`, `gradient`; `hess` returns the matrix |
| `parinit` | `par` |
| `...` | none: use variables around the function |
| `fterm`, `mterm`: small change of the value | `gterm`: largest element of the gradient |
| `blather = TRUE` returns the path | `trace = TRUE` prints it |
| result `argument` | `par` |
| result `converged` | `status == "converged"` |
| value `NaN` is an error | the point is rejected |
| start not finite: error "parinit not feasible" | status `"not finite at the start"` |
| radius after a rejected step: a quarter of the radius | a quarter of the step length |
| an error in the objective is caught and returned | it stops the call |

An objective written for `trust` works without being split, at the price of
Hessians that are computed and not used:

```r
o <- trust_fast(objfun, function(x, out) out$hessian, parinit, rinit, rmax)
```

## Speed

Median time per solve compared with `trust`, 40 parameters, 50 invented problems,
one thread, one workstation:

| Problem | Time in the package alone | Whole solve |
|---|---|---|
| Logistic regression, few rows | 11 times faster | 4.6 times |
| Logistic regression, 2,000 rows | 12 times | 2.0 times |
| Hessian with many negative eigenvalues | 2.8 times | 2.6 times |

The more the objective itself costs, the smaller the gain. The stopping rules of
the two functions differ. All sizes are in [SPEC.md](SPEC.md), section 12; to
repeat the measurement (about a minute):

```bash
OPENBLAS_NUM_THREADS=1 Rscript bench/speed.R
```

## For developers

- `SPEC.md`: what the package must do and why, and what the build changed.
- `src/fast.c`, `src/compat.c`: the two solvers. `src/step.c`: the step.
  `src/root.c`: the root search. `src/linalg.c`: eigendecomposition and products.
- `bench/convergence.R`: invented problems, many of them very hard, for checking
  changes of the solver. `bench/speed.R`: speed.
- `tests/testthat/test-trust-record.R` records what `trust` does;
  `test-compat.R` compares the port with it. Tests use standard functions and
  invented data only.

```bash
R CMD build . && R CMD check --as-cran trustFast_*.tar.gz
```

The PDFs in `docs/` are built with `sh docs/build.sh`, which needs LaTeX and the
installed package. Run it after every change of the guide or the help pages.

## License

MIT. The algorithm, checks and return value of `trust_compat()`, and the
eigenvalue method of the step, are ported from `trust`, copyright 2005, 2008
Charles J. Geyer. See `LICENSE` and `DESCRIPTION`.
