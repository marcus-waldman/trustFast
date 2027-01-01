# trustFast: specification, draft v0.8

Written by claude (syn-funding-cctsi-A), 2027-01-01, from a conversation with the PI, Marcus Waldman. **(PI)** marks what the PI asked for or agreed to. Everything else is a proposal, pending the PI. Steps 1 to 3 of section 10 are built; **section 12 lists what v0.8 changed and measured.** Versions 0.2 and 0.6 each had an adversarial review by Fable. The second said "ready after listed fixes"; the fixes are worked in here.

## 1. Purpose

A fast, general trust region optimizer as an R package, written in C **(PI)**. It starts from the R package `trust` 0.1-9 (Charles J. Geyer, MIT license).

**It contains no objective function of any project (PI).** The user supplies the objective. An objective that is itself written in C is called through an ordinary R function with `.Call` inside.

## 2. What makes it faster than `trust`

- **Cholesky instead of an eigendecomposition.** `trust` does a full eigendecomposition of the Hessian after every accepted step, also where a plain Newton step is then taken. A Newton step needs only one Cholesky factorization, and a step on the boundary about four. Microseconds per step, positive definite Hessians, one thread, workstation (`trials/`):

| Parameters | Eigendecomposition in R (us) | The same in C (us) | Newton step by Cholesky in C (us) | Boundary step by Cholesky in C (us) |
|---|---|---|---|---|
| 5 | 20 | 7 | 3 | 4 |
| 20 | 52 | 38 | 4 | 8 |
| 39 | 142 | 120 | 7 | 20 |
| 100 | 843 | 808 | 27 | 90 |

  In entropy balancing problems with 39 parameters, 94% to 100% of the steps were Newton steps from an ordinary start, and about 17% from a start that is far off.
- **The rest in C.** The root search for the boundary step takes about 35 us in R, and the checks and bookkeeping more. `trust` alone takes about 1.4 to 1.7 ms per solve with 39 parameters (5 to 8 steps). Moving the code to C without changing the eigendecomposition would leave most of that.
- **Fewer evaluations.** `trust` asks for value, gradient and Hessian at every trial point, also where the step is then rejected, and once more at the end. Here the Hessian is asked for only at the start and at accepted points, and nothing is computed twice. In a test problem with 39 parameters this means 6 Hessians per solve instead of 8 (not counting one of the 6, at the end point, gave the 5 of earlier drafts).

For a series of similar problems, pass the parameters and the radius of the previous result as `par` and `rinit`. No other feature is needed.

## 3. Scope

**First version:** the trust region method with exact Hessians; separate requests for value and gradient, and for the Hessian; a function that replaces `trust::trust`.

**Not in the first version:** BFGS with a switch to the exact Hessian (**PI**; rule kept in section 6), conjugate gradients, line searches, limited-memory updates, constraints, several threads, GPU, sparse matrices, a C interface for other packages (the solver is written so that one can be added).

## 4. Functions for the user

| Function | Purpose |
|---|---|
| `trust_compat(objfun, parinit, rinit, rmax, parscale, iterlim, fterm, mterm, minimize, blather, ...)` | Arguments, defaults, return value and stopping rules of `trust::trust`, for replacing it in old code and for comparison |
| `trust_fast(fn, hess, par, rinit, rmax, parscale, iterlim, minimize, gterm, trace)` | `fn(par)` returns a list with `value` and `gradient`; `hess` returns the Hessian |

**`trust_fast`:**
- **`gterm`** is the largest absolute element allowed in the gradient after division by `parscale`, the one the solver works with. Default 1e-6.
- **No `...`.** Data reach `fn` and `hess` through closures.
- **No repeated work in the user's function.** If `hess` has an argument named `out`, it is called as `hess(par, out = )` with the whole list that `fn` returned at that point, which may hold extra elements (for example weights). Otherwise it is called as `hess(par)`. The package keeps the lists of the current and the trial point apart, so `hess` always gets the one of its own point.
- **Only the lower triangle of the Hessian is read,** everywhere. The help page says so.
- **Returned:** parameters, value, gradient, Hessian, status, iterations, radius, number of calls of `fn` and of `hess`, length of the last step and whether it was on the boundary. A long last step on the boundary is the usual sign that no minimum exists.
- **Status:**
  - *converged*: the gradient is within `gterm` **and** the Hessian there is positive definite (Cholesky succeeds) or, failing that, its smallest eigenvalue is at least -p x machine precision x the largest in size. At a saddle point or a maximum the search therefore goes on, as in `trust`;
  - *iteration limit*;
  - *no further progress* (section 5);
  - *not finite at the start*.
- **No statement about existence.** Where a minimum does not exist, the gradient can still fall below the limit while the parameters grow. `trust` has the same property. The help page says so.

## 5. The solver

**State:** point, value, gradient, extra elements of `fn`, radius, Hessian B.

**Each iteration:**
1. Converged (section 4)? Stop. Otherwise solve the trust region problem for B:
   - **Newton step.** Cholesky factorization of B. If it exists and the step is inside the radius, take it.
   - **Boundary step.** If it exists and the step is too long: Newton's method on the length of the step, starting from lambda = 0, with one Cholesky factorization of B + lambda I each time (More and Sorensen; to be verified before the method is cited). It ends when the length is within 0.001 of the radius, relative.
   - **Fallback:** the eigendecomposition and the method of `trust`, with the "hard case", using the same code as `trust_compat`. It is used if the factorization fails; if the largest element of (B + lambda I)s + g exceeds 1e-6 times the largest element of g; or if 20 factorizations do not reach the radius. The decomposition is kept, so that a rejected step at the same point reuses it.
2. Value and gradient at the trial point. Worse than any number (+Inf when minimizing) or not a number, or a gradient that is not finite: reject. Infinitely good (-Inf when minimizing): error, the function has no minimum.
3. Ratio of the actual to the predicted decrease. When both are at most 1e-12 x max(1, absolute value) in size, the ratio means nothing: accept if the largest gradient element falls, otherwise stop with "no further progress".
4. Ratio below 1/4: reject, and set the radius to a quarter of **the length of the step**. (`trust` uses a quarter of the radius and can repeat the same step.) The Hessian is not asked for again. If the new radius is at most 4 x machine precision x max(1, length of the scaled point): stop with "no further progress".
5. Otherwise accept. If the ratio is above 3/4 and the step is not an interior Newton step: double the radius, up to `rmax`.
6. Hessian at the new point. Not finite: error.

The step is a C function of its own (B, g, radius in; step, lambda, type out) with an unexported R entry, so that tests can call it.

**Differences from `trust`, all intended:** the radius after a rejection, the stopping rule, and acceptance at rounding level.

**`trust_compat` is a faithful port,** also in what follows:
- **Eigendecomposition:** the LAPACK routine that R's `eigen` uses, on the lower triangle. The predicted decrease uses the full matrix, as there. No Cholesky.
- **Root search:** R does not offer its root finder to packages. The port has its own code for Brent's method, written from the published algorithm and not copied from R (R is under the GPL, this package under MIT), with `uniroot`'s default tolerance and limit.
- **Values:** +Inf when minimizing and -Inf when maximizing reject the step, and gradient and Hessian may then be missing. The opposite sign and NA are errors.
- **Errors in `objfun`** are caught, by `try` in an R wrapper, and returned as `trust` returns them: `error`, `argument`, `converged = FALSE`, `iterations`, with its warnings.
- **Return value:** all elements of a last call of `objfun` at the end point, signs as the user's function gives them, plus `argument`, `converged`, `iterations`, and with `blather` the ten elements of the path.
- **Where `trust` stops because a comparison is not a number** (possible with `fterm = mterm = 0`), the port stops with an error. C does not do this by itself.

## 6. For later: BFGS with a switch

The PI's rule: update by BFGS while predictions are good; when they become poor, one exact Hessian, then back to BFGS. Of use where a Hessian costs much more than value and gradient. In test problems with 39 parameters it cut exact Hessians from 5 to 2 per solve and raised calls of `fn` from 6 to 10.5; on hard problems it saved almost no Hessians and took about three times as many steps.

With s the step, y the change in gradient and B the approximation, checked in this order:

| Order | Situation | Action |
|---|---|---|
| 1 | Trial value not finite | Reject, shrink the radius. No new Hessian |
| 2 | Rejected, B not exact here | Exact Hessian at the current point, same radius |
| 3 | Rejected, B exact here | Shrink the radius |
| 4 | Accepted, ratio below 0.5 or above 1.5 | Exact Hessian at the new point |
| 5 | Accepted, s'y <= 1e-8 x length of s x length of y, or s'Bs <= 0 | Exact Hessian at the new point |
| 6 | Accepted, 10 updates since the last exact Hessian | Exact Hessian at the new point |
| 7 | Accepted otherwise | BFGS update |

At most one exact Hessian per point, so rows 2 and 3 cannot loop. The first Hessian is exact. No stop on a small predicted decrease while B is approximate. BFGS cannot describe a function that curves downward, so it would be an option and not the default.

## 7. Code rules

- C99, `.Call`, registered routines. BLAS and LAPACK that come with R. No dependencies when running.
- R's ordinary compiler flags. No `-ffast-math` (it removes the checks for infinite and missing values) and no `-march=native`.
- Same binary, same BLAS and same number of threads give the same result. The package does not set the number of threads.
- Working memory from `R_alloc` or protected R objects, never `malloc`, so that an error or interrupt in a user's function leaves nothing behind. All of it is allocated once, before the loop.
- A new parameter vector for each call of a user's function. Objects that change with the iterations are protected by index, so that the protection stack does not grow.
- Type, length and dimensions of every return are checked; integers are converted; zero parameters are refused; p x p is computed without overflow. **Gradient and Hessian are checked to be finite before any LAPACK call,** because LAPACK does not refuse bad input. `info` is checked after every call.
- The loop checks for a user interrupt in every iteration.
- License: MIT. Charles J. Geyer is named in DESCRIPTION as contributor and copyright holder for the code of `trust` (2005, 2008), with a comment that says what comes from him. LICENSE names both holders. To be checked against CRAN's rules before any release.
- **No patient data, real or derived, in the repository or the tests.** Standard test functions and invented data with fixed seeds only.

## 8. Tests

| What is tested | Passes if |
|---|---|
| `trust_compat` against `trust`: standard problems, not convex, maximizing, `parscale`, `rmax` reached, a Hessian with unequal triangles, a gradient orthogonal to the lowest eigenvector ("hard-hard" and "hard-easy" both occur) | Same sequence of accepted and rejected steps and of step types; with `fterm = mterm = 1e-14`, end points within 1e-8 on well-conditioned problems; same names and values of all returned elements |
| `trust_compat`: value +Inf, -Inf, NA; error in the first, a middle and the last call | Same return, warning or error as `trust` |
| Root search against `uniroot`, 1,000 invented cases | Same root within `uniroot`'s tolerance |
| The step, called by itself: condition numbers 1e2 to 1e15, indefinite, singular, hard case, radius from 0.9 to 1e-9 of the Newton length | The conditions of the problem hold: (B + lambda I)s = -g within 1e-6 of the size of g; lambda >= 0; B + lambda I not indefinite; length within 0.001 of the radius, or lambda = 0 and inside. Above condition number 1e12 and where rounding makes this impossible, the predicted decrease is at least 0.999 of that of the eigendecomposition. It always ends, and the type shows where the fallback was used |
| `trust_fast` against `trust`, positive definite Hessian at the minimum, `gterm = 1e-8` | End points within 1e-8 |
| Calls of `hess` | Exactly accepted steps plus one. After a rejected step the next call gets the list of its own point |
| Radius | A quarter of the step length after a rejection; no doubling after an interior Newton step |
| Start at a minimum; at a saddle; at a maximum; at the minimum of a sum of fourth powers | Stops at once; moves away; moves away; stops at once |
| A value with added rounding noise | Ends with "no further progress" or "converged", not at the iteration limit |
| A logistic regression against `glm` | Coefficients within 1e-8 |
| Each status | One case that triggers it |
| User function that stops, is interrupted, returns a wrong length or type, or a Hessian that is not finite | Clear error, no crash, no memory definitely lost by this package (valgrind); one toy run under `gctorture(TRUE)` |
| `R CMD check --as-cran` | No error, no warning |

## 9. Speed: how it is judged

One thread, ordinary flags, 5, 20, 40 and 100 parameters, at least 50 problems each, with a cheap objective and an expensive one. Reported: median and 95th percentile of the time in the package alone and of the whole solve, and the number of calls. Time in the package alone is measured with an objective that returns stored results. Goal for it: at least 5 times faster than `trust` at 40 parameters where the Hessian is positive definite. Where it is not, the eigendecomposition stays and little is gained.

## 10. Order of work

1. Git repository, package skeleton, tests that record what `trust` does.
2. `trust_compat` in C.
3. The step by itself, then `trust_fast`. Measure.
4. Code review by Fable, then documentation.

Each step ends with all tests passing.

## 11. Who builds it

Opus writes the code and Fable reviews it **(PI, 2027-01-01)**. The trustFast session directs the work. Codex is not used.

## 12. Changes and results from the build (v0.8, 2027-01-01, claude, trustFast session)

Not reviewed yet. Sections 1 to 11 are as in v0.7.

**Changes**
- **Root search in the fallback of `trust_fast`** goes on to rounding level. The tolerance of `uniroot` (1.2e-4, absolute) can be larger than lambda, and the length would then miss the radius by more than 0.001. `trust_compat` keeps the tolerance of `uniroot`.
- **Names on the objective's value.** If `objfun` returns a named value, `trust` carries the name into `rho`, `valpath` and `valtry`. `trust_compat` leaves it out.
- **`trust_compat` keeps a bug of `trust`:** maximizing with `blather = TRUE`, an error at the first trial point ends in "invalid argument to unary operator".
- **Path of `trust_compat`:** its memory grows by doubling, because `iterlim` can be far larger than the number of steps. All other memory is allocated once.
- **Hessian not finite at the start** is an error, as at any other point. "Not finite at the start" is for value and gradient.
- **Last step** in the value of `trust_fast` is the last accepted one.
- **Limits in the tests of the step** have an allowance for the rounding error of B s (4 x machine precision x norm of B x length). At condition number 1e12 to 1e15 that error is as large as the limits.
- **valgrind** is not installed here. In its place: address and undefined behavior sanitizers of gcc, all tests, nothing found. They do not show leaks; the package never calls `malloc`. valgrind is still to be run.

**Speed** (`bench/speed.R`, one run on this workstation, one thread, load about 2 from other work). Microseconds per solve, median over 50 problems (95th percentile). The logistic regressions have a penalty.

| Problem | Parameters | Package alone: `trust` | `trust_compat` | `trust_fast` | Times faster | Whole solve: `trust` | `trust_fast` | Times faster |
|---|---|---|---|---|---|---|---|---|
| Logistic, few rows | 5 | 230 (306) | 69 (76) | 25 (30) | 9.2 | 378 (481) | 97 (116) | 3.9 |
| | 20 | 562 (656) | 279 (308) | 51 (60) | 10.7 | 792 (915) | 183 (234) | 4.2 |
| | 40 | 1222 (1438) | 880 (1021) | 113 (132) | 11.1 | 1609 (1838) | 342 (377) | 4.5 |
| | 100 | 5958 (6706) | 5316 (5830) | 550 (591) | 10.7 | 7165 (8042) | 1512 (1565) | 4.7 |
| Logistic, 2,000 rows | 5 | 219 (328) | 69 (82) | 25 (28) | 8.4 | 1025 (1262) | 564 (682) | 1.6 |
| | 20 | 393 (412) | 224 (231) | 40 (46) | 9.5 | 1770 (1845) | 979 (1174) | 1.7 |
| | 40 | 910 (919) | 699 (709) | 77 (88) | 11.7 | 3176 (3244) | 1627 (1944) | 1.9 |
| | 100 | 4510 (4626) | 4151 (4226) | 357 (368) | 12.6 | 10834 (12585) | 5522 (7426) | 2.0 |
| Indefinite | 5 | 448 (628) | 95 (114) | 43 (54) | 10.8 | 566 (796) | 112 (135) | 5.3 |
| | 40 | 2625 (3826) | 1539 (2259) | 920 (1292) | 2.8 | 2966 (4321) | 1135 (1565) | 2.6 |

The goal of section 9 (5 times at 40 parameters, positive definite) is met. The stopping rules differ (gradient at most 1e-6 against change below 1.5e-8), and so do the numbers of steps.
