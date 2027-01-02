# trustFast: specification, draft v0.14

Written by claude (syn-funding-cctsi-A), 2027-01-01, from a conversation with the PI, Marcus Waldman. **(PI)** marks what the PI asked for or agreed to. Everything else is a proposal, pending the PI. The package is built and reviewed; **section 12 lists what the build and the review changed, and the measurements.** Versions 0.2 and 0.6 each had an adversarial review by Fable. The second said "ready after listed fixes"; the fixes are worked in here.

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

For a series of similar problems, pass the parameters of the previous result as `par` and its radius as `rinit`, but not below the radius of the first problem (section 12). No other feature is needed.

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
- **Returned:** parameters, value, gradient, Hessian, status, iterations, radius, number of calls of `fn` and of `hess`, length of the last step and whether it was on the boundary. A long last step, on the boundary or not, is the usual sign that no minimum exists (corrected, section 12).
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
   - **Boundary step.** If it exists and the step is too long: Newton's method on the length of the step, starting from lambda = 0, with one Cholesky factorization of B + lambda I each time (Moré and Sorensen 1983, doi:10.1137/0904038, checked against Crossref). It ends when the length is within 0.001 of the radius, relative.
   - **Fallback:** the eigendecomposition and the method of `trust`, with the "hard case", using the same code as `trust_compat`. It is used if the factorization fails; if the largest element of (B + lambda I)s + g exceeds 1e-6 times the largest element of g; or if 20 factorizations do not reach the radius. The decomposition is kept, so that a rejected step at the same point reuses it.
2. Value and gradient at the trial point. Worse than any number (+Inf when minimizing) or not a number, or a gradient that is not finite: reject. Infinitely good (-Inf when minimizing): error, the function has no minimum.
3. Ratio of the actual to the predicted decrease. When it is below 1/4 although both are at most `small` = 1e-12 x max(1, absolute value) in size, rounding may be the reason, and the gradients g0 and g1 at the two ends of the step s decide; s is then the difference of the two points as stored, and the predicted change the one for it. (Changed in v0.9 to v0.13, section 12.) Never accept a value more than `small` above the lowest one so far. Call the value *flat* if it is at most 10 x machine precision x max(1, absolute value) above the lowest one. Accept if one of these holds:
   - s'g1 is at most a quarter of the predicted change, and g1 is the same as g0 (within 1e-6, relative), or shorter, or the Hessian has a negative eigenvalue beyond rounding. For a convex function s'g1 is an upper bound of the true change. Every step that is short enough qualifies.
   - g1 is shorter than every gradient since the value last changed by more than `small`, and s'(g0 + g1)/2 is at least a quarter of the predicted change. This is for Newton steps, where s'g1 is about 0.

   Both only if the value is flat, or its change is above s'g1 and the Hessian has no such negative eigenvalue. A convex function cannot change by more than s'g1, so what is above it is rounding error or noise; a rise below it may be real.

   Under the first, at most 20 steps are accepted without a new shortest gradient, and 100 with the same gradient and a flat value. So the search ends, also where the gradient is nothing but rounding error.
4. Ratio below 1/4: reject, and set the radius to a quarter of **the length of the step**. (`trust` uses a quarter of the radius and can repeat the same step.) The Hessian is not asked for again. Stop with "no further progress" if a step is too short to change any parameter, or the radius is no longer a positive number. This says that the model at this point gives no usable step, not that no better point exists. There is no lower limit for the radius, and none for rejected steps in a row.
5. Otherwise accept (also by the gradient, step 3). If the ratio is above 3/4 and the step is not an interior Newton step: double the radius, up to `rmax`.
   After 3 accepted steps on the boundary in a row that each turn back on the one before (negative product) at an unchanged radius, all three with changes of at most `small` (step 3): set the radius to a quarter of the step. Such steps cross a narrow direction to and fro, and the others hardly move.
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

## 12. Changes and results from the build and the review (v0.9, 2027-01-01, claude, trustFast session)

**Review.** Fable reviewed the code, tests and documentation (commit 4428440): "ready after listed fixes", nothing critical. The fixes are worked in; nobody has reviewed them since.

**Changes after the review**
- **Stop at rounding level** (section 5, step 3). The old rule stopped whenever both changes were below 1e-12 x max(1, absolute value) and the gradient did not fall. With a large constant in the value (1e10), or a small factor on the function (1e-12), that stopped far from the minimum. Compared on test problems, the new rule converged as often as or more often than the old one everywhere. The simpler repair, a limit of 10 x machine precision x absolute value alone, was worse where the value cancels to about zero (25% to 67% converged against 100%).
- **Radius for a series of problems.** After "no further progress" the radius can be 1e-16, and a solve that starts from it ends at once. The advice is now `max(radius, first radius)`. The radius returned is still the true one.
- **Between the two hard cases** rounding could give a step that is not a number. `trust_fast` now takes the limit. `trust_compat` keeps the behavior of `trust`.
- **`rmax` may be missing** in `trust_compat` until it is needed, as in `trust`. Other differences for arguments of unusual types are in the help page.
- **Tests added** for all of this, for the acceptance limit of 1/4, for the check of the residual, and for a real interrupt.

**Added after the review:** `trust_fast` returns `n_fallback`, the number of steps found by the eigenvalue method, and `chol_ok`, whether the Hessian at the end has a Cholesky factorization. Not reviewed.

**Documentation, 2027-01-01:** a guide (`vignettes/trustFast.Rnw`) with a complete objective in C (`inst/examples/logit.c`, compiled and compared in the tests), and PDFs in `docs/`. Writing it showed an error in the earlier text: where no minimum exists, the last step is long but need not be on the boundary. In a logistic regression with perfect separation it was a Newton step of length 19.5.

**Second review (v0.10).** Codex (gpt-6.1-sol, read-only) reviewed commits 1d7563b, 72b4b08 and fc5dce7: "approve after listed fixes". All four findings were reproduced and are fixed:
- **Stop at rounding level, again.** With a large constant in the value, the rule of v0.9 could still stop a convex search at its start, because the largest gradient element can rise in a good step. In a convex quadratic the 2-norm of the gradient falls in every trust region step (the new gradient is -lambda s, the old one is at least lambda x length of s), so the rule of v0.10 used that norm, and shrank the radius before it gave up (replaced in v0.11, below). Compared on 23 kinds of invented problem, 60 each: where the value hides the steps (sum of sqrt(1 + u^2), a function with negative curvature, Rosenbrock's function; factor 1e-8 or 1e-9, constant 1e10) 0% converged before and 100% now; nowhere did fewer converge. **Ordinary problems take the same path, bit for bit** (logistic regression, entropy balancing with `gterm = 1e-10`, a function with negative curvature; 240 problems). With `gterm = 0`, where a search can only end at rounding level, the last steps can differ.
- **Very large or very small functions.** Squares of the gradient overflowed above about 1e154, and vanished below about 1e-162, in the eigenvalue method; the step was then zero. In v0.10 `trust_fast` divided eigenvalues and gradient by a common power of 2 first (replaced in v0.11). `trust_compat` keeps the behavior of `trust`.
- **`step_boundary`** is now also `TRUE` for a Newton step whose length equals the radius exactly.
- **Two gaps in the tests** (reset of the fallback count; growth of the radius at rounding level) are closed.

**Third review (v0.11).** Codex reviewed the fixes of v0.10 (commit c85ebef): "do not approve". All findings were reproduced. Two were new faults of v0.10:
- **A cycle in a convex problem.** v0.10 took s'(g0 + g1)/2 for the true change. That is exact for a quadratic only; a step uphill could pass, and alternate for ever with steps downhill.
- **Mixed scales.** Division by a common factor made small parts of the gradient vanish next to a very large Hessian.
- Two were older: a stop where the gradient stays the same while the function falls, and a stop after 10 rejected steps, which proves nothing.

The rule is now the one of section 5, step 3. Lengths whose squares overflow or vanish are computed from scaled numbers, each by its own scale; nothing else is scaled. Further problems showed that such rules can follow a gradient of pure rounding error to the iteration limit (fc5dce7 did in 1 of 60 cases, v0.10 in 5); the limits of 20 and 100 steps and the stop for steps that change no parameter prevent it.

| Test (invented problems) | fc5dce7 | v0.10 | v0.11 |
|---|---|---|---|
| Ordinary problems compared with fc5dce7: every point and every returned value | | identical (240; `step_boundary` not compared) | identical (600) |
| 1,500 random convex functions like those of the review, scales from 1e-12 to 1e2, constants up to 1e10: converged | 866 | 1,161 | 1,430 |
| 31 kinds of problem, 60 each: searches at the iteration limit | 1 | 5 | 0 |
| 1,600 searches with `gterm = 0` or with values that hide the steps (8 kinds, 200 each): at the limit of 1,000 iterations | 14 | | 3 |

Most of the 70 left are beyond what the numbers can resolve; in others the parameters differ in scale by many powers of 10, which is what `parscale` is for. Three of them converge with fc5dce7, two at rounding level. (This table is as measured then; v0.12 below.)

**Fourth review (v0.12).** Codex reviewed v0.11 (commit d15c55f): "do not approve", nothing of high severity. All findings were reproduced and are fixed:
- **Lower limit of the radius.** It was 4 x machine precision x max(1, length of the point), and stopped searches whose minimum is closer than that to a start at 0. Now only steps that change no parameter, or 40 rejections in a row, end the search.
- **Uphill steps.** v0.11 could accept a visible rise of the value of up to 1e-12 x max(1, absolute value). See step 3 for what counts as visible now. What is left: a function that is not convex, at a point where its Hessian shows no negative curvature, can rise by up to that much.
- **Smallest and largest numbers.** The root search for the multiplier ends at the smallest number there is, not at 2e-308; a step longer than the radius is shortened; differences of eigenvalues no longer overflow.
- **Tests** for all of this, for accepted values, and for infinite elements in a Newton step.
- **The problems behind the numbers here** are in `bench/convergence.R`.

| `bench/convergence.R` | fc5dce7 | v0.12 |
|---|---|---|
| `ordinary`: 600 problems, every point and every returned value | | identical |
| `random`: 1,500 convex functions, converged | 866 | 1,430 |
| `kinds`: 31 kinds, 60 each, at the iteration limit | 1 | 0 |
| `noise`: 8 kinds, 200 each, at the limit of 1,000 iterations | 14 | 3 |

Of the 1,500, fc5dce7 solves two that v0.12 does not (seeds 123 and 441; 510 and 686, named in the third review, converge now). Their parameters have scales from 1e-9 or 1e-6 to 5, and both are solved with `parscale`. So are all 14 of the 70 left in which single parameters have the different scales. In the other 56 the scales belong to directions across the parameters; `parscale` solves 15 of them. Where a search can only end at rounding level (`gterm = 0`), v0.12 calls `fn` more often before it gives up: 12 instead of 8 times in a logistic regression.

**Fifth review (v0.13).** Codex reviewed v0.12 (commit a2be7ee) and reproduced all its numbers: "do not approve", nothing of high severity. All findings were reproduced and are fixed; the last one is now described as what it is (section 5, step 4):
- **Uphill steps.** v0.12 used the step asked for. Where adding it to the parameters rounds parts of it away, the step made can lead uphill.
- **40 rejected steps in a row** ended a search that needs 55. This limit is gone. A wrong gradient at a start at 0 can now take about 500 calls of `fn` if `iterlim` allows them.
- **Seeds 123 and 441** went to and fro across one narrow direction. The rule for this in step 5 is new. They now take 72 and 102 iterations (fc5dce7: 484 and 105).
- **Smallest numbers next to the largest, and extreme radii,** in the eigenvalue method.

| `bench/convergence.R` | fc5dce7 | v0.13 |
|---|---|---|
| `ordinary`: 600 problems, every point and every returned value | | identical |
| `random`: seeds 1 to 1,500, converged | 866 | 1,448 |
| The same with seeds 1,501 to 4,500, not used for choosing the rule | 1,738 | 2,859 |
| `kinds`: 31 kinds, 60 each, at the iteration limit | 1 | 0 |
| `noise`: 8 kinds, 200 each, at the limit of 1,000 iterations | 14 | 1 |

600 further logistic regressions, with columns on scales up to 1e-3 to 1e3, took as many iterations as before.

**Sixth review (v0.14).** Codex reviewed v0.13 (commit d12c904): "approve after listed fixes". It marked each finding as plausible, unlikely or implausible in real use.
- **Fixed, plausible:** the rule for steps to and fro (section 5, step 5) also acted where the steps show in the value. There it could start a slow drift, and searches that fc5dce7 finishes in 144 iterations reached 1,000. It now acts only where the actual and the predicted change are at most `small`.
- **Tests added** for this, for the predicted change of the step that was made, for the limit of 20 steps, and for a multiplier above the largest number.
- **Known limits, not fixed.** Marked implausible, and far outside what an objective can resolve: (a) with a gradient of about 5e-324 the step can fail or be too short, (b) with a radius of about 1e-310 it can fail. Marked unlikely: (c) seed 3374 of `bench/convergence.R` converges with fc5dce7 in 763 iterations and now needs more than 1,000; its scales differ by 1e12, and its gradient at the start is already below 1e-10.

| `bench/convergence.R` | fc5dce7 | v0.14 |
|---|---|---|
| `ordinary`: 600 problems, every point and every returned value | | identical |
| `nonlinear`: 6,000 ordinary convex problems with narrow and broad directions, `gterm = 1e-10`, every point and every returned value | | identical (5,987 converge) |
| `random`: seeds 1 to 1,500, converged | 866 | 1,441 |
| `random`: seeds 1,501 to 4,500, converged | 1,738 | 2,845 |
| `kinds`: 31 kinds, 60 each, at the iteration limit | 1 | 0 |
| `noise`: 8 kinds, 200 each, at the limit of 1,000 iterations | 14 | 2 |

**Check of v0.14 (commit 8028ebd).** Codex: "approve", no new fault in the code, and at least as safe as fc5dce7 for the use in the study. Two remarks:
- The reset of the count after a rejected step had no test. It has one now (seed 189 of `bench/convergence.R`).
- `small` is a chosen limit, and not always the limit of what the value can show. For a value near 0 a change below 1e-12 can be exact; seed 123 shortens its radius at such a change. No harm from this was found.

**Changes in the build**
- **Root search in the fallback of `trust_fast`** goes on to rounding level. The tolerance of `uniroot` (1.2e-4, absolute) can be larger than lambda, and the length would then miss the radius by more than 0.001. `trust_compat` keeps the tolerance of `uniroot`.
- **Names on the objective's value.** If `objfun` returns a named value, `trust` carries the name into `rho`, `valpath` and `valtry`. `trust_compat` leaves it out.
- **`trust_compat` keeps a bug of `trust`:** maximizing with `blather = TRUE`, an error at the first trial point ends in "invalid argument to unary operator".
- **Path of `trust_compat`:** its memory grows by doubling, because `iterlim` can be far larger than the number of steps. All other memory is allocated once.
- **Hessian not finite at the start** is an error, as at any other point. "Not finite at the start" is for value and gradient.
- **Last step** in the value of `trust_fast` is the last accepted one.
- **Limits in the tests of the step** have an allowance for the rounding error of B s (4 x machine precision x norm of B x length). At condition number 1e12 to 1e15 that error is as large as the limits.
- **valgrind** 3.26, all tests that run the package: no invalid access, no use of uninitialized memory, nothing definitely lost. The one note (368 bytes "possibly lost") comes from the timer thread of the package cli, which testthat loads, and appears without this package too. The address and undefined behavior sanitizers of gcc found nothing either.
- **Without extended precision** (valgrind, arm64) sums in R carry more rounding error. If the value cancels to about zero in a sum of thousands of terms, that error can exceed the 1e-12 of section 5, and `trust_fast` may then end with "no further progress" at a gradient of 1e-8 to 1e-7. Otherwise the tests pass under valgrind as they do without it.

**Speed** (`bench/speed.R`, the code after the review, this workstation, one thread, load about 1 from other work; a run before the review gave the same within about 10%). Microseconds per solve, median over 50 problems (95th percentile). The logistic regressions have a penalty. Calls: mean per solve, `trust` and `trust_compat` / `fn` / `hess`.

| Problem | Parameters | Package alone: `trust` | `trust_compat` | `trust_fast` | Times faster | Whole solve: `trust` | `trust_compat` | `trust_fast` | Times faster | Calls |
|---|---|---|---|---|---|---|---|---|---|---|
| Logistic, few rows | 5 | 219 (289) | 68 (74) | 25 (28) | 9.0 | 363 (445) | 183 (202) | 94 (113) | 3.9 | 6.5 / 5.1 / 5.1 |
| | 20 | 549 (580) | 275 (286) | 48 (55) | 10.8 | 767 (812) | 470 (492) | 171 (193) | 4.2 | 7.7 / 6.3 / 6.3 |
| | 40 | 1196 (1393) | 869 (1004) | 111 (121) | 11.2 | 1522 (1753) | 1175 (1352) | 329 (359) | 4.6 | 8.4 / 7.0 / 7.0 |
| | 100 | 5877 (6486) | 5276 (5799) | 540 (553) | 10.8 | 7048 (7836) | 6392 (7055) | 1490 (1520) | 4.8 | 9.2 / 7.9 / 7.9 |
| Logistic, 2,000 rows | 5 | 217 (322) | 69 (81) | 25 (28) | 8.4 | 1014 (1267) | 838 (976) | 556 (673) | 1.6 | 6.7 / 5.3 / 5.3 |
| | 20 | 395 (414) | 224 (231) | 41 (46) | 9.6 | 1761 (2618) | 1554 (2397) | 1055 (1569) | 1.7 | 6.9 / 5.4 / 5.4 |
| | 40 | 904 (919) | 699 (710) | 77 (89) | 11.6 | 3176 (3272) | 2902 (2949) | 1615 (1950) | 2.0 | 7.0 / 5.4 / 5.4 |
| | 100 | 4510 (4588) | 4162 (4220) | 359 (368) | 12.6 | 10775 (12731) | 10284 (12910) | 5528 (7304) | 1.9 | 7.0 / 5.8 / 5.8 |
| Indefinite | 5 | 440 (627) | 95 (112) | 43 (52) | 10.6 | 555 (785) | 196 (238) | 110 (132) | 5.3 | 9.7 / 8.5 / 7.9 |
| | 40 | 2634 (3792) | 1539 (2256) | 909 (1284) | 2.8 | 2935 (4266) | 1817 (2636) | 1121 (1561) | 2.6 | 16.9 / 15.6 / 12.9 |

The goal of section 9 (5 times at 40 parameters, positive definite) is met. The stopping rules differ (gradient at most 1e-6 against change below 1.5e-8), and so do the numbers of steps.
