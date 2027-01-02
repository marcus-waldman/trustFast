# trustFast 0.0.0.9000

First version, not released.

* Since commit fc5dce7: `trust_fast()` no longer stops early where a large constant in
  the value hides its changes, works for functions with very large, very small or very
  different scales, ends at once when a step is too short to change the point, and sets `step_boundary` for a Newton step that ends exactly on the radius.
  Searches whose steps show in the value take the same path as before. Commit c85ebef
  had a first version of these changes that could go round in circles, and d15c55f
  and a2be7ee ones that could accept small steps uphill.
* `trust_fast()` shortens the radius when steps go to and fro across a narrow direction
  and change the value by at most `1e-12 * max(1, |value|)`. In commit d12c904 it did so for all steps, which made some
  ordinary searches slow.

* `trust_compat()`: the function `trust()` of package trust 0.1-9 in C.
* `trust_fast()`: value and gradient separate from the Hessian, steps by Cholesky
  factorization, stopping rule on the gradient. The result tells how many steps
  needed the eigenvalue method (`n_fallback`) and whether the Hessian at the end has
  a Cholesky factorization (`chol_ok`).
* A guide, `vignette("trustFast")`, and an example of an objective in C,
  `system.file("examples", "logit.c", package = "trustFast")`.
