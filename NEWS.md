# trustFast 0.0.0.9000

First version, not released.

* Since commit fc5dce7: `trust_fast()` no longer stops early where a large constant in
  the value hides its changes, works for functions scaled by factors such as 1e200 or
  1e-200, and sets `step_boundary` for a Newton step that ends exactly on the radius.
  Searches whose steps show in the value take the same path as before.

* `trust_compat()`: the function `trust()` of package trust 0.1-9 in C.
* `trust_fast()`: value and gradient separate from the Hessian, steps by Cholesky
  factorization, stopping rule on the gradient. The result tells how many steps
  needed the eigenvalue method (`n_fallback`) and whether the Hessian at the end has
  a Cholesky factorization (`chol_ok`).
* A guide, `vignette("trustFast")`, and an example of an objective in C,
  `system.file("examples", "logit.c", package = "trustFast")`.
