# trustFast 0.0.0.9000

First version, not released.

* `trust_compat()`: the function `trust()` of package trust 0.1-9 in C.
* `trust_fast()`: value and gradient separate from the Hessian, steps by Cholesky
  factorization, stopping rule on the gradient. The result tells how many steps
  needed the eigenvalue method (`n_fallback`) and whether the Hessian at the end has
  a Cholesky factorization (`chol_ok`).
* A guide, `vignette("trustFast")`, and an example of an objective in C,
  `system.file("examples", "logit.c", package = "trustFast")`.
