zero <- function(f, lower, upper, tol = .Machine$double.eps^0.25, maxit = 1000)
  .Call(trustFast:::C_zero, f, lower, upper, tol, maxit)

test_that("same root as uniroot, 1,000 invented cases", {
  set.seed(11)
  tol <- .Machine$double.eps^0.25
  d <- matrix(NA, 1000, 3)
  for (i in 1:1000) {
    p <- sample(2:8, 1)
    a <- rexp(p); b <- c(0, sort(rexp(p - 1, 0.1))); r <- exp(rnorm(1, 0, 2))
    f <- switch(i %% 3 + 1,
      function(x) sqrt(1 / sum((a / (b + x))^2)) - 1 / r,       # as in the boundary step
      function(x) (x - r) * (1 + a[1] * x^2),
      function(x) tanh(a[1] * (x - r)))
    up <- if (i %% 3 == 0) sqrt(sum(a^2)) / r * 1.01 else 3 * r
    low <- if (i %% 3 == 0) a[1] / r * 0.99 else 0
    u <- uniroot(f, c(low, up))$root
    z <- zero(f, low, up)
    exact <- uniroot(f, c(low, up), tol = 1e-14)$root
    d[i, ] <- c(abs(z[1] - u), abs(z[1] - exact), z[2])
  }
  expect_lte(max(d[, 1]), 2 * tol)
  expect_lte(max(d[, 2]), tol)
  expect_true(all(d[, 3] == 1))
})

test_that("zero tolerance, root at an end, too few iterations", {
  f <- function(x) x^2 - 2
  expect_equal(zero(f, 0, 2, tol = 0)[1], sqrt(2), tolerance = 1e-15)
  expect_equal(zero(function(x) x, 0, 1), c(0, 1))
  expect_equal(zero(f, 0, 2, tol = 0, maxit = 2)[2], 0)
})
