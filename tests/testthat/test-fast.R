# fn and hess from an objective in the form of trust, with a record of calls
split <- function(f) {
  force(f)
  log <- new.env(); log$fn <- list(); log$hess <- list(); log$out <- list()
  list(log = log,
       fn = function(par) {
         log$fn <- c(log$fn, list(par))
         o <- f(par); c(o[names(o) != "hessian"], list(id = length(log$fn)))
       },
       hess = function(par, out) {
         log$hess <- c(log$hess, list(par)); log$out <- c(log$out, list(out))
         f(par)$hessian
       })
}
fast <- function(problem, ...) {
  names(problem)[1:4] <- c("f", "par", "rinit", "rmax")
  s <- split(problem$f); problem$f <- NULL
  o <- do.call(trust_fast, c(list(s$fn, s$hess), problem, list(...)))
  o$log <- s$log
  o
}
quadratic <- function(B, b) function(x)
  list(value = sum(x * (B %*% x)) / 2 + sum(b * x), gradient = drop(B %*% x) + b, hessian = B)
fourth <- function(x) list(value = sum(x^4), gradient = 4 * x^3, hessian = diag(12 * x^2, length(x)))

test_that("same end points as trust", {
  skip_if_not_installed("trust")
  for (name in setdiff(names(problems()), c("iterlim_2", "unequal", "ball"))) {
    a <- call_with(trust::trust, problems()[[name]], fterm = 1e-14, mterm = 1e-14)
    b <- fast(problems()[[name]], gterm = 1e-8)
    expect_equal(b$status, "converged", info = name)
    # the exact hard case has two solutions; the sign of an eigenvector decides
    d <- if (grepl("hard|tie", name)) abs(b$par) - abs(a$argument) else b$par - a$argument
    if (name != "tie_lowest") expect_lt(max(abs(d)), 1e-8, label = name)
    expect_equal(b$value, unname(a$value), tolerance = 1e-10, info = name)
  }
})

test_that("elements of the value", {
  o <- trust_fast(function(x) rosenbrock(x)[1:2], function(x) rosenbrock(x)$hessian,
                  c(a = 3, b = 1), 1, 5)
  expect_named(o, c("par", "value", "gradient", "hessian", "status", "iterations", "radius",
                    "n_fn", "n_hess", "n_fallback", "chol_ok", "step_length", "step_boundary"))
  expect_named(o$par, c("a", "b"))
  expect_equal(o[c("value", "gradient", "hessian")], rosenbrock(o$par), ignore_attr = TRUE)
  m <- fast(problems()$rosenbrock_max); n <- fast(problems()$rosenbrock)
  expect_equal(m$par, unname(n$par)); expect_equal(m$value, -n$value); expect_equal(m$hessian, -n$hessian)
})

test_that("one call of fn for each iteration, hess only at accepted points", {
  for (name in names(problems())) {
    o <- fast(problems()[[name]])
    L <- o$log
    expect_equal(c(o$n_fn, o$n_hess), c(length(L$fn), length(L$hess)), info = name)
    expect_equal(o$n_fn, o$iterations + 1, info = name)
    # every list handed to hess comes from the call of fn at that very point
    at <- vapply(L$out, `[[`, 0, "id")
    expect_identical(unname(L$hess), unname(L$fn[at]), info = name)
    # the accepted points: each better than the last (or equal up to rounding)
    v <- vapply(L$out, `[[`, 0, "value") * if (isFALSE(problems()[[name]]$minimize)) -1 else 1
    expect_true(all(diff(v) <= 1e-12 * pmax(1, abs(v[-1]))), info = name)
    expect_true(all(diff(at) >= 1), info = name)
    expect_equal(unname(L$hess[[length(L$hess)]]), unname(o$par), info = name)
  }
  expect_gt(o <- with(fast(problems()$rosenbrock_far), iterations + 1 - n_hess), 0)
})

test_that("hess without 'out' is called with the parameters only", {
  n <- 0
  o <- trust_fast(rosenbrock, function(...) { n <<- max(n, ...length()); rosenbrock(..1)$hessian },
                  c(3, 1), 1, 5)
  expect_equal(n, 1)
  expect_equal(o$status, "converged")
})

test_that("each call gets a new parameter vector", {
  kept <- list()
  o <- trust_fast(function(x) { kept <<- c(kept, list(x)); rosenbrock(x) },
                  function(x) rosenbrock(x)$hessian, c(3, 1), 1, 5)
  expect_equal(nrow(unique(do.call(rbind, kept))), length(kept))
})

test_that("radius", {
  # interior Newton step: not doubled
  o <- fast(list(quadratic(diag(2), c(-0.1, 0)), c(0, 0), 1, 10))
  expect_equal(o[c("iterations", "radius", "step_boundary", "step_length")],
               list(iterations = 1L, radius = 1, step_boundary = FALSE, step_length = 0.1))
  # boundary steps, all predictions exact: 1, 2, 4, then rmax
  o <- fast(list(quadratic(diag(2), c(-100, 0)), c(0, 0), 1, 5), iterlim = 4)
  expect_equal(vapply(o$log$fn, `[`, 0, 1), c(0, 1, 3, 7, 12), tolerance = 1e-3)
  expect_equal(o$radius, 5)
  # a rejected interior step of length 0.01 with radius 1: then 0.0025
  f <- function(x) list(value = if (x == 0) 0 else 1, gradient = 1, hessian = matrix(100))
  o <- fast(list(f, 0, 1, 1), iterlim = 3)
  expect_equal(unlist(o$log$fn), -c(0, 0.01, 0.01 / 4, 0.01 / 16), tolerance = 2e-3)
  expect_equal(o$radius, 0.01 / 64, tolerance = 2e-3)
  expect_equal(c(o$n_hess, o$step_length), c(1, 0))
})

test_that("start at a minimum, a saddle point, a maximum, a flat minimum", {
  o <- fast(list(rosenbrock, c(1, 1), 1, 5)); expect_equal(c(o$iterations, o$n_fn), c(0, 1))
  expect_equal(o$status, "converged")
  o <- fast(list(fourth, c(0, 0, 0), 1, 5)); expect_equal(o$iterations, 0)
  expect_equal(o$status, "converged")
  for (d in list(c(-1, 1), c(-1, -2), c(-1e-3, 1))) {
    o <- fast(list(quartic(d, c(0, 0)), c(0, 0), 0.1, 5), gterm = 1e-10)
    expect_equal(o$status, "converged")
    expect_equal(sort(abs(o$par)), sort(sqrt(pmax(0, -d))), tolerance = 1e-5)
  }
})

test_that("values that are not finite", {
  for (bad in list(Inf, NaN, NA_real_, NA)) {
    o <- trust_fast(failing(rosenbrock, 2, function(o) list(value = bad)),
                    function(x) rosenbrock(x)$hessian, c(3, 1), 1, 5)
    expect_equal(o$status, "converged")
    o <- fast(list(function(x) list(value = bad), 1, 1, 5))
    expect_equal(o$status, "not finite at the start")
    expect_equal(c(o$n_fn, o$n_hess), 1:0)
  }
  o <- trust_fast(failing(rosenbrock, 2, function(o) { o$gradient[2] <- NaN; o }),
                  function(x) rosenbrock(x)$hessian, c(3, 1), 1, 5)
  expect_equal(o$status, "converged")
  expect_equal(fast(problems()$ball)$status, "converged")
  f <- function(x) list(value = if (x > 2) -Inf else -x, gradient = -1, hessian = matrix(0))
  expect_error(fast(list(f, 0, 1, 5)), "no minimum")
  expect_error(fast(list(negate(f), 0, 1, 5), minimize = FALSE), "no maximum")
})

test_that("rounding noise ends the search before the iteration limit", {
  for (seed in 1:30) for (size in c(1e-13, 1e-10, 1e-6)) {
    set.seed(seed)
    f <- logistic(5, seed)
    noisy <- function(x) { o <- f(x); o$value <- o$value + size * runif(1, -1, 1); o }
    o <- fast(list(noisy, rep(0, 5), 1, 100), gterm = 1e-13, iterlim = 200)
    expect_true(o$status %in% c("no further progress", "converged"), info = paste(seed, size))
    expect_lt(max(abs(o$gradient)), sqrt(size) * 100)
  }
})

test_that("each status", {
  expect_equal(fast(problems()$iterlim_2)$status, "iteration limit")
  expect_equal(fast(problems()$iterlim_2)$iterations, 2)
  expect_equal(fast(list(rosenbrock, c(3, 1), 1, 5, iterlim = 0))$iterations, 0)
  # the gradient is wrong, so no step helps
  wrong <- function(x) list(value = sum(x^2), gradient = -2 * x - 1, hessian = diag(2, 2))
  o <- fast(list(wrong, c(1, 1), 1, 5)); expect_equal(o$status, "no further progress")
  expect_lt(o$iterations, 60)
})

test_that("no minimum: the last step is long and on the boundary", {
  o <- fast(list(function(x) list(value = exp(-x), gradient = -exp(-x), hessian = matrix(exp(-x))),
                 0, 0.1, 1e3))
  expect_equal(o$status, "converged")
  o <- fast(list(function(x) list(value = -x, gradient = -1, hessian = matrix(0)), 0, 1, 1e3))
  expect_equal(o[c("status", "step_boundary", "radius")],
               list(status = "iteration limit", step_boundary = TRUE, radius = 1e3))
})

test_that("parscale: the same as solving the scaled problem", {
  ps <- c(4, 0.5)
  scaled <- function(y) { o <- rosenbrock(y / ps)
    list(value = o$value, gradient = o$gradient / ps, hessian = o$hessian / outer(ps, ps)) }
  a <- fast(list(rosenbrock, c(3, 1), 1, 5), parscale = ps)
  b <- fast(list(scaled, c(3, 1) * ps, 1, 5))
  expect_equal(a$par, b$par / ps); expect_equal(a$iterations, b$iterations)
  expect_equal(a$radius, b$radius)
})

test_that("logistic regression against glm", {
  for (p in c(3, 10)) {
    f <- logistic(p, p, 200); d <- attr(f, "data")
    o <- fast(list(f, rep(0, p), 1, 100), gterm = 1e-9)
    g <- glm.fit(d$X, d$y, family = binomial(), control = glm.control(epsilon = 1e-15, maxit = 50))
    expect_lt(max(abs(o$par - g$coefficients)), 1e-8)
  }
})

test_that("a start from the last result", {
  a <- fast(problems()$logistic39)
  b <- fast(list(logistic(39, 3), a$par, a$radius, 100))
  expect_equal(c(b$iterations, b$n_fn, b$n_hess), c(0, 1, 1))
})

test_that("the upper triangle is not read", {
  f <- function(x) { o <- rosenbrock(x); o$hessian[1, 2] <- NaN; o }
  expect_identical(fast(list(f, c(3, 1), 1, 5))$par, fast(problems()$rosenbrock)$par)
})

test_that("integers are converted", {
  o <- trust_fast(function(x) list(value = 5L, gradient = c(0L, 0L)), function(x) diag(2L), c(1L, 2L), 1, 5)
  expect_equal(o$status, "converged"); expect_equal(o$par, c(1, 2))
  expect_error(trust_fast(function(x) list(value = 5L, gradient = c(0L, 0L)),
                          function(x) matrix(c(1L, NA, NA, 1L), 2), c(1, 2), 1, 5), "row 2, column 1")
})

test_that("clear errors for wrong returns", {
  h <- function(x) rosenbrock(x)$hessian
  run <- function(fn = rosenbrock, hess = h, ...) trust_fast(fn, hess, c(3, 1), 1, 5, ...)
  at <- function(k, how) failing(rosenbrock, k, how)
  for (k in c(1, 3)) {
    expect_error(run(at(k, function(o) stop("broken"))), "broken")
    expect_error(run(at(k, function(o) 1)), "must return a list")
    expect_error(run(at(k, function(o) NULL)), "must return a list")
    expect_error(run(at(k, function(o) unname(o))), "'value'")
    expect_error(run(at(k, function(o) o[-1])), "'value'")
    expect_error(run(at(k, function(o) { o$value <- "a"; o })), "'value'")
    expect_error(run(at(k, function(o) { o$value <- 1:2; o })), "length 1, not 2")
    expect_error(run(at(k, function(o) o[-2])), "'gradient'")
    expect_error(run(at(k, function(o) { o$gradient <- 1:3; o })), "length 2, not 3")
  }
  hk <- function(k, how) { i <- 0; function(x) { i <<- i + 1; if (i == k) how(h(x)) else h(x) } }
  for (k in c(1, 3)) {
    expect_error(run(hess = hk(k, function(H) stop("broken"))), "broken")
    expect_error(run(hess = hk(k, function(H) NULL)), "numeric matrix")
    expect_error(run(hess = hk(k, function(H) format(H))), "numeric matrix")
    expect_error(run(hess = hk(k, function(H) as.data.frame(H))), "numeric matrix")
    expect_error(run(hess = hk(k, function(H) c(H))), "2 by 2")
    expect_error(run(hess = hk(k, function(H) diag(3))), "2 by 2")
    expect_error(run(hess = hk(k, function(H) { H[2, 1] <- Inf; H })), "not finite in row 2, column 1")
  }
})

test_that("clear errors for wrong arguments", {
  run <- function(par = c(3, 1), rinit = 1, rmax = 5, ...)
    trust_fast(rosenbrock, function(x) rosenbrock(x)$hessian, par, rinit, rmax, ...)
  expect_error(run(numeric()), "at least one"); expect_error(run("a"), "numeric")
  expect_error(run(c(1, NA)), "finite"); expect_error(run(rinit = 0), "rinit")
  expect_error(run(rinit = 6), "rinit"); expect_error(run(rinit = 1:2), "one number")
  expect_error(run(gterm = -1), "gterm"); expect_error(run(iterlim = NA), "one number")
  expect_error(run(parscale = 1), "parscale"); expect_error(run(parscale = c(1, 0)), "parscale")
  expect_error(run(minimize = NA), "TRUE or FALSE"); expect_error(run(trace = 1), "TRUE or FALSE")
  expect_equal(run(iterlim = Inf, rmax = Inf)$status, "converged")
})

test_that("trace prints one line for each iteration", {
  o <- NULL
  out <- capture.output(o <- trust_fast(rosenbrock, function(x) rosenbrock(x)$hessian,
                                        c(-1.2, 1), 1, 5, trace = TRUE))
  expect_length(out, o$iterations + 2)
  expect_match(out, "rejected", all = FALSE)
})

test_that("the functions may call trust_fast themselves", {
  inner <- function(x) { fast(problems()$rosenbrock); rosenbrock(x) }
  expect_equal(fast(list(inner, c(3, 1), 1, 5))$par, c(1, 1))
})

test_that("an interrupt gets through", {
  skip_on_os("windows")
  press <- function() failing(rosenbrock, 3, function(o) { tools::pskill(Sys.getpid(), tools::SIGINT); o })
  h <- function(x) rosenbrock(x)$hessian
  for (run in list(function(f) trust_fast(f, h, c(3, 1), 1, 5), function(f) trust_compat(f, c(3, 1), 1, 5)))
    expect_equal(tryCatch({ run(press()); "missed" }, interrupt = function(e) "caught"), "caught")
  expect_equal(trust_fast(rosenbrock, h, c(3, 1), 1, 5)$status, "converged")
})

test_that("garbage collection at every allocation", {
  f <- logistic(3, 1, 20)
  want <- list(fast(list(f, rep(0, 3), 0.5, 10))$par, trust_compat(f, rep(0, 3), 0.5, 10, blather = TRUE))
  fn <- function(x) f(x)[1:2]; h <- function(x, out) f(x)$hessian
  gctorture(TRUE); on.exit(gctorture(FALSE))
  a <- trust_fast(fn, h, rep(0, 3), 0.5, 10)
  b <- trust_compat(f, rep(0, 3), 0.5, 10, blather = TRUE)
  gctorture(FALSE)
  expect_equal(list(a$par, b), want)
})

test_that("an objective for trust works without being split", {
  n <- 0
  f <- function(x) { n <<- n + 1; rosenbrock(x) }
  o <- trust_fast(f, function(x, out) out$hessian, c(3, 1), 1, 5)
  expect_equal(o$status, "converged")
  expect_equal(n, o$n_fn)
})

test_that("a step is accepted from a quarter of the predicted decrease on", {
  # from 0 the Newton step is 1 and the predicted decrease 1/2
  f <- function(q) function(x) list(value = if (x == 0) 0 else -q / 2, gradient = x - 1, hessian = matrix(1))
  for (q in c(0.01, 0.2, 0.249)) {
    o <- fast(list(f(q), 0, 2, 5), iterlim = 1)
    expect_equal(c(o$par, o$radius, o$n_hess), c(0, 0.25, 1))
  }
  for (q in c(0.251, 0.5, 2)) {
    o <- fast(list(f(q), 0, 2, 5), iterlim = 1)
    expect_equal(c(o$par, o$radius, o$n_hess), c(1, 2, 2))
  }
})

# value * k + c, with gradient and Hessian to match
change <- function(f, k = 1, c = 0) {
  force(f); force(k); force(c)
  function(x) { o <- f(x); list(value = o$value * k + c, gradient = o$gradient * k, hessian = o$hessian * k) }
}

test_that("a large constant or a small factor does not stop the search early", {
  for (start in list(c(3, 1), c(-1.2, 1))) {
    for (c in c(1e8, 1e10, -1e10)) {
      o <- fast(list(change(rosenbrock, c = c), start, 1, 5))
      expect_equal(o$status, "converged", info = paste(c))
      expect_equal(o$par, c(1, 1), tolerance = 1e-5)
    }
    for (k in c(1e-10, 1e-12, 1e-100, 1e100)) {
      o <- fast(list(change(rosenbrock, k), start, 1, 5), gterm = 1e-6 * k)
      expect_equal(o$status, "converged", info = paste(k))
      expect_equal(o$par, c(1, 1), tolerance = 1e-5)
    }
  }
})

test_that("a value that cancels to about zero, with a strict limit", {
  # few rows, so that the rounding error of the sum stays below 1e-12 also where
  # R has no extended precision (valgrind, arm64)
  for (seed in 1:20) {
    f <- logistic(5, seed, 200)
    v <- fast(list(f, rep(0, 5), 1, 100), gterm = 1e-4)$value
    o <- fast(list(change(f, c = -v), rep(0, 5), 1, 100), gterm = 1e-9)
    expect_equal(o$status, "converged", info = paste(seed))
  }
})

test_that("a very small radius at the start grows", {
  for (r in 10^-c(8, 13, 15))
    expect_equal(fast(list(rosenbrock, c(-1.2, 1), r, 5), iterlim = 200)$status, "converged")
})

test_that("a series of problems: the radius after an end without progress", {
  # as the help page advises: the last radius, but not below the first one
  bad <- 0
  for (seed in 1:20) {
    f <- logistic(5, seed, 200)
    noisy <- function(x) { o <- f(x); o$value <- o$value + 1e-8 * runif(1, -1, 1); o }
    a <- fast(list(noisy, rep(0, 5), 1, 100), gterm = 1e-9)
    bad <- bad + (a$radius < 1e-6)
    b <- fast(list(logistic(5, seed + 100, 200), a$par, max(a$radius, 1), 100))
    expect_equal(b$status, "converged")
  }
  expect_gt(bad, 0)
})

test_that("steps by the eigenvalue method are counted, and the last Cholesky reported", {
  what <- function(o) list(o$status, o$n_fallback, o$chol_ok)
  # positive definite everywhere, also with boundary steps and when maximizing
  expect_equal(what(fast(problems()$logistic20)), list("converged", 0L, TRUE))
  f <- quadratic(diag(2), c(-100, 0))
  expect_equal(what(fast(list(f, c(0, 0), 1, 5), iterlim = 4)), list("iteration limit", 0L, TRUE))
  expect_equal(what(fast(list(negate(f), c(0, 0), 1, 500), minimize = FALSE)), list("converged", 0L, TRUE))
  # never positive definite, every step rejected: each one counts
  f <- function(x) list(value = if (x == 0) 0 else 1, gradient = 1, hessian = matrix(-100))
  expect_equal(what(fast(list(f, 0, 1, 1), iterlim = 3)), list("iteration limit", 3L, FALSE))
  # one step away from a saddle point; the points after it are positive definite
  o <- fast(list(quartic(c(-1, 1), c(0, 0)), c(0, 0), 1, 5))
  expect_equal(what(o), list("converged", 1L, TRUE))
  # flat minimum: converged, but without a factorization
  expect_equal(what(fast(list(fourth, c(0, 0), 1, 5))), list("converged", 0L, FALSE))
  # the factorization exists, but its step is not accurate
  set.seed(1); Q <- qr.Q(qr(matrix(rnorm(25), 5)))
  B <- Q %*% (10^seq(0, -13, length.out = 5) * t(Q)); B <- (B + t(B)) / 2
  o <- fast(list(quadratic(B, rnorm(5)), rep(0, 5), 1e15, 1e16), iterlim = 1)
  expect_equal(o$n_fallback, 1L); expect_true(o$chol_ok)
  # hess never called
  expect_equal(what(fast(list(function(x) list(value = NaN), 1, 1, 5))),
               list("not finite at the start", 0L, NA))
})

test_that("a constant that hides all changes of the value does not stop the search", {
  # convex quadratic: the first step raises the largest gradient element, and
  # lowers the length of the gradient
  B <- diag(1e-8, 39); B[1:2, 1:2] <- 1e-11 * matrix(c(1, -2, -2, 5), 2)
  f <- quadratic(B, c(1e-8, 9e-9, rep(0, 37)))
  for (c in c(0, 1e10)) {
    o <- fast(list(change(f, c = c), rep(0, 39), 1, 1e6), gterm = 1e-10)
    expect_equal(o$status, "converged", info = paste(c))
    expect_equal(o$par, c(-6800, -2900, rep(0, 37)))
  }
  # convex, not quadratic: needs several shorter steps in a row
  for (seed in 1:20) {
    set.seed(seed); A <- matrix(rnorm(25), 5); m <- 20 * rnorm(5)
    f <- function(x) {
      u <- drop(A %*% (x - m)); d <- sqrt(1 + u^2)
      list(value = sum(d), gradient = drop(crossprod(A, u / d)), hessian = crossprod(A * d^-1.5))
    }
    o <- fast(list(change(f, 1e-8, 1e10), rep(0, 5), 1, 1e4), gterm = 1e-14, iterlim = 1000)
    expect_equal(o$status, "converged", info = paste(seed))
    expect_equal(o$par, m, tolerance = 1e-4)
  }
  # away from a saddle point, where the gradient has to rise
  o <- fast(list(change(quartic(c(-1, 1), c(0, 0)), 1e-8, 1e10), c(0, 0), 0.1, 5), gterm = 1e-14)
  expect_equal(o$status, "converged")
  expect_equal(abs(o$par), c(1, 0), tolerance = 1e-5)
})

test_that("the radius grows while the value hides the changes", {
  f <- function(x) list(value = 1e16 + 5e-13 * (x - 1e5)^2, gradient = 1e-12 * (x - 1e5),
                        hessian = matrix(1e-12))
  o <- fast(list(f, 0, 1, 1e6), gterm = 1e-10)
  expect_equal(o$status, "converged"); expect_equal(o$par, 1e5)
})

test_that("very large and very small functions", {
  # the first step is one of the eigenvalue method; squares of k are 0 or infinite
  f <- function(x) list(value = sum(x^4) / 4 + x[1], gradient = x^3 + c(1, rep(0, 38)),
                        hessian = diag(3 * x^2))
  for (k in c(1, 1e155, 1e200, 1e300, 1e-155, 1e-200, 1e-290)) {
    o <- fast(list(change(f, k), rep(0, 39), 1, 1e6), gterm = 1e-10 * k)
    expect_equal(o$status, "converged", info = paste(k))
    expect_equal(o$par, c(-1, rep(0, 38)), info = paste(k))
  }
  # indefinite: the same step for every factor, lambda in proportion
  B <- diag(c(-1, 2, 3)); g <- c(0.5, 1, -1); r <- c(0.1, 1, 10)
  step <- function(k) .Call(C_step, k * B, k * g, r)
  for (k in 2^c(-900, 600, 1000)) {
    expect_equal(step(k)$step, step(1)$step, info = paste(k))
    expect_equal(step(k)$lambda / k, step(1)$lambda, info = paste(k))
  }
})

test_that("a Newton step that ends exactly on the radius is on the boundary", {
  f <- quadratic(matrix(1), -1)
  flag <- function(r) unlist(fast(list(f, 0, r, 5), iterlim = 1)[c("step_length", "step_boundary", "radius")])
  expect_equal(flag(1), c(step_length = 1, step_boundary = 1, radius = 1))
  expect_equal(flag(1.01), c(step_length = 1, step_boundary = 0, radius = 1.01))
})

test_that("the fallback count starts anew with every step", {
  f <- function(x) list(value = x^4 / 4 - x^2 / 2, gradient = x^3 - x, hessian = matrix(3 * x^2 - 1))
  o <- fast(list(f, 0, 0.1, 1e6), gterm = 1e-10)
  expect_equal(o$n_fallback, 3L); expect_gt(o$iterations, 3L)
  expect_equal(o$status, "converged")
})

# the calls of the second and third review
study <- function(f, p = 39, ...) fast(list(f, rep(0, p), 1, 1e6), gterm = 1e-10, iterlim = 1000, ...)
logcosh <- function(z) abs(z) + log1p(exp(-2 * abs(z))) - log(2)

test_that("steps accepted by value and by gradient do not go round in circles", {
  # convex; the average of the two gradients takes steps uphill for downhill
  d <- 1e-5; k <- 1e-12; a <- 20; c0 <- acosh(sqrt(15)) / a
  f <- function(x) {
    u <- x[1] / d; z <- a * (u - c0)
    list(value = k * (0.75 / a * (logcosh(z) - logcosh(-a * c0)) - 0.25 * u) + sum(x[-1]^2) / 2,
         gradient = c(k / d * (0.75 * tanh(z) - 0.25), x[-1]),
         hessian = diag(c(k / d^2 * 0.75 * a / cosh(z)^2, rep(1, 38))))
  }
  o <- study(f)
  expect_equal(o$status, "converged"); expect_lt(o$iterations, 60)
  expect_equal(o$par[1] / d, c0 + atanh(1 / 3) / a, tolerance = 1e-3)
})

test_that("a gradient that stays the same does not stop the search", {
  A <- 1e-8; d <- 1e-10; m <- 0.1; L <- 1e5
  f <- function(x) {
    u <- x[1] - m; v <- sqrt(d^2 + u^2)
    list(value = A * (v - sqrt(d^2 + m^2)) + sum(x[-1]^2) / 2 - L * x[2],
         gradient = c(A * u / v, x[2] - L, x[-(1:2)]),
         hessian = diag(c(A * d^2 / v^3, rep(1, 38))))
  }
  o <- study(f)
  expect_equal(o$status, "converged"); expect_equal(o$par[1:2], c(m, L))
})

test_that("many rejected steps in a row do not stop the search", {
  A <- 1e-8; d <- 1e-14; m <- 1e-12
  f <- function(x) {
    z <- (x[1] - m) / d
    list(value = 1e10 + A * d * (logcosh(z) - logcosh(-m / d)) + sum(x[-1]^2) / 2,
         gradient = c(A * tanh(z), x[-1]), hessian = diag(c(A / d / cosh(z)^2, rep(1, 38))))
  }
  o <- study(f)
  expect_equal(o$status, "converged"); expect_equal(o$par[1] / m, 1, tolerance = 1e-3)
})

test_that("very different scales in one problem", {
  for (K in c(1, 1e165, 1e200, 1e300)) for (tiny in c(0, 1e-310)) {
    f <- function(x) list(value = x[1]^4 / 4 + x[1] + tiny * x[1]^2 / 2 + K * sum(x[-1]^2) / 2,
                          gradient = c(x[1]^3 + 1 + tiny * x[1], K * x[-1]),
                          hessian = diag(c(3 * x[1]^2 + tiny, rep(K, 38))))
    o <- study(f)
    expect_equal(o$status, "converged", info = paste(K, tiny))
    expect_equal(o$par, c(-1, rep(0, 38)), info = paste(K, tiny))
  }
  # a multiplier too large for a number is not a solution
  expect_error(.Call(C_step, matrix(0), 1e308, 0.1), "no usable step")
})

test_that("a gradient that is all rounding error ends the search", {
  # gterm = 0 cannot be reached; a duplicated column gives a flat direction
  for (seed in 1:40) {
    f <- logistic(5, seed, 200)
    P <- rbind(diag(5), c(0, 1, 0, 0, 0))
    flat <- function(b) {
      o <- f(drop(crossprod(P, b)))
      list(value = o$value, gradient = drop(P %*% o$gradient), hessian = P %*% o$hessian %*% t(P))
    }
    for (pr in list(list(f, rep(0, 5), 1, 100), list(flat, rep(0, 6), 1, 1e6))) {
      o <- fast(pr, gterm = 0, iterlim = 1000)
      expect_true(o$status != "iteration limit", info = paste(seed))
      expect_lt(max(abs(o$gradient)), 1e-10)
    }
  }
})

test_that("a step too short to change the point ends the search without a call", {
  f <- function(x) list(value = (x - 1e10)^2 * 5e5, gradient = 0.5, hessian = matrix(1e6))
  o <- fast(list(f, 1e10, 1, 5), gterm = 1e-3)
  expect_equal(o[c("status", "par", "n_fn", "iterations")],
               list(status = "no further progress", par = 1e10, n_fn = 1L, iterations = 1L))
})

test_that("a value that keeps rising is not followed", {
  # the gradient has the wrong sign; each step raises the value by little
  f <- function(x) list(value = 1e-13 * x, gradient = -1e-13, hessian = matrix(0))
  o <- fast(list(f, 0, 1, 1), gterm = 1e-20, iterlim = 1000)
  expect_equal(o$status, "no further progress")
  expect_lt(o$value, 1.2e-12)
})

test_that("negative curvature and a gradient that is all rounding error", {
  # without a limit on steps that make no progress some of these never end
  for (seed in 1:200) {
    set.seed(seed); Q <- qr.Q(qr(matrix(rnorm(100), 10)))
    A <- Q %*% (seq(-2, 2, length.out = 10) * t(Q)); A <- (A + t(A)) / 2; b <- rnorm(10)
    f <- function(x) {
      z <- drop(A %*% x)
      list(value = sum(x^4) / 4 + sum(x * z) / 2 + sum(b * x), gradient = x^3 + z + b,
           hessian = A + diag(3 * x^2))
    }
    expect_equal(fast(list(f, rep(0, 10), 1, 100), gterm = 0, iterlim = 300)$status,
                 "no further progress", info = paste(seed))
  }
})

test_that("the slope at the new point decides, not the average slope", {
  # steps of length 1 from 0 to 1, accepted by the value, and from 1 to 2, where the
  # value does not change; the gradient at 2 is shorter than at 1, not than at 0
  k <- 1e-13
  f <- function(g2) function(x) list(value = c(0, -0.5, -0.5)[x + 1] * k,
                                     gradient = c(-1, -3, g2)[x + 1] * k, hessian = matrix(c(1, 3, 1)[x + 1] * k))
  end <- function(g2) fast(list(f(g2), 0, 1, 1), gterm = 0, iterlim = 2)$par
  expect_equal(end(-1), 2)      # still falls at 2
  expect_equal(end(2), 1)       # rises at 2, although the average slope is negative
})

# values at the accepted points, in order
accepted <- function(f, ...) {
  v <- c()
  o <- trust_fast(f, function(x, out) { v <<- c(v, out$value); out$hessian }, ...)
  expect_equal(o$status, "converged")
  v
}

test_that("no step is accepted whose value visibly rises", {
  cycle <- function(k, c) {
    d <- 1e-5; a <- 20; c0 <- acosh(sqrt(15)) / a
    function(x) {
      u <- x[1] / d; z <- a * (u - c0)
      list(value = c + k * (0.75 / a * (logcosh(z) - logcosh(-a * c0)) - 0.25 * u) + sum(x[-1]^2) / 2,
           gradient = c(k / d * (0.75 * tanh(z) - 0.25), x[-1]),
           hessian = diag(c(k / d^2 * 0.75 * a / cosh(z)^2, rep(1, 38))))
    }
  }
  eps <- .Machine$double.eps
  v <- accepted(cycle(1e-12, 0), rep(0, 39), 1, 1e6, gterm = 1e-10, iterlim = 1000)
  expect_lt(max(diff(v)), 10 * eps)
  v <- accepted(cycle(1e-10, -600), rep(0, 39), 1, 1e6, gterm = 1e-10, iterlim = 1000)
  expect_lt(max(diff(v)), 6000 * eps)
  # negative curvature at the start; the value rises on the way to 1
  f <- function(x) list(value = 1e-12 * (-x^2 / 2 + 2 * x^4 - 8 * x^6 / 6 + x^8 / 16),
                        gradient = 1e-12 * (-x + 8 * x^3 - 8 * x^5 + x^7 / 2),
                        hessian = matrix(1e-12 * (-1 + 24 * x^2 - 40 * x^4 + 3.5 * x^6)))
  expect_lt(max(diff(accepted(f, 0, 1, 10, gterm = 1e-10 * 1e-8))), 10 * eps)
})

test_that("noise in the value is not taken for a rise", {
  # Newton steps close to the minimum, where the value only shows noise
  n <- 0
  for (seed in 1:30) {
    f <- logistic(5, seed, 200)
    noisy <- function(x) { o <- f(x); o$value <- o$value + 1e-11 * runif(1, -1, 1); o }
    o <- fast(list(noisy, rep(0, 5), 1, 1e6), gterm = 1e-9)
    expect_equal(o$status, "converged", info = paste(seed)); n <- n + o$n_hess
  }
  expect_lt(n / 30, 7)
})

test_that("the radius may become far smaller than the parameters' unit", {
  A <- 1e-7; d <- 1e-16; z0 <- atanh(0.945)
  f <- function(x) {
    z <- x[1] / d + z0
    list(value = -600 + A * d * (logcosh(z) - logcosh(z0) - 0.88 * x[1] / d) + sum(x[-1]^2) / 2,
         gradient = c(A * (tanh(z) - 0.88), x[-1]), hessian = diag(c(A / d / cosh(z)^2, rep(1, 38))))
  }
  o <- study(f)
  expect_equal(o$status, "converged")
  expect_equal(o$par[1] / d, atanh(0.88) - z0, tolerance = 0.01)
  # a gradient that is wrong at 0, where every step changes the point
  o <- fast(list(function(x) list(value = abs(x), gradient = 1, hessian = matrix(1)), 0, 1, 5), iterlim = 1000)
  expect_equal(o$status, "no further progress")
})

test_that("steps near the largest and the smallest numbers", {
  step <- function(B, g, r) .Call(C_step, B, g, r)
  want <- step(diag(c(1, 0)), c(1, 1), 1)
  for (k in c(1e-308, 1e-310)) {                # multipliers with few digits
    o <- step(diag(c(k, 0)), c(k, k), 1)
    expect_equal(o$step, want$step, tolerance = 1e-6, info = paste(k))
    expect_equal(o$lambda / k, want$lambda, tolerance = 1e-6, info = paste(k))
  }
  expect_lte(sqrt(sum(step(diag(c(1e-320, 0)), c(1e-320, 1e-320), 1)$step^2)), 1.001)
  # the difference of the eigenvalues is above the largest number
  expect_equal(step(diag(c(-1e308, 1e308)), c(1, 1e308), 1)$step[, 1], -c(sqrt(0.75), 0.5))
  # the Newton step has infinite elements: the boundary step is the answer
  Q <- matrix(c(1, 1, 1, 1, 1, -1, 1, -1, 1, 1, -1, -1, 1, -1, -1, 1), 4) / 2
  g <- c(1, 1, 1, -1)
  expect_equal(step(Q %*% (c(1, 2, 3, 4) * 1e-310 * t(Q)), g, 1)$step[, 1], -g / 2)
})

test_that("five hard convex problems that an earlier version solved", {
  # seeds of bench/convergence.R
  random <- function(s) {
    set.seed(s)
    p <- sample(c(1, 2, 5), 1); m <- rnorm(p) * 10^runif(p, -6, 2)
    d <- pmax(abs(m), 1e-8) * 10^runif(p, -4, 1); A <- 10^runif(p, -9, -1)
    C <- sample(c(0, 0, 1, 1e5, 1e10), 1); K <- 10^sample(c(0, 0, -6, -12), 1)
    Q <- if (p > 1) qr.Q(qr(matrix(rnorm(p^2), p))) else matrix(1)
    if (s %% 2) Q <- diag(p)
    list(f = function(x) {
      u <- drop(crossprod(Q, x) - crossprod(Q, m)) / d
      H <- Q %*% (K * A / d / cosh(pmin(abs(u), 300))^2 * t(Q))
      list(value = C + K * sum(A * d * logcosh(u)), gradient = K * drop(Q %*% (A * tanh(u))),
           hessian = (H + t(H)) / 2)
    }, p = p, d = d, limit = 1e-4 * K * min(A))
  }
  for (s in c(107, 123, 441, 510, 686)) {
    P <- random(s)
    o <- fast(list(P$f, rep(0, P$p), 1, 1e6), gterm = P$limit, iterlim = 1000)
    expect_equal(o$status, "converged", info = paste(s))
    # 123 and 441: steps to and fro across the narrowest direction
    if (s %in% c(123, 441)) expect_lt(o$iterations, 200)
  }
  # a rejected step ends a series of steps to and fro: here one comes in between, and the
  # radius would be a quarter of this if the steps before it still counted
  P <- random(189)
  o <- fast(list(P$f, rep(0, P$p), 1, 1e6), gterm = P$limit, iterlim = 10)
  expect_equal(o$radius, 0.125, tolerance = 0.01)
  # the same with parscale, and the limit for the gradient as it was
  P <- random(441)
  o <- fast(list(P$f, rep(0, P$p), 1, 1e6), gterm = P$limit * min(P$d) / 10, iterlim = 1000,
            parscale = 1 / P$d)
  expect_lte(max(abs(o$gradient)), P$limit)
})

test_that("a step is never longer than the radius, and rejected steps end the search", {
  # the smallest numbers: the multiplier has one or two digits
  for (k in c(5e-324, 2e-323, 5e-323)) for (a in 0:1) {
    s <- .Call(C_step, diag(c(k, a * k)), c(k, k), 1)$step
    expect_lte(sqrt(sum(s^2)), 1.001)
  }
  # no step from 0 is any good, however short
  f <- function(x) list(value = if (x == 0) 0 else 1, gradient = 1, hessian = matrix(1))
  o <- fast(list(f, 0, 1, 1), iterlim = 1000)
  expect_equal(o[c("status", "par")], list(status = "no further progress", par = 0))
  expect_equal(fast(list(f, 1e-3, 1, 1), iterlim = 1000)$status, "no further progress")
})

test_that("the gradient decides along the step that was made, not the one asked for", {
  # rounding in par + step takes away two of its three parts; what is left leads uphill
  d <- 2^-53; X <- c(1, 1 / 32, 1); b <- c(-4.5083, 0.7613, 10.764)
  H <- matrix(c(17.01, -20, -12, -20, 32.01, 0, -12, 0, 32.01), 3)
  for (case in list(c(1e-13, 0), c(1e-10, -600))) {
    k <- case[1]
    f <- function(x) {
      u <- (x - X) / d
      list(value = case[2] + k * (sum(u * (H %*% u)) / 2 + sum(b * u)),
           gradient = k / d * (drop(H %*% u) + b), hessian = k * H / d^2)
    }
    o <- fast(list(f, X, 1, 1e6), gterm = 1e-10)
    expect_lte(o$value, case[2])
  }
})

test_that("more than 40 rejected steps in a row", {
  for (d in c(1e-28, 1e-30)) {
    f <- function(x) {
      z <- x[1] / d - 100
      list(value = logcosh(z) - logcosh(-100) + 1e-12 * sum(x^2) / 2,
           gradient = c(tanh(z) / d, rep(0, 38)) + 1e-12 * x,
           hessian = diag(c(1 / d^2 / cosh(z)^2 + 1e-12, rep(1e-12, 38))))
    }
    o <- study(f)
    expect_equal(o$status, "converged"); expect_equal(o$par[1] / d, 100)
  }
})

test_that("the smallest numbers next to the largest, and extreme radii", {
  step <- function(B, g, r) .Call(C_step, B, g, r)
  for (g in c(-5e-324, 5e-324, -1e-323)) {
    o <- step(diag(c(0, 1e301)), c(g, 0), 1)
    expect_equal(o$step[, 1], c(-sign(g), 0)); expect_lt(o$pred, 0)
  }
  # gradient zero, negative curvature: to the boundary, whatever the radius
  o <- step(matrix(-1e200), 0, 1e-200)
  expect_equal(abs(o$step[1]) / 1e-200, 1); expect_equal(o$pred / -5e-201, 1)
  o <- step(matrix(-1e-200), 0, 1e160)
  expect_equal(abs(o$step[1]) / 1e160, 1); expect_equal(o$pred / -5e119, 1)
})

test_that("steps to and fro that are visible in the value keep the radius", {
  # a narrow direction next to a broad one with a weak penalty. With a shorter radius
  # the broad one only drifts, and 1,000 iterations are not enough
  d <- 0.002084
  f <- function(x) {
    u <- (x[1] - 0.135) / d
    list(value = 0.43 * d * (logcosh(u) - logcosh(-0.135 / d)) + 0.0038 * (x[2]^2 - 250 * x[2]) / 2 +
           sum(x[-(1:2)]^2) / 2,
         gradient = c(0.43 * tanh(u), 0.0038 * (x[2] - 125), x[-(1:2)]),
         hessian = diag(c(0.43 / d / cosh(u)^2, 0.0038, rep(1, 37))))
  }
  o <- study(f)
  expect_equal(o$status, "converged"); expect_lt(o$iterations, 300)
  expect_equal(o$par[1:2], c(0.135, 125))
})

test_that("the predicted change is the one for the step that was made", {
  # only the second of three equal parts of the step survives rounding
  d <- 2^-53; X <- c(1, 1 / 32, 1); b <- c(0.4, 0.125, 0.4); k <- 1e-13
  f <- function(x) {
    u <- (x - X) / d
    list(value = -600 + k * (sum(u^2) / 2 + sum(b * u)), gradient = k / d * (u + b),
         hessian = diag(k / d^2, 3))
  }
  for (ps in list(NULL, c(2, 3, 4))) {
    o <- fast(list(f, X, 1, 1e6), gterm = 1e-10, iterlim = 1, parscale = ps)
    expect_equal((o$par - X) / d, c(0, -0.125, 0))
  }
})

test_that("steps without a new shortest gradient are limited in number", {
  # the value is too coarse, the gradient grows: nothing but the limit ends this
  f <- function(x) list(value = 1e10 - 1e-14 * (x + x^2 / 2), gradient = -1e-14 * (1 + x),
                        hessian = matrix(-1e-14))
  o <- fast(list(f, 0, 1, 1), gterm = 1e-20, iterlim = 1000)
  expect_equal(o$status, "no further progress"); expect_lt(o$iterations, 400)
})

test_that("a multiplier above the largest number, with negative curvature", {
  expect_error(.Call(C_step, matrix(-1e308), 1e308, 1), "no usable step")
})
