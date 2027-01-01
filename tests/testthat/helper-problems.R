# Standard test functions and invented data only. Every objective returns
# value, gradient and hessian in the form that trust::trust asks for.

rosenbrock <- function(x) {
  a <- x[1]; b <- x[2]
  list(value = 100 * (b - a^2)^2 + (1 - a)^2,
       gradient = c(-400 * a * (b - a^2) - 2 * (1 - a), 200 * (b - a^2)),
       hessian = matrix(c(1200 * a^2 - 400 * b + 2, -400 * a, -400 * a, 200), 2))
}

# The sum of x^4 / 4, a diagonal quadratic form and a linear term. With
# gradient zero in the coordinate of the lowest eigenvalue this gives the
# hard case exactly, because the eigenvectors are unit vectors.
quartic <- function(d, b) {
  force(d); force(b)
  function(x) list(value = sum(x^4) / 4 + sum(d * x^2) / 2 + sum(b * x),
                   gradient = x^3 + d * x + b,
                   hessian = diag(3 * x^2 + d, length(d)))
}

# Finite only inside the unit ball.
ball <- function(d) {
  mu <- 10 * seq_len(d)
  function(x) {
    o <- 1 - sum(x^2)
    if (o <= 0) return(list(value = Inf))
    list(value = sum(x * mu) - log(o), gradient = mu + 2 * x / o,
         hessian = 4 * outer(x, x) / o^2 + 2 * diag(d) / o)
  }
}

logistic <- function(p, seed, n = 10 * p) {
  set.seed(seed)
  X <- cbind(1, matrix(rnorm(n * (p - 1)), n))
  y <- rbinom(n, 1, plogis(drop(X %*% (rnorm(p) / sqrt(p)))))
  f <- function(b) {
    eta <- drop(X %*% b); pr <- plogis(eta)
    list(value = -sum(y * eta - log1p(exp(eta))),
         gradient = -drop(crossprod(X, y - pr)),
         hessian = crossprod(X * sqrt(pr * (1 - pr))))
  }
  attr(f, "data") <- list(X = X, y = y)
  f
}

negate <- function(f) { force(f); function(x) lapply(f(x), `-`) }

# One step of the path depends on the lower triangle only, another on the
# whole matrix; this makes the two differ.
unequal <- function(f, by = 1e-3) {
  force(f)
  function(x) {
    o <- f(x)
    if (!is.null(o$hessian))
      o$hessian[upper.tri(o$hessian)] <- o$hessian[upper.tri(o$hessian)] + by
    o
  }
}

# name = list(objfun, parinit, rinit, rmax, other arguments)
problems <- function() list(
  rosenbrock      = list(rosenbrock, c(3, 1), 1, 5),
  rosenbrock_far  = list(rosenbrock, c(-1.2, 1), 1, 5),
  rosenbrock_max  = list(negate(rosenbrock), c(3, 1), 1, 5, minimize = FALSE),
  rosenbrock_scale = list(rosenbrock, c(3, 1), 1, 5, parscale = c(2, 0.5)),
  rmax_reached    = list(rosenbrock, c(8, -6), 0.5, 1),
  unequal         = list(unequal(rosenbrock), c(3, 1), 1, 5),
  named           = list(rosenbrock, c(a = 3, b = 1), 1, 5),
  integer_start   = list(rosenbrock, c(3L, 1L), 1, 5),
  ball            = list(ball(5), rep(0, 5), 1, 100),
  not_convex      = list(quartic(c(-3, -1, 2), c(0.5, 0.2, 1)), c(0.1, 0, 0), 0.5, 10),
  hard_hard       = list(quartic(c(-2, 1, 3), c(0, 0.3, 0.2)), c(0, 0, 0), 1, 10),
  hard_easy       = list(quartic(c(-2, 1, 3), c(0, 30, 20)), c(0, 0, 0), 1, 10),
  hard_scale_max  = list(negate(quartic(c(-2, 1, 3), c(0, 0.3, 0.2))), c(0, 0, 0), 1, 10,
                         parscale = c(1, 2, 4), minimize = FALSE),
  tie_lowest      = list(quartic(c(-2, -2, 3), c(0, 0, 0.2)), c(0, 0, 0), 1, 10),
  logistic5       = list(logistic(5, 1), rep(0, 5), 1, 100),
  logistic20      = list(logistic(20, 2), rep(0, 20), 0.1, 100),
  logistic39      = list(logistic(39, 3), rep(0, 39), 1, 100),
  logistic_far    = list(logistic(10, 4), rep(2, 10), 0.3, 100),
  one_parameter   = list(quartic(1, 2), 3, 1, 10),
  iterlim_2       = list(rosenbrock, c(3, 1), 1, 5, iterlim = 2)
)

call_with <- function(optimizer, problem, ...) {
  names(problem)[1:4] <- c("objfun", "parinit", "rinit", "rmax")
  do.call(optimizer, c(problem, list(...)))
}

# An objective that misbehaves at call number `at`.
failing <- function(f, at, how) {
  force(f); force(how); i <- 0
  function(x) {
    i <<- i + 1
    if (i == at) how(f(x)) else f(x)
  }
}

# Value, warnings and error message of a call, for comparing two functions.
outcome <- function(expr) {
  w <- character()
  v <- suppressMessages(withCallingHandlers(
    tryCatch(list(value = expr), error = function(e) list(error = conditionMessage(e))),
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") }))
  c(v, list(warnings = w))
}
quietly <- function(expr) {
  old <- options(show.error.messages = FALSE); on.exit(options(old)); expr
}
