skip_if_not_installed("trust")

# trust carries a name of the objective's value (here "b", from a named
# parameter) into three vectors of the path. The port leaves that name out.
plain <- function(o) {
  for (k in intersect(c("rho", "valpath", "valtry"), names(o))) o[[k]] <- unname(o[[k]])
  o
}
both <- function(problem, ...) {
  list(trust = plain(call_with(trust::trust, problem, ...)),
       port = call_with(trust_compat, problem, ...))
}

test_that("same path as trust, and the same elements", {
  for (name in names(problems())) {
    o <- both(problems()[[name]], blather = TRUE)
    expect_identical(names(o$port), names(o$trust), info = name)
    expect_identical(lapply(o$port, attributes), lapply(o$trust, attributes), info = name)
    expect_identical(lapply(o$port, typeof), lapply(o$trust, typeof), info = name)
    for (k in c("steptype", "accept", "iterations", "converged"))
      expect_identical(o$port[[k]], o$trust[[k]], info = paste(name, k))
    expect_equal(o$port, o$trust, tolerance = 1e-3, info = name)
  }
})

test_that("same end points with narrow stopping rules", {
  for (name in setdiff(names(problems()), c("iterlim_2", "ball"))) {
    o <- both(problems()[[name]], fterm = 1e-14, mterm = 1e-14)
    expect_lt(max(abs(o$port$argument - o$trust$argument)), 1e-8, label = name)
    expect_identical(names(o$port), names(o$trust))
  }
})

test_that("without blather, and with arguments passed on", {
  f <- function(x, shift, scale = 1) {
    o <- rosenbrock(x - shift)
    o$value <- o$value * scale; o$gradient <- o$gradient * scale; o$hessian <- o$hessian * scale
    o$extra <- "kept"
    o
  }
  a <- trust::trust(f, c(3, 1), 1, 5, shift = 1, scale = 2)
  b <- trust_compat(f, c(3, 1), 1, 5, shift = 1, scale = 2)
  expect_equal(b, a, tolerance = 1e-6)
  expect_identical(b$extra, "kept")
})

test_that("same outcome when the objective misbehaves, at any call", {
  n <- call_with(trust::trust, problems()$rosenbrock)$iterations + 2
  hows <- list(
    error = function(o) stop("broken"),
    posinf = function(o) list(value = Inf),
    neginf = function(o) list(value = -Inf),
    na = function(o) list(value = NA_real_),
    nan = function(o) list(value = NaN),
    not_list = function(o) 1,
    null = function(o) NULL,
    no_value = function(o) o[-1],
    partial = function(o) { names(o) <- c("value1", "grad", "hessian.matrix"); o },
    partial_ok = function(o) { names(o) <- c("value1", "gradient1", "hessian1"); o },
    two_values = function(o) { o$value <- c(1, 2); o },
    character = function(o) { o$value <- "a"; o },
    logical = function(o) { o$value <- TRUE; o },
    factor = function(o) { o$value <- factor(1); o },
    integer = function(o) { o$value <- 1000000L; o },
    no_gradient = function(o) o[-2],
    short_gradient = function(o) { o$gradient <- 1; o },
    na_gradient = function(o) { o$gradient[1] <- NA; o },
    text_gradient = function(o) { o$gradient <- c("a", "b"); o },
    no_hessian = function(o) o[-3],
    vector_hessian = function(o) { o$hessian <- c(o$hessian); o },
    large_hessian = function(o) { o$hessian <- diag(3); o },
    inf_hessian = function(o) { o$hessian[1, 2] <- Inf; o })
  for (how in names(hows)) for (at in c(1, 2, 4, n)) for (blather in c(FALSE, TRUE)) {
    one <- function(optimizer) quietly(outcome(
      optimizer(failing(rosenbrock, at, hows[[how]]), c(3, 1), 1, 5, blather = blather)))
    expect_equal(one(trust_compat), one(trust::trust), tolerance = 1e-3,
                 info = paste(how, at, blather))
    up <- function(optimizer) quietly(outcome(
      optimizer(failing(negate(rosenbrock), at, hows[[how]]), c(3, 1), 1, 5,
                minimize = FALSE, blather = blather)))
    expect_equal(up(trust_compat), up(trust::trust), tolerance = 1e-3,
                 info = paste("maximize", how, at, blather))
  }
})

test_that("same errors for bad arguments", {
  cases <- list(
    list(rosenbrock, "a", 1, 5), list(rosenbrock, c(1, NA), 1, 5),
    list(rosenbrock, c(3, 1), 1, 5, parscale = 1),
    list(rosenbrock, c(3, 1), 1, 5, parscale = c(1, -1)),
    list(rosenbrock, c(3, 1), 1, 5, parscale = c(1, Inf)),
    list(rosenbrock, c(3, 1), 1, 5, minimize = 1),
    list(rosenbrock, c(3, 1), 1, 5, minimize = NA))
  for (k in cases)
    expect_equal(outcome(do.call(trust_compat, k))$error, outcome(do.call(trust::trust, k))$error)
  expect_error(trust_compat(function(x) list(), numeric(), 1, 5), "no elements")
})

test_that("a comparison that is not a number is an error, as in trust", {
  # at the minimum with both limits zero: 0 / 0
  f <- function(x) list(value = sum(x^2), gradient = 2 * x, hessian = diag(2, 2))
  for (optimizer in list(trust::trust, trust_compat))
    expect_error(optimizer(f, c(0, 0), 1, 5, fterm = 0, mterm = 0), "TRUE/FALSE needed")
})

test_that("iterlim is used as in trust, also where it makes no sense", {
  for (k in c(0, 1, 2.5))
    expect_equal(trust_compat(rosenbrock, c(3, 1), 1, 5, iterlim = k, blather = TRUE),
                 trust::trust(rosenbrock, c(3, 1), 1, 5, iterlim = k, blather = TRUE),
                 tolerance = 1e-3)
  expect_true(trust_compat(rosenbrock, c(3, 1), 1, 5, iterlim = 1e9)$converged)
})

test_that("more steps than the path first has room for", {
  o <- both(list(rosenbrock, c(8, -60), 0.05, 0.05, iterlim = 300), blather = TRUE)
  expect_gt(o$trust$iterations, 100)
  expect_equal(o$port, o$trust, tolerance = 1e-3)
})

test_that("rmax may be missing as long as it is not needed", {
  f <- function(x) list(value = sum(x^2), gradient = 2 * x, hessian = diag(2, 2))
  expect_equal(trust_compat(f, c(1, 1), 10), trust::trust(f, c(1, 1), 10))
  for (optimizer in list(trust::trust, trust_compat))
    expect_error(optimizer(rosenbrock, c(3, 1), 1), '"rmax" is missing')
  for (optimizer in list(trust::trust, trust_compat))
    expect_error(optimizer(f, c(1, 1), 1, 5, minimize = c(TRUE, FALSE)), "length")
})

test_that("between the two hard cases the port fails where trust fails", {
  a <- -0.13481903448700905; b <- 0.49486430236138401; t <- 2.4190080771222711
  B <- matrix(c(a, b, b, a), 2)
  f <- function(x) list(value = sum(x * (B %*% x)) / 2 + t * sum(x) + sum(x^4),
                        gradient = drop(B %*% x) + t + 4 * x^3, hessian = B + diag(12 * x^2))
  one <- function(optimizer) outcome(optimizer(f, c(0, 0), 3.4564970779182729, 100))
  expect_equal(one(trust_compat), one(trust::trust), tolerance = 1e-3)
})
