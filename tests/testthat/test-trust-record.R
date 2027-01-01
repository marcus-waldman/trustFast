# What trust::trust 0.1-9 does, recorded. If a later version of trust breaks
# one of these, trust_compat still follows 0.1-9.
skip_if_not_installed("trust")

run <- function(name, ...) call_with(trust::trust, problems()[[name]], ..., blather = TRUE)

test_that("the problems cover all step types and both decisions", {
  o <- lapply(names(problems()), run)
  names(o) <- names(problems())
  expect_setequal(unique(unlist(lapply(o, `[[`, "steptype"))),
                  c("Newton", "easy-easy", "hard-easy", "hard-hard"))
  expect_equal(o$hard_hard$steptype[1], "hard-hard")
  expect_equal(o$tie_lowest$steptype[1], "hard-hard")
  expect_equal(o$hard_easy$steptype[1], "hard-easy")
  expect_true(any(!o$rosenbrock_far$accept))
  expect_equal(max(o$rmax_reached$r), 1)
})

test_that("return value: names and order", {
  o <- call_with(trust::trust, problems()$rosenbrock)
  expect_named(o, c("value", "gradient", "hessian", "argument", "converged", "iterations"))
  o <- run("rosenbrock")
  expect_equal(names(o)[7:16], c("argpath", "argtry", "steptype", "accept", "r", "rho",
                                 "valpath", "valtry", "preddiff", "stepnorm"))
  expect_equal(dim(o$argpath), c(o$iterations, 2L))
  expect_named(run("named")$argument, c("a", "b"))
})

test_that("a rejected step divides the radius, not the step length, by 4", {
  o <- run("rosenbrock_far")
  i <- which(!o$accept[-o$iterations])
  expect_equal(o$r[i + 1], o$r[i] / 4)
})

test_that("trust may take the same step again after a rejection", {
  # A Newton step well inside the radius is rejected, and still fits r / 4.
  f <- function(x) list(value = if (x == 0) 0 else 1, gradient = 1, hessian = matrix(100))
  o <- trust::trust(f, 0, 1, 1, iterlim = 3, blather = TRUE)
  expect_equal(o$argtry[, 1], rep(-0.01, 3))
  expect_equal(o$accept, rep(FALSE, 3))
})

test_that("the objective is called once for each trial, and once at each end", {
  n <- 0
  f <- function(x) { n <<- n + 1; rosenbrock(x) }
  o <- trust::trust(f, c(3, 1), 1, 5)
  expect_equal(n, o$iterations + 2)
})

test_that("values that are not finite", {
  expect_error(trust::trust(function(x) list(value = Inf), 0, 1, 1), "parinit not feasible")
  for (v in c(-Inf, NA)) {
    f <- failing(rosenbrock, 2, function(o) list(value = v))
    expect_error(trust::trust(f, c(3, 1), 1, 5), if (is.na(v)) "NA or NaN" else "-Inf value")
  }
  o <- trust::trust(failing(rosenbrock, 2, function(o) list(value = Inf)), c(3, 1), 1, 5, blather = TRUE)
  expect_false(o$accept[1])
  expect_equal(o$rho[1], -Inf)
})

test_that("errors in the objective", {
  bad <- function(o) stop("broken")
  n <- call_with(trust::trust, problems()$rosenbrock)$iterations
  expect_warning(o <- quietly(trust::trust(failing(rosenbrock, 1, bad), c(3, 1), 1, 5)), "first call")
  expect_named(o, c("error", "argument", "converged", "iterations"))
  expect_equal(o$iterations, 0)
  o <- quietly(trust::trust(failing(rosenbrock, 3, bad), c(3, 1), 1, 5))
  expect_s3_class(o$error, "try-error")
  expect_equal(o$iterations, 2)
  expect_false(o$converged)
  expect_warning(o <- quietly(trust::trust(failing(rosenbrock, n + 2, bad), c(3, 1), 1, 5)), "last call")
  expect_true(o$converged)
})
