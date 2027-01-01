# The objective in C that the guide shows: compiles, and agrees with R

test_that("the example in C gives the same result as the same objective in R", {
  skip_on_cran()
  file <- system.file("examples", "logit.c", package = "trustFast")
  expect_true(nzchar(file))
  dir <- tempfile("logit")
  dir.create(dir)
  old <- setwd(dir)
  on.exit({ setwd(old); unlink(dir, recursive = TRUE) })
  file.copy(file, "logit.c")
  writeLines("PKG_LIBS = $(BLAS_LIBS) $(FLIBS)", "Makevars")
  log <- suppressWarnings(system2(file.path(R.home("bin"), "R"),
    c("CMD", "SHLIB", "logit.c"), stdout = TRUE, stderr = TRUE))
  so <- paste0("logit", .Platform$dynlib.ext)
  if (!file.exists(so)) fail(paste(log, collapse = "\n"))
  dll <- dyn.load(so)
  on.exit(dyn.unload(dll[["path"]]), add = TRUE, after = FALSE)

  set.seed(1)
  for (n in c(1, 100, 256, 600)) {              # blocks of 256 rows in C
    X <- cbind(1, matrix(rnorm(4 * n), n))
    y <- as.double(rbinom(n, 1, 0.4))
    fn <- function(b) {
      eta <- drop(X %*% b)
      pr <- plogis(eta)
      list(value = sum(log1p(exp(eta)) - y * eta) + sum(b^2) / 2,
           gradient = drop(crossprod(X, pr - y)) + b, pr = pr)
    }
    hess <- function(b, out) crossprod(X * sqrt(out$pr * (1 - out$pr))) + diag(5)
    cfn <- function(b) .Call("logit_fn", b, X, y)
    chess <- function(b, out) .Call("logit_hess", X, out$rw)
    b <- rnorm(5)
    r <- fn(b); k <- cfn(b)
    low <- lower.tri(diag(5), diag = TRUE)
    expect_equal(k[c("value", "gradient")], r[c("value", "gradient")], tolerance = 1e-12)
    expect_equal(chess(b, k)[low], hess(b, r)[low], tolerance = 1e-12)
    o <- trust_fast(cfn, chess, rep(0, 5), 1, 100)
    expect_identical(o$status, "converged")
    expect_equal(o$par, trust_fast(fn, hess, rep(0, 5), 1, 100)$par, tolerance = 1e-10)
  }
})
