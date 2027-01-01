# Speed, as in section 9 of SPEC.md. One R process; set OPENBLAS_NUM_THREADS=1.
# Time in the package alone: the objective returns stored results.
# Whole solve: penalized logistic regressions, a cheap one (few rows) and an
# expensive one (2,000 rows). Microseconds: median (95th percentile) over the
# problems; the time of one problem is the median of repeated solves, with the
# three functions in turn.
library(trustFast)
K <- 50                                     # problems for each size
now <- function() as.numeric(Sys.time())
time <- function(fs, inner, outer) {        # us per call, one for each function
  t <- matrix(0, outer, length(fs))
  for (i in seq_len(outer)) for (j in seq_along(fs)) {
    f <- fs[[j]]; t0 <- now(); for (k in seq_len(inner)) f(); t[i, j] <- now() - t0
  }
  apply(t, 2, median) / inner * 1e6
}
logit <- function(p, n, seed) {
  set.seed(seed)
  X <- cbind(1, matrix(rnorm(n * (p - 1)), n)); y <- rbinom(n, 1, plogis(drop(X %*% (rnorm(p) / sqrt(p)))))
  fn <- function(b) { eta <- drop(X %*% b); pr <- plogis(eta)
    list(value = sum(log1p(exp(eta)) - y * eta) + sum(b^2) / 2, gradient = drop(crossprod(X, pr - y)) + b, pr = pr) }
  hess <- function(b, out) { H <- crossprod(X * sqrt(out$pr * (1 - out$pr))); diag(H) <- diag(H) + 1; H }
  list(fn = fn, hess = hess, all = function(b) { o <- fn(b); o$hessian <- hess(b, o); o })
}
indefinite <- function(p, n, seed) {        # many directions of negative curvature
  set.seed(seed); Q <- qr.Q(qr(matrix(rnorm(p^2), p))); A <- Q %*% (seq(-2, 2, length.out = p) * t(Q)); b <- rnorm(p)
  fn <- function(x) { Ax <- drop(A %*% x); list(value = sum(x^4) / 4 + sum(x * Ax) / 2 + sum(b * x), gradient = x^3 + Ax + b) }
  hess <- function(x) { H <- A; diag(H) <- diag(H) + 3 * x^2; H }
  list(fn = fn, hess = hess, all = function(x) { o <- fn(x); o$hessian <- hess(x); o })
}
run <- function(make, p, n, label) {
  r <- NULL
  for (k in seq_len(K)) {
    m <- make(p, n, 1000 * p + k); x0 <- rep(0, p)
    # record, then replay
    A <- list(); all <- function(x) { o <- m$all(x); A[[length(A) + 1L]] <<- o; o }
    a <- trust::trust(all, x0, 1, 100)
    V <- list(); H <- list()
    with_out <- "out" %in% names(formals(m$hess))
    b <- trust_fast(function(x) { o <- m$fn(x); V[[length(V) + 1L]] <<- o; o },
                    if (with_out) function(x, out) { h <- m$hess(x, out); H[[length(H) + 1L]] <<- h; h }
                    else function(x) { h <- m$hess(x); H[[length(H) + 1L]] <<- h; h }, x0, 1, 100)
    stopifnot(b$status == "converged", a$converged, b$value <= a$value + 1e-6 * abs(a$value) || p > 5 && identical(make, indefinite))
    i <- j <- 0L
    ca <- function(x) { i <<- i + 1L; A[[i]] }
    cf <- function(x) { i <<- i + 1L; V[[i]] }
    ch <- function(x) { j <<- j + 1L; H[[j]] }
    alone <- time(list(function() { i <<- 0L; trust::trust(ca, x0, 1, 100) },
                       function() { i <<- 0L; trust_compat(ca, x0, 1, 100) },
                       function() { i <<- j <<- 0L; trust_fast(cf, ch, x0, 1, 100) }), 3, 5)
    whole <- time(list(function() trust::trust(m$all, x0, 1, 100),
                       function() trust_compat(m$all, x0, 1, 100),
                       function() trust_fast(m$fn, m$hess, x0, 1, 100)), 1, 5)
    r <- rbind(r, c(alone, whole, a$iterations + 2, b$n_fn, b$n_hess))
  }
  q <- function(x) sprintf("%.0f (%.0f)", median(x), quantile(x, 0.95))
  cat(sprintf("| %s | %d | %s | %s | %s | %.1f | %s | %s | %s | %.1f | %.1f | %.1f / %.1f |\n", label, p,
              q(r[, 1]), q(r[, 2]), q(r[, 3]), median(r[, 1] / r[, 3]),
              q(r[, 4]), q(r[, 5]), q(r[, 6]), median(r[, 4] / r[, 6]),
              mean(r[, 7]), mean(r[, 8]), mean(r[, 9])))
}
cat("| Problem | p | alone: trust | trust_compat | trust_fast | times faster | whole: trust | trust_compat | trust_fast | times faster | calls: trust | trust_fast fn / hess |\n|---|---|---|---|---|---|---|---|---|---|---|---|\n")
for (p in c(5, 20, 40, 100)) run(logit, p, 2 * p + 20, "cheap")
for (p in c(5, 20, 40, 100)) run(logit, p, 2000, "expensive")
for (p in c(5, 40)) run(indefinite, p, 0, "indefinite")
