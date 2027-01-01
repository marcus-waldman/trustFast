step <- function(B, g, r) {
  o <- .Call(trustFast:::C_step, B, g, as.double(r))
  o$type <- trustFast:::step_types[o$type]
  o
}
# Predicted change (negative) of the best step, found from the eigendecomposition
# in R with the root at rounding level. Evaluated with B itself, like that of the
# package: with condition numbers near 1e15 the eigenvalues give another number.
change <- function(B, g, s) sum(s * (g + drop(B %*% s) / 2))
best <- function(B, g, r) {
  e <- eigen(B, symmetric = TRUE); q <- drop(crossprod(e$vectors, g)); v <- e$values
  value <- function(w) change(B, g, drop(e$vectors %*% w))
  len <- function(x) { m <- max(0, abs(x)); if (m == 0) 0 else m * sqrt(sum((x / m)^2)) }
  low <- min(v)
  if (low > 0 && len(q / v) <= r) return(value(-q / v))
  b <- v - low; k <- b > 0
  if (len(q[k] / b[k]) < r && all(q[!k] == 0)) {
    w <- ifelse(k, -q / b, 0); i <- which(!k)[1]
    w[i] <- sqrt(r^2 - sum(w^2))
    return(value(w))
  }
  # on the log scale, so that a root near zero is found too
  f <- function(t) min(1e3, log(len(q / (b + exp(t)))) - log(r))
  t <- uniroot(f, c(-700, log(len(q) / r) + 1e-6), tol = 1e-13)$root
  w <- -q / (b + exp(t))
  value(w * min(1, r / len(w)))
}
spectrum <- function(v, seed) {
  set.seed(seed)
  Q <- qr.Q(qr(matrix(rnorm(length(v)^2), length(v))))
  B <- Q %*% (v * t(Q))
  list(B = (B + t(B)) / 2, g = rnorm(length(v)), Q = Q)
}
# The conditions of section 8 of the specification. `noise` is the rounding error
# of B s; for a step of length 1e12 or more it exceeds the limits themselves.
holds <- function(B, g, r, o, strict = TRUE, info = NULL) {
  s <- o$step[, 1]; n <- sqrt(sum(s^2)); l <- o$lambda
  noise <- 4 * .Machine$double.eps * norm(B, "2") * n
  ok <- c(finite = all(is.finite(s)), lambda = l >= 0, length = n <= r * 1.001,
          decrease = o$pred <= 0.999 * best(B, g, r) + noise * n)
  if (strict) {
    v <- eigen(B, symmetric = TRUE, only.values = TRUE)$values
    ok <- c(ok, residual = max(abs(B %*% s + l * s + g)) <= 1e-6 * max(abs(g)) + noise,
            on_radius = abs(n - r) <= 1e-3 * r || l == 0,
            curvature = min(v) + l >= -1e-12 * max(abs(v)))
  }
  # one expectation for all conditions: there are thousands of steps
  failed <- names(ok)[is.na(ok) | !ok]
  expect(length(failed) == 0, paste(c(info, "fails:", failed), collapse = " "))
}
best_length <- function(B, g) {
  e <- eigen(B, symmetric = TRUE)
  sqrt(sum((drop(crossprod(e$vectors, g)) / pmax(e$values, 1e-17))^2))
}
fractions <- c(0.9, 0.5, 0.1, 1e-2, 1e-4, 1e-6, 1e-9)

test_that("positive definite, condition numbers 1e2 to 1e15", {
  fallback <- 0; residual <- 0
  for (p in c(2, 5, 39)) for (k in c(2, 5, 8, 10, 12, 13, 15)) for (seed in 1:3) {
    m <- spectrum(10^seq(0, -k, length.out = p), seed)
    newton <- best_length(m$B, m$g)
    for (r in newton * c(2, fractions)) {
      o <- step(m$B, m$g, r)
      holds(m$B, m$g, r, o, strict = k <= 12,
            info = paste(p, k, seed, r / newton, o$type))
      if (k <= 8) expect_match(o$type, "Cholesky")
      if (!grepl("Cholesky", o$type)) fallback <- fallback + 1
      # B is positive definite and few factorizations are enough here, so that
      # only the check of the residual leads away from Cholesky
      if (k == 13 && !grepl("Cholesky", o$type) && o$nfact < 15) residual <- residual + 1
      expect_lte(o$nfact, 20)
    }
  }
  expect_gt(fallback, 0)
  expect_gt(residual, 0)
})

test_that("indefinite, negative definite, singular", {
  for (p in c(2, 5, 39)) for (seed in 1:3)
    for (v in list(seq(-1, 2, length.out = p), -seq_len(p), c(rep(0, p - 1), 1),
                   c(0, seq_len(p - 1)), c(-1e-9, seq_len(p - 1)), rep(-1, p))) {
      m <- spectrum(v, seed)
      for (r in c(100, 1, 1e-3, 1e-8)) {
        o <- step(m$B, m$g, r)
        holds(m$B, m$g, r, o, info = paste(p, seed, v[1], r, o$type))
        if (min(v) < 0) expect_false(grepl("Cholesky", o$type))
      }
    }
})

test_that("zero matrix, zero gradient, one parameter", {
  o <- step(matrix(0, 3, 3), c(3, 0, 4), 2)
  expect_equal(o$step[, 1], c(-1.2, 0, -1.6))
  o <- step(diag(c(-1, 1)), c(0, 0), 2)
  expect_equal(o$type, "hard-hard")
  expect_equal(abs(o$step[, 1]), c(2, 0))
  expect_equal(step(diag(2), c(0, 0), 2)$step[, 1], c(0, 0))
  expect_equal(step(matrix(4), 2, 1)$step[1], -0.5)
  expect_equal(step(matrix(4), 2, 0.1)$step[1], -0.1, tolerance = 1e-3)
  expect_equal(step(matrix(-4), 2, 0.1)$step[1], -0.1)
})

test_that("hard case, exactly and nearly", {
  B <- diag(c(-2, 1, 3))
  o <- step(B, c(0, 0.3, 0.2), 1)
  expect_equal(o$type, "hard-hard"); holds(B, c(0, 0.3, 0.2), 1, o)
  o <- step(B, c(0, 30, 20), 1)
  expect_equal(o$type, "hard-easy"); holds(B, c(0, 30, 20), 1, o)
  for (tiny in 10^-c(4, 8, 12, 16, 100)) {
    g <- c(tiny, 0.3, 0.2)
    holds(B, g, 1, step(B, g, 1), info = tiny)
  }
  for (seed in 1:20) {                  # orthogonal up to rounding
    m <- spectrum(c(-2, 1, 3, 4), seed)
    g <- drop(m$Q %*% c(0, 0.3, 0.2, 0.1))
    holds(m$B, g, 1, step(m$B, g, 1), info = seed)
  }
})

test_that("scale of B and g does not matter", {
  m <- spectrum(c(-1, 1, 2), 1)
  for (k in 10^c(-100, -8, 8, 100)) {
    expect_equal(step(m$B * k, m$g * k, 0.5)$step, step(m$B, m$g, 0.5)$step)
    expect_equal(step(m$B * k + 2 * k * diag(3), m$g * k, 0.1)$step,
                 step(m$B + 2 * diag(3), m$g, 0.1)$step)
  }
})

test_that("only the lower triangle is read", {
  for (v in list(1:4, c(-1, 1, 2, 3))) {
    m <- spectrum(v, 2); B <- m$B; B[upper.tri(B)] <- NaN
    expect_identical(step(B, m$g, 0.1), step(m$B, m$g, 0.1))
  }
})

test_that("several radii at one point give what each gives alone", {
  for (v in list(1:4, c(-1, 1, 2, 3))) {
    m <- spectrum(v, 3); r <- c(10, 0.5, 0.01, 0.2)
    o <- step(m$B, m$g, r)
    for (i in seq_along(r)) {
      a <- step(m$B, m$g, r[i])
      expect_identical(o$step[, i], a$step[, 1])
      expect_identical(o$type[i], a$type)
    }
  }
})

test_that("a radius exactly between the two hard cases", {
  # rounding gives 0 / 0 or the root of a negative number for some of these
  for (seed in 1:200) {
    set.seed(seed); a <- runif(1, -2, 0); b <- runif(1, 0.1, 2); t <- runif(1, 0.1, 3)
    B <- matrix(c(a, b, b, a), 2); g <- c(t, t)
    for (k in -2:2) {
      r <- t * sqrt(2) / (2 * b) * (1 + k * .Machine$double.eps)
      o <- step(B, g, r)
      holds(B, g, r, o, info = paste(seed, k))
    }
  }
})
