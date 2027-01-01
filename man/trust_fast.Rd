\name{trust_fast}
\alias{trust_fast}
\title{Trust Region Optimization with Few Hessians}
\description{
  Minimizes or maximizes a function with known gradient and Hessian by a trust
  region method. The Hessian is asked for only at the start and at accepted
  points, and the steps are found by Cholesky factorization where the Hessian
  is positive definite.
}
\usage{
trust_fast(fn, hess, par, rinit, rmax, parscale = NULL, iterlim = 100,
           minimize = TRUE, gterm = 1e-6, trace = FALSE)
}
\arguments{
  \item{fn}{function of the parameters that returns a list with the elements
    \code{value} (one number) and \code{gradient} (one number for each
    parameter). The list may hold further elements; see \code{hess}. Where the
    function is not defined, it may return \code{list(value = Inf)}
    (\code{-Inf} when maximizing) or a value that is \code{NA} or \code{NaN};
    such a point is rejected, and so is one with a gradient that is not finite.
    \code{-Inf} (\code{Inf} when maximizing) at a trial point is an error: the
    function then has no minimum (maximum).}
  \item{hess}{function that returns the Hessian, a numeric matrix. If it has an
    argument named \code{out}, it is called as \code{hess(par, out = )} with
    the whole list that \code{fn} returned at the same point, so that nothing
    has to be computed twice. Otherwise it is called as \code{hess(par)}.
    \strong{Only the lower triangle of the matrix is read.}}
  \item{par}{start, a numeric vector. Its names are kept.}
  \item{rinit, rmax}{radius of the trust region at the start, and the largest
    radius allowed.}
  \item{parscale}{\code{NULL} or one positive number for each parameter. The
    solver works with \code{par * parscale}; the radius and \code{gterm} refer
    to these scaled parameters.}
  \item{iterlim}{largest number of iterations, rejected steps included.}
  \item{minimize}{\code{FALSE} to maximize.}
  \item{gterm}{largest absolute element allowed in the gradient, after division
    by \code{parscale}, at the solution.}
  \item{trace}{\code{TRUE} to print one line for each iteration.}
}
\details{
  There is no \code{...} argument: data reach \code{fn} and \code{hess} through
  their environment.

  For a series of similar problems, pass \code{par} and \code{radius} of the
  last result as \code{par} and \code{rinit}, but do not let the radius fall
  below the one of the first problem: \code{rinit = max(last$radius, r0)}. After
  \code{"no further progress"} the radius can be as small as rounding error, and
  a solve that starts from it ends at once. A radius that is too large costs
  only a few calls of \code{fn}.

  \strong{The method does not show that a minimum exists.} Where none exists,
  the gradient can still fall below \code{gterm} while the parameters grow, and
  the status is then \code{"converged"}. A long last step (\code{step_length}) is the
  usual sign. It need not be on the boundary of the trust region: in a logistic
  regression with perfectly separated outcomes it can be a full Newton step.
  A long last step can also mean that the minimum is not unique.

  Changes of the value up to \code{1e-12 * max(1, abs(value))} are taken for possible
  rounding error, and the gradient then decides whether a step is accepted. Multiply
  a function whose values are all that small by a constant, and \code{gterm} too.

  A Hessian that is not finite, and any return of the wrong type or length, is
  an error.
}
\value{
  A list:
  \item{par}{the parameters at the end.}
  \item{value, gradient, hessian}{what \code{fn} and \code{hess} returned there.}
  \item{status}{\describe{
    \item{\code{"converged"}}{the gradient is within \code{gterm} and the Hessian
      has no negative eigenvalue beyond rounding. At a saddle point the search
      goes on.}
    \item{\code{"iteration limit"}}{\code{iterlim} was reached.}
    \item{\code{"no further progress"}}{changes of the value are down to rounding
      error and shorter steps do not improve the gradient either, or the steps are too
      short to change the parameters. Common when \code{gterm} is smaller than the
      accuracy of \code{fn} allows; it can also mean that the gradient is wrong.}
    \item{\code{"not finite at the start"}}{the value or the gradient at
      \code{par} is not finite, whatever the sign of the value. \code{hess} was not called.}}}
  \item{iterations}{number of iterations.}
  \item{radius}{the radius at the end.}
  \item{n_fn, n_hess}{number of calls of \code{fn} and of \code{hess}.}
  \item{n_fallback}{number of steps, rejected ones included, that were found by
    the eigenvalue method because the Cholesky factorization failed or its step
    was not accurate enough. Such steps are as good as the others; the number
    shows where the Hessian was not positive definite, or nearly singular.}
  \item{chol_ok}{does the Hessian at the end have a Cholesky factorization?
    (Its negative, when maximizing; after division by \code{parscale}.)
    \code{NA} if \code{hess} was not called. \code{TRUE} does not show
    that the solution is well determined: the factorization can succeed for a
    Hessian that is singular up to rounding. Look at the eigenvalues of
    \code{hessian} for that.}
  \item{step_length, step_boundary}{length of the last accepted step, and
    whether it was on the boundary of the trust region; 0 and \code{FALSE} if
    no step was accepted.}
}
\references{
  Moré, J. J. and Sorensen, D. C. (1983). Computing a trust region step.
  \emph{SIAM Journal on Scientific and Statistical Computing} \bold{4}(3), 553--572.
  \doi{10.1137/0904038}
}
\seealso{\code{\link{trust_compat}} for the interface of package \pkg{trust}. The
  guide \code{vignette("trustFast")} has more examples, one with an objective in C.}
\examples{
# Logistic regression with a small penalty. fn hands the fitted
# probabilities to hess.
set.seed(1)
X <- cbind(1, matrix(rnorm(400), 100))
y <- rbinom(100, 1, plogis(X[, 2]))
fn <- function(b) {
  eta <- drop(X \%*\% b)
  pr <- plogis(eta)
  list(value = sum(log1p(exp(eta)) - y * eta) + sum(b^2) / 2,
       gradient = drop(crossprod(X, pr - y)) + b,
       pr = pr)
}
hess <- function(b, out) crossprod(X * sqrt(out$pr * (1 - out$pr))) + diag(5)
o <- trust_fast(fn, hess, rep(0, 5), rinit = 1, rmax = 100)
o$status
o$par
}
\keyword{optimize}
