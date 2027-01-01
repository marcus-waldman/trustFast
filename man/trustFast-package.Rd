\name{trustFast-package}
\alias{trustFast-package}
\alias{trustFast}
\docType{package}
\title{Fast Trust Region Optimization}
\description{
  Local optimization of a function with known gradient and Hessian, by a trust
  region method written in C.
}
\details{
  \describe{
    \item{\code{\link{trust_fast}}}{for new code. The Hessian is asked for only at
      the start and at accepted points.}
    \item{\code{\link{trust_compat}}}{for code that calls \code{trust()} of package
      \pkg{trust}: same arguments, value, stopping rules and sequence of steps.}
  }

  In each iteration the function is approximated by its gradient and Hessian at
  the current point, and the best step within a given radius is taken from that
  approximation. The step is accepted if the function falls by at least a
  quarter of what was predicted; otherwise the radius shrinks. After a good step
  that reached the radius, the radius doubles.

  An objective for \code{trust()} can be used in \code{trust_fast} without
  splitting it: give it as \code{fn}, and \code{function(x, out) out$hessian} as
  \code{hess}.

  The guide \code{vignette("trustFast")} explains the use and the method.

  The package does not set the number of threads of the BLAS. That is done outside
  R, for example with the environment variable \code{OPENBLAS_NUM_THREADS}.
}
\author{
  Marcus Waldman. \code{trust_compat} and the eigenvalue method of the step are
  ported from package \pkg{trust} by Charles J. Geyer.
}
\keyword{package}
\keyword{optimize}
