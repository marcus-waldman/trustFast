\name{trust_compat}
\alias{trust_compat}
\title{The Function 'trust' of Package 'trust', in C}
\description{
  Arguments, defaults, value, stopping rules and sequence of steps of
  \code{trust()} in package \pkg{trust} 0.1-9 by Charles J. Geyer. Meant for
  replacing it in existing code and for comparisons. For new code,
  \code{\link{trust_fast}} is faster and needs fewer Hessians.
}
\usage{
trust_compat(objfun, parinit, rinit, rmax, parscale, iterlim = 100,
             fterm = sqrt(.Machine$double.eps),
             mterm = sqrt(.Machine$double.eps),
             minimize = TRUE, blather = FALSE, ...)
}
\arguments{
  \item{objfun}{function that returns a list with the elements \code{value},
    \code{gradient} and \code{hessian}. Outside its domain it returns
    \code{list(value = Inf)}, or \code{-Inf} when maximizing.}
  \item{parinit}{start, a numeric vector.}
  \item{rinit, rmax}{radius of the trust region at the start, and the largest
    radius allowed. As in \code{trust()}, \code{rmax} may be missing as long as
    the radius never has to grow.}
  \item{parscale}{one positive number for each parameter: the solver works with
    \code{parinit * parscale}. May be missing.}
  \item{iterlim}{largest number of iterations.}
  \item{fterm, mterm}{the search ends when the change of the value, or the
    predicted change, is smaller than this in size.}
  \item{minimize}{\code{FALSE} to maximize.}
  \item{blather}{\code{TRUE} to return the path as well.}
  \item{...}{further arguments for \code{objfun}.}
}
\details{
  The steps use the eigendecomposition of the Hessian, as in \code{trust()}.
  The root search for steps on the boundary has the tolerance of
  \code{\link{uniroot}} but is separate code, so that numbers can differ from
  those of \code{trust()}. That tolerance is for the root, so points along the
  path can differ by more; end points agree far more closely. Names that
  \code{objfun} puts on its value, and names of \code{parscale}, do not appear in
  \code{rho}, \code{valpath} and \code{valtry}.

  Arguments and returns of unusual types are treated more strictly or less
  strictly than in \code{trust()} in a few cases. \code{rinit}, \code{rmax},
  \code{fterm} and \code{mterm} must each be one number, and \code{objfun} must
  return an ordinary list. A gradient with dimensions is accepted.

  An error in \code{objfun} is caught, and returned as the element \code{error}.
}
\value{
  All elements of the list that \code{objfun} returns at the end point, and
  \item{argument}{the end point.}
  \item{converged}{\code{TRUE} if a stopping rule was met.}
  \item{iterations}{number of iterations, rejected steps included.}

  With \code{blather = TRUE} also, for each iteration:
  \item{argpath, argtry}{the point at its start, and the trial point (matrices
    with one row for each iteration).}
  \item{steptype}{\code{"Newton"}, \code{"easy-easy"}, \code{"hard-easy"} or
    \code{"hard-hard"}.}
  \item{accept}{was the step accepted?}
  \item{r}{the radius.}
  \item{rho}{actual divided by predicted change.}
  \item{valpath, valtry}{the values at the two points.}
  \item{preddiff}{the predicted change.}
  \item{stepnorm}{the length of the step.}
}
\references{
  Geyer, C. J. \pkg{trust}: Trust Region Optimization. R package version 0.1-9.
  \url{https://CRAN.R-project.org/package=trust}
}
\seealso{\code{\link{trust_fast}}}
\examples{
# Rosenbrock's function
f <- function(x) {
  list(value = 100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2,
       gradient = c(-400 * x[1] * (x[2] - x[1]^2) - 2 * (1 - x[1]),
                    200 * (x[2] - x[1]^2)),
       hessian = matrix(c(1200 * x[1]^2 - 400 * x[2] + 2, -400 * x[1],
                          -400 * x[1], 200), 2))
}
o <- trust_compat(f, c(3, 1), 1, 5, blather = TRUE)
o$argument
o$steptype
}
\keyword{optimize}
