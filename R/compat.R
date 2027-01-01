# The argument checks, and the way the value is put together, are those of
# trust() in package trust 0.1-9 by Charles J. Geyer.

step_types <- c("Newton", "easy-easy", "hard-easy", "hard-hard",
                "Newton (Cholesky)", "boundary (Cholesky)")

trust_compat <- function(objfun, parinit, rinit, rmax, parscale, iterlim = 100,
                         fterm = sqrt(.Machine$double.eps),
                         mterm = sqrt(.Machine$double.eps),
                         minimize = TRUE, blather = FALSE, ...)
{
    if (!is.numeric(parinit))
        stop("parinit not numeric")
    if (!all(is.finite(parinit)))
        stop("parinit not all finite")
    d <- length(parinit)
    if (missing(parscale)) {
        parscale <- NULL
        shape <- parinit + numeric(d)
    } else {
        if (length(parscale) != d)
            stop("parscale and parinit not same length")
        if (!all(parscale > 0))
            stop("parscale not all positive")
        if (!all(is.finite(parscale) & is.finite(1 / parscale)))
            stop("parscale or 1 / parscale not all finite")
        shape <- parinit + numeric(d) / parscale
        parscale <- as.double(parscale)
    }
    if (!is.logical(minimize))
        stop("minimize not logical")
    if (length(minimize) > 1L)
        stop("minimize has length > 1")

    # The names of the arguments show in the messages of try().
    at_theta <- function(theta) try(objfun(theta, ...))
    at_trial <- function(theta.try) try(objfun(theta.try, ...))

    o <- .Call(C_trust_compat, at_theta, at_trial, parinit, shape,
               number(rinit, "rinit"), if (!missing(rmax)) number(rmax, "rmax"), parscale, 1:iterlim,
               number(fterm, "fterm"), number(mterm, "mterm"), minimize, blather)

    if (o$status == 1L) {
        warning("error in first call to objfun")
        return(list(error = o$out, argument = o$argument, converged = FALSE,
                    iterations = 0))
    }
    if (o$status == 2L) {
        out <- list(error = o$out, argument = o$argument, converged = FALSE)
    } else {
        out <- o$out
        if (o$status == 3L) {
            out <- list(error = out)
            warning("error in last call to objfun")
        }
        out$argument <- o$argument
        out$converged <- o$converged
    }
    out$iterations <- o$iterations
    if (blather) {
        p <- o$path
        out$argpath <- p$argpath
        if (length(p$accept)) {
            out$argtry <- p$argtry
            out$steptype <- step_types[p$steptype]
            out$accept <- p$accept == 1
        }
        out$r <- p$r
        if (length(p$accept)) out$rho <- p$rho
        out$valpath <- p$valpath
        if (length(p$accept)) {
            out$valtry <- p$valtry
            out$preddiff <- if (minimize) p$preddiff else -p$preddiff
            out$stepnorm <- p$stepnorm
        } else if (!minimize) {
            stop("invalid argument to unary operator")
        }
    }
    out
}

number <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || is.na(x))
        stop(name, " is not one number", call. = FALSE)
    as.double(x)
}
