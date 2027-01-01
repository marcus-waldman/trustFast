statuses <- c("converged", "iteration limit", "no further progress",
              "not finite at the start")

trust_fast <- function(fn, hess, par, rinit, rmax, parscale = NULL, iterlim = 100,
                       minimize = TRUE, gterm = 1e-6, trace = FALSE)
{
    fn <- match.fun(fn)
    hess <- match.fun(hess)
    if (!is.numeric(par) || !length(par))
        stop("'par' must be a numeric vector with at least one element")
    if (!all(is.finite(par)))
        stop("'par' must be finite")
    storage.mode(par) <- "double"
    rinit <- number(rinit, "'rinit'")
    rmax <- number(rmax, "'rmax'")
    gterm <- number(gterm, "'gterm'")
    iterlim <- number(iterlim, "'iterlim'")
    if (!(rinit > 0 && is.finite(rinit) && rinit <= rmax))
        stop("'rinit' must be positive, finite and at most 'rmax'")
    if (gterm < 0)
        stop("'gterm' must not be negative")
    if (iterlim < 0)
        stop("'iterlim' must not be negative")
    if (!is.null(parscale)) {
        if (!is.numeric(parscale) || length(parscale) != length(par) ||
            !all(is.finite(parscale) & parscale > 0 & is.finite(1 / parscale)))
            stop("'parscale' must hold one positive finite number for each parameter")
        parscale <- as.double(parscale)
    }
    for (x in list(minimize, trace))
        if (!is.logical(x) || length(x) != 1L || is.na(x))
            stop("'minimize' and 'trace' must be TRUE or FALSE")

    o <- .Call(C_trust_fast, environment(), par, rinit, rmax, parscale,
               as.integer(min(iterlim, .Machine$integer.max)), minimize, gterm,
               "out" %in% names(formals(args(hess))), trace)
    o$status <- statuses[o$status]
    o
}
