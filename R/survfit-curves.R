# State or transition is the last dimension. Select it before flattening
# so each requested curve retains all the newdata rows.
survfit_curves <- function(x, cumhaz, noplot, fun, cumprob=FALSE, conf.int=FALSE) {
    columns <- function(z, keep=NULL) {
        if (is.null(z)) return(NULL)
        if (is.null(dim(z))) z <- as.matrix(z)
        if (length(dim(z)) == 3L) {
            if (!is.null(keep)) z <- z[,,keep, drop=FALSE]
            return(matrix(z, nrow=dim(z)[1]))
        }
        if (is.null(keep)) z else z[,keep, drop=FALSE]
    }

    ms <- inherits(x, "survfitms")
    if (is.numeric(cumhaz) || cumhaz) {
        if (is.null(x$cumhaz))
            stop("survfit object does not contain a cumulative hazard")
        keep <- NULL
        if (is.numeric(cumhaz)) {
            if (!ms && any(cumhaz != 1))
                stop("numeric cumhaz argument only applies to multi-state")
            n <- if (is.null(dim(x$cumhaz))) 1L else utils::tail(dim(x$cumhaz), 1L)
            if (!all(cumhaz == floor(cumhaz))) stop("cumhaz argument is not integer")
            if (any(cumhaz < 1 | cumhaz > n)) stop("subscript out of range")
            keep <- cumhaz
        }
        return(list(y=columns(x$cumhaz, keep), se=columns(x$std.chaz, keep),
                    hazard=TRUE, zero=FALSE))
    }
    if (!ms) {
        if (!missing(fun) && is.character(fun) && fun == "cumhaz") {
            if (!is.null(x$cumhaz))
                return(list(y=columns(x$cumhaz), se=columns(x$std.chaz),
                            hazard=TRUE, zero=TRUE))
            se <- x$std.err
            if (!is.null(se) && !x$logse) se <- se/x$surv
            return(list(y=columns(-log(x$surv)), se=columns(se),
                        hazard=TRUE, zero=TRUE))
        }
        return(list(y=columns(x$surv), se=columns(x$std.err),
                    hazard=FALSE, zero=TRUE))
    }
    if (!identical(cumprob, FALSE)) {
        if (conf.int) stop("confidence intervals not available when cumprob=TRUE")
        n <- length(x$states)
        if (isTRUE(cumprob)) cumprob <- seq_len(n)
        if (!is.numeric(cumprob) || !length(cumprob) ||
            any(cumprob < 1 | cumprob > n | cumprob != floor(cumprob)))
            stop("cumprob contains an invalid numeric")
        y <- columns(x$pstate, cumprob)
        # Adjacent blocks contain the same subjects in successive states.
        width <- ncol(y) / length(cumprob)
        for (j in seq_len(ncol(y) - width))
            y[, j + width] <- y[, j + width] + y[, j]
        return(list(y=y, hazard=FALSE, zero=FALSE))
    }
    keep <- !(x$states %in% noplot)
    if (all(keep) || !any(keep)) keep <- NULL
    list(y=columns(x$pstate, keep), se=columns(x$std.err, keep),
         lower=columns(x$lower, keep), upper=columns(x$upper, keep),
         hazard=FALSE, zero=FALSE)
}
