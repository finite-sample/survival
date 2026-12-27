brier <- function(fit, times, newdata, ties=TRUE, detail =FALSE, timefix=TRUE,
                  efron = FALSE) {
    Call <- match.call()
    if (!inherits(fit, "coxph")) stop("fit must be a coxph object")

    if (missing(newdata)) {
        mf <- stats::model.frame(fit)
        # Predict on raw inputs (terms may be transformed), in fitted row order.
        data <- as.data.frame(eval(fit$call$data, environment(terms(fit))))
        rows <- match(row.names(mf), row.names(data))
        if (anyNA(rows)) stop("cannot match fitted rows to original data")
        data <- data[rows, , drop=FALSE]
    } else {
        data <- as.data.frame(newdata)
        # model.frame.coxph replays the call in the formula environment.
        # Supply the actual validation frame and discard the training subset.
        validation <- fit
        validation$call$subset <- NULL
        mf <- do.call(stats::model.frame, list(formula=validation, data=data))
        if (anyNA(mf)) stop("missing values in validation data")
    }
    Y <- mf[[1]] # the survival object
    if (!is.Surv(Y)) stop("response must be a Surv object")
    type <- attr(Y, "type")
    if (!(type %in% c("right", "mright", "counting", "mcounting")))
        stop("response must be right censored")
    n <- nrow(Y)
    ny <- ncol(Y)  # 3 = time1, time2 data

    if (!is.logical(timefix) || length(timefix) > 1)
        stop("invalid value for timefix option")
    if (timefix) Y <- aeqSurv(Y) 

    casewt <- model.weights(mf)
    if (is.null(casewt)) casewt <- rep(1, n)
    else {
        if (!is.numeric(casewt)) stop("weights must be numeric")
        if (any(!is.finite(casewt))) stop("weights must be finite") 
        if (any(casewt <0)) stop("weights must be non-negative")
        casewt <- as.numeric(casewt)  # transform integer to numeric
    }

    id <- model.extract(mf, "id")
    if (ny==3 && (is.null(id))) stop("id is required for start-stop data")
    if (!is.null(id)) {
        if (is.null(attr(Y, 'states'))) {
            ytemp <- Y
            attr(ytemp, 'states') <- 'event'  # survcheck2 wants a states attr
            check <- survcheck2(ytemp, id)
        }
        else check <- survcheck2(Y, id)

        if (any(check$flag > 0)) 
                stop("one or more flags are >0 in survcheck")
        n.startstate <- sum(check$transitions[,1] >1)
        if (ny ==2) samestart=TRUE   # everyone starts at the same time
        else {
           etemp  <- tapply(Y[,1], id, min)
           samestart <- all(etemp== etemp[1])
        }    
    } else check <- NULL
    if (length(id)==0) id <- seq.int(n)

    # Finally, it's time to do the work.
    if (is.null(check) || (n.startstate==1 & samestart)) simple <- TRUE
    else simple <- FALSE
    if (!simple) stop("delayed entry is not yet implemented")
    
    if (ny == 3 && anyDuplicated(id)) {
        # survcheck2 has ruled out gaps and overlap. Only the last stop
        # is an endpoint. Earlier boundaries are not censoring times.
        if (type != "counting") stop("multiple states are not supported")
        group <- match(id, unique(id))
        if (anyDuplicated(group[Y[,3] != 0]))
            stop("recurrent events are not supported")
        if (nrow(unique(data.frame(group, mf[-1]))) != max(group))
            stop("time-varying predictors or weights are not supported")
        ord <- order(group, Y[,2])
        last <- ord[!duplicated(group[ord], fromLast=TRUE)]
        if (any(Y[-last,3] != 0))
            stop("events before the last interval are not supported")
        Y <- Surv(Y[last,2], Y[last,3])
        ny <- 2
        n <- length(last)
        data <- data[last, , drop=FALSE]
        casewt <- casewt[last]
    }

    # For baseline predicted probabilities, use the same approximations as the
    #  Cox model, if allowed by the 'efron' option.
    if (efron && fit$method == "efron") 
        s0 <- survfit(Y ~1, weights= casewt, se.fit=FALSE, ctype=2, stype=2)
    else s0 <- survfit(Y ~1, weights= casewt,se.fit=FALSE, stype=1)
    if (missing(times)) times <- s0$time[s0$n.event >0]
    p0 <- 1- summary(s0, times, extend=TRUE)$surv

    # model predictions
    Terms <- terms(fit)
    if (missing(newdata) && identical(class(fit), "coxph") &&
        type == "right" && length(fit$linear.predictors) == n &&
        !length(unlist(attr(Terms, "specials"))) &&
        is.null(attr(Terms, "offset")) && !any(attr(Terms, "order") > 1)) {
        # For a single baseline, expand only the requested horizons.
        # Apply risk before exponentiation so a tiny baseline survival
        # does not round to zero before multiplication on the hazard scale.
        base <- survfit(fit, se.fit=FALSE)
        h <- summary(base, times, extend=TRUE)$cumhaz
        p1 <- -expm1(-outer(h, exp(fit$linear.predictors)))
        dimnames(p1) <- list(NULL, row.names(mf))
    } else {
        s1 <- survfit(fit, newdata=data, se.fit=FALSE)
        p1 <- 1- summary(s1, times, extend=TRUE)$surv
    }
    # With strata, summary stacks one curve per subject. A single
    # validation subject also yields a vector.
    if (length(p1) != length(times)*n)
        stop("expected one prediction per outcome and time")
    if (is.null(dim(p1))) dim(p1) <- c(length(times), n)

    dtime <- Y[,ny-1]  # time and status in the data
    dstat <- Y[,ny]
    n <- length(dtime)
    ntime <- length(times)

    # Censoring distribution
    scoretime <- times
    if (ties) {
        # Use ranks so that censoring follows same-time events and scores
        # without ever moving past a later evaluation time.
        grid <- sort(unique(c(dtime, times)))
        scoretime <- 2 * match(times, grid)
        dtime <- 2 * match(dtime, grid) + (dstat == 0)
    }

    c0 <- survfit0(survfit(Surv(dtime, 1-dstat) ~ 1, weights=casewt))
    b0 <- b1 <- matrix(0, nrow=n, ncol=ntime)
    casewt <- casewt/sum(casewt)
    brier <- matrix(0, ntime, 2)
    eff.n <- double(ntime)  # the effective n
    for (i in 1:ntime) {
        indx <- findInterval(pmin(dtime, scoretime[i]), c0$time)
        wt <- ifelse(dtime < scoretime[i] & dstat==0, 0, casewt/c0$surv[indx])
        eff.n[i] <- 1/sum(wt^2)  # the sum of the weights is always 1
                     
        b0[,i] <- ifelse(dtime > scoretime[i], p0[i]^2, (dstat- p0[i])^2)
        b1[,i] <- ifelse(dtime > scoretime[i], p1[i,]^2, (dstat- p1[i,])^2)
        brier[i,] <- c(sum(wt*b0[,i]), sum(wt*b1[,i]))/ sum(wt)
    }       
    ret <- list(rsquared= 1- brier[,2]/brier[,1], brier=brier[,2], times=times)
    if (detail) {
        ret$p0 <- p0
        ret$phat <- p1
        ret$eff.n <- eff.n
    }
    ret
}
