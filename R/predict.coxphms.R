# Modified from predict.coxph
predict.coxphms <- function(object, newdata, 
                       type=c("lp", "risk", "expected", "terms", "survival"),
                       se.fit=FALSE, na.action=na.pass,
                       terms=names(object$assign), collapse, 
                       reference=c("strata", "sample", "zero"), ...) {
    if (!inherits(object, 'coxphms'))
        stop("Primary argument much be a coxphms object")

    has.strata <- nrow(object$smap) >1
    type <-match.arg(type)
    if (missing(reference) && (type=="terms" || !has.strata)) 
        reference <- "sample"
    else reference <- match.arg(reference)

    if (type=="lp" || type=="risk") {
        # this is a common and simple case, so dispose of it first
        beta <- coef(object, matrix=TRUE)
        if (missing(newdata)) X <- model.matrix(object)
        else X <- model.matrix(object, data=newdata)
        if (reference=="sample") X <- X- rep(object$means, each=nrow(X))
        else if (reference=="strata") stop ("strata reference unfinished")
        eta <- X %*% beta 
        if (type=="lp") return(eta) else return(exp(eta))
    }       

    stop("predict.coxphms not complete for type expected, survival and terms")
}
