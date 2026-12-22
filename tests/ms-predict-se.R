library(survival)

d <- transform(mgus2, time=pmin(ptime, futime),
               event=factor(ifelse(pstat == 1 & ptime <= futime, 1, 2*death)))
fit <- coxph(Surv(time, event) ~ age, d, id=id)
for (kind in c("lp", "risk")) {
    error <- tryCatch(predict(fit, type=kind, se.fit=TRUE), error=conditionMessage)
    stopifnot(is.character(error), grepl("se.fit", error, fixed=TRUE))
}
stopifnot(all.equal(predict(fit, type="risk"), exp(predict(fit))))
