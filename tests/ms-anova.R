library(survival)

d <- transform(mgus2, time=pmin(ptime, futime),
               event=factor(ifelse(pstat == 1 & ptime <= futime, 1, 2*death)))
fit <- coxph(Surv(time, event) ~ age, d, id=id)
larger <- update(fit, ~ . + sex)
ordinary <- coxph(Surv(futime, death) ~ age, d)
for (models in list(list(fit), list(fit, larger), list(ordinary, fit))) {
    error <- tryCatch(do.call(anova, models), error=conditionMessage)
    stopifnot(is.character(error), grepl("not available for multistate", error))
}
stopifnot(inherits(anova(ordinary), "anova"))
