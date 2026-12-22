library(survival)

d <- transform(lung, off=ifelse(sex == 1, 0, .5))
for (fit in list(survreg(Surv(time, status) ~ age + offset(off), d),
                 survreg(Surv(time, status) ~ age + offset(off), d, scale=1),
                 survreg(Surv(time, status) ~ age + offset(off) + strata(sex), d))) {
    for (kind in c("lp", "response", "quantile", "uquantile")) {
        original <- predict(fit, type=kind)
        a <- predict(fit, d, type=kind, se.fit=TRUE)
        b <- predict(fit, transform(d, off=off + log(2)), type=kind, se.fit=TRUE)
        stopifnot(all.equal(as.numeric(original), as.numeric(a$fit)))
        if (kind %in% c("lp", "uquantile"))
            stopifnot(all.equal(b$fit, a$fit + log(2)), all.equal(b$se.fit, a$se.fit))
        else
            stopifnot(all.equal(b$fit, 2*a$fit), all.equal(b$se.fit, 2*a$se.fit))
    }
}
