library(survival)
d <- transform(lung, w=1+seq_along(time)%%3)
tau <- c(2, 60, 356, 1500)
for (method in c("breslow", "efron")) {
    fit <- coxph(Surv(time,status) ~ age + factor(sex), d,
                 weights=w, ties=method)
    train <- brier(fit, tau, detail=TRUE)
    explicit <- brier(fit, tau, newdata=d, detail=TRUE)
    stopifnot(isTRUE(all.equal(train, explicit, tolerance=1e-10)))
}

# Baseline survival can underflow even for a finite subject hazard.
d <- data.frame(t=1:600, x=c(rep(0,299), 1, 0, rep(1,299)))
fit <- coxph(Surv(t) ~ x, d)
risk <- exp(d$x * coef(fit))
haz <- sum(1/rev(cumsum(rev(risk)))[1:450])
expected <- -expm1(-haz*risk[600])
stopifnot(abs(brier(fit, 450, detail=TRUE)$phat[1,600] - expected) < 1e-9)
