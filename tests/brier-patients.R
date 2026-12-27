library(survival)
d <- transform(lung, dead=status==2, pid=seq_along(time), w=1+seq_along(time)%%2)
f <- coxph(Surv(time, dead) ~ age + sex, d, weights=w)
s <- survSplit(Surv(time, dead) ~ ., d, cut=c(90, 180, 365))
s <- s[rev(seq_len(nrow(s))), ]
g <- coxph(Surv(tstart, time, dead) ~ age + sex, s, id=pid, weights=w)
tau <- c(60, 240, 400)
a <- brier(f, tau, detail=TRUE)
b <- brier(g, tau, detail=TRUE)
stopifnot(isTRUE(all.equal(coef(f), coef(g))),
          isTRUE(all.equal(a$brier, b$brier)),
          isTRUE(all.equal(a$rsquared, b$rsquared)),
          isTRUE(all.equal(a$eff.n, b$eff.n)), ncol(b$phat) == nrow(d))
s$age <- s$age + (s$tstart > 0)
vary <- coxph(Surv(tstart, time, dead) ~ age + sex, s, id=pid)
stopifnot(inherits(try(brier(vary, tau), silent=TRUE), "try-error"))
