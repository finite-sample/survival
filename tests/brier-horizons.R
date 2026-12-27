library(survival)
d <- data.frame(t=1:8, e=c(1,0,1,1,0,1,1,1), x=c(0,1,1,0,0,1,0,1))
f <- coxph(Surv(t,e) ~ x, d, ties="breslow")
# One death at 1 and one censoring at 2. The next event is at 3.
s <- brier(f, c(2.25, 2.75), detail=TRUE)
p <- s$phat[1, ]
expected <- ((1-p[1])^2 + (7/6)*sum(p[3:8]^2))/8
stopifnot(isTRUE(all.equal(s$brier, rep(unname(expected), 2))))
