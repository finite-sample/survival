library(survival)
d <- data.frame(id=1:6, t=1:6, status=factor(c(0,1,2,1,2,0)))
fit <- survfit(Surv(t, status) ~ 1, d, id=id)
curves <- survival:::survfit_curves
stopifnot(all.equal(curves(fit, FALSE, "(s0)")$y, fit$pstate[, -1, drop=FALSE]),
          all.equal(curves(fit, 2, "(s0)")$y, fit$cumhaz[, 2, drop=FALSE]))
p <- curves(fit, FALSE, "(s0)", cumprob=c(3, 2))$y
stopifnot(all.equal(p[,1], fit$pstate[,3]),
          all.equal(p[,2], rowSums(fit$pstate[,2:3])))
# With two prediction rows, selecting transition 2 must retain both rows.
fit$cumhaz <- array(1:12, c(3,2,2))
fit$std.chaz <- fit$cumhaz / 10
h <- curves(fit, 2, "(s0)")
stopifnot(identical(h$y, fit$cumhaz[,,2]), identical(h$se, fit$std.chaz[,,2]))
