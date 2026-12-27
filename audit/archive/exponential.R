library(survival)
options(warn = 2)
d <- data.frame(t = c(seq(.5, 1.5, length.out = 30), 1800, 2000, 2200),
                g = rep(0:1, c(30, 3)))
fit <- survreg(Surv(t) ~ g, data = d, dist = "exponential")
ll <- function(mu) sum(dexp(d$t, rate = 1 / mu, log = TRUE))
exact <- c(ll(mean(d$t)), ll(ave(d$t, d$g)))
print(rbind(package = c(fit$loglik, summary(fit)$chi),
            direct = c(exact, 2 * diff(exact))), digits = 12)
print(coef(fit))
print(fit$iter)
stopifnot(abs(fit$loglik[2] - exact[2]) < 1e-6)
# The same times with only an intercept expose the failure hidden in the two-group fit.
print(tryCatch(survreg(Surv(t) ~ 1, data = d, dist = "exponential"),
               error = conditionMessage))
