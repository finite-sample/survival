library(survival)

# A change of units should leave both the term and its uncertainty unchanged.
a <- survreg(Surv(time, status) ~ age, lung)
b <- survreg(Surv(time, status) ~ I(age/10), lung)
pa <- predict(a, type="terms", se.fit=TRUE)
pb <- predict(b, type="terms", se.fit=TRUE)
expected <- abs(lung$age - mean(lung$age)) * sqrt(vcov(a)[2,2])
stopifnot(all.equal(c(pa$fit), c(pb$fit)),
          all.equal(c(pa$se.fit), expected),
          all.equal(c(pb$se.fit), expected))

# A factor term includes covariance between its coefficients.
d <- subset(lung, !is.na(ph.ecog))
fit <- survreg(Surv(time, status) ~ age + factor(ph.ecog), d, x=TRUE)
j <- 3:ncol(fit$x)
x <- sweep(fit$x[,j], 2, fit$means[j])
ref <- sqrt(diag(x %*% vcov(fit)[j,j] %*% t(x)))
p <- predict(fit, d, type="terms", terms=2, se.fit=TRUE)
stopifnot(all.equal(c(p$se.fit), unname(ref)))

# An intercept alone leaves no term columns.
fit <- survreg(Surv(time, status) ~ 1, lung)
p <- predict(fit, type="terms", se.fit=TRUE)
stopifnot(identical(dim(p$fit), c(nrow(lung), 0L)),
          identical(dim(p$fit), dim(p$se.fit)))
