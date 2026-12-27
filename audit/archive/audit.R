# Run with Rscript --vanilla audit.R [output.csv] [--strict].
# No package other than survival and base R is needed.
library(survival)
options(warn = 2)
args <- commandArgs(TRUE)
dest <- setdiff(args, "--strict")
stopifnot(length(dest) <= 1, !length(dest) || endsWith(dest, ".csv"))
results <- list()
same <- function(a, b, tol = 1e-7) {
    isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol))
}
compare <- function(test, reported, reference) {
    stopifnot(length(reported) == 1, length(reference) == 1,
              is.finite(reported), is.finite(reference))
    results[[test]] <<- data.frame(
        version = as.character(packageVersion("survival")), test,
        reported = unname(reported), reference = unname(reference),
        agrees = same(reported, reference)
    )
}

# 1. A held-out score cannot depend on a different object in the formula environment.
# With no censoring through day 90 the Brier score is ordinary mean squared error.
local({
    train <- lung[1:114, ]
    test <- lung[115:228, ]
    tau <- c(60, 90)
    stopifnot(min(lung$time[lung$status == 1]) > max(tau))
    fit <- coxph(Surv(time, status) ~ age + sex, train, ties = "breslow")
    risk <- function(d) exp(coef(fit)[1] * d$age + coef(fit)[2] * d$sex)
    event_times <- train$time[train$status == 2]
    H <- vapply(tau, function(t) {
        sum(vapply(event_times[event_times <= t], function(u) {
            1 / sum(risk(train)[train$time >= u])
        }, numeric(1)))
    }, numeric(1))
    prob <- -expm1(-outer(H, risk(test)))
    observed <- outer(tau, test$time, ">=") * 1
    mse <- rowMeans((observed - prob)^2)
    null <- rowMeans((observed - rowMeans(observed))^2)
    newdata <- test
    control <- brier(fit, tau, newdata = test, detail = TRUE)
    stopifnot(same(control$brier, mse), same(control$phat, prob))
    newdata <- train
    actual <- brier(fit, tau, newdata = test, detail = TRUE)
    stopifnot(same(actual$phat, prob))
    compare("Brier day 60", actual$brier[1], mse[1])
    compare("Brier day 90", actual$brier[2], mse[2])
    compare("Scaled Brier day 60", actual$rsquared[1], 1 - mse[1] / null[1])
    # Identify which outcomes reproduce the wrong answer.
    mixed <- rowMeans((outer(tau, train$time, ">=") - prob)^2)
    if (!same(actual$brier, mse)) stopifnot(same(actual$brier, mixed))
    newdata <- test[114:1, ]
    reversed <- brier(fit, tau, newdata = test)
    compare("Brier day 60, reversed decoy", reversed$brier[1], mse[1])
})

# 2. For a lognormal model the median is exp(X beta + offset).
# The sex-based offset is a synthetic test input, not a clinical assumption.
local({
    d <- transform(lung, o = log(2) * (sex - 1))
    fit <- survreg(Surv(time, status) ~ age + offset(o), d, dist = "lognormal")
    target <- exp(coef(fit)[1] + coef(fit)[2] * d$age + d$o)
    stopifnot(same(predict(fit), target), same(d$o[7], log(2)))
    compare("Lognormal response row 7", predict(fit, d)[7], target[7])
    q <- predict(fit, d, type = "quantile", p = .5, se.fit = TRUE)
    compare("Lognormal median row 7", q$fit[7], target[7])
    x <- c(1, d$age[7])
    delta <- target[7] * sqrt(drop(x %*% vcov(fit)[1:2, 1:2] %*% x))
    compare("Lognormal median SE row 7", q$se.fit[7], delta)
    pair <- data.frame(age = c(62, 62), o = c(0, log(2)))
    y <- predict(fit, pair, type = "quantile", p = .5)
    compare("Median ratio at equal age", y[2] / y[1], 2)
})

# 3. Compare diagnostics to a direct maximization on the original time scale.
# At a fixed shape the saturated model chooses the best scale for this one interval.
interval <- function(hi, sigma) {
    d <- data.frame(lo = c(6, 8, 9, 10, 11, 12, 14),
                    hi = c(6, 8, 9, hi, 11, 12, 14))
    f <- survreg(Surv(lo, hi, type = "interval2") ~ 1, d,
                 dist = "weibull", scale = sigma)
    prob <- function(mu) pweibull(hi, 1/sigma, mu) - pweibull(10, 1/sigma, mu)
    best <- optimize(prob, c(1, 50), maximum = TRUE, tol = 1e-10)
    mu <- exp(unname(coef(f)))
    stopifnot(same(log(prob(mu)), residuals(f, "matrix")[4, "g"]))
    list(fit = f, center = best$maximum, fitted = mu,
         dev = sqrt(2 * log(best$objective / prob(mu))))
}
local({
    a <- interval(10.1, 1)
    compare("Absolute deviance (10,10.1]", abs(residuals(a$fit, "deviance")[4]), a$dev)
    b <- interval(12, .25)
    compare("Implied center (10,12]", b$fitted + residuals(b$fit, "response")[4], b$center)
})

# Sensitivity exercise. Replace each exact death time with (time, time+1].
# A missing upper endpoint preserves right censoring. This is modified lung data.
local({
    d <- transform(lung, end = ifelse(status == 2, time + 1, NA_real_))
    f <- survreg(Surv(time, end, type = "interval2") ~ age + sex, d)
    event <- d$status == 2
    lo <- d$time[event]
    hi <- lo + 1
    k <- 1 / f$scale
    fitted <- exp(f$linear.predictors[event])
    logp <- function(mu) log(pweibull(hi, k, mu) - pweibull(lo, k, mu))
    center <- ((hi^k - lo^k) / (k * log(hi / lo)))^(1/k)
    numerical <- vapply(lo, function(t) {
        p <- function(mu) pweibull(t + 1, k, mu) - pweibull(t, k, mu)
        optimize(p, c(t/2, 2*(t+1)), maximum = TRUE, tol = 1e-9)$objective
    }, numeric(1))
    stopifnot(all(center > lo & center < hi),
              max(abs(exp(logp(center)) - numerical)) < 1e-12,
              max(abs(logp(fitted) - residuals(f, "matrix")[event, "g"])) < 1e-9)
    ref <- sqrt(2 * (log(numerical) - logp(fitted)))
    got <- abs(residuals(f, "deviance")[event])
    compare("Deaths with |deviance residual| > 3", sum(got > 3), sum(ref > 3))
    compare("Absolute deviance (387,388]", got[lo == 387], ref[lo == 387])
    if (length(dest)) {
        write.csv(data.frame(row = which(event), lo, hi, fitted, center,
                             reported_abs = got, reference_abs = ref),
                  sub("[.]csv$", "-intervals.csv", dest),
                  row.names = FALSE)
    }
})

# 4. A standard error request must leave the point estimate unchanged.
local({
    d <- transform(lung, o = log(2) * (sex - 1))
    f <- coxph(Surv(time, status) ~ age + offset(o), d)
    target <- exp((d$age - mean(d$age)) * coef(f) + d$o)
    risk <- predict(f, type = "risk", reference = "sample")
    stopifnot(same(target, risk), same(risk, exp(f$linear.predictors)))
    with_se <- predict(f, type = "risk", reference = "sample", se.fit = TRUE)$fit
    compare("Cox risk with SE row 1", with_se[1], target[1])
    stopifnot(same(with_se / with_se[1], risk / risk[1]))
    compare("Cox risk on explicit data with SE",
            predict(f, d, type = "risk", reference = "sample", se.fit = TRUE)$fit[1], target[1])
})

# 5. Known upstream issue 326. All fail at distinct times, with one crossover.
# Solve the partial likelihood score independently, then sum the hazard increments.
local({
    n <- 300L
    d <- data.frame(t = seq_len(2*n), x = c(rep(0, n-1), 1, 0, rep(1, n-1)))
    revsum <- function(x) rev(cumsum(rev(x)))
    score <- function(b) {
        w <- exp(b * d$x)
        sum(d$x - revsum(w*d$x)/revsum(w))
    }
    beta <- uniroot(score, c(-15, 0), tol = 1e-12)$root
    H <- cumsum(exp(beta)/revsum(exp(d$x * beta)))
    S <- exp(-H)
    f <- coxph(Surv(t) ~ x, d)
    curve <- survfit(f, newdata = data.frame(x = 1), stype = 2)
    flipped <- transform(d, x = 1 - x)
    other <- survfit(coxph(Surv(t) ~ x, flipped), newdata = data.frame(x = 0))
    stopifnot(same(coef(f), beta), same(curve$cumhaz, H), same(other$surv, S))
    compare("Cox survival at 450", curve$surv[450], S[450])
    compare("Cox median time", median(curve), which(S < .5)[1])
})
out <- do.call(rbind, results)
options(width = 115)
print(out, row.names = FALSE, digits = 9)
if (length(dest)) write.csv(out, dest[1], row.names = FALSE)
if ("--strict" %in% args) stopifnot(all(out$agrees))
