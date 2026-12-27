library(survival)
options(warn = 2)
same <- function(x, y) stopifnot(max(abs(x - y)) < 1e-9)
mse <- function(y, p) mean((y - p)^2)

# Before the first censoring, every outcome is observed. Reconstruct
# absolute risk directly from the Efron risk sets and fitted coefficients.
risk <- function(time, dead, X, beta, day) {
    stopifnot(min(time[!dead]) > day)
    r <- exp(drop(X %*% beta))
    H <- 0
    for (t in unique(time[dead & time <= day])) {
        events <- dead & time == t
        k <- sum(events)
        H <- H + sum(1 / (sum(r[time >= t]) - (0:(k-1))/k * sum(r[events])))
    }
    -expm1(-H * r)
}

e <- subset(colon, etype == 2)
form <- Surv(time, status) ~ rx + age + sex + node4 + extent
a <- coxph(form, colon, subset = etype == 2)
b <- coxph(form, e)
same(coef(a), coef(b))
X <- with(e, cbind(rx == "Lev", rx == "Lev+5FU", age, sex, node4, extent))
p <- risk(e$time, e$status == 1, X, coef(b), 365)
y <- with(e, time <= 365 & status == 1)
sa <- brier(a, 365, detail = TRUE)
sb <- brier(b, 365, detail = TRUE)
same(sb$phat[1, ], p)
same(sb$brier, mse(y, p))
same(sa$brier, mse(y, sa$phat[1, seq_along(y)]))
if (ncol(sa$phat) == nrow(colon)) same(sa$phat[1, colon$etype == 2], p)
ref <- 1 - mse(y, p) / mse(y, mean(y))
same(sb$rsquared, ref)
out <- data.frame(metric = "colon scaled Brier 365", representation = c("subset=", "filtered"),
                  rows = c(ncol(sa$phat), ncol(sb$phat)),
                  reported = c(sa$rsquared, sb$rsquared), reference = ref)

d <- transform(lung, dead = status == 2, pid = seq_along(time))
f <- coxph(Surv(time, dead) ~ age + sex, d)
p <- risk(d$time, d$dead, with(d, cbind(age, sex)), coef(f), 60)
ref <- mse(d$time <= 60 & d$dead, p)
same(brier(f, 60)$brier, ref)
out <- rbind(out, data.frame(metric = "lung Brier 60", representation = "intact",
                             rows = nrow(d), reported = brier(f, 60)$brier, reference = ref))
for (cuts in list(90, seq(90, 360, 30))) {
    s <- survSplit(Surv(time, dead) ~ ., d, cut = cuts)
    g <- coxph(Surv(tstart, time, dead) ~ age + sex, s, id = pid)
    same(coef(g), coef(f))
    z <- brier(g, 60, detail = TRUE)
    same(z$phat[1, ], p[s$pid])
    same(z$brier, mse(s$time <= 60 & s$dead == 1, p[s$pid]))
    out <- rbind(out, data.frame(metric = "lung Brier 60", representation = paste(length(cuts), "cuts"),
                                 rows = nrow(s), reported = z$brier, reference = ref))
}

v <- with(veteran, data.frame(t = ceiling(time/7), s = status, x = trt))
cells <- aggregate(list(w = rep(1, nrow(v))), v, sum)
full <- coxph(Surv(t, s) ~ x, v, ties = "breslow")
compressed <- coxph(Surv(t, s) ~ x, cells, weights = w, ties = "breslow")
same(coef(full), coef(compressed))
same(vcov(full), vcov(compressed))
km <- function(dat) {
    u <- sort(unique(dat$t))
    h <- vapply(u, function(t) sum(dat$s[dat$t == t])/sum(dat$t >= t), numeric(1))
    left <- c(0, 1 - cumprod(1 - h))
    function(t) left[match(t, u)]
}
test <- function(fit, tr = "km") cox.zph(fit, transform = tr)$table[1, 3]
same(test(full, "identity"), test(compressed, "identity"))
same(test(full), test(full, km(v)))
same(test(full), test(compressed, km(v)))
same(test(compressed), test(full, km(cells)))
out <- rbind(out, data.frame(metric = "veteran PH p", representation = c("individual", "frequency"),
                             rows = c(nrow(v), nrow(cells)), reported = c(test(full), test(compressed)),
                             reference = test(full, km(v))))
out$version <- as.character(packageVersion("survival"))
print(out, row.names = FALSE)
args <- commandArgs(TRUE)
if (length(args)) write.csv(out, args[1], row.names = FALSE)
