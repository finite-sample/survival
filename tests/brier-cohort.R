library(survival)
d <- subset(colon, etype == 2)
form <- Surv(time, status) ~ rx + age + sex + node4 + extent
a <- coxph(form, colon, subset=etype == 2)
b <- coxph(form, d)
sa <- brier(a, 365, detail=TRUE)
sb <- brier(b, 365, detail=TRUE)
stopifnot(isTRUE(all.equal(sa$brier, sb$brier)), ncol(sa$phat) == nrow(d))

# Missing covariates, nonconsecutive row names and a transformed term.
train <- lung[1:114, ]
test <- lung[115:228, ]
train$age[3] <- NA
fit <- coxph(Surv(time, status) ~ log(age) + sex, train, na.action=na.exclude)
s <- brier(fit, 60, detail=TRUE)
stopifnot(ncol(s$phat) == 113)
newdata <- train
held <- brier(fit, 60, newdata=test, detail=TRUE)
stopifnot(isTRUE(all.equal(held$brier, mean((held$phat - (test$time <= 60))^2))))
rm(newdata)
subfit <- coxph(Surv(time, status) ~ log(age) + sex, lung, subset=1:114)
stopifnot(ncol(brier(subfit, 60, test[1:40, ], detail=TRUE)$phat) == 40)

g <- coxph(Surv(time, status) ~ age + strata(sex), lung)
val <- lung[c(10, 2, 9, 1), ]
tau <- c(30, 60)
curves <- vapply(seq_len(nrow(val)), function(i) {
    sf <- survfit(g, newdata=val[i, , drop=FALSE], se.fit=FALSE)
    1-summary(sf, times=tau, extend=TRUE)$surv
}, numeric(2))
stopifnot(isTRUE(all.equal(brier(g, tau, val, detail=TRUE)$phat, curves)),
          isTRUE(all.equal(brier(g, tau, val[1, ])$brier, curves[,1]^2)))
