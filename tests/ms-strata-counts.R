library(survival)

# Include a stratum with one event and one with only censoring.
d <- data.frame(id=1:12, time=rep(1:4, 3), g=rep(1:3, each=4),
                status=factor(c(0,1,2,1, 0,0,2,0, 0,0,0,0)))
fit <- survfit(Surv(time, status) ~ g, d, id=id)
s <- summary(fit)
stopifnot(identical(dim(s$n.transition), c(4L, 2L)),
          all(s$n.transition == rbind(c(1,0), c(0,1), c(1,0), c(0,1))),
          all(s$n.censor[,1] == c(1,0,0,2)),
          all(s$n.censor[,-1] == 0),
          all(table(s$strata) == c(3,1,0)))
df <- summary(fit, data.frame=TRUE)
stopifnot(identical(df$n.censor, c(s$n.censor)))

# With one event per group, apply simplifies every result to a vector.
d$status[c(3,4)] <- "0"
fit <- survfit(Surv(time, status) ~ g, d, id=id)
s <- summary(fit)
stopifnot(identical(colnames(s$n.transition), colnames(fit$n.transition)),
          identical(colnames(s$n.censor), colnames(fit$n.censor)),
          all(s$n.transition == diag(2)))
