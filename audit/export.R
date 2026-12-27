library(survival)
options(warn=2)
out <- commandArgs(TRUE)[1]
dir.create(out, showWarnings=FALSE, recursive=TRUE)
d <- with(lung, data.frame(time, event=as.integer(status==2), age, sex))
write.csv(d, file.path(out, "lung.csv"), row.names=FALSE)
f <- coxph(Surv(time,event) ~ age + sex, d, ties="breslow")
tau <- c(60, 92.25, 92.75, 120.75, 365.75)
stopifnot(!any(d$time[d$event==0] %in% tau))
km <- survfit(Surv(time,event) ~ 1,d)
scores <- data.frame(day=tau, km=summary(km, times=tau)$surv,
                     age=unname(coef(f)[1]), sex=unname(coef(f)[2]),
                     brier=brier(f,tau)$brier)
write.csv(scores, file.path(out, "scores.csv"), row.names=FALSE)
