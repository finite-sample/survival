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

d$pid <- seq_len(nrow(d))
s <- survSplit(Surv(time,event) ~ ., d, cut=seq(90,360,30))
splitfit <- coxph(Surv(tstart,time,event) ~ age + sex, s, id=pid, ties="breslow")
train <- d[1:114, ]
val <- d[115:228, ]
heldfit <- coxph(Surv(time,event) ~ age + sex, train, ties="breslow")
newdata <- train
mort <- subset(colon, etype == 2)
form <- Surv(time,status) ~ rx + age + sex + node4 + extent
whole <- coxph(form, colon, subset=etype == 2, ties="breslow")
filtered <- coxph(form, mort, ties="breslow")
design <- data.frame(time=mort$time, event=mort$status, model.matrix(filtered))
write.csv(design, file.path(out, "mortality.csv"), row.names=FALSE)
scores <- data.frame(case=c("lung", "split", "holdout", "subset", "filtered"),
                     score=c(brier(f,60)$brier, brier(splitfit,60)$brier,
                             brier(heldfit,60,newdata=val)$brier,
                             brier(whole,365)$brier, brier(filtered,365)$brier))
write.csv(scores, file.path(out, "cohorts.csv"), row.names=FALSE)
