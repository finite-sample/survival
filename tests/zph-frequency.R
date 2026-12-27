library(survival)
# Under Breslow ties a frequency table represents the same risk sets.
v <- with(veteran, data.frame(week=ceiling(time/7), status, trt))
cells <- aggregate(list(freq=rep(1, nrow(v))), v, sum)
a <- coxph(Surv(week, status) ~ trt, v, ties="breslow")
b <- coxph(Surv(week, status) ~ trt, cells, weights=freq, ties="breslow")
stopifnot(isTRUE(all.equal(coef(a), coef(b))))
u <- sort(unique(v$week))
haz <- vapply(u, function(t)
    sum(v$status[v$week == t])/sum(v$week >= t), numeric(1))
left <- function(t) c(0, 1-cumprod(1-haz))[match(t,u)]
expected <- cox.zph(a, transform=left)$table
stopifnot(isTRUE(all.equal(cox.zph(a)$table, expected)),
          isTRUE(all.equal(cox.zph(b)$table, expected)))
cells$freq <- as.integer(cells$freq)
ci <- coxph(Surv(week, status) ~ trt, cells, weights=freq, ties="breslow")
stopifnot(isTRUE(all.equal(cox.zph(ci)$table, expected)),
          isTRUE(all.equal(cox.zph(ci, "identity")$table,
                           cox.zph(a, "identity")$table)))
