library(survival)
d <- data.frame(id=1:8, time=rep(1:4,2), status=factor(rep(c(2,0,1,1),2)),
                group=rep(1:2,each=4))
# Identical histories. The second stratum represents twice as many subjects.
for (i in list(1:8, c(1,5,2,6,3,7,4,8))) {
    f <- finegray(Surv(time, status) ~ id + strata(group), d[i, ], weights=group)
    expected <- c(1, 2/3, 1, 1, 1)
    stopifnot(isTRUE(all.equal(f$fgwt, c(expected, 2*expected))))
}
