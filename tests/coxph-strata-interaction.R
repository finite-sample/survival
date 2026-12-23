library(survival)

# A two-level factor and its 0/1 indicator encode the same interaction.
d <- transform(lung, group=factor(age > 60), older=as.numeric(age > 60))
a <- coxph(Surv(time, status) ~ group * strata(sex), d)
b <- coxph(Surv(time, status) ~ older * strata(sex), d)
rows <- c(11, 8, 5, 2, 7)
nd <- d[rows, ]
for (ref in c("strata", "sample", "zero")) {
    expected <- predict(b, se.fit=TRUE, reference=ref)
    p <- predict(a, nd, se.fit=TRUE, reference=ref)
    stopifnot(all.equal(unname(p$fit), unname(expected$fit[rows])),
              all.equal(unname(p$se.fit), unname(expected$se.fit[rows])),
              all.equal(p$fit, predict(a, nd, reference=ref)))
}

# The fitted means and factor levels suffice for sample-centered predictions.
expected <- predict(a, nd, reference="sample")
rm(d)
stopifnot(all.equal(predict(a, nd, reference="sample"), expected))
