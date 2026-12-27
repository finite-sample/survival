library(survival)
loadfun <- function(file) {
    env <- new.env(parent=asNamespace("survival"))
    sys.source(file, env)
    env$brier
}
args <- commandArgs(TRUE)
before <- loadfun(args[1])
after <- loadfun(args[2])
for (n in c(228, 2982)) {
    d <- rotterdam[seq_len(n), ]
    f <- coxph(Surv(rtime,recur) ~ age + meno + nodes, d)
    score <- function(fun) fun(f, c(365,730,1095), detail=TRUE)
    a <- score(before)
    b <- score(after)
    print(all.equal(a,b, tolerance=1e-10))
    stopifnot(isTRUE(all.equal(a,b,tolerance=1e-10)))
    measure <- function(fun) {
        gc()
        system.time(score(fun), gcFirst=FALSE)[["elapsed"]]
    }
    for (i in 1:6) {
        order <- if (i%%2) c(1,2) else c(2,1)
        elapsed <- vapply(list(before,after)[order], measure, numeric(1))
        cat(n,i,elapsed[order],"\n")
    }
}
