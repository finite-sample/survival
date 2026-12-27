library(survival)
late <- data.frame(id=c(1,2,1,3,4,5), start=c(0,2,.5,0,0,0),
                   stop=c(.5,4,6,1,5,7), status=factor(c(0,1,1,2,1,0)))
getwt <- function(d) {
    z <- finegray(Surv(start, stop, status) ~ id, d, id=id)
    z$fgwt[z$id == 3]
}
stopifnot(isTRUE(all.equal(getwt(late[order(late$id), ]), c(1,4/3))),
          isTRUE(all.equal(getwt(late), c(1,4/3))))
