# Diagnostic only. Run from this directory in a fresh Rscript process.
library(survival)
trace("survreg.fit", where = asNamespace("survival"), print = FALSE,
      exit = quote(if (exists("fit0", inherits = FALSE))
          print(fit0[c("flag", "iter", "coef", "loglik")])))
source("exponential.R")
untrace("survreg.fit", where = asNamespace("survival"))
