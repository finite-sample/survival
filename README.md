# survival <img src='man/figures/logo.png' align="right" height="120" />

This is the source code for the "survival" package in R.  It gets posted to the comprehensive R archive (CRAN) at intervals, each such posting preceded a thorough test. (I run the test suite for all 800+ packages that depend on survival.)  In general, each new push to CRAN will update the second term of the version number, e.g. 2.40-5 to 2.41-0.  Updates only to the github source increment after the dash.  (If an error is found in the process of CRAN submission then the published CRAN version may be x.yy-1 or even x.yy-2 or 3.) I of course have local working and test versions, which is where I would pull suggested updates to check them out.

The vignettes are slowly being migrated to a companion package survivalVignettes. One reason is that the survival package is already very large, a second is that a recommended package cannot depend on any other packages outside of base + recommended. Some vignettes reference methods or data in other packages, and Rmd is more natural than Sweave for a substantial fraction of users.

A ToDo file lists additions and issues that I am thinking of. New things get added faster than old ones are removed, unfortunately. At the start are some that I would particularly appreciate help with. I have recently shifted to git, which should help with this. (The package has spent 8-11 years managed successively in each of SCCS, rcs, svn, and mercurial.) For those who want to contribute, remember this is a recommended package: you can not use your favorite tidyverse, ggxxx, data.table, etc. package. Recommended packages are only allowed to depend on base R + other recommended packages. 

I am happy to receive pull requests but will not accept them until I i. pull a copy down to my development area ii. merge with the current master and iii. run CMD check. If I make any small tweaks (such as the inst/NEWS.Rd entry) I'll merge it back via my branch. Unfortunately, I am often quite slow.

Edit package code directly in `R/` and `src/`. The [noweb notes](noweb/Readme)
preserve historical descriptions of the algorithms. Their code excerpts
can differ from the current implementations.
