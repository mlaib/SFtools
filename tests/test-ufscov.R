# The result on a stored data set is the result of version 1.0.0.
library(SFtools)
dat <- read.csv(system.file("extdata", "sim300.csv", package = "SFtools"))
ref <- read.csv(system.file("extdata", "sim300_ufscov.csv", package = "SFtools"))

res <- UfsCov(dat, threads = 2)
stopifnot(identical(res$VarName, ref$feature))
stopifnot(isTRUE(all.equal(res$CoValue, ref$coverage, tolerance = 1e-12)))

par <- UfsCov_par(dat, ncores = 2)
stopifnot(identical(par$VarName, res$VarName))
stopifnot(isTRUE(all.equal(par$CoValue, res$CoValue, tolerance = 1e-12)))

# A matrix without column names gives the column numbers.
m <- as.matrix(dat); colnames(m) <- NULL
stopifnot(identical(UfsCov(m, threads = 2)$CoValue, res$CoValue))

# A constant feature is never selected.
dat$k <- 1
con <- UfsCov(dat, threads = 2)
stopifnot(!("k" %in% con$VarName), identical(con$VarName, res$VarName))
cat("SFtools tests passed\n")
