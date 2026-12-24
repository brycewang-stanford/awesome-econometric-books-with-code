# R reference for the placebo runs of section 6.5 (sec6_5_placebo): the lasso
# synthetic control of basque.R for each of the 17 regions, with glmnet.
# Stata's lasso stops before the end of the penalty path in one leave-one-out
# training set for Madrid (13 years, 16 nearly collinear regions), so its
# cross-validation cannot see the smallest penalties.
#
# The penalties and the data are the files ch06_controls.py writes (run it
# first); leave-one-out folds. Run from this folder:  Rscript ch06.R
suppressMessages(library(glmnet))
glmnet.control(fdev = 0, devmax = 1)          # never leave the path early
bds <- file.path(Sys.getenv("BDS_CACHE", file.path(Sys.getenv("HOME"), ".cache", "bds-data")), "csv")
w <- read.csv(file.path(bds, "basque_wide.csv"))
pre <- w$year <= 1968
regions <- c(17, 2:16, 18)
rows <- NULL
for (r in regions) {
  y <- w[[paste0("r", r)]]
  X <- as.matrix(w[, paste0("r", setdiff(regions, r))])
  lam <- read.csv(file.path(bds, paste0("basque_lambda_", r, ".csv")))$lambda
  # one training set at a time, at exactly these penalties
  path <- function(i) {
    f <- glmnet(X[i, ], y[i], lambda = lam, thresh = 1e-16, maxit = 1e8)
    stopifnot(length(f$lambda) == length(lam))
    f
  }
  idx <- which(pre)
  err <- sapply(idx, function(k)
    (y[k] - predict(path(setdiff(idx, k)), X[k, , drop = FALSE]))^2)
  best <- which.min(rowMeans(err))
  gap <- predict(path(idx), X)[, best] - y
  rows <- rbind(rows, data.frame(id = "sec6_5_placebo", term = paste0("r", r),
                                 b = sprintf("%.15g", mean(gap[w$year > 1968])), se = 0))
  cat(r, best, "of", length(lam), min(rowMeans(err)), mean(gap[w$year > 1968]), "\n")
}
write.csv(rows, "../parity/r_results/ch06.csv", row.names = FALSE, quote = FALSE)
