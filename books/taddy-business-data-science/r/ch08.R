# R reference for the lasso of the ratings on the bigram counts (sec8_2_words),
# with the book's own engine, glmnet. In three training sets some bigram columns
# are exact linear combinations of others. glmnet keeps every column; Stata's
# lasso drops those first, which is another lasso problem (a dropped column can
# no longer share the penalty) with a different cross-validation error.
#
# The penalties, the data and the folds are the files ch08_text.py writes (run it
# first). Run from this folder:  Rscript ch08.R
suppressMessages(library(glmnet))
glmnet.control(fdev = 0, devmax = 1)          # never leave the path early
bds <- file.path(Sys.getenv("BDS_CACHE", file.path(Sys.getenv("HOME"), ".cache", "bds-data")), "csv")
d <- read.csv(file.path(bds, "we8there_lasso.csv"))
lam <- read.csv(file.path(bds, "we8there_lambda.csv"))$lambda
X <- as.matrix(d[, grep("^t[0-9]+$", names(d))])
y <- d$stars
folds <- sort(unique(d$fold))
raw <- sapply(folds, function(k) {
  i <- d$fold != k
  f <- glmnet(X[i, ], y[i], lambda = lam, thresh = 1e-14, maxit = 1e8)
  stopifnot(length(f$lambda) == length(lam))
  colMeans((y[!i] - predict(f, X[!i, ]))^2)
})
# cv.glmnet's mean and standard error: folds weighted by their size
w <- as.numeric(table(d$fold))
cvm <- as.vector(raw %*% w) / sum(w)
cvsd <- sqrt(as.vector((raw - cvm)^2 %*% w) / sum(w) / (length(folds) - 1))
imin <- which.min(cvm)
i1se <- min(which(cvm <= cvm[imin] + cvsd[imin]))
val <- c(lambda_min = lam[imin], cvm_min = cvm[imin], lambda_1se = lam[i1se],
         cvm_sel = cvm[imin], oos_r2 = 1 - cvm[imin] / cvm[1])
write.csv(data.frame(id = "sec8_2_words", term = names(val), b = sprintf("%.15g", val), se = 0),
          "../parity/r_results/ch08.csv", row.names = FALSE, quote = FALSE)
print(val, digits = 12)
