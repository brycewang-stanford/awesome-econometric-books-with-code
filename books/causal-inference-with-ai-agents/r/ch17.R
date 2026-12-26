# Chapter 17. Double/Debiased Machine Learning
# https://brycewang-stanford.github.io/statspai-book/chapters/17-double-ml.html
# Run from the book's folder.
setwd("data/ch17")

# --- Lasso, with and without cross-fitting ---
library(haven)
library(hdm)

big <- as.data.frame(read_dta("sim17.dta"))
X <- as.matrix(big[, setdiff(names(big), c("y", "train", "fold"))])

# the full sample, as dsregress and the first two rows of the Python table
ds <- rlassoEffect(X, big$y, big$train, method = "double selection")
po <- rlassoEffect(X, big$y, big$train, method = "partialling out")
rbind("double selection" = c(estimate = ds$alpha, se = ds$se),
      "partialling out" = c(po$alpha, po$se))

# cross-fitted on the fold column of the file, with the rigorous lasso of hdm
rx <- ry <- numeric(nrow(big))
for (k in unique(big$fold)) {
  out <- big$fold == k
  ry[out] <- big$y[out] - predict(rlasso(X[!out, ], big$y[!out]), X[out, ])
  rx[out] <- big$train[out] - predict(rlasso(X[!out, ], big$train[!out]), X[out, ])
}
alpha <- sum(rx * ry) / sum(rx^2)
se <- sqrt(sum(rx^2 * (ry - alpha * rx)^2)) / sum(rx^2)
c(estimate = alpha, se = se)
