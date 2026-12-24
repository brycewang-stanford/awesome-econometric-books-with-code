# R reference for the balance p-values of ch13, Snippet 11 (window selection
# with covariates), with the authors' own package rdlocrand.
#
# rdlocrand 2.0's rdwinselect breaks the ties of this 0.01-step score
# differently from Stata's and forms other windows (11 and 17 observations in
# the first one, not 14 and 17). To compare the p-values window by window, the
# ten windows are therefore Stata's (parity/stata_results/ch13.csv); in each,
# rdrandinf tests the five covariates and the balance p-value is the smallest
# one, as rdwinselect does. The recommended window follows rdwinselect's rule:
# the last one before a p-value below 0.15.
#
# Run from this folder after `python ../cit_data.py`:  Rscript ch13.R
suppressMessages({library(haven); library(rdlocrand)})
cache <- Sys.getenv("CIT_CACHE", file.path(Sys.getenv("HOME"), ".cache", "cit-data"))
data <- as.data.frame(read_dta(file.path(cache, "CIT_2024_CUP_fuzzy.dta")))
X1 <- data$X1
covs <- c("icfes_female", "icfes_age", "icfes_urm", "icfes_stratum", "icfes_famsize")
st <- read.csv("../parity/stata_results/ch13.csv", strip.white = TRUE)
st <- st[st$id == "ex13_11", ]
rows <- NULL
add <- function(id, b) rows <<- rbind(rows, data.frame(id = id, term = "_scalar", b = b, se = NA))
p <- w <- numeric(10)
for (j in 1:10) {
  w[j] <- st$b[st$term == paste0("w", j)]
  n <- st[st$term == paste0("n", j), ]
  h <- w[j] + 1e-9                     # keep the end points in the window
  stopifnot(sum(X1 < 0 & X1 >= -h) == n$b, sum(X1 >= 0 & X1 <= h) == n$se)
  p[j] <- min(sapply(covs, function(y)
    rdrandinf(data[[y]], X1, wl = -h, wr = h, quietly = TRUE)$p.value))
  add(paste0("ex13_11_bal", j), p[j])
}
stop_at <- which(p < 0.15)
add("ex13_11_w", if (length(stop_at)) w[stop_at[1] - 1] else w[10])
write.csv(rows, "../parity/r_results/ch13.csv", row.names = FALSE, na = "", quote = FALSE)
