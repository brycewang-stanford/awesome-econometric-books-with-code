# R reference for the residual tests of ch09's final VECM: sec9_4_veclmar
# (LM test of autocorrelation) and sec9_4_vecnorm (Jarque-Bera, skewness and
# kurtosis tests).
#
# Why not Stata: for a VECM with lags(1), Stata's veclmar and vecnorm use rows
# before the estimation sample. The model is the same (1990q4-2011q1, log
# likelihood -648.2701) whether the data start in 1990q1, 1990q2 or 1990q3,
# but veclmar's chi2 at lag 1 is 3.47, 7.63 or 7.17 and vecnorm's
# Jarque-Bera chi2 of D_dcwage 1.85, 1.75 or 1.58.
#
# Here the VECM is estimated in base R (Johansen's reduced-rank regression)
# and the tests are computed from its residuals with the formulas of the
# Stata manual ([TS] veclmar, vecnorm). As a check the script also computes
# the LM test of the lags(3), trend(rtrend) model, where the rows do not
# matter and Stata and R agree (Stata's numbers are printed next to it).
#
# Run from this folder after the data are in the cache (python
# ../ch09_cointegration.py downloads them):  Rscript ch09.R
library(haven)
cache <- Sys.getenv("BECKETTI_CACHE", file.path(Sys.getenv("HOME"), ".cache", "becketti-data"))
d <- as.data.frame(read_dta(file.path(cache, "conwages.dta")))
Y <- sapply(c("conwgdc", "conwgmd", "conwgva"), function(v) 100 * as.numeric(d[[v]]) / as.numeric(d[[v]])[1])
colnames(Y) <- paste0("D_", c("dcwage", "mdwage", "vawage"))

# VECM with p lags in levels, rank r and the estimation sample rows first..n;
# trend "rconstant": constant inside the cointegrating relations only;
# "rtrend": free constant, trend inside the relations
vecm <- function(Y, p, r, trend, first) {
  n <- nrow(Y); t <- first:n; k <- ncol(Y)
  D <- rbind(NA, diff(Y))
  Z0 <- D[t, , drop = FALSE]
  Z1 <- cbind(Y[t - 1, ], if (trend == "rconstant") 1 else t - first + 1)
  Z2 <- do.call(cbind, c(lapply(seq_len(p - 1), function(j) D[t - j, ]),
                         if (trend == "rtrend") list(rep(1, length(t)))))
  if (is.null(Z2)) { R0 <- Z0; R1 <- Z1 } else { R0 <- qr.resid(qr(Z2), Z0); R1 <- qr.resid(qr(Z2), Z1) }
  T <- length(t); S00 <- crossprod(R0) / T; S11 <- crossprod(R1) / T; S01 <- crossprod(R0, R1) / T
  C <- solve(t(chol(S11)))                         # S11^(-1/2)
  e <- eigen(C %*% t(S01) %*% solve(S00) %*% S01 %*% t(C), symmetric = TRUE)
  beta <- t(C) %*% e$vectors[, 1:r]
  X <- cbind(Z1 %*% beta, Z2)
  U <- qr.resid(qr(X), Z0)
  S <- crossprod(U) / T
  list(U = U, X = X, S = S, T = T, k = k,
       ll = -T / 2 * (k * log(2 * pi) + log(det(S)) + k))
}

# [TS] veclmar: residuals on the regressors and their own lag s (0 before the sample)
lmar <- function(m, s) {
  L <- rbind(matrix(0, s, m$k), m$U[seq_len(m$T - s), ])
  X <- cbind(m$X, L)
  S1 <- crossprod(qr.resid(qr(X), m$U)) / m$T
  chi2 <- (m$T - ncol(X) - 0.5) * log(det(m$S) / det(S1))
  c(chi2 = chi2, p = pchisq(chi2, m$k^2, lower.tail = FALSE))
}

# [TS] vecnorm: residuals standardised with the Cholesky factor of their covariance
norm_test <- function(m) {
  w <- t(solve(t(chol(m$S)), t(m$U)))
  b1 <- colMeans(w^3); b2 <- colMeans(w^4)
  l1 <- m$T * b1^2 / 6; l2 <- m$T * (b2 - 3)^2 / 24
  out <- NULL
  add <- function(test, x, df) {
    chi2 <- c(x, ALL = sum(x)); p <- pchisq(chi2, c(rep(df, m$k), df * m$k), lower.tail = FALSE)
    out <<- c(out, setNames(c(chi2, p), c(paste0(test, "_", names(chi2), "_chi2"), paste0(test, "_", names(chi2), "_p"))))
  }
  nm <- colnames(m$U)
  add("jarque-bera", setNames(l1 + l2, nm), 2); add("skewness", setNames(l1, nm), 1); add("kurtosis", setNames(l2, nm), 1)
  c(out, setNames(b1, paste0("skewness_", nm)), setNames(b2, paste0("kurtosis_", nm)))
}

first <- which(as.numeric(d$date) == (1990 - 1960) * 4 + 3)        # 1990q4
chk <- vecm(Y, 3, 2, "rtrend", first)
cat("check, lags(3) rtrend: R", c(lmar(chk, 1)["chi2"], lmar(chk, 2)["chi2"]), "\n")
stata <- read.csv("../parity/stata_results/ch09.csv")
print(stata[stata$id == "sec9_4_veclmar_rtrend3", c("term", "b")])

m <- vecm(Y, 1, 2, "rconstant", first)
cat("final model: log likelihood", m$ll, "\n")
a <- lmar(m, 1); b <- lmar(m, 2)
lm <- c(chi2_1 = a[["chi2"]], p_1 = a[["p"]], chi2_2 = b[["chi2"]], p_2 = b[["p"]])
no <- norm_test(m)
print(lm); print(no)
rows <- rbind(data.frame(id = "sec9_4_veclmar", term = names(lm), b = format(lm, digits = 15, trim = TRUE), se = 0),
              data.frame(id = "sec9_4_vecnorm", term = names(no), b = format(no, digits = 15, trim = TRUE), se = 0))
write.csv(rows, "../parity/r_results/ch09.csv", row.names = FALSE, quote = FALSE)
