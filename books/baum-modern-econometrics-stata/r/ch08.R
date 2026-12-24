# R reference for ex8_10 (Pagan-Hall test, fitted value and its square) of
# ch08_instrumental_variables.py. `ivhettest, fitsq` misaligns the coefficients
# and the regressors when the model has factor variables (i.year), so the test is
# written out here in matrix algebra after Baum, Schaffer and Stillman (2003,
# The Stata Journal 3(1)), on the two-step GMM fit of
#   ivreg2 lw s expr tenure rns smsa i.year (iq = med kww), gmm2s robust
#
# Run from this folder after `python ../bm_data.py`:  Rscript ch08.R
suppressMessages(library(haven))
cache <- Sys.getenv("IMEUS2_CACHE", file.path(Sys.getenv("HOME"), ".cache", "imeus2"))
d <- as.data.frame(zap_labels(read_dta(file.path(cache, "griliches.dta"))))
y <- d$lw
W <- model.matrix(~ s + expr + tenure + rns + smsa + factor(year), d)
X <- cbind(iq = d$iq, W)
Z <- cbind(med = d$med, kww = d$kww, W)
n <- length(y)

gmm <- function(A) solve(t(X) %*% Z %*% A %*% t(Z) %*% X, t(X) %*% Z %*% A %*% t(Z) %*% y)
e1 <- drop(y - X %*% gmm(solve(crossprod(Z))))         # 2SLS residuals
b <- gmm(solve(crossprod(Z * e1)))                     # efficient two-step GMM
e <- drop(y - X %*% b)

Xhat <- Z %*% solve(crossprod(Z), crossprod(Z, X))     # projections on the instruments
yhat <- drop(Xhat %*% b)
Psi <- scale(cbind(yhat, yhat^2), scale = FALSE)       # indicator variables, demeaned
s2 <- mean(e^2); mu3 <- mean(e^3); mu4 <- mean(e^4)
D <- crossprod(Psi, e^2 - s2) / n
G <- crossprod(Psi, X * e) / n
Q <- n * solve(crossprod(Xhat))
B1 <- (mu4 - s2^2) * crossprod(Psi) / n                # fourth moments, no other equation
B1n <- 2 * s2^2 * crossprod(Psi) / n                   # the same under normality
B2 <- -2 * mu3 * (crossprod(Psi, Xhat) / n) %*% Q %*% t(G)
B4 <- 4 * s2 * G %*% Q %*% t(G)
H <- function(B) drop(n * t(D) %*% solve(B, D))
out <- c(ph = H(B1 + B2 + t(B2) + B4), phnorm = H(B1n + B4), nr2 = H(B1), bpg = H(B1n), df = ncol(Psi))
print(out, digits = 10)
write.csv(data.frame(id = "ex8_10", term = names(out), b = sprintf("%.17g", out), se = 0),
          "../parity/r_results/ch08.csv", row.names = FALSE, quote = FALSE)
