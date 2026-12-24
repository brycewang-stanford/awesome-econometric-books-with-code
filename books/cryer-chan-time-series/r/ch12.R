# R reference for the standard errors of two GARCH fits of ch12: ex12_23_g22
# (GARCH(2,2) of a simulated GARCH(1,1)) and ex12_35_hk_garch (the SAS model
# of the Hong Kong dollar: AR(1) errors, GARCH(3,1), an outlier in the mean).
#
# Why not Stata: Stata's arch finds the same maximum (stata/ch12.do), but it
# differentiates these flat likelihoods numerically and its standard errors
# are not reproducible. For the Hong Kong dollar the one of alpha1 is .0954,
# then .0909 after one more Newton-Raphson run from its own estimate, and
# .0763 when the series is multiplied by 10 (a change of units that must
# leave it unchanged).
#
# Here the same Gaussian log likelihood is written out, maximised from
# several neutral starts, and its score, computed by the exact recursions, is
# differentiated once by Richardson extrapolation (numDeriv::jacobian). It is conditional as Stata's: the
# disturbance before the sample is 0 and the variance recursion starts at
# the mean squared residual. The maxima it prints are Stata's.
#
# Run from this folder after `python ../tsa_data.py` and `python
# ../ch12_garch.py` (which writes the simulated series):  Rscript ch12.R
library(numDeriv)
cache <- Sys.getenv("TSA_CACHE")
if (cache == "") cache <- file.path(Sys.getenv("HOME"), ".cache", "tsa-data")

# log likelihood of residuals e with ARCH coefficients a, GARCH coefficients b
# and constant w
garch_ll <- function(e, a, b, w) {
  n <- length(e); s0 <- mean(e^2)
  e2 <- c(rep(s0, length(a)), e^2)
  h <- c(rep(s0, length(b)), numeric(n))
  for (t in 1:n)
    h[t + length(b)] <- w + sum(a * e2[t + length(a) - seq_along(a)]) + sum(b * h[t + length(b) - seq_along(b)])
  h <- h[-seq_along(b)]
  if (any(!is.finite(h)) || any(h <= 0)) return(-1e10)
  -0.5 * sum(log(2 * pi) + log(h) + e^2 / h)
}

# its score: de holds the derivatives of e with respect to all parameters
# (one column each), ia, ib, iw the positions of a, b and w among them
garch_score <- function(e, de, a, b, w, ia, ib, iw) {
  n <- length(e); k <- ncol(de); s0 <- mean(e^2); ds0 <- colMeans(2 * e * de)
  p <- length(a); q <- length(b)
  e2 <- c(rep(s0, p), e^2); de2 <- rbind(matrix(ds0, p, k, byrow = TRUE), 2 * e * de)
  h <- c(rep(s0, q), numeric(n)); dh <- rbind(matrix(ds0, q, k, byrow = TRUE), matrix(0, n, k))
  for (t in 1:n) {
    i <- t + p - seq_len(p); j <- t + q - seq_len(q)
    h[t + q] <- w + sum(a * e2[i]) + sum(b * h[j])
    d <- colSums(a * de2[i, , drop = FALSE]) + colSums(b * dh[j, , drop = FALSE])
    d[iw] <- d[iw] + 1; d[ia] <- d[ia] + e2[i]; d[ib] <- d[ib] + h[j]
    dh[t + q, ] <- d
  }
  h <- h[-seq_len(q)]; dh <- dh[-seq_len(q), , drop = FALSE]
  colSums(0.5 * (e^2 / h - 1) / h * dh - e / h * de)
}

# best of several starts, then Newton steps to a zero gradient
maximise <- function(f, score, starts, scale) {
  neg <- function(q) -f(q * scale)
  climb <- function(p) {
    q <- p / scale
    for (i in 1:3) {
      q <- optim(q, neg, control = list(maxit = 5000, reltol = 1e-12))$par      # Nelder-Mead
      q <- nlminb(q, neg, control = list(iter.max = 1000, eval.max = 5000, rel.tol = 1e-14))$par
    }
    list(par = q * scale, value = -neg(q))
  }
  fits <- lapply(starts, climb)
  cat("log likelihood from each start:", sprintf("%.5f", sapply(fits, `[[`, "value")), "\n")
  p <- fits[[which.max(sapply(fits, `[[`, "value"))]]$par
  g <- function(q) score(q * scale) * scale        # in scaled units
  q <- p / scale
  hess <- function(q) { H <- jacobian(g, q, method.args = list(d = 1e-4, eps = 1e-4)); (H + t(H)) / 2 }
  for (i in 1:20) {
    step <- solve(hess(q), g(q))
    q <- q - step
    if (max(abs(step)) < 1e-9) break
  }
  V <- solve(-hess(q))
  list(b = q * scale, se = sqrt(diag(V)) * scale, ll = f(q * scale))
}

rows <- NULL
add <- function(id, fit, n) {
  cat(sprintf("%s: log likelihood %.8f\n", id, fit$ll))
  print(cbind(b = fit$b, se = fit$se))
  rows <<- rbind(rows, data.frame(id = id, term = c(names(fit$b), "_N"),
                                  b = format(c(unname(fit$b), n), digits = 15, trim = TRUE),
                                  se = c(format(unname(fit$se), digits = 15, trim = TRUE), NA)))
}

x <- read.csv(file.path(cache, "sim", "garch11.csv"))$x
f <- function(p) garch_ll(x, p[1:2], p[3:4], p[5])
nm <- c("ARCH_arch1", "ARCH_arch2", "ARCH_garch1", "ARCH_garch2", "_cons")
v <- var(x)
starts <- list()
for (b in list(c(.2, .6), c(.4, .4), c(.6, .2), c(0, .8), c(-.2, .9)))
  starts <- c(starts, list(setNames(c(.05, .05, b, v * (.9 - sum(b))), nm)))
s <- function(p) garch_score(x, matrix(0, length(x), 5), p[1:2], p[3:4], p[5], 1:2, 3:4, 5)
add("ex12_23_g22", maximise(f, s, starts, c(.1, .1, .1, .1, .1 * v)), length(x))

hk <- read.csv(file.path(cache, "csv", "usd_hkd.csv"))
f <- function(p) {
  u <- hk$hkrate - p[1] * hk$outlier1
  garch_ll(u - p[2] * c(0, u[-length(u)]), p[3], p[4:6], p[7])
}
nm <- c("outlier1", "ARMA_ar1", "ARCH_arch1", "ARCH_garch1", "ARCH_garch2", "ARCH_garch3", "ARCH_cons")
ols <- lm(hkrate ~ 0 + outlier1, hk); v <- mean(resid(ols)^2)
starts <- list()
for (b in list(c(.2, .2, .2), c(.4, 0, .3), c(.6, 0, 0), c(0, 0, .6), c(.4, -.2, .4)))
  starts <- c(starts, list(setNames(c(coef(ols), 0, .2, b, v * (.8 - sum(b))), nm)))
s <- function(p) {
  lag1 <- function(v) c(0, v[-length(v)])
  u <- hk$hkrate - p[1] * hk$outlier1
  de <- cbind(-hk$outlier1 + p[2] * lag1(hk$outlier1), -lag1(u), matrix(0, length(u), 5))
  garch_score(u - p[2] * lag1(u), de, p[3], p[4:6], p[7], 3, 4:6, 7)
}
add("ex12_35_hk_garch", maximise(f, s, starts, c(.1, .1, .1, .1, .1, .1, .1 * v)), nrow(hk))

write.csv(rows, "../parity/r_results/ch12.csv", row.names = FALSE, na = "", quote = FALSE)
