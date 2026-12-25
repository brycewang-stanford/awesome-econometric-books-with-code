# R reference for ch11_ordinal_responses.py: the schizophrenia ordered logits
# with the mode-curvature quadrature (7 points) and with the Laplace
# approximation, in ordinal::clmm, whose rules are the same. Stata's meologit
# keeps the nodes fixed within each Newton step and stops short of the maximum
# (random intercept: log likelihood -1701.387132, here -1701.387120; random
# slope: -1679.3061552, here -1679.3061528).
# Run from this folder after `python ../rh_data.py`:  Rscript ch11.R
suppressMessages({library(ordinal); library(numDeriv)})
cache <- Sys.getenv("MLMUS4_CACHE", file.path(Sys.getenv("HOME"), ".cache", "mlmus4"))
d <- as.data.frame(haven::zap_labels(haven::read_dta(file.path(cache, "schiz.dta"))))
d <- d[d$imps != -9, ]
d$y <- factor(1 + (d$imps > 2.4) + (d$imps > 4.4) + (d$imps > 5.4))
fl <- function(x) readBin(writeBin(as.double(x), raw(), size = 4), "double", n = length(x), size = 4)
d$weeksqrt <- fl(sqrt(d$week))                       # Stata's generate stores floats
d$interact <- fl(d$weeksqrt * d$treatment)
d$id <- factor(d$id)
ct <- clmm.control(gradTol = 1e-10, maxIter = 500, maxLineIter = 500, innerCtrl = "noWarn")
X <- c("weeksqrt", "treatment", "interact")
# clmm's own estimate, then Newton steps on clmm's own likelihood: its optimizer
# stops with a gradient of about 1e-4, 1e-5 short in the near-zero coefficient.
# The parameters are the three cut points, the coefficients and those of the
# Cholesky factor (for a single random intercept the log of its standard deviation).
finish <- function(m, rho, obj) {
  f <- function(p) obj(rho, p)
  p <- unname(m$optRes$par)
  for (i in 1:6) {
    H <- hessian(f, p); step <- drop(solve(H, grad(f, p))); p <- p - step
    if (max(abs(step)) < 1e-9) break
  }
  cat(sprintf("log likelihood: clmm %.10f, after the Newton steps %.10f (last step %.1e)\n",
              as.numeric(logLik(m)), -f(p), max(abs(step))))
  list(b = p, se = sqrt(diag(solve(hessian(f, p)))))
}
rows <- NULL
add <- function(id, term, b, se) rows <<- rbind(rows, data.frame(id = id, term = term, b = b, se = se))
f1 <- y ~ weeksqrt + treatment + interact + (1 | id)
m <- clmm(f1, data = d, nAGQ = 7, control = ct)
stopifnot(names(coef(m)) == c("1|2", "2|3", "3|4", X), abs(exp(m$optRes$par[7]) - m$ST[[1]][1]) < 1e-8)
r <- finish(m, clmm(f1, data = d, nAGQ = 7, control = ct, doFit = FALSE), ordinal:::getNAGQ.ssr)
add("sec11_6_meologit_mcag", X, r$b[4:6], r$se[4:6])
add("sec11_6_meologit_mcag", "_N", nobs(m), NA)
add("sec11_6_meologit_mcag_cuts", c("m1", "m2", "m3"), r$b[1:3], r$se[1:3])
add("sec11_6_meologit_mcag_var", "m1", exp(2 * r$b[7]), 2 * exp(2 * r$b[7]) * r$se[7])
f2 <- y ~ weeksqrt + treatment + interact + (1 + weeksqrt | id)
m <- clmm(f2, data = d, control = ct)
r <- finish(m, clmm(f2, data = d, control = ct, doFit = FALSE), ordinal:::getNLA)
add("sec11_7_rc", X, r$b[4:6], r$se[4:6])
add("sec11_7_rc", "_N", nobs(m), NA)
rows$b <- sprintf("%.17g", rows$b); rows$se <- ifelse(is.na(rows$se), "", sprintf("%.17g", rows$se))
write.csv(rows, "../parity/r_results/ch11.csv", row.names = FALSE, quote = FALSE)
