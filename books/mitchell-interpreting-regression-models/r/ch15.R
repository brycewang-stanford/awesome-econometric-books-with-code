# R reference for ch15: random-slope models in lme4. Stata's mixed stops short on
# these likelihoods, which are flat in the school variances; with tighter
# tolerances or 20,000 EM iterations it stays short of the maximum. lme4 gives no standard errors
# of variances: they come from the numerical Hessian of its deviance in
# (standard deviations, correlation, sigma), profiled over the coefficients,
# and the delta method. That is the inverse information Stata reports.
# Run from this folder after the data are cached (see ../README.md):  Rscript ch15.R
source("tight_lmer.R")
cache <- Sys.getenv("IVRM2_CACHE", file.path(Sys.getenv("HOME"), ".cache", "ivrm2"))
rd <- function(f) as.data.frame(haven::zap_labels(haven::read_dta(file.path(cache, f))))
vc <- function(m) {
  v <- VarCorr(m)[[1]]; s <- sigma(m)
  sd <- sqrt(diag(v)); r <- v[1, 2] / prod(sd)
  dev <- as.function(m); n <- nobs(m)            # profiled over sigma and the coefficients
  dd <- function(p) {                            # -2 log likelihood at (sd_cons, corr, sd_slope, sigma)
    dev(c(p[1], p[2] * p[3], sqrt(1 - p[2]^2) * p[3]) / p[4])
    e <- environment(dev)
    e$pp$ldL2() + n * log(2 * pi * p[4]^2) + (e$resp$wrss() + e$pp$sqrL(1)) / p[4]^2
  }
  p <- c(sd[1], r, sd[2], s)
  stopifnot(abs(dd(p) + 2 * logLik(m)) < 1e-6)
  V <- 2 * solve(hessian(dd, p))
  f <- function(p) c(p[3]^2, p[1]^2, p[1] * p[2] * p[3], p[4]^2)   # slope, _cons, cov, residual
  J <- jacobian(f, p)
  data.frame(term = paste0("m", 1:4), b = f(p), se = sqrt(diag(J %*% V %*% t(J))))
}
d <- rd("school_math.dta")
m <- tight_lmer(math ~ gender + clsize + (gender | schoolid), d, REML = FALSE)
print(VarCorr(m), comp = "Variance"); print(logLik(m), digits = 14)
rows <- cbind(id = "sec15_2_slope_vc", vc(m))
d <- rd("school_write.dta")
m <- tight_lmer(write ~ ses * stucomp + (ses | schoolid), d, REML = FALSE)
print(VarCorr(m), comp = "Variance"); print(logLik(m), digits = 14)
rows <- rbind(rows, cbind(id = "sec15_5_mixed_vc", vc(m)))
d <- rd("school_read.dta"); d$ty <- factor(d$schtype)
m <- tight_lmer(read ~ ses * ty + (ses | schoolid), d, REML = FALSE)
print(VarCorr(m), comp = "Variance"); print(logLik(m), digits = 14)
b <- fixef(m); i <- grep("^ses:ty", names(b)); V <- as.matrix(vcov(m, use.hessian = FALSE))[i, i]
chi2 <- drop(b[i] %*% solve(V, b[i]))
rows <- rbind(rows, data.frame(id = "sec15_3_mixed_test", term = c("stat", "df", "p"),
                               b = c(chi2, length(i), pchisq(chi2, length(i), lower.tail = FALSE)), se = 0))
write_rows(rows, "../parity/r_results/ch15.csv")
