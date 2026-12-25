# R reference for ch10_binary_responses.py: the toenail random-intercept logits
# fitted with the mode-curvature quadrature (30 points) and with the Laplace
# approximation, in lme4::glmer, whose rule is the same. Stata's
# melogit, intmethod(mcaghermite) keeps the nodes fixed within each Newton step
# and stops short of the maximum: log likelihood -625.397133, here -625.397094.
# Run from this folder after `python ../rh_data.py`:  Rscript ch10.R
source("tight_lmer.R")
cache <- Sys.getenv("MLMUS4_CACHE", file.path(Sys.getenv("HOME"), ".cache", "mlmus4"))
d <- as.data.frame(haven::zap_labels(haven::read_dta(file.path(cache, "toenail.dta"))))
d$trt_month <- d$treatment * d$month
fit <- function(k) {
  m <- glmer(outcome ~ treatment + month + trt_month + (1 | patient), d, family = binomial, nAGQ = k,
             control = glmerControl(optimizer = "nloptwrap", tolPwrss = 1e-13,
                                    optCtrl = list(ftol_abs = 1e-14, xtol_abs = 1e-10, ftol_rel = 1e-15,
                                                   xtol_rel = 1e-10, maxeval = 5000)))
  dev <- update(m, devFunOnly = TRUE)      # deviance in (sd of the intercept, coefficients)
  p <- c(getME(m, "theta"), fixef(m))
  for (i in 1:3) p <- p - solve(hessian(dev, p), grad(dev, p))
  se <- sqrt(diag(2 * solve(hessian(dev, p))))
  cat(k, "points: log likelihood", sprintf("%.10f", as.numeric(logLik(m))), "\n")
  list(b = p[c(3:5, 2)], se = se[c(3:5, 2)], var = p[1]^2, se_var = 2 * p[1] * se[1], n = nobs(m))
}
rows <- NULL
for (s in list(list("sec10_6_melogit_mcag", 30), list("sec10_10_laplace", 1))) {
  f <- fit(s[[2]])
  rows <- rbind(rows,
    data.frame(id = s[[1]], term = c("treatment", "month", "trt_month", "_cons", "_N"),
               b = c(f$b, f$n), se = c(f$se, NA)),
    data.frame(id = paste0(s[[1]], "_var"), term = "m1", b = f$var, se = f$se_var))
}
write_rows(rows, "../parity/r_results/ch10.csv")
