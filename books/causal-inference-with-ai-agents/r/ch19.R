# Chapter 19. Sensitivity to Unmeasured Confounding
# https://brycewang-stanford.github.io/statspai-book/chapters/19-sensitivity.html
# Run from the book's folder.
setwd("data/ch19")

# --- In StatsPAI, Stata and R ---
library(haven)
library(sensemakr)
library(EValue)
library(robomit)
library(rbounds)

nh <- as.data.frame(read_dta("nhefs19.dta"))
covs <- grep("^(sex|race|age|wt71|smoke|education_|exercise_|active_)", names(nh), value = TRUE)
fit <- lm(reformulate(c("qsmk", covs), "wt82_71"), data = nh)

sens <- sensemakr(fit, treatment = "qsmk", benchmark_covariates = list(age = c("age", "age_sq")),
                  kd = 1:3)
print(sens$sensitivity_stats[, c("estimate", "se", "rv_q", "rv_qa")], digits = 4)
print(sens$bounds[, c("bound_label", "r2dz.x", "r2yz.dx", "adjusted_estimate", "adjusted_se")],
      digits = 4)

evalues.RR(est = 1.595, lo = 1.392, hi = 1.827)

r2max <- 1.3 * summary(fit)$r.squared
o_delta(y = "wt82_71", x = "qsmk", con = paste(covs, collapse = " + "), beta = 0,
        R2max = r2max, type = "lm", data = nh)
o_beta(y = "wt82_71", x = "qsmk", con = paste(covs, collapse = " + "), delta = 1,
       R2max = r2max, type = "lm", data = nh)

pairs <- as.data.frame(read_dta("pairs19.dta"))
none <- rep(0, nrow(pairs))  # psens() wants two columns: use the differences and zero
psens(pairs$diff, none, Gamma = 2, GammaInc = 0.2)$bounds
hlsens(pairs$diff, none, Gamma = 2, GammaInc = 0.2, pr = 0.1)$bounds
