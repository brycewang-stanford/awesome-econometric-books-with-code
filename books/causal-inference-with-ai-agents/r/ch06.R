# Chapter 6. Regression in Experiments
# https://brycewang-stanford.github.io/statspai-book/chapters/06-regression-in-experiments.html
# Run from the book's folder.
setwd("data/ch06")

# --- In StatsPAI, Stata and R: sp.regress and sp.ancova; regress with vce(robust); feols and lm_lin ---
library(haven)
library(estimatr)
library(fixest)

df <- read_dta("thornton.dta")
ru <- subset(df, district == "Rumphi")

# additive
feols(got ~ any + age + male + distvct + hiv2004, data = ru, vcov = "HC2")

# interacted (Lin): lm_lin centres the covariates and interacts them
lin <- lm_lin(got ~ any, covariates = ~ age + male + distvct + hiv2004,
              data = ru, se_type = "HC2")
unlist(tidy(lin)[2, c("estimate", "std.error", "conf.low", "conf.high")])
