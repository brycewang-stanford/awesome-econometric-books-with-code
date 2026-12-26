# Chapter 15. The Propensity Score: Matching and Weighting
# https://brycewang-stanford.github.io/statspai-book/chapters/15-propensity-score.html
# Run from the book's folder.
setwd("data/ch15")

# --- Matching ---
library(haven)
library(MatchIt)

obs <- as.data.frame(read_dta("nsw15.dta"))
f <- treat ~ age + educ + black + hisp + married + nodegree + re74k + re75k
m <- matchit(f, data = obs, method = "nearest", distance = "glm", replace = TRUE)
round(summary(m)$sum.matched[, c("Means Treated", "Means Control", "Std. Mean Diff.")], 3)

matched <- match_data(m)
fit <- lm(re78 ~ treat, data = matched, weights = weights)
coef(fit)["treat"]

# --- Weighting ---
library(WeightIt)

w <- weightit(f, data = obs, method = "glm", estimand = "ATT")
fit_w <- lm_weightit(re78 ~ treat, data = obs, weightit = w)
summary(fit_w)
summary(w)$effective.sample.size
