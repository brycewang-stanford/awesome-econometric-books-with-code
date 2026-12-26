# Chapter 16. Doubly Robust Estimation: AIPW and TMLE
# https://brycewang-stanford.github.io/statspai-book/chapters/16-doubly-robust.html
# Run from the book's folder.
setwd("data/ch16")

# --- sp.aipw and teffects aipw ---
library(haven)

nh <- as.data.frame(read_dta("nhefs16.dta"))
for (v in c("sex", "race", "education", "exercise", "active")) nh[[v]] <- factor(nh[[v]])
x <- ~ sex + race + age + I(age^2) + education + smokeintensity + I(smokeintensity^2) +
  smokeyrs + I(smokeyrs^2) + exercise + active + wt71 + I(wt71^2)

e <- fitted(glm(update(x, qsmk ~ .), data = nh, family = binomial))
m1 <- predict(lm(update(x, wt82_71 ~ .), data = nh, subset = qsmk == 1), nh)
m0 <- predict(lm(update(x, wt82_71 ~ .), data = nh, subset = qsmk == 0), nh)
a <- nh$qsmk; y <- nh$wt82_71
score <- m1 - m0 + a * (y - m1) / e - (1 - a) * (y - m0) / (1 - e)
c(AIPW = mean(score), se = sd(score) / sqrt(length(score)))

# --- teffects ipwra: the other doubly robust estimator ---
library(WeightIt)
library(marginaleffects)

w <- weightit(update(x, qsmk ~ .), data = nh, method = "glm", estimand = "ATE")
ipwra <- lm_weightit(update(x, wt82_71 ~ qsmk * (.)), data = nh, weightit = w)
print(avg_comparisons(ipwra, variables = "qsmk"), digits = 7)

# --- sp.tmle and eltmle ---
library(tmle)

fit <- tmle(Y = y, A = a, W = model.matrix(x, nh)[, -1], Q = cbind(m0, m1), g1W = e)
with(fit$estimates$ATE, c(estimate = psi, se = sqrt(var.psi), lower = CI[1], upper = CI[2]))

# --- Against the experimental benchmark: four estimators against the NSW experiment ---
nsw <- as.data.frame(read_dta("nsw16.dta"))
score_fit <- glm(treat ~ age + educ + black + hisp + married + nodegree + re74 + re75,
                 data = nsw, family = binomial)
sum(fitted(score_fit) < 1e-8)
