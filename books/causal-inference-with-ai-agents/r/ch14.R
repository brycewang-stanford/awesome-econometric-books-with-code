# Chapter 14. Outcome Regression and Standardization
# https://brycewang-stanford.github.io/statspai-book/chapters/14-outcome-regression.html
# Run from the book's folder.
setwd("data/ch14")

# --- A continuous outcome ---
library(haven)
library(marginaleffects)

nh <- as.data.frame(read_dta("nhefs14.dta"))
for (v in c("sex", "race", "education", "exercise", "active")) nh[[v]] <- factor(nh[[v]])

fit <- lm(wt82_71 ~ qsmk * smokeintensity + I(smokeintensity^2) + sex + race +
            age + I(age^2) + education + smokeyrs + I(smokeyrs^2) +
            exercise + active + wt71 + I(wt71^2), data = nh)
print(avg_comparisons(fit, variables = "qsmk", vcov = "HC1"), digits = 6)

# a separate regression in each arm: every term interacted with the treatment
x <- wt82_71 ~ sex + race + age + I(age^2) + education + smokeintensity +
  I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) + exercise + active + wt71 + I(wt71^2)
by_arm <- lm(update(x, . ~ qsmk * (.)), data = nh)
ate <- avg_comparisons(by_arm, variables = "qsmk", vcov = "HC0")
att <- avg_comparisons(by_arm, variables = "qsmk", vcov = "HC0", newdata = subset(nh, qsmk == 1))
rbind(ATE = c(estimate = ate$estimate, se = ate$std.error), ATT = c(att$estimate, att$std.error))

# add the variance that comes from averaging over a sample of people
each <- comparisons(by_arm, variables = "qsmk", vcov = FALSE)$estimate
c(ATE = sqrt(ate$std.error^2 + var(each) / nrow(nh)),
  ATT = sqrt(att$std.error^2 + var(each[nh$qsmk == 1]) / sum(nh$qsmk)))

# --- A binary outcome ---
death_fit <- glm(death ~ qsmk + sex + race + age + I(age^2) + education + smokeintensity +
                   smokeyrs + exercise + active + wt71, data = nh, family = binomial)
summary(death_fit)$coefficients["qsmk", ]
print(avg_predictions(death_fit, variables = "qsmk"), digits = 6)
print(avg_comparisons(death_fit, variables = "qsmk"), digits = 6)

# --- Against the experimental benchmark: the NSW experiment and a known-truth simulation ---
nsw <- as.data.frame(read_dta("nsw14.dta"))
covs <- c("age", "educ", "black", "hisp", "married", "nodegree", "re74", "re75")
untreated <- lm(reformulate(covs, "re78"), data = subset(nsw, treat == 0))
men <- subset(nsw, treat == 1)
c(without_training = mean(predict(untreated, men)), earned = mean(men$re78),
  ATT = mean(men$re78 - predict(untreated, men)))
