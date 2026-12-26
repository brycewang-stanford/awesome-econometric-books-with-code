# Chapter 9. Online Experiments: A/B Tests at Scale
# https://brycewang-stanford.github.io/statspai-book/chapters/09-online-experiments.html
# Run from the book's folder.
setwd("data/ch09")

# --- Variance reduction ---
library(haven)
library(fixest)

ab <- read_dta("ab09.dta")

# CUPED in two steps
theta <- coef(lm(minutes ~ minutes_before, data = ab))["minutes_before"]
ab$minutes_cuped <- ab$minutes - theta * (ab$minutes_before - mean(ab$minutes_before))
t.test(minutes_cuped ~ new_ranking, data = ab)

# the same adjustment in one step
feols(minutes ~ new_ranking + minutes_before, data = ab, vcov = "HC2")

# --- The sample-ratio check ---
chisq.test(c(10087, 9517))  # equal shares are the default
binom.test(9517, 19604, p = 0.5)$p.value

# --- Sequential designs ---
library(gsDesign)

gs <- gsDesign(k = 5, test.type = 2, alpha = 0.025, beta = 0.2, sfu = "OF")
data.frame(look = 1:5, share = gs$timing, upper = round(gs$upper$bound, 4),
           p = round(2 * pnorm(-gs$upper$bound), 4))
max(gs$n.I)  # maximum sample, fixed design = 1
