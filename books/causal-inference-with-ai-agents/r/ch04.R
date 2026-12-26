# Chapter 4. Potential Outcomes and Causal Estimands
# https://brycewang-stanford.github.io/statspai-book/chapters/04-potential-outcomes.html
# Run from the book's folder.
setwd("data/ch04")

# --- In StatsPAI, Stata and R: effect measures from a 2x2 table ---
library(haven)
library(epiR)

th <- read_dta("thornton.dta")
tab <- table(incentive = factor(th$any, c(1, 0)), collected = factor(th$got, c(1, 0)))
tab

two <- epi.2by2(tab, method = "cohort.count")$massoc.detail
rbind(RD = two$ARisk.strata.wald / 100, RR = two$RR.strata.wald, OR = two$OR.strata.wald)
