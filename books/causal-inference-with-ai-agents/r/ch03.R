# Chapter 3. A First Analysis, Three Ways
# https://brycewang-stanford.github.io/statspai-book/chapters/03-first-analysis.html
# Run from the book's folder.
setwd("data/ch03")

# --- In Stata and in R: regress and feols ---
library(haven)
library(fixest)

df <- read_dta("card_1995.dta")
ols <- feols(lwage ~ educ + exper + expersq + black + south + smsa,
             data = df, vcov = "HC1")
ols

# --- Reading the two outputs side by side ---
for (v in names(coef(ols))) {
  cat(sprintf("%-12s %15.12f  %15.12f\n", v, coef(ols)[v], se(ols)[v]))
}
