# Chapter 18. Heterogeneous Effects and Policy Learning
# https://brycewang-stanford.github.io/statspai-book/chapters/18-heterogeneous-effects.html
# Run from the book's folder.
setwd("data/ch18")

# --- In Stata and R: interactions and margins ---
library(haven)
library(fixest)
library(marginaleffects)

th <- as.data.frame(read_dta("thornton18.dta"))
feols(got ~ any * far, data = th, vcov = "HC2")
print(avg_slopes(lm(got ~ any * far, data = th), variables = "any", by = "far", vcov = "HC2"),
      digits = 6)
