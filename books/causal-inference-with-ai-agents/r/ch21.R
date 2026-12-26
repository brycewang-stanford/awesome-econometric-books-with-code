# Chapter 21. Regression Discontinuity
# https://brycewang-stanford.github.io/statspai-book/chapters/21-regression-discontinuity.html
# Run from the book's folder.
setwd("data/ch21")

# --- In StatsPAI, Stata and R: sp.rdrobust; rdrobust ---
library(haven)
library(rdrobust)

sen <- as.data.frame(read_dta("senate21.dta"))
rd <- rdrobust(y = sen$y, x = sen$x, c = 0)
summary(rd)

# --- The picture: sp.rdplot ---
plot_data <- rdplot(y = sen$y, x = sen$x, c = 0, hide = TRUE)
summary(plot_data)

# --- The window as an experiment ---
library(rdlocrand)

ri <- rdrandinf(sen$y, sen$x, cutoff = 0, wl = -0.75, wr = 0.75, reps = 10000, seed = 21)

# --- The density test is a balance test on the count ---
library(rddensity)

dens <- rddensity(X = sen$x, c = 0)
summary(dens)
