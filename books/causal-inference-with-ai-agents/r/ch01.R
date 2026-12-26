# Chapter 1. Causal Questions in Three Languages
# https://brycewang-stanford.github.io/statspai-book/chapters/01-causal-questions.html
# Run from the book's folder.
setwd("data/ch01")

# --- Association is not causation: one dataset, two answers ---
# the same two regressions, from the same two .dta files
library(haven)
library(fixest)

obs <- read_dta("obs.dta")
rct <- read_dta("rct.dta")
feols(earnings ~ training, data = obs, vcov = "HC2")
feols(earnings ~ training, data = rct, vcov = "HC2")
