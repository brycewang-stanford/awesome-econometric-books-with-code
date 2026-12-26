# Chapter 29. From the Trial to the Target Population
# https://brycewang-stanford.github.io/statspai-book/chapters/29-transport.html
# Run from the book's folder.
setwd("data/ch29")

# --- Transport by weighting ---
library(haven)
library(fixest)

d <- as.data.frame(read_dta("transport_stack.dta"))
p <- fitted(glm(s ~ longterm + age, data = d, family = binomial))
d$w <- (1 - p) / p
feols(y ~ a, data = subset(d, s == 1), weights = ~w, vcov = "HC1")

# --- Meta-analysis and meta-regression ---
library(metafor)

sites <- as.data.frame(read_dta("site_trials.dta"))
pooled <- rma(yi = est, sei = se, data = sites, method = "DL", slab = site)
pooled
predict(pooled, predtype = "riley")
rma(yi = est, sei = se, mods = ~ share_long, data = sites, method = "DL")
