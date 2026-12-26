# Chapter 26. Time-Varying Treatments and G-Methods
# https://brycewang-stanford.github.io/statspai-book/chapters/26-g-methods.html
# Run from the book's folder.
setwd("data/ch26")

# --- Stabilized weights and sp.msm ---
library(haven)
library(fixest)

long <- as.data.frame(read_dta("gm_long.dta"))
long <- long[order(long$id, long$visit), ]
long$A_lag <- ave(long$A, long$id, FUN = function(v) c(0, head(v, -1)))

p_den <- fitted(glm(A ~ A_lag + L, data = long, family = binomial))
p_num <- fitted(glm(A ~ A_lag, data = long, family = binomial))
ratio <- ifelse(long$A == 1, p_num / p_den, (1 - p_num) / (1 - p_den))
long$sw <- ave(ratio, long$id, FUN = cumprod)
long$cumA <- ave(long$A, long$id, FUN = cumsum)

round(t(sapply(split(long$sw, long$visit), function(w) c(mean = mean(w), min = min(w), max = max(w)))), 3)
feols(Y ~ cumA, data = subset(long, visit == 3), weights = ~sw, cluster = ~id)
