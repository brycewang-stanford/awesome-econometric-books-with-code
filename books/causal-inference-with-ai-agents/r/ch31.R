# Chapter 31. The Garden of Forking Paths at Machine Speed
# https://brycewang-stanford.github.io/statspai-book/chapters/31-forking-paths.html
# Run from the book's folder.
setwd("data/ch31")

# --- Specification curves ---
library(haven)
library(fixest)

panel <- as.data.frame(read_dta("null_panel.dta"))
feols(y ~ treat + x1 + x2 | unit + year, data = panel, cluster = ~unit)

specs <- expand.grid(outcome = c("y", "y_alt", "y_rate"),
                     fe = c("unit + year", "region + year", "unit"),
                     vcov = c("hetero", "cluster"), sample = c("all", "late"),
                     stringsAsFactors = FALSE)
fits <- lapply(seq_len(nrow(specs)), function(i) with(specs[i, ], feols(
  as.formula(paste(outcome, "~ treat + x1 + x2 |", fe)),
  data = if (sample == "late") subset(panel, year >= 2010) else panel,
  vcov = if (vcov == "cluster") ~unit else "hetero")))
specs$b <- sapply(fits, function(m) coef(m)[["treat"]])
specs$p <- sapply(fits, function(m) pvalue(m)[["treat"]])
sum(specs$p < 0.05)
head(specs[order(specs$p), ], 6)

# --- Cheaper corrections, and what they assume ---
outcomes <- c("y", "y_alt", "y_rate")
fit <- function(d, id) lapply(outcomes, function(o)
  feols(as.formula(paste(o, "~ treat + x1 + x2")), data = d, cluster = id))
b <- function(fits) sapply(fits, function(m) coef(m)[["treat"]])
s <- function(fits) sapply(fits, function(m) se(m)[["treat"]])

panel$id <- panel$unit
real <- fit(panel, ~id)
t_real <- abs(b(real) / s(real))

# 1,000 resamples of whole units; a unit drawn twice becomes two clusters
rows <- split(seq_len(nrow(panel)), panel$unit)
set.seed(31)
t_boot <- replicate(1000, {
  draw <- rows[sample(length(rows), replace = TRUE)]
  d <- panel[unlist(draw), ]
  d$id <- rep(seq_along(draw), lengths(draw))
  boot <- fit(d, ~id)
  abs((b(boot) - b(real)) / s(boot))
})

# step down from the largest statistic
adjusted <- numeric(3); running <- 0; left <- order(-t_real)
while (length(left)) {
  j <- left[1]
  top <- apply(t_boot[left, , drop = FALSE], 2, max)
  running <- max(running, (1 + sum(top >= t_real[j])) / 1001)
  adjusted[j] <- running
  left <- left[-1]
}
data.frame(outcome = outcomes, p = sapply(real, function(m) pvalue(m)[["treat"]]),
           romano_wolf = adjusted)
