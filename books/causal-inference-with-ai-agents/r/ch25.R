# Chapter 25. Synthetic Control
# https://brycewang-stanford.github.io/statspai-book/chapters/25-synthetic-control.html
# Run from the book's folder.
setwd("data/ch25")

# --- The synthetic control ---
library(haven)
library(Synth)

prop <- as.data.frame(read_dta("prop99.dta"))
prop <- prop[order(prop$state, prop$year), ]  # dataprep() needs the rows sorted by state
prop$id <- as.integer(factor(prop$state))  # alphabetical: California is 3
donors <- setdiff(unique(prop$id), 3)

prep <- function(unit, pool) dataprep(
  foo = prop, dependent = "cigsale", unit.variable = "id", unit.names.variable = "state",
  time.variable = "year", treatment.identifier = unit, controls.identifier = pool,
  predictors = c("lnincome", "retprice", "age15to24"), predictors.op = "mean",
  time.predictors.prior = 1980:1988,
  special.predictors = list(list("beer", 1984:1988, "mean"), list("cigsale", 1988, "mean"),
                            list("cigsale", 1980, "mean"), list("cigsale", 1975, "mean")),
  time.optimize.ssr = 1970:1988, time.plot = 1970:2000)

dp <- prep(3, donors)
invisible(capture.output(out <- synth(dp)))
weights <- synth.tab(out, dp)$tab.w
weights[weights$w.weights > 0.001, c("unit.names", "w.weights")]
gap <- drop(dp$Y1plot - dp$Y0plot %*% out$solution.w)
c(pre_rmspe = sqrt(mean(gap[1:19]^2)), average_gap = mean(gap[20:31]))

# --- Synthetic difference-in-differences ---
library(synthdid)

prop$treated <- as.integer(prop$state == "California" & prop$year >= 1989)
setup <- panel.matrices(prop[, c("state", "year", "cigsale", "treated")])
set.seed(1)
for (m in c("did", "sc", "synthdid")) {
  fit <- get(paste0(m, "_estimate"))(setup$Y, setup$N0, setup$T0)
  cat(sprintf("%-9s %9.5f   placebo se %8.5f\n", m, fit,
              sqrt(vcov(fit, method = "placebo", replications = 200))))
}

# --- In StatsPAI, Stata and R ---
# the placebo loop: each state in turn plays the treated one
rmspe <- function(unit) {
  dp <- prep(unit, setdiff(donors, unit))
  invisible(capture.output(out <- synth(dp)))
  gap <- drop(dp$Y1plot - dp$Y0plot %*% out$solution.w)
  c(pre = sqrt(mean(gap[1:19]^2)), post = sqrt(mean(gap[20:31]^2)))
}
placebo <- as.data.frame(t(sapply(sort(unique(prop$id)), rmspe)))
placebo$state <- levels(factor(prop$state))
placebo$ratio <- placebo$post / placebo$pre
placebo <- placebo[order(-placebo$ratio), ]
head(placebo[, c("state", "pre", "post", "ratio")], 5)
which(placebo$state == "California") / nrow(placebo)
