# Chapter 24. Staggered Adoption and Event Studies
# https://brycewang-stanford.github.io/statspai-book/chapters/24-staggered-did.html
# Run from the book's folder.
setwd("data/ch24")

# --- Sun and Abraham: the same effects from one regression ---
library(haven)
library(did)
library(bacondecomp)

castle <- as.data.frame(read_dta("castle24.dta"))
parts <- bacon(l_homicide ~ treated, data = castle, id_var = "sid", time_var = "year")

cs <- att_gt(yname = "l_homicide", tname = "year", idname = "sid", gname = "g",
             data = castle, base_period = "universal", bstrap = FALSE, cband = FALSE)
simple <- aggte(cs, type = "simple")
c(ATT = simple$overall.att, se = simple$overall.se)
event <- aggte(cs, type = "dynamic", min_e = 0, max_e = 5)
data.frame(e = event$egt, att = event$att.egt, se = event$se.egt)

library(fixest)

castle$cohort <- ifelse(castle$g == 0, 10000, castle$g)  # a year outside the data: never
sa <- feols(l_homicide ~ sunab(cohort, year) | sid + year, data = castle, cluster = ~sid)
round(coeftable(sa)[, 1:2], 4)

library(polars)  # DIDmultiplegtDYN needs it attached
library(DIDmultiplegtDYN)

dcdh <- did_multiplegt_dyn(castle, outcome = "l_homicide", group = "sid", time = "year",
                           treatment = "treated", effects = 5, placebo = 4, cluster = "sid",
                           graph_off = TRUE)
round(dcdh$results$Effects[, 1:4], 4)

# --- How wrong could parallel trends be? sp.honest_did ---
library(HonestDiD)

es <- aggte(cs, type = "dynamic", min_e = -5, max_e = 4)
keep <- es$egt != -1  # the reference year
n <- length(unique(castle$sid))
V <- crossprod(es$inf.function$dynamic.inf.func.e[, keep]) / n^2
arg <- list(betahat = es$att.egt[keep], sigma = V, numPrePeriods = 4, numPostPeriods = 5)

# the solver behind the package warns about accuracy; the bounds below are the check
suppressWarnings({
  relative <- do.call(createSensitivityResults_relativeMagnitudes, c(arg, list(Mbarvec = seq(0, 1, 0.25))))
  smooth <- do.call(createSensitivityResults, c(arg, list(Mvec = seq(0, 0.04, 0.01))))
})
as.data.frame(relative[, c("Mbar", "lb", "ub")])
as.data.frame(smooth[, c("M", "lb", "ub")])
