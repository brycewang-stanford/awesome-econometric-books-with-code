# Chapter 32. Tables, Replication and Cross-Checks Against Stata
# https://brycewang-stanford.github.io/statspai-book/chapters/32-tables-replication.html
# Run from the book's folder.
setwd("data/ch32")

# --- The Stata and R counterparts ---
library(haven)
library(fixest)

castle <- as.data.frame(read_dta("castle.dta"))
ctrl <- c("l_police", "unemployrt", "poverty", "l_income", "l_prisoner", "l_lagprisoner",
          "blackm_15_24", "whitem_15_24", "blackm_25_44", "whitem_25_44",
          "l_exp_subsidy", "l_exp_pubwelfare")
m1 <- feols(l_homicide ~ post | sid + year, data = castle, cluster = ~sid)
m2 <- feols(l_homicide ~ post | sid + year, data = castle, weights = ~popwt, cluster = ~sid)
m3 <- feols(l_homicide ~ post + .[ctrl] | sid + year, data = castle, weights = ~popwt, cluster = ~sid)

etable(m1, m2, m3, keep = "Castle", dict = c(post = "Castle doctrine law"),
       digits = "r3", digits.stats = "r3", fitstat = ~ n + r2,
       signif.code = c("***" = 0.01, "**" = 0.05, "*" = 0.10))

# --- Running the same model in Stata with stata-code ---
for (m in list(m1, m2, m3)) cat(sprintf("%.9f  %.9f\n", coef(m)["post"], se(m)["post"]))

# --- Same estimator, different coding: 0.110 or 0.019 ---
library(did)

for (shift in 0:1) {
  castle$g <- ifelse(is.na(castle$effyear), 0, castle$effyear + shift)
  gt <- att_gt(yname = "l_homicide", tname = "year", idname = "sid", gname = "g",
               data = castle, est_method = "dr", bstrap = FALSE, cband = FALSE)
  att <- aggte(gt, type = "simple")
  cat(sprintf("effyear + %d:  ATT %.7f  se %.7f\n", shift, att$overall.att, att$overall.se))
}

# --- Same estimate, different standard error ---
library(ivreg)
library(sandwich)

card <- as.data.frame(read_dta("card.dta"))
iv <- ivreg(lwage ~ exper + expersq + black + south + smsa | educ | nearc4, data = card)
n <- nobs(iv); k <- length(coef(iv))
se <- function(V) sqrt(V["educ", "educ"])
c("vcov(iv)" = se(vcov(iv)), "times (n - k) / n" = se(vcov(iv) * (n - k) / n),
  HC0 = se(vcovHC(iv, type = "HC0")), HC1 = se(vcovHC(iv, type = "HC1")))
