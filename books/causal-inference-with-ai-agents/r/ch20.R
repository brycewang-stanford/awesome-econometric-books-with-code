# Chapter 20. Instrumental Variables
# https://brycewang-stanford.github.io/statspai-book/chapters/20-instrumental-variables.html
# Run from the book's folder.
setwd("data/ch20")

# --- In StatsPAI, Stata and R: sp.ivreg; ivregress 2sls and ivreg2; feols ---
library(haven)
library(fixest)

card <- as.data.frame(read_dta("card20.dta"))
iv <- feols(lwage ~ exper + expersq + black + south + smsa | educ ~ nearc4,
            data = card, vcov = "HC1")
coeftable(iv)["fit_educ", ]
confint(iv)["fit_educ", ]
fitstat(iv, ~ ivwald1)

# Anderson-Rubin with robust errors: regress y - b * educ on the instrument and
# the controls, and keep every b at which the instrument's t test does not reject
ar_p <- function(b) {
  card$left <- card$lwage - b * card$educ
  m <- feols(left ~ nearc4 + exper + expersq + black + south + smsa, data = card, vcov = "HC1")
  pvalue(m)[["nearc4"]]
}
ar_p(0)  # H0: no return to schooling
edge <- function(lo, hi) uniroot(function(b) ar_p(b) - 0.05, c(lo, hi), tol = 1e-9)$root
c(edge(-0.1, coef(iv)["fit_educ"]), edge(coef(iv)["fit_educ"], 0.5))

# --- The estimate, in StatsPAI, Stata and R ---
adh <- as.data.frame(read_dta("adh20.dta"))
china <- feols(d_sh_empl_mfg ~ t2 + l_shind_manuf_cbp + .[grep("^reg_", names(adh), value = TRUE)] +
                 l_sh_popedu_c + l_sh_popfborn + l_sh_empl_f + l_sh_routine33 + l_task_outsource |
                 d_tradeusch_pw ~ d_tradeotch_pw_lag,
               data = adh, weights = ~timepwt48, cluster = ~statefip)
coeftable(china)["fit_d_tradeusch_pw", ]
fitstat(china, ~ ivwald1)

# --- The estimate in one picture ---
bail <- as.data.frame(read_dta("bail_shifts.dta"))
iv_bail <- feols(guilt ~ 1 | cell | jail3 ~ factor(magistrate), data = bail,
                 weights = ~cases, cluster = ~tour)
print(coeftable(iv_bail)["fit_jail3", ], digits = 7)
fitstat(iv_bail, ~ ivwald1)
