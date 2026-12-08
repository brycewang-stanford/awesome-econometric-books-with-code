# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 9 — Health and lifestyles over time: static and dynamic panel probits
#
# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* (2nd ed., 2012),
# Chapter 9, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Eight waves (1991–1998) of the British Household Panel Survey: whether a
# health problem limits daily activities (`hllt`), on marital status,
# education, household composition, age, ethnicity, income and social class.
# The chapter compares pooled probits with cluster-robust standard errors,
# Mundlak's correlated random effects (the individual mean of log income),
# random-effects probits and the conditional (fixed-effects) logit, then adds
# state dependence — last wave's health problem — and Wooldridge's treatment
# of the initial conditions (the first wave's health problem). Every model is
# fitted on the unbalanced panel and on the balanced panel of people seen in
# all eight waves. The Stata reference run is [`stata/ch09.do`](stata/ch09.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `probit y $xvars, robust cluster(pid)` | `sp.probit(f, d, cluster="pid")` |
# | `probit y i.male … c.age#c.age …` + `margins, dydx(*)` | `sp.probit("y ~ C(male) + … + I(age**2)", …)` + `sp.margins` |
# | `clogit y $xvars, group(pid)` | `sp.clogit(f, d, group="pid")` |
#
# **Not covered.** The nine random-effects probits (`xtprobit`, static,
# Mundlak, dynamic and Wooldridge, with `margins, dydx(*) predict(pu0)`).
# `sp.panel_probit(…, n_quadrature=24)` exists, but one fit on the balanced
# panel (48,560 observations, 22 regressors) had not finished after 40
# minutes, where Stata takes a few minutes; it also takes no formula, so the
# average partial effects at u = 0 of the factor-variable models cannot be
# asked of `sp.margins`. The book's `dprobit` calls (obsolete since Stata 11)
# are replaced by `margins, dydx(*)` on the same models.
#
# Original code for this chapter: [`AHE_2ed_Ch_9.do`](original/AHE_2ed_Ch_9.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ahefit import only, scalars, summ
from ahe_panel import XV, XVARD, XVARW, ape, factor_formula, panel


XVARM = XV + ["mlninc"]
PARITY_NOTES = {
    "sec9_2_clogit": "StatsPAI problem (fixed on StatsPAI main): sp.clogit 1.47.0 uses the one-choice-per-"
                     "group likelihood; with several y = 1 in a person's panel Stata's clogit uses the exact "
                     "conditional likelihood (widowed -0.31542 in Stata, -0.63322 here)",
    "sec9_2_clogit_bal": "the same sp.clogit problem on the balanced panel (widowed -0.53656 in Stata)",
}

d = panel(XV)
bal = d[d["allwavesm"] == 1]
# In the balanced panel `armed != 0 predicts failure perfectly`: Stata drops armed and its 20
# observations, and so do we.
balp = bal[bal["armed"] != 1]
no_armed = lambda xs: [v for v in xs if v != "armed"]
probit = lambda xs, data: sp.probit("y ~ " + " + ".join(xs), data, cluster="pid")

# %% [markdown]
# ## Section 9.2 — The data

# %%
sec9_1_summ = summ(d, ["y"] + XV)
sec9_1_summ_bal = summ(bal, ["y"] + XV)
sec9_1_counts = scalars(insampm=d["insampm"].sum(), allwavesm=d["allwavesm"].sum(),
                        nextwavem=d["nextwavem"].notna().sum())
print(sec9_1_counts.params)

# %% [markdown]
# ## Section 9.3 — Static models
# Pooled probit with cluster-robust standard errors, and its average partial effects
# (`margins, dydx(*)` after the factor-variable version of the model).

# %%
sec9_2_pooled = probit(XV, d)
sec9_2_pooled_ape = ape(sp.probit(factor_formula("y", XV), d, cluster="pid"), d)
sec9_2_pooled_bal = probit(no_armed(XV), balp)
sec9_2_pooled_bal_ape = ape(sp.probit(factor_formula("y", no_armed(XV)), bal, cluster="pid"), bal)
sec9_2_pooled

# %% [markdown]
# Mundlak's specification adds the individual mean of log income.

# %%
sec9_2_mundlak = probit(XVARM, d)
sec9_2_mundlak_ape = ape(sp.probit(factor_formula("y", XVARM), d, cluster="pid"), d)
sec9_2_mundlak_bal = probit(no_armed(XVARM), balp)
sec9_2_mundlak.params[["lninc", "mlninc"]]

# %% [markdown]
# The conditional logit uses only the people whose health limitation changes over the panel;
# time-invariant regressors drop out.

# %%

s = d[d["insampm"] == 1]
# Stata omits the regressors with no within-person variance (male, deghdeg, hndalev, ocse, nonwhite)
within = lambda data: [v for v in XV if (data.groupby("pid")[v].nunique() > 1).any()]
sec9_2_clogit = sp.clogit("y ~ " + " + ".join(within(s)), s, group="pid")
sec9_2_clogit_bal = sp.clogit("y ~ " + " + ".join(within(bal)), bal, group="pid")
sec9_2_clogit

# %% [markdown]
# ## Section 9.4 — Dynamic models
# State dependence: last wave's health problem (`hprobt_1`), first in the pooled probit, then
# with Wooldridge's initial-conditions terms: the first wave's health problem (`hprobt1`) and
# the individual mean of log income.

# %%
sec9_3_dyn = probit(XVARD, d)
sec9_3_dyn_ape = ape(sp.probit(factor_formula("y", XVARD), d, cluster="pid"), d)
sec9_3_dyn_bal = probit(no_armed(XVARD), balp)
sec9_3_wool = probit(XVARW, d)
sec9_3_wool_ape = ape(sp.probit(factor_formula("y", XVARW), d, cluster="pid"), d)
sec9_3_wool_bal = probit(no_armed(XVARW), balp)
pd.DataFrame({"pooled": sec9_3_dyn.params, "Wooldridge": sec9_3_wool.params}).loc[["hprobt_1", "hprobt1"]]
