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
# # Chapter 10 — Models based on panel data
#
# Verbeek, *A Guide to Modern Econometrics*, Chapter 10, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# **Data.** `males` (545 young men of the NLS Youth Sample, 1980–1987, as
# in Vella and Verbeek 1998); the same file in the 2nd and the 5th edition.
#
# | R (Negash, plm) | StatsPAI | Stata |
# |---|---|---|
# | `plm(..., model="between")` | `sp.panel(d, f, entity="NR", time="YEAR", method="be")` | `xtreg ..., be` |
# | `plm(..., model="within")` | `method="fe"` | `xtreg ..., fe` |
# | `plm(..., model="pooling")` | `sp.regress(f, d)` | `regress` |
# | `plm(..., model="random")` | `method="re"` | `xtreg ..., re` |
# | `phtest(fe, re)` | `sp.hausman(fe, re)` | `hausman fe re` |
#
# **How the numbers compare with R's.** Negash's R code asks `plm` for a
# two-way random-effects model (`effect = "twoway"`); the book's Table
# 10.2 and Stata's `xtreg, re` are one-way (individual effects), which is
# what is compared here. The between regression has one observation per
# man: `sp.panel(method="be")` gives the 545 men as `nobs` and the 4,360
# person-years as `model_info["n_rows"]`, which is Stata's `e(N)` and the
# number compared.
#
# **Not covered.** Tables 10.3–10.4 (dynamic models for firms' debt
# ratios: the 5th edition's `debtratio` data have no open copy). R's
# two-way random-effects model: StatsPAI 1.48.0 fits it as `plm` does
# (`sp.panel(method="re", effect="twoways", random_method="swar")`), but
# Stata has no two-way random-effects GLS to check it against.
#
# Original code for this chapter:
# [`negash-r/chapter10.R`](original/negash-r/chapter10.R),
# [`negash-stata/chapter10.txt`](original/negash-stata/chapter10.txt)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from vb_data import read
from vbfit import Fit

PARITY_NOTES = {
    "ex10_2_be": "N is model_info['n_rows'] (4,360 person-years, Stata's e(N)); the result's nobs is the 545 men",
}

# %% [markdown]
# ## Table 10.2 — Wage equation, males 1980–1987
#
# Between, fixed effects (within), pooled OLS and random effects (GLS). The
# within estimator cannot identify the time-invariant regressors (schooling,
# black, hispanic). Stata: `xtreg WAGE SCHOOL EXPER EXPER2 UNION MAR BLACK
# HISP PUB, be` (then `fe`, `re`) and `regress`.

# %%
m = read("males")
m["EXPER2"] = m["EXPER"] ** 2
f = "WAGE ~ SCHOOL + EXPER + EXPER2 + UNION + MAR + BLACK + HISP + PUB"
be = sp.panel(m, f, entity="NR", time="YEAR", method="be")
ex10_2_be = Fit(be.params, be.std_errors, nobs=be.model_info["n_rows"])
ex10_2_fe = sp.panel(m, f, entity="NR", time="YEAR", method="fe")
ex10_2_ols = sp.regress(f, data=m)
ex10_2_re = sp.panel(m, f, entity="NR", time="YEAR", method="re")
print(ex10_2_re.summary())

# %% [markdown]
# ## Section 10.2.6 — The Hausman test, fixed against random effects
#
# Stata: `hausman fe re`

# %%
ex10_2_hausman = sp.hausman(ex10_2_fe, ex10_2_re)
ex10_2_hausman
