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
# # Chapter 4 — Heteroskedasticity and autocorrelation
#
# Verbeek, *A Guide to Modern Econometrics*, Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# **Data.** `labour2` (569 Belgian firms, 1996) and `icecream` (Hildreth
# and Lu, 30 four-weekly observations, 1951–53) are the same in the 2nd and
# the 5th edition. The forward-rate illustration uses the 2nd edition's
# `forward2c` (January 1979 – December 2001, 276 months); the 5th edition's
# `forward5` has the same series and span but is not openly available, so
# the numbers may differ slightly from the 5th edition's tables.
#
# | R (Negash) | StatsPAI | Stata |
# |---|---|---|
# | `coeftest(m, vcovHC(m, type="HC1"))` | `sp.regress(..., robust="hc1")` | `regress ..., vce(robust)` |
# | `lm(..., weights=wt)` | `sp.regress(..., weights="w")` | `regress ... [aweight=w]` |
# | `bptest`-type auxiliary regression | `sp.estat(m, "hettest", rhs=True)` | `estat hettest, rhs iid` |
# | White's test | `sp.estat(m, "white")` | `estat imtest, white` |
# | `dwtest(...)` | `sp.estat(m, "dwatson")` | `estat dwatson` |
# | `cochrane.orcutt(m)` | `sp.prais(..., method="corc", time="time")` | `prais ..., corc` |
#
# **Not covered.** Figures 4.1–4.7 (simulated data and plots).
#
# Original code for this chapter:
# [`negash-r/chapter04.R`](original/negash-r/chapter04.R),
# [`negash-stata/chapter04.txt`](original/negash-stata/chapter04.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from vb_data import read

# %% [markdown]
# ## Table 4.1 — OLS results linear model (labour demand)
#
# Stata: `regress labor wage output capital`

# %%
lab = read("labour2")
ex4_1 = sp.regress("labor ~ wage + output + capital", data=lab)
print(ex4_1.summary())

# %% [markdown]
# ## Table 4.2 — Auxiliary regression Breusch–Pagan test
#
# The squared residuals on the regressors; the test statistic is N·R².
# Stata: `regress u2 wage output capital`; `estat hettest, rhs iid` after
# the model.

# %%
lab["u2"] = np.asarray(ex4_1.residuals()) ** 2
ex4_2 = sp.regress("u2 ~ wage + output + capital", data=lab)
print(ex4_2.summary())
ex4_2_bp = sp.estat(ex4_1, "hettest", rhs=True, print_results=False)
ex4_2_bp

# %% [markdown]
# ## Table 4.3 — OLS results loglinear model
#
# Stata: `regress lnlabor lnwage lnoutput lncapital`

# %%
for v in ["labor", "wage", "output", "capital"]:
    lab["ln" + v] = np.log(lab[v])
ex4_3 = sp.regress("lnlabor ~ lnwage + lnoutput + lncapital", data=lab)
print(ex4_3.summary())

# %% [markdown]
# ## Table 4.4 — Auxiliary regression White test
#
# The squared residuals on the regressors, their squares and cross
# products. Stata: `regress uh2 lnwage lnoutput lncapital lnwage2 lnoutput2
# lncapital2 wo wc oc`; `estat imtest, white` after the model gives N·R².

# %%
lab["uh2"] = np.asarray(ex4_3.residuals()) ** 2
lab["lnwage2"], lab["lnoutput2"], lab["lncapital2"] = lab.lnwage ** 2, lab.lnoutput ** 2, lab.lncapital ** 2
lab["wo"], lab["wc"], lab["oc"] = lab.lnwage * lab.lnoutput, lab.lnwage * lab.lncapital, lab.lnoutput * lab.lncapital
ex4_4 = sp.regress("uh2 ~ lnwage + lnoutput + lncapital + lnwage2 + lnoutput2 + lncapital2 + wo + wc + oc",
                   data=lab)
print(ex4_4.summary())
ex4_4_white = sp.estat(ex4_3, "white", print_results=False)
ex4_4_white

# %% [markdown]
# ## Table 4.5 — Loglinear model with White standard errors
#
# Stata: `regress lnlabor lnwage lnoutput lncapital, vce(robust)` (HC1, as
# R's `vcovHC(type="HC1")`)

# %%
ex4_5 = sp.regress("lnlabor ~ lnwage + lnoutput + lncapital", data=lab, robust="hc1")
print(ex4_5.summary())

# %% [markdown]
# ## Table 4.6 — Auxiliary regression multiplicative heteroskedasticity
#
# Stata: `regress lnuh2 lnwage lnoutput lncapital`

# %%
lab["lnuh2"] = np.log(lab["uh2"])
ex4_6 = sp.regress("lnuh2 ~ lnwage + lnoutput + lncapital", data=lab)
print(ex4_6.summary())

# %% [markdown]
# ## Table 4.7 — EGLS results loglinear model
#
# Weighted least squares with weights 1/exp(fitted log squared residual).
# Stata: `regress lnlabor lnwage lnoutput lncapital [aweight=w]`

# %%
lab["w"] = 1 / np.exp(np.asarray(ex4_6.fitted_values()))
ex4_7 = sp.regress("lnlabor ~ lnwage + lnoutput + lncapital", data=lab, weights="w")
print(ex4_7.summary())

# %% [markdown]
# ## Figure 4.2 — Ice cream consumption on income and price (id ex4_8)
#
# The regression behind the fitted line. Stata: `regress cons income price`

# %%
ice = read("icecream")
ex4_8 = sp.regress("cons ~ income + price", data=ice)
print(ex4_8.summary())

# %% [markdown]
# ## Table 4.9 — OLS results ice cream, and the Durbin–Watson statistic
#
# Stata: `regress cons income price temp`, `estat dwatson`

# %%
ex4_9 = sp.regress("cons ~ income + price + temp", data=ice)
print(ex4_9.summary())
ex4_9_dw = sp.estat(ex4_9, "dwatson", print_results=False)
ex4_9_dw

# %% [markdown]
# ## Table 4.10 — EGLS (iterative Cochrane–Orcutt)
#
# Stata: `prais cons income price temp, corc`

# %%
ex4_10 = sp.prais("cons ~ income + price + temp", data=ice, method="corc", time="time")
print(ex4_10.summary())
ex4_10_rho = float(ex4_10.model_info["rho"])
ex4_10_rho

# %% [markdown]
# ## Table 4.11 — OLS results extended specification (lagged temperature)
#
# Stata: `regress cons income price temp L.temp`

# %%
ice["temp_1"] = ice["temp"].shift(1)
ex4_11 = sp.regress("cons ~ income + price + temp + temp_1", data=ice)
print(ex4_11.summary())

# %% [markdown]
# ## Risk premia in foreign exchange markets (ids ex4_12, ex4_13 number the examples in order)
#
# With s the log spot rate and f the log forward rate: the 1-month excess
# return s(t) − f1(t−1) on the forward discount s(t−1) − f1(t−1), and the
# 3-month version s(t) − f3(t−3) on s(t−3) − f3(t−3), for US$/£ and
# US$/€. The 3-month regressions use overlapping observations; R's code adds
# heteroskedasticity-robust (HC1) standard errors. Stata: `regress` on the
# same variables, then `regress ..., vce(robust)`.

# %%
fx = read("forward2c")
for cur, f1 in (("bp", "F1USB"), ("eur", "F1USEUR")):
    s = np.log(fx["EXUS" + cur.upper()])
    fx[f"y1_{cur}"] = s - np.log(fx[f1]).shift(1)
    fx[f"x1_{cur}"] = (s - np.log(fx[f1])).shift(1)
    f3 = np.log(fx["F3US" + cur.upper()])
    fx[f"y3_{cur}"] = s - f3.shift(3)
    fx[f"x3_{cur}"] = (s - f3).shift(3)
ex4_12_bp = sp.regress("y1_bp ~ x1_bp", data=fx)
ex4_12_eur = sp.regress("y1_eur ~ x1_eur", data=fx)
ex4_13_bp = sp.regress("y3_bp ~ x3_bp", data=fx)
ex4_13_eur = sp.regress("y3_eur ~ x3_eur", data=fx)
ex4_13_bp_hc1 = sp.regress("y3_bp ~ x3_bp", data=fx, robust="hc1")
ex4_13_eur_hc1 = sp.regress("y3_eur ~ x3_eur", data=fx, robust="hc1")
print(ex4_13_bp_hc1.summary())
