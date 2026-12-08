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
# # Chapter 9 — The generalized regression model and heteroscedasticity
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# Greene publishes no code for this chapter. The examples use the credit
# card expenditure data (Table F9.1; the 72 card holders with positive
# average expenditure) and the Baltagi–Griffin gasoline panel (F9.2); the
# ids number the examples of this port, not Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `regress y x, vce(robust)` / `vce(hc2)` / `vce(hc3)` | `sp.regress(..., robust="hc1"/"hc2"/"hc3")` |
# | `estat imtest, white` | `sp.estat(r, "white")` |
# | `estat hettest` / `estat hettest, rhs iid` | `sp.estat(r, "hettest", ...)` |
# | `regress y x [aweight = w]` | `sp.regress(..., weights="w")` |
# | `xtgls y x, panels(heteroskedastic) [igls]` | `sp.panel_fgls(df, y, x, panels="heteroskedastic", igls=...)` |
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read
from grfit import scalars

# %% [markdown]
# ## 9.1 — Credit card expenditure: OLS and robust standard errors (Table F9.1)
#
# Average monthly expenditure on age, home ownership, income and income²
# (income in $10,000s). Stata: `regress AVGEXP AGE OWNRENT INCOME INC2`
# with `vce(robust)`, `vce(hc2)`, `vce(hc3)`.

# %%
cc = read("F9.1")
cc = cc[cc["AVGEXP"] > 0].copy()
cc["INC2"] = cc["INCOME"] ** 2
f = "AVGEXP ~ AGE + OWNRENT + INCOME + INC2"
sec9_1 = sp.regress(f, data=cc)
sec9_1_hc1 = sp.regress(f, data=cc, robust="hc1")
sec9_1_hc2 = sp.regress(f, data=cc, robust="hc2")
sec9_1_hc3 = sp.regress(f, data=cc, robust="hc3")
print(sp.esttab(sec9_1, sec9_1_hc1, sec9_1_hc3))

# %% [markdown]
# ## 9.2 — Tests for heteroscedasticity
#
# White's test (all regressors, squares and cross products), the
# Breusch–Pagan test on the fitted values (normal version, Stata's
# default) and Koenker's version on the regressors. Stata:
# `estat imtest, white`, `estat hettest`, `estat hettest, rhs iid`.

# %%
white = sp.estat(sec9_1, "white", print_results=False)
bp = sp.estat(sec9_1, "hettest", variables="fitted", version="normal", print_results=False)
koenker = sp.estat(sec9_1, "hettest", variables="rhs", version="iid", print_results=False)
sec9_2 = scalars(white=white["statistic"], bp_fitted=bp["statistic"], koenker_rhs=koenker["statistic"])
print(sec9_2)

# %% [markdown]
# ## 9.3 — Weighted and feasible GLS
#
# WLS with variance proportional to income and to income²; then two-step
# FGLS with multiplicative heteroscedasticity, σᵢ² = exp(γ₀ + γ₁ ln incomeᵢ):
# regress ln e² on ln income and weight by 1/exp(fitted). Stata:
# `regress ... [aweight = 1/INCOME]` and so on.

# %%
cc["w1"] = 1 / cc["INCOME"]
cc["w2"] = 1 / cc["INCOME"] ** 2
sec9_3_wls1 = sp.regress(f, data=cc, weights="w1")
sec9_3_wls2 = sp.regress(f, data=cc, weights="w2")
cc["lne2"] = np.log(sec9_1.residuals() ** 2)
cc["lninc"] = np.log(cc["INCOME"])
aux = sp.regress("lne2 ~ lninc", data=cc)
sec9_3_aux = aux
cc["wf"] = 1 / np.exp(aux.fitted_values())
sec9_3_fgls = sp.regress(f, data=cc, weights="wf")
print(sp.esttab(sec9_3_wls1, sec9_3_wls2, sec9_3_fgls))

# %% [markdown]
# ## 9.4 — Groupwise heteroscedasticity: gasoline demand in 18 OECD countries (Table F9.2)
#
# ln gasoline per car on ln income per capita, ln real gasoline price and
# ln cars per capita, 1960–1978, with a different disturbance variance in
# each country: two-step and iterated FGLS. Stata:
# `xtgls LGASPCAR LINCOMEP LRPMG LCARPCAP, panels(heteroskedastic) [igls]`.

# %%
oecd = read("F9.2")
oecd["cid"] = oecd["COUNTRY"].astype("category").cat.codes + 1
xs = ["LINCOMEP", "LRPMG", "LCARPCAP"]
sec9_4_ols = sp.regress("LGASPCAR ~ " + " + ".join(xs), data=oecd)
sec9_4_fgls = sp.panel_fgls(oecd, "LGASPCAR", xs, id="cid", time="YEAR", panels="heteroskedastic")
sec9_4_igls = sp.panel_fgls(oecd, "LGASPCAR", xs, id="cid", time="YEAR", panels="heteroskedastic", igls=True)
print(sec9_4_fgls.params, sec9_4_igls.params, sep="\n\n")
