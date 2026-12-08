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
# # Chapter 10 — Data summary for multiple regression
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 10, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): house prices
# regressed on size, bedrooms, bathrooms, lot size, age and month sold; the
# correlation matrix; partial effects through the Frisch–Waugh–Lovell
# theorem; R², adjusted R², AIC and BIC. The Stata reference run is
# [`stata/ch10.do`](stata/ch10.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress price size bedrooms ...` | `sp.regress("price ~ size + bedrooms + ...", data=d)` |
# | `correlate x1 x2 ...`, `pwcorr ..., sig` | `sp.pwcorr(d, [...])` |
# | `predict r, resid` | `m.residuals()` |
# | `estat ic` | `sp.estat(m, "ic")` |
#
# The numbers are the book's (Table 10.3: size 68.37, bedrooms 2,685;
# R² 0.651, adjusted R² 0.555).
#
# **Not covered.** The figures and the formatting variants of
# `estimates table`.
#
# Original code for this chapter: [`aed_ch10.do`](original/stata/aed_ch10.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import fitstats, scalars, summ

X = ["size", "bedrooms", "bathrooms", "lotsize", "age", "monthsold"]
full = "price ~ " + " + ".join(X)

# %% [markdown]
# ## 10.1–10.2 House data (Tables 10.1 and 10.2)

# %%
house = read("house")
sec10_1_summ = summ(house, ["price"] + X)
sec10_2_bed = sp.regress("price ~ bedrooms", data=house)
sec10_2_bedsize = sp.regress("price ~ bedrooms + size", data=house)
print(sp.regtable(sec10_2_bed, sec10_2_bedsize))

# %% [markdown]
# ## 10.3 Correlation matrix (Table 10.2)

# %%
corr = sp.pwcorr(house, ["price"] + X, output="dataframe", stars=False)
print(corr.round(3))
names = ["price"] + X
cvals = {f"r{i + 1}_{j + 1}": float(corr.iloc[i, j]) for i in range(len(names)) for j in range(i)}
sec10_3_corr = scalars(**cvals)

# %% [markdown]
# ## 10.4–10.5 Multiple regression and the partial effect of size
#
# Frisch–Waugh–Lovell: the residual of size on the other regressors gives
# the same slope as size in the full regression.

# %%
sec10_4_full = sp.regress(full, data=house)
print(sec10_4_full.summary())
aux = sp.regress("size ~ " + " + ".join(X[1:]), data=house)
house["res_size"] = np.asarray(aux.residuals(), float)
sec10_5_aux = aux
sec10_5_fwl = sp.regress("price ~ res_size", data=house)

# %% [markdown]
# ## 10.6–10.7 Goodness of fit: R², adjusted R², AIC and BIC

# %%
m = sec10_4_full
sec10_6_fit = fitstats(m)
pprice = np.asarray(m.predict(house), float)
sec10_6_corr2 = scalars(r2=np.corrcoef(house["price"], pprice)[0, 1] ** 2)
ic = sp.estat(m, "ic", print_results=False)
sec10_6_ic = scalars(ll=ic["ll"], AIC=ic["AIC"], BIC=ic["BIC"])
print(ic)

# %% [markdown]
# ## 10.8 Computer output (Table 10.4)

# %%
sec10_8_reg = sp.regress("price ~ size + bedrooms", data=house)
sec10_8_fit = fitstats(sec10_8_reg)
print(sec10_8_reg.summary())
