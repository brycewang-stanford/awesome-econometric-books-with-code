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
# # Chapter 8 — Autocorrelation
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 8: tests for serial
# correlation, Newey-West standard errors and feasible GLS with AR(1) errors
# on 30 four-week periods of ice-cream consumption (Hildreth and Lu), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch08.do`](stata/ch08.do) (the author's
# `Chapter_08.do`).
#
# | Stata | StatsPAI |
# |---|---|
# | `estat bgodfrey` / `, nomiss0` | `sp.estat(fit, "bgodfrey", fill="zero")` / `fill="drop"` |
# | `wntestq e1` | `sp.ljungbox(e1, lags)` |
# | `corrgram e1` | `sp.corrgram(e1)` |
# | `estat dwatson` | `sp.estat(fit, "dwatson")` |
# | `newey y x, lag(3)` | `sp.regress(..., robust="newey", hac_lags=3)` |
# | `prais y x, corc` / `prais y x` | `sp.prais(..., method="corc")` / `method="prais"` |
# | `L.temp` | `sp.lag(d, "temp", 1, time="time")` |
#
# Original code for this chapter: [`Chapter_08.do`](original/Chapter_08.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)  # Stata's float storage
d = read_data("icecream").sort_values("time").reset_index(drop=True)

# %% [markdown]
# ## 8.5 OLS and tests for autocorrelation
#
# ```stata
# tsset time
# reg consumption temp price income
# predict e1, r
# estat bgodfrey
# estat bgodfrey, nomiss0
# wntestq e1
# corrgram e1
# estat dwatson
# ```
#
# The time plots, the scatter plots of `e1` on its lags and `ac e1` are
# skipped; `corrgram` prints the same autocorrelations.

# %%
f = "consumption ~ temp + price + income"
sec8_5_ols = sp.regress(f, data=d)
print(sec8_5_ols.summary())


def chi2(res):
    return scalars(chi2=res["statistic"], df=res["df"])


sec8_5_bg = chi2(sp.estat(sec8_5_ols, "bgodfrey", lags=1, print_results=False))
sec8_5_bg_nomiss0 = chi2(sp.estat(sec8_5_ols, "bgodfrey", lags=1, fill="drop", print_results=False))
e1 = pd.Series(f32(sec8_5_ols.residuals()), name="e1")  # predict stores a float
cg = sp.corrgram(e1)  # min(n/2 - 2, 40) = 13 lags, as Stata
print(cg)
q = sp.ljungbox(e1, len(cg)).iloc[-1]  # wntestq: the default number of lags is corrgram's
sec8_5_q = scalars(Q=q["statistic"], df=q["df"])
sec8_5_corrgram = scalars(**{f"{c}{k}": cg.loc[k, col] for k in cg.index
                             for c, col in (("ac", "AC"), ("pac", "PAC"), ("q", "Q"))})
sec8_5_dw = sp.estat(sec8_5_ols, "dwatson", print_results=False)["statistic"]
print(f"BG chi2(1) = {sec8_5_bg.params['chi2']:.3f} (nomiss0 {sec8_5_bg_nomiss0.params['chi2']:.3f}), "
      f"Q(13) = {q['statistic']:.3f}, DW = {sec8_5_dw:.4f}")

# %% [markdown]
# ## 8.5 Newey-West standard errors
#
# ```stata
# newey consumption temp price income, lag(3)
# newey consumption temp price income, lag(6)
# ```

# %%
sec8_5_newey3 = sp.regress(f, data=d, robust="newey", hac_lags=3)
sec8_5_newey6 = sp.regress(f, data=d, robust="newey", hac_lags=6)

# %% [markdown]
# ## 8.5 Feasible GLS: Cochrane-Orcutt and Prais-Winsten
#
# ```stata
# prais consumption temp price income, corc
# prais consumption temp price income, nolog
# ```

# %%
def ar1(fit):
    mi = fit.model_info
    return scalars(ar1=mi["rho"], dw0=mi["dw_original"], dw=mi["dw_transformed"], N=fit.nobs)


sec8_5_corc = sp.prais(f, data=d, time="time", method="corc")
sec8_5_corc_rho = ar1(sec8_5_corc)
sec8_5_prais = sp.prais(f, data=d, time="time", method="prais")
sec8_5_prais_rho = ar1(sec8_5_prais)
print(sp.regtable(sec8_5_ols, sec8_5_newey3, sec8_5_corc, sec8_5_prais,
                  model_labels=["OLS", "Newey lag(3)", "Cochrane-Orcutt", "Prais-Winsten"]))

# %% [markdown]
# ## 8.5 Adding lagged temperature
#
# ```stata
# reg consumption temp L.temp price income
# estat bgodfrey
# estat dwatson
# ```

# %%
d["L_temp"] = sp.lag(d, "temp", 1, time="time")
sec8_5_ols_ltemp = sp.regress("consumption ~ temp + L_temp + price + income", data=d)
sec8_5_ltemp_bg = chi2(sp.estat(sec8_5_ols_ltemp, "bgodfrey", lags=1, print_results=False))
sec8_5_ltemp_dw = sp.estat(sec8_5_ols_ltemp, "dwatson", print_results=False)["statistic"]
print(sec8_5_ols_ltemp.summary())
