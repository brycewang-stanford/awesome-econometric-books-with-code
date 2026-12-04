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
# # Chapter 12 — Advanced forecasting methods: vector autoregressions
#
# *Forecasting: Principles and Practice, the Pythonic Way*, Section 12.3,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# | Book (statsmodels) | Stata | StatsPAI |
# |---|---|---|
# | `VAR(us_change).fit(ic="aic")`, `ic="bic"` | `varsoc ..., maxlag(14)` | `sp.varsoc(data, maxlag=14)` |
# | `VAR(...).fit(5)` | `var ..., lags(1/5)` | `sp.var(data, lags=5)` |
# | `fit.forecast_interval(y, steps=8)` | `fcast compute f_, step(8)` | `.forecast(8, param_uncertainty=True)` |
#
# The VAR uses all five series of `us_change`, as the book's
# `VAR(us_change)` does. AIC picks five lags and BIC one. Stata's
# `fcast compute` standard errors include parameter uncertainty, so
# StatsPAI's forecast is asked for the same.
#
# **Left out.** The rest of the chapter: MSTL with multiple seasonal periods
# (bank calls, electricity), Prophet, the neural network autoregression
# and bootstrapping/bagging. None has a Stata counterpart, and the
# bootstraps are random.
#
# Original code for this chapter: [`12-advanced.py`](original/12-advanced.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import fp_data
from fpfit import Fit, join, scalars, vector

# %%
us = fp_data.read("US_change", parse_dates=["ds"]).rename(columns={"y": "Consumption"})
names = ["Consumption", "Income", "Production", "Savings", "Unemployment"]
us = us[["ds"] + names]
fp_data.save("ch12_us_change", us)
soc = sp.varsoc(us[names], maxlag=14)
sec12_3_varsoc = join(vector("aic", soc["AIC"]), vector("sbic", soc["SBIC"]), vector("hqic", soc["HQIC"]))
print("AIC:", int(soc["AIC"].idxmin()), " BIC:", int(soc["SBIC"].idxmin()))
soc


# %%
def var_fit(r, p):
    """Coefficients in the order of Stata's e(b): by equation, by variable, lags 1..p, constant."""
    keys = [f"{eq}:L{k}.{v}" for eq in names for v in names for k in range(1, p + 1)]
    keys = [k for eq in names for k in keys if k.startswith(eq + ":")]
    order = []
    for eq in names:
        order += [f"{eq}:L{k}.{v}" for v in names for k in range(1, p + 1)] + [f"{eq}:_cons"]
    idx = [f"v{j}" for j in range(1, len(order) + 1)]
    return Fit(pd.Series(r.params[order].to_numpy(), index=idx),
               pd.Series(r.std_errors[order].to_numpy(), index=idx), nobs=int(r.n_obs))


var5 = sp.var(us[names], lags=5)
var1 = sp.var(us[names], lags=1)
sec12_3_var5 = var_fit(var5, 5)
sec12_3_var1 = var_fit(var1, 1)
fc = var5.forecast(8, param_uncertainty=True)
z = 1.959963984540054
sec12_3_var5_fc = join(*[Fit(pd.Series(fc[v].to_numpy(), index=[f"{v[:3]}{h}" for h in range(1, 9)]),
                             pd.Series(((fc[f"{v}_upper"] - fc[v]) / z).to_numpy(),
                                       index=[f"{v[:3]}{h}" for h in range(1, 9)]))
                         for v in ["Consumption", "Income"]])
fc[["Consumption", "Consumption_lower", "Consumption_upper"]].round(3)

# %%
fig, ax = plt.subplots(figsize=(8, 3.5))
ax.plot(us["ds"], us["Consumption"], color="black", lw=1)
future = pd.date_range(us["ds"].iloc[-1], periods=9, freq="QS")[1:]
ax.plot(future, fc["Consumption"])
ax.fill_between(future, fc["Consumption_lower"], fc["Consumption_upper"], alpha=0.3)
ax.set(title="VAR(5) forecasts of US consumption", ylabel="% change")
plt.show()
