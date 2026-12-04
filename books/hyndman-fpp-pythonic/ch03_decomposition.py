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
# # Chapter 3 — Time series decomposition
#
# *Forecasting: Principles and Practice, the Pythonic Way*, Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | Book (coreforecast / statsmodels / pandas) | Stata | StatsPAI |
# |---|---|---|
# | `boxcox_lambda(y, method="guerrero", season_length=4)` | Guerrero's criterion in Mata | `sp.boxcox_lambda(y, 4)` |
# | `rolling(k, center=True).mean()` | `(L2.y + … + F2.y)/5` | pandas |
# | `seasonal_decompose(y, period=12)` | 2×12-MA, monthly means | `sp.classical_decompose(y, 12)` |
# | `STL(y, period=12, …)` | — | `sp.stl(y, 12, …)` (run only) |
#
# Guerrero's method chooses λ to make the coefficient of variation of
# `sd / mean^(1-λ)` over the non-overlapping years as small as possible;
# the do-file codes it and minimises over [−1, 2] by golden-section search.
#
# **Left out.** The population and inflation adjustments (plain arithmetic
# on the data) and the X-11/SEATS decompositions, which the book itself
# skips in Python. STL has no Stata command and is shown run-only.
#
# Original code for this chapter:
# [`03-decomposition.py`](original/03-decomposition.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import fp_data
from fpfit import join, scalars, vector

# %% [markdown]
# ## 3.1 Transformations — Guerrero's λ for Australian gas production

# %%
production = fp_data.read("aus_production", parse_dates=["ds"])
gas = production[["ds", "Gas"]].rename(columns={"Gas": "y"})
fp_data.save("ch03_gas", gas)
lam = sp.boxcox_lambda(gas["y"].to_numpy(), 4)
sec3_1_gas_lambda = scalars(gas_lambda=lam)
round(lam, 4)

# %% [markdown]
# ## 3.2 STL of US retail employment (run only)

# %%
emp = fp_data.read("us_employment", parse_dates=["ds"])
retail = emp.loc[(emp["unique_id"] == "Retail Trade") & (emp["ds"] >= "1990"), ["ds", "y"]]
retail = retail.reset_index(drop=True)
fp_data.save("ch03_retail", retail)
ry = retail["y"].to_numpy()
stl = sp.stl(ry, period=12)
fig, axes = plt.subplots(4, 1, figsize=(8, 7), sharex=True)
for ax, (name, comp) in zip(axes, [("data", ry), ("trend", stl.trend), ("seasonal", stl.seasonal),
                                   ("remainder", stl.remainder)]):
    ax.plot(retail["ds"], np.asarray(comp), color="black", lw=0.8)
    ax.set_ylabel(name)
axes[0].set_title("STL decomposition of US retail employment")
plt.show()

# %% [markdown]
# ## 3.3 Moving averages
#
# A 5-MA of Australian exports, the 2×4-MA of beer production since 1992,
# and the 2×12-MA of retail employment (the classical trend).

# %%
econ = fp_data.read("global_economy")
exports = econ.loc[econ["unique_id"] == "Australia", ["ds", "Exports"]].reset_index(drop=True)
fp_data.save("ch03_exports", exports)
ma5 = exports["Exports"].rolling(5, center=True).mean()
beer = production.loc[production["ds"] >= "1992", ["ds", "Beer"]].reset_index(drop=True)
fp_data.save("ch03_beer", beer)
ma4 = beer["Beer"].rolling(4, center=True).mean().shift(-1)
ma2x4 = ma4.rolling(2, center=True).mean()
ma12 = retail["y"].rolling(12, center=True).mean()
ma2x12 = ma12.rolling(2, center=True).mean()
sec3_3_exports_ma5 = vector("m", ma5.dropna())
sec3_3_beer_ma2x4 = vector("m", ma2x4.dropna())
sec3_3_retail_ma2x12 = vector("m", ma2x12.dropna())
pd.DataFrame({"Beer": beer["Beer"], "4-MA": ma4, "2x4-MA": ma2x4}).head(6)

# %% [markdown]
# ## 3.4 Classical decomposition — additive, retail employment
#
# Trend = 2×12-MA; seasonal = the monthly means of the detrended series,
# centred to sum to zero. Compared: the twelve seasonal indices (from
# January) and the remainder.

# %%
cd = sp.classical_decompose(ry, 12, model="additive")
seasonal = np.asarray(cd.seasonal)
remainder = np.asarray(cd.remainder)
sec3_4_retail_seasonal = vector("s", seasonal[:12])
sec3_4_retail_remainder = vector("r", remainder[~np.isnan(remainder)])
sec3_4_retail_trend = vector("m", np.asarray(cd.trend)[~np.isnan(np.asarray(cd.trend))])
pd.Series(seasonal[:12], index=pd.date_range("1990-01", periods=12, freq="MS").month_name()).round(2)
