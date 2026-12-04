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
# # Chapter 26 — Estimation of Dynamic Causal Effects
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*, Chapter 26
# (Stock and Watson, Chapter 16): the dynamic effect of freezing weather on
# the price of frozen orange juice, re-done with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch26.do`](stata/ch26.do).
#
# The book fits the distributed lag models with `statsmodels` and
# `cov_type='HAC', maxlags=7`: Newey-West standard errors with Bartlett
# weights and **no** `N / (N - K)` factor. That is
# `sp.regress(..., robust="hac", hac_lags=7)`; in Stata, `newey, lag(7)`
# followed by removing its `N / (N - K)` factor.
#
# Original code for this chapter:
# [`Chapter16-DynamicCausalEffects.qmd`](original/Chapter16-DynamicCausalEffects.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from dg_data import read
from dgfit import Fit, scalars, summ

# The first 18 months of every regression are lost to the lags, as intended:
# StatsPAI's note about the rows it drops is not repeated for each model.
warnings.filterwarnings("ignore", message=r"regress: \d+ of \d+ rows dropped")

# %% [markdown]
# ## Application: orange juice prices and cold weather
#
# ### Data
#
# Monthly data, January 1950 to December 2000: the producer price index for
# frozen concentrated orange juice (`price`), the overall producer price
# index (`ppi`) and the number of freezing degree days in Orlando (`fdd`).
# The real price is `price / ppi` and `dprice` its monthly percentage
# change, `100 * (ln P_t - ln P_{t-1})`.

# %%
df = read("FrozenJuice.csv")
df.index = pd.date_range(start="1950-01-01", periods=len(df), freq="ME")
df["rprice"] = df["price"] / df["ppi"]
df["dprice"] = 100 * (np.log(df["rprice"]) - np.log(df["rprice"].shift(1)))

# Stata: summarize price ppi fdd rprice dprice, detail
sec26_1_summ = summ(df, ["price", "ppi", "fdd", "rprice", "dprice"])
print(sp.sumstats(df, vars=["price", "ppi", "fdd", "rprice", "dprice"]))

# %%
fig, ax = plt.subplots(2, 2, figsize=(8, 6))
for a, col, title, ylab in [
    (ax[0, 0], "rprice", "Price index for frozen concentrated orange juice", "Price index"),
    (ax[0, 1], "dprice", "Monthly percentage change in the prices", "Percent"),
    (ax[1, 0], "fdd", "Monthly freezing degree days", "Freezing degree days"),
]:
    a.plot(df.index, df[col], color="steelblue", linewidth=1)
    a.set_title(title, fontsize=10)
    a.set_ylabel(ylab, fontsize=10)
ax[1, 1].axis("off")
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Distributed lag models
#
# * Model 1: `dprice` on `fdd` and 18 of its lags, the dynamic multipliers.
# * Model 2: `dprice` on the change in `fdd` and 17 of its lags plus the
#   18th lag of `fdd`: its coefficients are the cumulative multipliers.
#   With HAC truncation 7 and 14.
# * Model 3: Model 2 with monthly indicators.
#
# All four use the 594 months from July 1951 on (the first 18 are lost to
# the lags).

# %%
df["dfdd"] = df["fdd"].diff()
for i in range(19):
    df[f"fdd{i}"] = df["fdd"].shift(i)
    df[f"dfdd{i}"] = df["dfdd"].shift(i)
month = df.index.month
for m in range(2, 13):
    df[f"m{m}"] = (month == m).astype(float)

lags1 = " + ".join(f"fdd{i}" for i in range(19))
lags2 = " + ".join(f"dfdd{i}" for i in range(18)) + " + fdd18"
months = " + ".join(f"m{m}" for m in range(2, 13))
hac = lambda formula, data, m: sp.regress(formula, data=data, robust="hac", hac_lags=m)

# Stata: newey dprice L(0/18).fdd, lag(7)   (then N/(N-K) removed)
sec26_2_model1 = hac(f"dprice ~ {lags1}", df, 7)
# Stata: newey dprice L(0/17).D.fdd L18.fdd, lag(7)
sec26_2_model2 = hac(f"dprice ~ {lags2}", df, 7)
# Stata: newey dprice L(0/17).D.fdd L18.fdd, lag(14)
sec26_2_model2_m14 = hac(f"dprice ~ {lags2}", df, 14)
# Stata: newey dprice L(0/17).D.fdd L18.fdd i.month, lag(7)
sec26_2_model3 = hac(f"dprice ~ {lags2} + {months}", df, 7)
print(sp.regtable([sec26_2_model1, sec26_2_model2, sec26_2_model2_m14, sec26_2_model3],
                  model_names=["Model 1", "Model 2 (m=7)", "Model 2 (m=14)", "Model 3"]))

# %% [markdown]
# ### Dynamic and cumulative multipliers

# %%
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for a, model, ylab in [(ax[0], sec26_2_model1, "Dynamic multiplier"),
                       (ax[1], sec26_2_model2, "Cumulative multiplier")]:
    b, se = model.params.iloc[1:20], model.std_errors.iloc[1:20]
    a.plot(range(19), b, color="steelblue", linewidth=2, label="Point estimate")
    a.fill_between(range(19), b - 1.96 * se, b + 1.96 * se, color="lightsteelblue", alpha=0.5,
                   label="95% CI")
    a.axhline(0, color="gray", linestyle="--")
    a.set_xlabel("Lag")
    a.set_ylabel(ylab)
    a.legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Sensitivity checks
#
# Are the monthly indicators of Model 3 jointly zero? A HAC Wald test,
# reported as F = W / 11.

# %%
# Stata: testparm i.month
t = sp.test(sec26_2_model3, " ".join(f"m{m}" for m in range(2, 13)))
sec26_3_month_F = scalars(F=t["statistic"], p=t["pvalue"])
print(f"F = {t['statistic']:.3f}, p = {t['pvalue']:.4f}")

# %% [markdown]
# Model 2 in three subperiods. As in the book's code, each subsample is cut
# with `df.loc['1950-01-01':'1966-12-01']` and so on: the month-end index
# makes these slices stop in November (203 months each), and the lags are
# taken within the subsample, so each regression uses 185 months.

# %%
periods = [("1950-01-01", "1966-12-01", "1950-1966"), ("1967-01-01", "1983-12-01", "1967-1983"),
           ("1984-01-01", "2000-12-01", "1984-2000")]
fig, ax = plt.subplots(figsize=(6, 4))
for k, (a, b, label) in enumerate(periods, start=1):
    sub = df.loc[a:b, ["dprice", "fdd", "dfdd"]].copy()
    for i in range(19):
        sub[f"fdd{i}"] = sub["fdd"].shift(i)
        sub[f"dfdd{i}"] = sub["dfdd"].shift(i)
    # Stata: newey dprice L(0/17).D.fdd L18.fdd if <subperiod>, lag(7)
    res = hac(f"dprice ~ {lags2}", sub, 7)
    globals()[f"sec26_4_period{k}"] = res
    ax.plot(range(19), res.params.iloc[1:20], linewidth=2, label=label)
ax.axhline(0, color="gray", linestyle="--")
ax.set_xlabel("Lag")
ax.set_ylabel("Cumulative dynamic multiplier")
ax.legend()
plt.show()
