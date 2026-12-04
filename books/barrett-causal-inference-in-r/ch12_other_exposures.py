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
# # Chapter 12 — Continuous exposures
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 12
# (a draft chapter), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# Does the posted wait between 8 and 9 AM change the actual wait between 9
# and 10 AM? With a continuous exposure the propensity "score" is a density:
# a linear model of the posted wait on the confounders gives the
# denominator, a normal density at the fitted value with the residual
# standard deviation; the intercept-only model gives the numerator of the
# stabilized weights. Like `broom::augment()`, the standard deviation is the
# mean of the leave-one-out residual standard deviations (`.sigma`).
#
# Original code for this chapter:
# [`12-other-exposures.qmd`](original/chapters/12-other-exposures.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cirfit import scalars, seven_dwarfs
from scipy.stats import norm

warnings.filterwarnings("ignore")
PARITY_NOTES = {}

# %% [markdown]
# ## The data
#
# The 8 AM rows with the 9 AM actual wait joined on, days without an actual
# wait at 9 dropped.

# %%
eight = seven_dwarfs(8).drop(columns="wait_minutes_actual_avg")
nine = seven_dwarfs(9)[["park_date", "wait_minutes_actual_avg"]]
wt = eight.merge(nine, on="park_date", how="left").dropna(subset=["wait_minutes_actual_avg"]).reset_index(drop=True)
print(len(wt), "days")


def loo_sigma(e, X):
    """Mean of the leave-one-out residual standard deviations (broom's .sigma)."""
    e = np.asarray(e, float)
    q, _ = np.linalg.qr(X)
    h = (q ** 2).sum(axis=1)
    n, p = X.shape
    rss = (e ** 2).sum()
    return float(np.sqrt((rss - e ** 2 / (1 - h)) / (n - p - 1)).mean())


# %% [markdown]
# ## Denominator and numerator models
#
# ```stata
# regress wait_minutes_posted_avg park_close park_extra_magic_morning park_temperature_high regular value
# predict double h, hat
# * sigma_i = sqrt((RSS - e_i^2/(1 - h_i))/(n - p - 1)); denominator = normalden(x, xb, mean(sigma_i))
# ```

# %%
rhs = ["park_close", "park_extra_magic_morning", "park_temperature_high", "regular", "value"]
ex12_1 = sp.regress("wait_minutes_posted_avg ~ " + " + ".join(rhs), data=wt)
X = np.column_stack([np.ones(len(wt)), wt[rhs].to_numpy(float)])
fitted = X @ ex12_1.params[["Intercept"] + rhs].to_numpy()
wt["resid"] = wt["wait_minutes_posted_avg"] - fitted
s_den = loo_sigma(wt["resid"], X)
ex12_2 = sp.regress("wait_minutes_posted_avg ~ 1", data=wt)
x = wt["wait_minutes_posted_avg"].to_numpy()
s_num = loo_sigma(x - x.mean(), np.ones((len(wt), 1)))
den = norm.pdf(x, fitted, s_den)
num = norm.pdf(x, x.mean(), s_num)
wt["swts"] = num / den
print(ex12_1.summary())

# %% [markdown]
# ## The stabilized weights
#
# Their summary, and the days whose weight exceeds 10: days whose posted
# wait was far from what the confounders predict.

# %%
s = wt["swts"]
ex12_3 = scalars(sigma_den=s_den, sigma_num=s_num, mean=s.mean(), min=s.min(), max=s.max(), sum=s.sum(),
                 over10=(s > 10).sum())
big = wt[s > 10]
print(big[["park_date", "wait_minutes_posted_avg", "park_close", "park_extra_magic_morning",
           "park_temperature_high", "park_ticket_season", "swts"]])
ex12_4 = scalars(**{f"posted{j}": v for j, v in enumerate(big["wait_minutes_posted_avg"], 1)},
                 **{f"fitted{j}": v for j, v in enumerate(fitted[s.to_numpy() > 10], 1)})
print(ex12_3.params.to_dict())
