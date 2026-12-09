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
# # Chapter 5 — Models for nonstationary time series
#
# Cryer and Chan (2nd ed.), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R (TSA) | Stata | StatsPAI |
# |---|---|---|
# | `BoxCox.ar(y)` | a loop of `arima y, ar(1/p)` fits over the grid of $\lambda$ (`stata/pboxcox.ado`) | `sp.boxcox_ar(y)` |
#
# **Box–Cox profile likelihood.** For each $\lambda = -2, -1.9, \dots, 2$
# TSA's `BoxCox.ar` transforms the series, fits autoregressions of order
# 0 to $P$ by exact maximum likelihood with a mean, keeps the one with the
# smallest AIC, and records $-\tfrac{n}{2}\log\hat\sigma^2 + (\lambda - 1)
# \sum \log y_t$. $P$ is the AIC order of the log series (at most 12). The
# series is first divided by $\max|y| + 1$, which shifts the curve but
# changes neither its maximum nor the interval. Stata has no such command:
# the do-file runs the same steps with `arima`. The whole curve is compared,
# with the maximising $\lambda$ and the 95% likelihood-ratio interval (both
# grid points).
#
# Not covered: the plots of Exhibits 5.1–5.10.
#
# Original code for this chapter: [`chap5.R`](original/chap5.R)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from tsa_data import series
from tsafit import boxcox_fit

# %% [markdown]
# ## Exhibit 5.11 — Box–Cox power transformation of the electricity series
#
# ```r
# BoxCox.ar(electricity)
# ```

# %%
bc = sp.boxcox_ar(series("electricity"))
ex5_11_boxcox = boxcox_fit(bc)
print("MLE of lambda:", bc.mle, " 95% interval:", bc.ci, " AR order searched up to", bc.order_max)
