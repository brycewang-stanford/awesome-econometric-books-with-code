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
# # Chapter 15 — Cointegration
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 15 (`cointegration.R`), with
# StatsPAI. Stata reference: [`stata/ch15.do`](stata/ch15.do).
#
# | R (urca) | StatsPAI | Stata |
# |---|---|---|
# | `ca.jo(X, K=2)` (`ecdet="none"`, `type="eigen"`) | `sp.johansen(X, lags=1, trend="c", test="maxeig")` | `vecrank X, lags(2) trend(constant) max` |
# | `ca.jo(X, K=8)` | `lags=7` | `lags(8)` |
# | `tseries::po.test(X)` | `sp.phillips_ouliaris(X, variables=, trend="c", test="Zalpha")` | the statistic in Mata |
#
# Each example gives the eigenvalues, the trace statistics and the maximum
# eigenvalue statistics (the ones `ca.jo` prints by default), for
# H0: rank <= r, r = 0, 1, ...
#
# **New in StatsPAI 1.48.0.** The Phillips–Ouliaris test `po.test`
# (`sp.phillips_ouliaris(test="Zalpha")`, at the end). Stata has no
# command for it; the do-file computes `tseries`' statistic from
# `regress` and a Bartlett long-run variance in Mata.
#
# **Not covered.** The simulated cointegrated pair (R's random numbers),
# plots.
#
# Original code for this chapter:
# [`cointegration.R`](original/cointegration.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import scalars

warnings.filterwarnings("ignore")


def johansen(X, K=2):
    tr = sp.johansen(X, lags=K - 1, trend="c", test="trace")
    mx = sp.johansen(X, lags=K - 1, trend="c", test="maxeig")
    k = X.shape[1]
    out = {f"eig{i + 1}": tr.eigenvalues[i] for i in range(k)}
    out.update({f"trace{r}": tr.test_stats[r] for r in range(k)})
    out.update({f"max{r}": mx.test_stats[r] for r in range(k)})
    return scalars(**out)


# %% [markdown]
# ## Treasury yields: 3 months to 3 years

# %%
ty = frame("treasury_yields")[["v3mo", "v6mo", "v1yr", "v2yr", "v3yr"]].dropna()
ex15_1_yields = johansen(ty)
ex15_1_yields

# %% [markdown]
# ## Ten midcap stocks (prices rebuilt from the log returns), zero-coupon yields, Coca-Cola and Pepsi

# %%
mid = frame("midcapD").iloc[:, 1:11]
ex15_2_midcap = johansen(np.exp(mid.cumsum()))
ex15_3_zero = johansen(frame("mk.zero2").iloc[:, 1:11])
ex15_4_cokepepsi = johansen(frame("CokePepsi"))
ex15_2_midcap, ex15_3_zero, ex15_4_cokepepsi

# %% [markdown]
# ## Ten stocks of Stock_FX_Bond, with K = 2 and K = 8

# %%
sfb = frame("Stock_FX_Bond")
adj = sfb[[c for c in sfb.columns[2:21:2]]]
print(list(adj.columns))
ex15_5_stocks = johansen(adj)
ex15_5_stocks_k8 = johansen(adj, K=8)
ex15_5_stocks, ex15_5_stocks_k8

# %% [markdown]
# ## Example 15.1: the Phillips–Ouliaris test of the yields
#
# ```r
# res = residuals(lm(dat[,3]~dat[,1]+dat[,2]+dat[,4]+dat[,5]))
# po.test(dat[,c(3,1,2,4,5)])
# ```
#
# The 1-year yield on the other four, with a constant: R gives
# Phillips-Ouliaris demeaned = −323.55, truncation lag 47, p-value below
# 0.01 (the smallest in its table), so no cointegration is rejected.
# StatsPAI does not give Zalpha a p-value (no critical values).

# %%
po = sp.phillips_ouliaris(ty, variables=["v1yr", "v3mo", "v6mo", "v2yr", "v3yr"], trend="c", test="Zalpha")
print(po.summary())
b_po = dict(zip(["b_cons", "b_v3mo", "b_v6mo", "b_v2yr", "b_v3yr"], po.coefficients))
ex15_1_po = scalars(Zalpha=po.statistic, lags=po.lags, n_series=po.n_obs, **b_po)
ex15_1_po
