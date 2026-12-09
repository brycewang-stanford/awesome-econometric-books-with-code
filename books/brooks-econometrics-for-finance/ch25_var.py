# %% [markdown]
# # Chapter 25 — Value at risk
#
# *Python Guide*, Chapter 25: the value at risk of a position in the S&P
# 500 from the normal distribution, from the historical distribution of
# daily log returns, and from extreme value theory (the Hill estimator and
# a generalised Pareto distribution fitted by maximum likelihood to the
# losses beyond a threshold). Stata reference: [`stata/ch25.do`](stata/ch25.do).
#
# | Stata | Python |
# |---|---|
# | `summarize ret`; `invnormal()` | `sp.value_at_risk(ret, alpha, method="normal", ddof=0)` |
# | percentiles of `ret` (linear interpolation) | `sp.value_at_risk(ret, alpha, method="historical")` (R type 7, pandas' rule) |
# | the guide's Hill estimator, written out | NumPy (no StatsPAI counterpart) |
# | Hill (1975), written out | `sp.hill(ret, k, tail="lower")` |
# | `mlexp` with the GPD log density | `sp.gpd_fit(-ret, threshold=0.025)` |
#
# The guide's "Hill estimator" takes the worst return as the reference
# order statistic; it is not Hill's (1975) estimator, and StatsPAI has no
# option for it, so it is written out in NumPy as in the guide. Hill's own
# estimator is added after it with `sp.hill`. The guide's VaR formula after
# the GPD fit is also its own, and is computed from StatsPAI's estimates.
#
# Original code for this chapter:
# [`VaR_calculation.py`](original/src/chapter-25-VaR-calculation/VaR_calculation.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np

import statspai as sp

import bf_data
from bffit import scalars

# %%
sp500 = bf_data.read_excel("sp500.xlsx", index_col=0)["sp500"]
ret = np.log(sp500 / sp500.shift(1)).dropna()
normal = {c: sp.value_at_risk(ret, alpha=round(1 - c, 2), method="normal", ddof=0) for c in (0.90, 0.95, 0.99)}
sec25_1_normal = scalars(mean=normal[0.90]["mean"], sd=normal[0.90]["sd"],
                         **{f"var{int(c * 100)}": normal[c]["var"] for c in (0.90, 0.95, 0.99)})
sec25_2_historical = scalars(**{f"var{int(c * 100)}": sp.value_at_risk(ret, alpha=round(1 - c, 2),
                                                                      method="historical")["var"]
                                for c in (0.90, 0.95, 0.99)})
print(sec25_1_normal.params, sec25_2_historical.params)

# %% [markdown]
# ## The Hill estimator
#
# The guide's version: the n returns at or below −2.5%, sorted from the
# worst, with the worst one as the reference, ξ = Σ (ln(−r₍1₎) − ln(−r₍i₎)) / (n − 1),
# and VaR₍i₎ = r₍i₎ (N/n · α)^(−ξ) at α = 1%.

# %%
threshold, alpha = -0.025, 0.01
tail = ret[ret <= threshold].sort_values()
n_u, N = len(tail), len(ret)
xi = (np.log(-tail.iloc[0]) - np.log(-tail)).sum() / (n_u - 1)
var_hill = (tail * (N / n_u * alpha) ** (-xi)).iloc[1:]
sec25_3_hill = scalars(n=n_u, xi=xi, first=var_hill.iloc[0], median=var_hill.median(), last=var_hill.iloc[-1])
print(sec25_3_hill.params)
plt.scatter(range(1, len(var_hill) + 1), var_hill, s=5)
plt.ylabel("VaR")
plt.show()

# %% [markdown]
# Hill's (1975) estimator on the same 197 losses beyond 2.5%: k = 196,
# with the smallest of them, X(197), as the reference,
# ξ = mean(ln X(1..196)) − ln X(197), and its standard error ξ/√k.

# %%
hill = sp.hill(ret, k=n_u - 1, tail="lower")
print(hill.table)
sec25_3_hill_std = scalars(xi=hill["xi"], se=hill["se"], threshold=hill["threshold"])

# %% [markdown]
# ## A generalised Pareto distribution by maximum likelihood
#
# The losses beyond the threshold, y = −0.025 − r, with density
# (1/σ)(1 + ξy/σ)^(−1−1/ξ). The guide minimises the negative log
# likelihood by Nelder–Mead from (ξ, σ) = (0.2, 1) with SciPy's default
# tolerances, which stop before the maximum; `sp.gpd_fit` maximises it
# fully. The VaR line is the guide's formula, from these estimates.

# %%
gpd = sp.gpd_fit(-ret, threshold=-threshold)
print(gpd.summary())
shape, scale = gpd["xi"], gpd["beta"]
var_mle = threshold + scale / shape * ((N / n_u * alpha) ** shape - 1)
sec25_4_gpd = scalars(shape=shape, scale=scale, ll=gpd["loglik"], var=var_mle)
sec25_4_gpd_se = scalars(shape=gpd["se"]["xi"], scale=gpd["se"]["beta"])
print(sec25_4_gpd.params, sec25_4_gpd_se.params)
