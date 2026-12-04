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
# | `summarize ret`; `invnormal()` | `scipy.stats.norm.ppf` |
# | percentiles of `ret` | `Series.quantile` (linear interpolation) |
# | `mlexp` with the GPD log density | `scipy.optimize.minimize` |
#
# StatsPAI has no value-at-risk or extreme-value functions; the numbers
# are computed with NumPy and SciPy, as in the guide.
#
# Original code for this chapter:
# [`VaR_calculation.py`](original/src/chapter-25-VaR-calculation/VaR_calculation.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm

import bf_data
from bffit import scalars

# %%
sp500 = bf_data.read_excel("sp500.xlsx", index_col=0)["sp500"]
ret = np.log(sp500 / sp500.shift(1)).dropna()
mean, sd = ret.mean(), ret.std(ddof=0)
sec25_1_normal = scalars(mean=mean, sd=sd, **{f"var{int(c * 100)}": norm.ppf(1 - c, mean, sd)
                                              for c in (0.90, 0.95, 0.99)})
sec25_2_historical = scalars(**{f"var{int(c * 100)}": ret.quantile(1 - c) for c in (0.90, 0.95, 0.99)})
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
# ## A generalised Pareto distribution by maximum likelihood
#
# The losses beyond the threshold, y = −0.025 − r, with density
# (1/σ)(1 + ξy/σ)^(−1−1/ξ). The guide minimises the negative log
# likelihood by Nelder–Mead from (ξ, σ) = (0.2, 1) with SciPy's default
# tolerances; here the tolerances are tightened so that the search stops
# at the maximum.

# %%
y = (threshold - tail).to_numpy()


def nll(par):
    shape, scale = par
    if scale <= 0 or np.any(1 + shape * y / scale <= 0):
        return np.inf
    return -np.sum(-np.log(scale) - (1 + 1 / shape) * np.log1p(shape * y / scale))


res = minimize(nll, x0=(0.2, 1.0), method="Nelder-Mead",
               options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 50_000, "maxfev": 100_000})
shape, scale = res.x
var_mle = threshold + scale / shape * ((N / n_u * alpha) ** shape - 1)
sec25_4_gpd = scalars(shape=shape, scale=scale, ll=-res.fun, var=var_mle)
print(res.x, var_mle)
