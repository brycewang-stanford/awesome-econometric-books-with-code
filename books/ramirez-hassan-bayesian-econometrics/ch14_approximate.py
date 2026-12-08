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
# # Chapter 14 — Approximate Bayesian methods
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 14 (data
# at commit `349106c` of the BSTApp repository). No Stata reference: Stata
# has no approximate Bayesian computation, INLA or variational Bayes, so
# nothing here is compared.
#
# | R (book) | StatsPAI |
# |---|---|
# | `EasyABC::ABC_rejection` | `sp.mcmc.abc(method="rejection")` |
# | Bayesian synthetic likelihood (`BSL`) | `sp.mcmc.abc(method="synthetic")` |
# | `INLA` spatial model, variational Bayes (§14.2) | no StatsPAI function |
#
# Original code for this chapter: [`sec14_1.R`](original/chapters/sec14_1.R),
# [`sec14_2.R`](original/chapters/sec14_2.R) ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp
from scipy import stats

from bst_data import read

warnings.filterwarnings("ignore")
SEED = 10101

# %% [markdown]
# ## 14.1 — ABC for a g-and-k model of USD/EUR returns
#
# The book models the returns with an MA(1) g-and-k distribution
# (parameters θ, a, b, g, k) and matches 12 summary statistics (octiles,
# robust skewness and kurtosis measures, two autocorrelations). Uniform
# priors as in the book. Rejection ABC keeps the closest 0.67% of 30,000
# prior draws (the book: 150,000).

# %%
usd = read("ExchangeRate")["USDEUR"].to_numpy()
n = len(usd)


def summaries(y):
    q = np.quantile(y, [0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875], axis=-1)
    e1 = q[5] - q[1]
    e2 = (q[5] + q[1] - 2 * q[3]) / e1
    e3 = (q[6] - q[4] + q[2] - q[0]) / e1
    yc = y - y.mean(-1, keepdims=True)
    den = (yc**2).sum(-1)
    ac1 = (yc[..., 1:] * yc[..., :-1]).sum(-1) / den
    ac2 = (yc[..., 2:] * yc[..., :-2]).sum(-1) / den
    return np.column_stack([*q, e1, e2, e3, ac1, ac2]) if np.ndim(y) > 1 else np.array([*q, e1, e2, e3, ac1, ac2])


def simulate(theta, rng):
    th, a, b, g, k = (theta[:, j:j + 1] for j in range(5))
    e = rng.normal(size=(theta.shape[0], n + 1))
    z = (e[:, 1:] + th * e[:, :-1]) / np.sqrt(1 + th**2)
    x = a + b * (1 + 0.8 * (1 - np.exp(-g * z)) / (1 + np.exp(-g * z))) * (1 + z**2) ** k * z
    return summaries(x)


prior = [stats.uniform(-1, 2), stats.uniform(0, 5), stats.uniform(0, 5), stats.uniform(-5, 10), stats.uniform(-0.5, 5.5)]
abc = sp.mcmc.abc(simulate, summaries(usd), prior, method="rejection", n_sim=30_000, quantile=0.0067,
                  vectorized=True, names=["theta", "a", "b", "g", "k"], seed=SEED)
print(abc.summary())
