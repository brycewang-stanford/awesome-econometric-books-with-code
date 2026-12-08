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
# # Chapter 12 — Machine learning
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 12.
# This chapter has no Stata reference: Stata's `bayes:` prefix has no
# Bayesian LASSO, spike-and-slab, BART or Gaussian-process regression
# (`bayesselect` is not part of Stata 18 here), so nothing is compared and
# the chapter contributes no rows to the parity report. The book's
# simulated designs are redrawn with NumPy and fitted with StatsPAI.
#
# | R (book) | StatsPAI |
# |---|---|
# | `bayesreg::bayesreg(prior = "lasso")` | `sp.bayes_shrink(prior="lasso")` |
# | `BoomSpikeSlab::lm.spike` (SSVS) | `sp.bayes_shrink(prior="ssvs")` |
# | `BART::wbart` | `sp.mcmc.bart` |
# | `DiceKriging::km` (Gaussian process) | `sp.mcmc.gp_regress` |
# | consensus Monte Carlo, SGLD (§12.5) | no StatsPAI function |
#
# Original code for this chapter: [`sec12_2.R`](original/chapters/sec12_2.R),
# [`sec12_3.R`](original/chapters/sec12_3.R), [`sec12_4.R`](original/chapters/sec12_4.R),
# [`sec12_5.R`](original/chapters/sec12_5.R) ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

warnings.filterwarnings("ignore")
SEED = 10101
rng = np.random.default_rng(SEED)

# %% [markdown]
# ## 12.2 — Bayesian LASSO and stochastic search variable selection
#
# n = 500, 100 standard normal regressors, the first ten with coefficients
# drawn from U(−3, 3), σ = 1.

# %%
n, p, s = 500, 100, 10
X = rng.normal(size=(n, p))
beta = np.concatenate([rng.uniform(-3, 3, s), np.zeros(p - s)])
d122 = pd.DataFrame(X, columns=[f"x{j}" for j in range(1, p + 1)])
d122["y"] = X @ beta + rng.normal(size=n)
f122 = "y ~ " + " + ".join(f"x{j}" for j in range(1, p + 1))
lasso = sp.bayes_shrink(f122, data=d122, prior="lasso", draws=2000, burnin=500, seed=SEED)
ssvs = sp.bayes_shrink(f122, data=d122, prior="ssvs", draws=2000, burnin=500, seed=SEED)
cmp = pd.DataFrame({"true": beta[:12], "lasso": lasso.params.iloc[1:13].to_numpy(),
                    "ssvs": ssvs.params.iloc[1:13].to_numpy()}, index=[f"x{j}" for j in range(1, 13)])
print(cmp.round(3))

# %% [markdown]
# ## 12.3 — Bayesian additive regression trees
#
# Friedman's function: N = 500, ten U(0, 1) regressors,
# f(x) = 10 sin(π x₁ x₂) + 20 (x₃ − 0.5)² + 10 x₄ + 5 x₅, σ² = 1; 80% training sample.

# %%
N, K = 500, 10
Xb = rng.random((N, K))
fx = 10 * np.sin(np.pi * Xb[:, 0] * Xb[:, 1]) + 20 * (Xb[:, 2] - 0.5) ** 2 + 10 * Xb[:, 3] + 5 * Xb[:, 4]
d123 = pd.DataFrame(Xb, columns=[f"x{j}" for j in range(1, K + 1)])
d123["y"] = fx + rng.normal(size=N)
ntr = int(0.8 * N)
bart = sp.mcmc.bart("y ~ " + " + ".join(f"x{j}" for j in range(1, K + 1)), data=d123.iloc[:ntr], n_trees=200,
                    draws=500, burnin=250, seed=SEED)
pred = bart.predict(d123.iloc[ntr:])["mean"].to_numpy()
print("BART test RMSE vs the true mean function:", np.sqrt(np.mean((pred - fx[ntr:]) ** 2)).round(3))

# %% [markdown]
# ## 12.4 — Gaussian-process regression
#
# A one-dimensional example: y = sin(2πx) + noise, 100 points.

# %%
xg = np.sort(rng.random(100))
d124 = pd.DataFrame({"x": xg, "y": np.sin(2 * np.pi * xg) + rng.normal(0, 0.2, 100)})
gp = sp.mcmc.gp_regress("y ~ x", data=d124, seed=SEED)
print(gp.summary() if hasattr(gp, "summary") else gp)
