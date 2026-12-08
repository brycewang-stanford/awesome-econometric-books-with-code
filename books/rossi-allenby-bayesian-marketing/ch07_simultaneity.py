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
# # Chapter 7 — Simultaneity: Bayesian instrumental variables (`rivGibbs`)
#
# Rossi, Allenby & McCulloch, *Bayesian Statistics and Marketing*, the
# Bayesian IV model of bayesm's `rivGibbs` on the `tuna` data (Chapter 7 of
# the 1st edition; `rivGibbs` itself is discussed in Chapter 5; the data and
# code are bayesm 3.1-7, the release for the 2nd edition, 2024), re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch07.do`](stata/ch07.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | bayesm (R) | StatsPAI | Stata |
# |---|---|---|
# | `apply(tuna[,2:5], 2, quantile)` | `numpy.quantile` (type 7) | type-7 quantiles in Mata |
# | — (classical anchor) | `sp.ivreg`, `sp.regress` | `ivregress 2sls`, `regress` |
# | `rivGibbs(Data=list(z, w, x, y))` | `sp.bayes_ivreg("y ~ b1 + b2 + b3 + (lprice ~ lwhprice)")` | `bayesmh` with a bivariate normal likelihood and an inverse-Wishart prior |
#
# **The model.** x = z'δ + e₁, y = βx + w'γ + e₂, (e₁, e₂) ~ N(0, Σ). The
# Jacobian of (e₁, e₂) → (x, y) is 1, so the likelihood is the bivariate
# normal density of the two residuals: `bayesmh` with
# `likelihood(mvnormal({Sigma,m}))` and the endogenous price as a regressor
# of the structural equation is exactly this model.
#
# **The prior** (bayesm's defaults, as `rivGibbs.Rd` documents them):
# δ ~ N(0, 100 I), (β, γ) ~ N(0, 100 I), Σ ~ IW(ν = 5, V = 5 I). StatsPAI
# takes `prior_var=100`, `first_stage_prior_var=100`,
# `sigma_prior=(5, 5.0)`; Stata takes `normal(0, 100)` and
# `iwishart(2, 5, 5*I(2))`. Both samplers are compared within Monte Carlo
# error (🎲).
#
# **Choices.**
# - `tuna.Rd` runs `rivGibbs` with `R` unset (the example sits in `if(0)`):
#   we use 20 000 draws after a burn-in (bayesm would keep all R draws).
# - The simulated example of `rivGibbs.Rd` is redrawn with NumPy (R's
#   `set.seed(66)` cannot be reproduced); Stata reads the same draws.
#
# Original code for this chapter:
# [`tuna.Rd`](original/man/tuna.Rd#L40-L88),
# [`rivGibbs.Rd`](original/man/rivGibbs.Rd#L74-L111)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bsm_data import read
from bsmfit import mc, q7, simfile

tuna = read("tuna")
print(tuna.shape)

# %% [markdown]
# ## Quantiles of sales (tuna.Rd:41-44)

# %%
ex7_1_q = q7(tuna, ["MOVE1", "MOVE2", "MOVE3", "MOVE4"])
print(ex7_1_q.params.to_frame("quantile"))

# %% [markdown]
# ## The data for `rivGibbs` (tuna.Rd:51-76)
#
# Shares are sales over mean store traffic; the outside share is one minus
# the shares of all seven brands; y is the log odds against the outside
# good. Brands 1–4 are stacked (4 × 338 rows), with an intercept and three
# brand dummies (w), the log price (x) and the log wholesale price as the
# instrument.

# %%
share = tuna[[f"MOVE{j}" for j in range(1, 8)]].astype(float) / tuna["FULLCUST"].astype(float).mean()
shareout = 1.0 - share.sum(axis=1)
rows = []
for j in range(1, 5):
    rows.append(pd.DataFrame({
        "y": np.log(share[f"MOVE{j}"] / shareout),
        "lprice": tuna[f"LPRICE{j}"].astype(float),
        "lwhprice": tuna[f"LWHPRIC{j}"].astype(float),
        "b1": float(j == 1), "b2": float(j == 2), "b3": float(j == 3),
    }))
s = pd.concat(rows, ignore_index=True)
s.to_csv(simfile("tuna_stack"), index=False, float_format="%.17g")
print(s.describe().T[["mean", "std", "min", "max"]])

# %% [markdown]
# ## Classical anchors: OLS and 2SLS
#
# Not in the book; they show what the instrument does before the Bayesian
# fit. OLS treats the price as exogenous.

# %%
ex7_2_ols = sp.regress("y ~ lprice + b1 + b2 + b3", data=s)
ex7_2 = sp.ivreg("y ~ b1 + b2 + b3 + (lprice ~ lwhprice)", data=s)
print(ex7_2_ols.summary())
print(ex7_2.summary())

# %% [markdown]
# ## `rivGibbs` on the tuna data (tuna.Rd:78-82)

# %%
PRIOR = dict(prior_var=100.0, first_stage_prior_var=100.0, sigma_prior=(5, 5.0))
fit_tuna = sp.bayes_ivreg("y ~ b1 + b2 + b3 + (lprice ~ lwhprice)", data=s,
                          draws=20000, burnin=2000, seed=66, **PRIOR)
print(fit_tuna.summary())

# %%
NAMES = {"lprice": "lprice", "b1": "b1", "b2": "b2", "b3": "b3", "Intercept": "_cons",
         "sigma2_y": "sigma2_y", "sigma2_d": "sigma2_d", "rho": "corr",
         "fs:lwhprice": "lprice:lwhprice", "fs:b1": "lprice:b1", "fs:b2": "lprice:b2",
         "fs:b3": "lprice:b3", "fs:Intercept": "lprice:_cons"}
ex7_3, _mcse3 = mc(fit_tuna, NAMES)
print(ex7_3.params.to_frame("posterior mean"))

# %% [markdown]
# ## The simulated example of `rivGibbs.Rd` (lines 74-111)
#
# n = 200, z = (1, U), w = 1, Σ = [[1, .8], [.8, 1]], δ = (1, 4), β = 0.5,
# γ = 1: a strong instrument and a strongly endogenous regressor.

# %%
rng = np.random.default_rng(66)
n = 200
Sigma = np.array([[1.0, 0.8], [0.8, 1.0]])
u = rng.uniform(size=n)
eps = rng.standard_normal((n, 2)) @ np.linalg.cholesky(Sigma).T
x = 1.0 + 4.0 * u + eps[:, 0]
y = 0.5 * x + 1.0 + eps[:, 1]
sim = pd.DataFrame({"y": y, "x": x, "z": u})
sim.to_csv(simfile("sim_ch07"), index=False, float_format="%.17g")

fit_sim = sp.bayes_ivreg("y ~ (x ~ z)", data=sim, draws=20000, burnin=2000, seed=66, **PRIOR)
print(fit_sim.summary())
ex7_4, _mcse4 = mc(fit_sim, {"x": "x", "Intercept": "_cons", "sigma2_y": "sigma2_y",
                             "sigma2_d": "sigma2_d", "rho": "corr", "fs:z": "x:z",
                             "fs:Intercept": "x:_cons"})

# %%
PARITY_MCMC = {"ex7_3": _mcse3, "ex7_4": _mcse4}
PARITY_NOTES = {
    "ex7_3": "rivGibbs prior (bayesm defaults as documented): both samplers, 20 000 draws each; "
             "corr is the error correlation, a function of Σ",
    "ex7_4": "simulated data drawn with NumPy and shared with Stata",
}
