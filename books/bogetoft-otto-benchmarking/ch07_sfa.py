# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
# ---

# %% [markdown]
# # Chapters 7–8 — Stochastic frontier analysis
#
# Bogetoft and Otto, *Benchmarking with DEA, SFA, and R* (Springer, 2011),
# Chapters 7 and 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI);
# Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# The book's code is the authors' R package Benchmarking. Its help pages
# hold the worked examples; the `sfa` page cites Chapters 7 and 8 and Eq.
# (7.21), p. 219, for the efficiencies.
#
# | Benchmarking (R) | StatsPAI | Stata |
# |---|---|---|
# | `sfa(x, y)` (normal–half-normal, production) | `sp.frontier(d, "y", [...], dist="half-normal")` | `frontier y x..., distribution(hnormal)` |
# | `sfa(x, y, TRANSPOSE...)`, cost frontier | `sp.frontier(..., cost=True)` | `frontier ..., cost` |
# | `te.sfa(o)`, `eff(o)`: E[exp(−u) \| ε] (Battese–Coelli, Eq. 7.21) | `res.efficiency("bc")` | `predict te, te` |
# | `teJ.sfa(o)`: exp(−E[u \| ε]) (Jondrow et al.) | `res.efficiency("jlms")` | `predict u, u` → `exp(-u)` |
# | `teMode.sfa(o)`: exp(−M[u \| ε]) (conditional mode) | none: NumPy formula on StatsPAI's estimates (`bofit.mode_efficiency`) | `predict m, m` → `exp(-m)` |
# | `sigma2.sfa(o)`, `lambda.sfa(o)` | from `ln_sigma_u`, `ln_sigma_v` | `e(sigma_u)`, `e(sigma_v)` |
#
# **How these numbers compare with the book's.** The help page simulates its
# data with R's `rnorm`, whose draws cannot be reproduced in Python. The data
# are drawn once with NumPy (seed 20110101, `dea_data.sfa_sim()`; the OLS
# residuals of this draw are negatively skewed, as the half-normal model
# needs) and Stata reads the same numbers, so StatsPAI and Stata are compared
# exactly but neither reproduces the help page's printed output. As in the
# help page, the one-sided term max(0, N(0, 1)) is a half-normal with a
# point mass at 0, not exactly the model fitted. Benchmarking maximises over
# (β, λ) with `ucminf` and a numerical Hessian; StatsPAI estimates ln σ_u and
# ln σ_v, Stata ln σ_u² and ln σ_v², both with the observed information
# matrix (OIM). The comparison doubles StatsPAI's ln σ (and its standard
# error) to Stata's ln σ².
#
# **Not covered.**
# - **Data envelopment analysis (DEA), most of the book (Chapters 2–6, 9–11):**
#   StatsPAI has no DEA function (radial efficiency under CRS/VRS/DRS/IRS/FDH,
#   slacks, peers and λ, super-efficiency, dual and weight-restricted DEA,
#   directional distance, MEA, the additive model, cost efficiency, the
#   Simar–Wilson bootstrap, merger analysis, the DEA Malmquist index). See the
#   README for the list of help-page examples.
# - **StoNED** (`stoned`, Chapter 8): no StatsPAI function, no Stata command.
# - `sfa.cost` has no example in the help pages; §7.3 below fits a cost
#   frontier to `pigdata` instead, labelled as not from the original code.
# - The help page's `summary(sfa(x, y))` optimiser output and the plots.
#
# Original code for this chapter: [`sfa.Rd`](original/man/sfa.Rd#L242-L270),
# [`eff.Rd`](original/man/eff.Rd), [`milkProd.Rd`](original/man/milkProd.Rd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bofit import frontier_fit, frontier_sigma, mode_efficiency, vector
from dea_data import read, sfa_sim

# %% [markdown]
# ## 7.1 — Normal–half-normal frontier, linear in x1 and x2 (`sfa.Rd`)
#
# Stata: `frontier y x1 x2, distribution(hnormal)`. As in the help page the
# frontier is linear in the levels of x1 and x2, not in logs.

# %%
sim = sfa_sim()
m7_1 = sp.frontier(sim, "y", ["x1", "x2"], dist="half-normal", vce="oim")
print(m7_1.summary())
ex7_1 = frontier_fit(m7_1)
ex7_1

# %% [markdown]
# ### σ², λ and the test of σ_u = 0 (`sigma2.sfa`, `lambda.sfa`)
#
# Stata: `e(sigma_u)`, `e(sigma_v)`, `e(ll)`, `e(chi2_c)`.

# %%
ex7_1_sigma = frontier_sigma(m7_1)
ex7_1_sigma

# %% [markdown]
# ### Efficiency of each unit
#
# Three definitions (`sfa.Rd`, note): Battese–Coelli E[exp(−u) | ε]
# (`te.sfa`, `eff(o)`, the book's Eq. 7.21; Stata `predict, te`),
# exp(−E[u | ε]) (`teJ.sfa`; Stata `predict, u`) and exp(−M[u | ε]), the
# conditional mode (`teMode.sfa`; Stata `predict, m`). StatsPAI has the
# first two; the mode is computed with NumPy from StatsPAI's estimates.

# %%
ex7_1_te = vector(m7_1.efficiency("bc"))
ex7_1_teJ = vector(m7_1.efficiency("jlms"))
ex7_1_teMode = vector(mode_efficiency(m7_1, sim, "y", ["x1", "x2"]))
pd.DataFrame({"te": ex7_1_te.params.to_numpy(), "teMode": ex7_1_teMode.params.to_numpy(),
              "teJ": ex7_1_teJ.params.to_numpy()}).head(10)

# %% [markdown]
# ## 7.2 — Danish milk producers (`milkProd`)
#
# The `milkProd` help page builds `y = milk` and `x = (energy, vet, cows)`;
# the log Cobb–Douglas frontier fitted here is this port's choice of model.
# Stata: `frontier lmilk lenergy lvet lcows, distribution(hnormal)`.

# %%
milk = read("milkProd")
for v in ["milk", "energy", "vet", "cows"]:
    milk["l" + v] = np.log(milk[v])
m7_2 = sp.frontier(milk, "lmilk", ["lenergy", "lvet", "lcows"], dist="half-normal", vce="oim")
print(m7_2.summary())
ex7_2_milk = frontier_fit(m7_2)
ex7_2_milk_sigma = frontier_sigma(m7_2)
ex7_2_milk_te = vector(m7_2.efficiency("bc"))
ex7_2_milk_sigma

# %% [markdown]
# ## 7.3 — Cost frontier of the pig producers (`pigdata`; not in the help pages)
#
# Benchmarking's `sfa` also fits cost frontiers, but no help page has an
# example. A log Cobb–Douglas cost function of the two outputs and the six
# input prices, homogeneous of degree one in prices (cost and prices divided
# by w6), on `pigdata`. Stata:
# `frontier lc ly2 ly4 lw1 lw2 lw3 lw4 lw5, cost distribution(hnormal)`.
# The efficiencies are E[exp(−u) | ε], Stata's `predict, te` after a cost
# frontier.

# %%
pig = read("pigdata")
pig["lc"] = np.log(pig["cost"] / pig["w6"])
pig["ly2"] = np.log(pig["y2"])
pig["ly4"] = np.log(pig["y4"])
for j in range(1, 6):
    pig[f"lw{j}"] = np.log(pig[f"w{j}"] / pig["w6"])
xs = ["ly2", "ly4", "lw1", "lw2", "lw3", "lw4", "lw5"]
m7_3 = sp.frontier(pig, "lc", xs, dist="half-normal", cost=True, vce="oim")
print(m7_3.summary())
ex7_3_pigcost = frontier_fit(m7_3)
ex7_3_pigcost_sigma = frontier_sigma(m7_3)
ex7_3_pigcost_te = vector(m7_3.efficiency("bc"))
ex7_3_pigcost_sigma

# %% [markdown]
# ## Notes for the parity report

# %%
PARITY_NOTES = {
    "ex7_2_milk": (
        "StatsPAI difference: estimates and log likelihood match (67.8255656); the "
        "standard errors of the frontier coefficients are up to 1.1% larger than Stata's "
        "(lenergy .035916 vs .035522). sp.frontier's Richardson Hessian uses a fixed step "
        "of 1e-3, too large for this likelihood: a central-difference Hessian with step "
        "1e-4 at StatsPAI's own estimates gives Stata's standard errors (.035521)"
    ),
    "ex7_1_teMode": (
        "computed with NumPy from StatsPAI's estimates (bofit.mode_efficiency): "
        "sp.frontier has no conditional-mode efficiency"
    ),
    "ex7_3_pigcost_te": (
        "Stata's predict, te after a cost frontier is E[exp(u)|e] >= 1; StatsPAI's "
        "efficiency('bc') is E[exp(-u)|e] <= 1. The do-file computes E[exp(-u)|e] from "
        "Stata's estimates with the Battese-Coelli formula"
    ),
}
