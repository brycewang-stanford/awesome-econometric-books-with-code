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
# # Chapter 9 — Stochastic shift interventions (tmle3shift)
#
# van der Laan et al., *Targeted Learning in R* (tlverse handbook),
# Chapter 9, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch09.do`](stata/ch09.do) and
# [`stata/lmtp1.ado`](stata/lmtp1.ado).
#
# | R (tmle3shift) | StatsPAI | Stata |
# |---|---|---|
# | `tmle_shift(shift_val = 0.5, shift_fxn = shift_additive)` | `sp.lmtp(d, "Y", ["A"], shift=lambda a: a + 0.5, baseline=["W1", "W2"])` | `lmtp1` (book-local, hand-coded) |
# | `Lrnr_haldensify` (conditional density of A) | density ratio by classification, logistic regression | `logit` on the stacked data |
# | `tmle_vimshift_delta`, `tmle_vimshift_msm` | `sp.lmtp` over a grid of shifts; MSM slope by least squares (NumPy) | `lmtp1` per shift, `regress` |
#
# **How the numbers compare with the book's.** The book simulates its data
# with R's random numbers (n = 400); here the same design is drawn with
# NumPy (`tlfit.shift_sim`, seed 34729), so the estimates differ from the
# printed ones by sampling noise. As the handbook's code is written,
# `rnorm(n, mean = tx_mult * W)` and `plogis(A + W)` use only the first
# column of the n × 2 matrix `W`: A ~ N(2·W1, 1), Y ~ Bernoulli(logit⁻¹(A +
# W1)), and W2 is noise. The same is done here.
#
# **Estimator.** `sp.lmtp` is a TMLE of the book's parameter, E[Y(A + δ)],
# but with lmtp's nuisance estimates (Díaz et al.), not tmle3shift's: the
# density ratio g(a − δ ∣ w) / g(a ∣ w) comes from a logistic regression
# that separates the observed rows from the shifted ones (trimmed at its
# 0.999 quantile), Q̄ from a logistic regression of Y on (W1, W2, A), no
# cross-fitting. Stata has no shift TMLE, so the same steps are coded in
# `lmtp1.ado`: the classifier on the 2n stacked rows, the trimmed ratios,
# Q̄ bounded to [1e-5, 1 − 1e-5], the weighted intercept-only logistic
# fluctuation with offset logit Q̄, ψ = mean Q̄*(A + δ, W) and SE =
# sd(EIF)/√n. With the book's HAL density estimator the numbers would
# differ; that estimator is not in StatsPAI.
#
# **Not covered.** HAL conditional-density estimation (`haldensify`), the
# inverse-variance weighted MSM of `tmle_vimshift_msm` (its slope is fitted
# here by ordinary least squares), the WASH Benefits shift of `momage`
# (`eval = FALSE` in the book), plots.
#
# Original code for this chapter:
# [`09-tmle3shift.R`](original/R_code/09-tmle3shift.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from tlfit import Fit, scalars, shift_sim

sim = shift_sim()
sim.describe()

# %% [markdown]
# ## Example 9.1 — E[Y(A + 0.5)]
# Stata: `lmtp1 Y A W1 W2, delta(0.5)`.

# %%
fit = sp.lmtp(sim, "Y", ["A"], shift=lambda a: a + 0.5, baseline=["W1", "W2"])
ex9_1 = Fit(pd.Series({"psi": fit.estimate, "effect": fit.model_info["effect"]}),
            pd.Series({"psi": fit.se, "effect": fit.model_info["effect_se"]}), nobs=len(sim))
ex9_1

# %% [markdown]
# ## Example 9.2 — a grid of shifts and the working MSM
# E[Y(A + δ)] for δ ∈ {−1, 0, 1} (`tmle_vimshift_delta`), and the
# least-squares slope of the three estimates on δ. Stata: `lmtp1` per δ,
# then `regress psi delta`.

# %%
psi, se = {}, {}
for k, dl in enumerate((-1.0, 0.0, 1.0), start=1):
    r = sp.lmtp(sim, "Y", ["A"], shift=(lambda a, dl=dl: a + dl), baseline=["W1", "W2"])
    psi[f"d{k}"], se[f"d{k}"] = r.estimate, r.se
ex9_2 = Fit(pd.Series(psi), pd.Series(se), nobs=len(sim))
ex9_2_msm = scalars(slope=np.polyfit([-1.0, 0.0, 1.0], list(psi.values()), 1)[0])
ex9_2, ex9_2_msm
