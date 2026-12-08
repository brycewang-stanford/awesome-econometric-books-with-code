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
# # Chapter 17 — Univariate time series methods
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 17, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch17.do`](stata/ch17.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | AR(3) in log GDP, posterior under a noninformative prior, `ar_geweke88.m` | `sp.regress("ly ~ ly1 + ly2 + ly3")` (posterior mean = OLS) | `regress ly L(1/3).ly` |
# | probability of an explosive / oscillatory AR(3) from 200,000 posterior t draws | NumPy draws from the `sp.regress` estimates and covariance | Mata draws |
# | TAR(2) with a known threshold, natural conjugate prior, `TAR_homo.m` | `sp.bayes_regress(..., model="conjugate")` on the regime-interacted design | the closed form in Mata |
# | least-squares TAR (unknown threshold) | `sp.threshold("dy ~ dy1 + dy2", threshold="dy1", vce="ols")` | `threshold dy, threshvar(L.dy) regionvars(L.dy L2.dy)` |
#
# **How the numbers compare with the book's.** The data are the book's
# (US real GDP, 234 quarters). The posterior probabilities of Exercise 17.1
# are Monte Carlo estimates from 200,000 draws on each side, drawn with
# different random numbers (NumPy and Mata), so they agree within Monte
# Carlo error (🎲), not exactly; `ar_geweke88.m` seeds from the clock, so
# the book's printed values are one such run as well.
#
# **Not covered.** The TAR posterior over an unknown threshold and delay
# (`TAR_thresh.m`), other trigger variables and the heteroskedastic TAR
# (`TAR_other_triggers.m`, `TAR_hetero.m`, Exercise 17.3), and the
# Sims–Uhlig experiment (`sims_uhlig.m`): no StatsPAI function for a
# Bayesian TAR or a posterior over the threshold, and no Stata command.
#
# Original code for this chapter: [`ar_geweke88.m`](original/ch17/code_for_exercise_1/ar_geweke88.m),
# [`TAR_homo.m`](original/ch17/code_for_exercise_2/TAR_homo.m)
# ([all of Chapter 17](original/ch17/); [sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bem_data import table
from ckfit import Est, lags

# %% [markdown]
# ## Exercise 17.1 — An AR(3) for log real GDP (Geweke 1988)
#
# Under the noninformative prior the posterior of β is multivariate t
# around the OLS estimate with scale s²(X'X)⁻¹ and T − k degrees of
# freedom, so the posterior mean is OLS. Stata: `regress ly L(1/3).ly`.

# %%
gdp = lags(table("realgdp"), "ly", 3)
ar3 = gdp.dropna(subset=["ly3"])
ex17_1 = sp.regress("ly ~ ly1 + ly2 + ly3", data=ar3)
print(ex17_1.params)

# %% [markdown]
# The probability that the AR(3) is explosive (smallest root of
# 1 − ρ1 z − ρ2 z² − ρ3 z³ inside the unit circle) and that it oscillates
# (a pair of complex roots), from 200,000 draws of β from its t posterior.
# The roots of the lag polynomial are the inverses of the eigenvalues of
# the companion matrix. Stata: the same in Mata, with its own draws.

# %%
R = 200_000
k, v = 4, len(ar3) - 4
b = ex17_1.params[["Intercept", "ly1", "ly2", "ly3"]].to_numpy()
X = np.column_stack([np.ones(len(ar3)), ar3[["ly1", "ly2", "ly3"]]])
s2 = float(((ar3["ly"] - X @ b) ** 2).sum() / v)
L = np.linalg.cholesky(s2 * np.linalg.inv(X.T @ X))
rng = np.random.default_rng(17)
draws = b + (rng.standard_normal((R, k)) @ L.T) / np.sqrt(rng.chisquare(v, R) / v)[:, None]
comp = np.zeros((R, 3, 3))
comp[:, 0, :] = draws[:, 1:]
comp[:, 1, 0] = comp[:, 2, 1] = 1
lam = np.linalg.eigvals(comp)
ex17_1_explosive = float(np.mean(np.abs(lam).max(axis=1) > 1))
ex17_1_oscillatory = float(np.mean((np.abs(lam.imag) > 0).sum(axis=1) == 2))
print(ex17_1_explosive, ex17_1_oscillatory)

# %% [markdown]
# ## Exercise 17.2 — A threshold autoregression with a known threshold
#
# GDP growth (100 × Δlog), TAR(2) with the threshold at the sample mean of
# y(t−1) and regime-specific intercepts and AR coefficients. With the
# threshold known this is a normal linear regression on the
# regime-interacted regressors; `TAR_homo.m` puts a natural conjugate prior
# on it: b0 = 0, V0 = I, ν0 = 5, s0² = 1, i.e. `sigma2_prior=(5, 5)`.
# Stata: `mata: conjpost(...)`.

# %%
gr = lags(table("realgdp").dropna(subset=["dy"]), "dy", 2)
tar = gr.dropna(subset=["dy2"]).copy()
low = (tar["dy1"] <= tar["dy1"].mean()).astype(float)
for side, w in (("r1", low), ("r2", 1 - low)):
    tar[side], tar[f"{side}_y1"], tar[f"{side}_y2"] = w, w * tar["dy1"], w * tar["dy2"]
ex17_2 = sp.bayes_regress("dy ~ 0 + r1 + r1_y1 + r1_y2 + r2 + r2_y1 + r2_y2", data=tar, model="conjugate",
                          prior_mean=0, prior_var=np.eye(6), sigma2_prior=(5, 5), seed=1)
ex17_2_lml = ex17_2.log_marginal_likelihood()
print(ex17_2.summary())

# %% [markdown]
# The least-squares counterpart with the threshold estimated (10% trimming
# on each side): the threshold value and the coefficients of the lower
# regime, with homoskedastic standard errors. Stata:
# `threshold dy, threshvar(L.dy) regionvars(L.dy L2.dy)`.

# %%
ls = sp.threshold("dy ~ dy1 + dy2", data=tar, threshold="dy1", vce="ols")
ex17_2_ls_threshold = float(ls.model_info["threshold"])
ex17_2_ls = Est(ls.params[["Intercept", "dy1", "dy2"]], ls.std_errors[["Intercept", "dy1", "dy2"]])
print(ex17_2_ls_threshold, ex17_2_ls, sep="\n")

PARITY_MC = {"ex17_1_explosive": R, "ex17_1_oscillatory": R}
