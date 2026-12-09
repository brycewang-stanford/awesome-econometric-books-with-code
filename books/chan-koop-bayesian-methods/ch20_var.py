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
# # Chapter 20 — Multivariate time series methods
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 20, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch20.do`](stata/ch20.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | VAR(2) for inflation, unemployment and the federal funds rate (OLS anchor for `VAR.m`) | `sp.var(d, variables=[...], lags=2)` | `var inflation unrate fedfunds, lags(1/2)` |
# | the same VAR(2) under the independent Normal–Wishart prior, Gibbs (`VAR.m`) | `sp.bvar(..., prior="normal-wishart")` | `bayes, minniwishprior(...) : var` |
# | Minnesota BVAR(1) with a fixed error covariance (`bvar_minnesota.m`) | `sp.bvar(..., prior_mean=0)` (closed form) | `bayes, minnfixedcovprior(...) : var` |
#
# **The sample.** `VAR.m` keeps the first four quarters as initial
# conditions and estimates on observations 5 onwards; with two lags it
# uses observations 3 and 4 as the presample. The same here: StatsPAI is
# given observations 3 onwards, Stata `if t >= 5`. 191 quarters.
#
# **How the numbers compare with the book's.** The data are the book's
# (`US_macrodata.csv`). The book estimates the VAR under an independent
# Normal–Wishart prior by Gibbs sampling. The OLS estimates (the posterior
# mean under a flat prior) are compared, and the Gibbs sampler itself:
# `sp.bvar(prior="normal-wishart")` (StatsPAI 1.48.0) and Stata's
# `bayes, minniwishprior()` with the book's prior, posterior means within
# Monte Carlo error (🎲). The Minnesota BVAR of 20.2 has a closed-form
# posterior in StatsPAI; Stata samples it, so it is compared the same way.
#
# **Not covered.** The impulse responses of 20.1 (drawn, not compared); the
# SSVS VAR (20.5), the TVP-VAR (20.6) and the VAR with stochastic
# volatility (20.7): no StatsPAI function.
#
# Original code for this chapter: [`VAR.m`](original/ch20/code_for_exercise_1/VAR.m)
# ([all of Chapter 20](original/ch20/); [sources and licence](original/README.md)).

# %%
import statspai as sp
from bem_data import table
from ckfit import Est

# %% [markdown]
# ## Exercise 20.1 — A VAR(2) by OLS
#
# Equation by equation OLS, standard errors with Stata's `var`
# convention (no degrees-of-freedom correction). StatsPAI's lag names
# (`L1.x`) are renamed to Stata's (`L.x`).

# %%
m = table("macro")
v = sp.var(m.iloc[2:], variables=["inflation", "unrate", "fedfunds"], lags=2)
ren = lambda t: t.replace(":L1.", ":L.")
ex20_1_ols = Est(v.params.rename(ren), v.std_errors.rename(ren), nobs=v.n_obs)
print(v.summary())


# %%
def stata_terms(res):
    """Stata's names of the BVAR coefficients (rows: lags, then _cons; columns: equations)."""
    names = {}
    for j, eq in enumerate(res.var_names):
        for i, c in enumerate(res.coef_names):
            c = c.replace("L1.", "L.")
            names[i, j] = c if j == 0 else f"{eq}:{c}"
    return names


def posterior(res, mcse):
    """Posterior means and s.d. in Stata's names, and the Monte Carlo s.e. of the means."""
    names = stata_terms(res)
    est = Est({nm: res.coef[i, j] for (i, j), nm in names.items()},
              {nm: res.coef_sd[i, j] for (i, j), nm in names.items()}, nobs=res.n)
    return est, {nm: float(mcse[i, j]) for (i, j), nm in names.items()}


# %% [markdown]
# ## Exercise 20.1 — The VAR(2) under the independent Normal–Wishart prior
#
# `VAR.m`: coefficients a priori N(0, 1), intercepts N(0, 10), all
# independent; Σ ~ inverse Wishart with ν₀ = n + 3 = 6 degrees of freedom
# and scale I. 20,000 draws after 1,000 burn-in, as the book. Stata:
# `bayes, minniwishprior(mean(0,0,0) cov(...) df(6) scale(I)) : var`. The
# Monte Carlo standard errors of the StatsPAI means are the time-series
# standard errors of `sp.mcmc_summary`.

# %%
V = ["inflation", "unrate", "fedfunds"]
nw = sp.bvar(m[V].iloc[2:].dropna(), lags=2, prior="normal-wishart", prior_mean=0.0,
             coef_prior_var=[1.0] * 6 + [10.0], sigma_df=6, sigma_scale=1.0,
             draws=20000, burnin=1000, seed=201)
draws = nw.coef_draws.reshape(len(nw.coef_draws), -1)
nw_mcse = sp.mcmc_summary(draws)["ts_se"].to_numpy().reshape(nw.coef.shape)
ex20_1_nw, mcse_nw = posterior(nw, nw_mcse)
# Σ: Stata lists the lower triangle as Sigma_i_j
sig = sp.mcmc_summary(nw.sigma_draws.reshape(len(nw.sigma_draws), -1))
for i in range(3):
    for j in range(i + 1):
        nm, row = f"Sigma_{i + 1}_{j + 1}", sig.iloc[3 * i + j]
        ex20_1_nw.params[nm], ex20_1_nw.std_errors[nm], mcse_nw[nm] = row["mean"], row["sd"], row["ts_se"]
print(nw.summary())

# %% [markdown]
# ## Exercise 20.2 — The Minnesota BVAR(1)
#
# `bvar_minnesota.m`: prior mean 0 for every coefficient; prior variances
# 0.5 / l² on own lags, 0.25 sᵢ² / (l² sⱼ²) on other lags and 100 sᵢ² on the
# intercepts, with sᵢ² the residual variance of an AR(1) for variable i.
# In `sp.bvar` (and Stata's `minnfixedcovprior`) these are λ₁ = √0.5,
# λ₂ = √0.5, λ₃ = 1, λ₄ = 10/√0.5, and `prior_mean=0` (StatsPAI 1.48.0).
# Σ is fixed at the diagonal of the AR variances; the book's code fixes it
# at the OLS covariance of the VAR, so its printed numbers differ a little.
# The StatsPAI posterior is exact (no Monte Carlo error); Stata's is
# sampled (10,000 draws).

# %%
mn = sp.bvar(m[V].dropna(), lags=1, prior_mean=0.0, lambda1=0.5 ** 0.5, lambda2=0.5 ** 0.5,
             lambda3=1.0, lambda4=10 / 0.5 ** 0.5)
ex20_2, mcse_mn = posterior(mn, 0 * mn.coef)
print(mn.summary())

PARITY_MCMC = {"ex20_1_nw": mcse_nw, "ex20_2": mcse_mn}
