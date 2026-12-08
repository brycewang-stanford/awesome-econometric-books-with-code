# %% [markdown]
# # Chapter 2 — Bayesian calculations: prior, likelihood and posterior
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 2. Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# | Book (Stata 12, the author's programs) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `logpost` + `integ` over a grid of θ or β | NumPy grid (`basfit.grid_posterior`) | the same grid, normalised sums |
# | `regress sbp age` (Figure 2.2) | `sp.regress("sbp ~ age", data=d)` | `regress sbp age` |
# | normal regression with priors α ~ N(105, 10²), β ~ N(0.55, 0.3²) | `sp.bayes_regress("sbp ~ age", prior_mean=[105, 0.55], prior_var=[100, 0.09], sigma2_prior=(0.02, 0.02))` | `bayes, prior(...): regress sbp age` |
#
# **How the numbers compare with the book's.** The grid posteriors are the
# book's own calculations (the posterior mean and standard deviation of θ
# or β, which the book shows as curves); the book normalises with `integ`
# (cubic splines), the port with sums over the grid, on both sides. The
# book's regression prior has σ ~ Uniform(5, 35), which neither
# `sp.bayes_regress` nor Stata's `bayes: regress` offers: both use
# σ² ~ InvGamma(0.01, 0.01) instead, so the Bayesian fit is the book's model
# with a different prior on σ. Its posterior means are compared within
# Monte Carlo error (🎲): StatsPAI runs a Gibbs sampler, Stata adaptive
# Metropolis–Hastings, each 20,000 draws after 5,000 burn-in.
#
# **Not covered.** The figures; Section 2.6–2.7 (how to write `logpost`
# and `logdensity` programs: the same grid as Section 2.4).
#
# Original code for this chapter: [`chapter2.do`](original/bas/do/chapter2.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from scipy import stats

from bas_data import read
from basfit import grid_posterior

swiss = read("swiss").dropna(subset=["sbp", "age"])

# %% [markdown]
# ## Section 2.2 — a discrete prior on a proportion (Figure 2.1)
#
# θ on 1,000 points from 0 to 1, prior uniform on [0.3, 0.5], likelihood
# θ⁵(1 − θ)⁵. Stata: `range theta 0 1 1000`, then the posterior as
# normalised sums.

# %%
theta = np.linspace(0, 1, 1000)
with np.errstate(divide="ignore"):
    logL = 5 * np.log(theta) + 5 * np.log(1 - theta)
prior = 5 * ((theta >= 0.3) & (theta <= 0.5))
with np.errstate(divide="ignore"):
    sec2_2_post = grid_posterior(theta, logL + np.log(prior))
print(sec2_2_post)

# %% [markdown]
# ## Section 2.4 — blood pressure and age (Figure 2.2)
#
# Stata: `regress sbp age` on the Swiss data.

# %%
sec2_4_ols = sp.regress("sbp ~ age", data=swiss)
print(sec2_4_ols.summary())

# %% [markdown]
# ## Section 2.4 — the posterior of the slope on a grid (Figure 2.3)
#
# The book's `logpost`: α = 100 and σ = 20 fixed, sbp ~ N(α + β age, σ),
# β ~ N(0.55, 0.3), evaluated for β from 0.4 to 0.8 in steps of 0.001.

# %%
def logpost_beta(d, beta, alpha=100.0, sigma=20.0, prior=(0.55, 0.3)):
    mu = alpha + np.outer(beta, d["age"].to_numpy())
    ll = stats.norm.logpdf(d["sbp"].to_numpy(), mu, sigma).sum(axis=1)
    return ll + stats.norm.logpdf(beta, *prior)


beta = np.round(np.arange(400, 801) / 1000, 3)
sec2_4_grid = grid_posterior(beta, logpost_beta(swiss, beta))
print(sec2_4_grid)

# %% [markdown]
# ## Section 2.4 — the same regression by MCMC
#
# Priors α ~ N(105, 100), β ~ N(0.55, 0.09), σ² ~ InvGamma(0.01, 0.01)
# (`sigma2_prior=(0.02, 0.02)` is (α₀, δ₀) with σ² ~ IG(α₀/2, δ₀/2)).
# Stata: `bayes, prior({sbp:_cons}, normal(105,100)) prior({sbp:age},
# normal(0.55,0.09)) prior({sigma2}, igamma(0.01,0.01)): regress sbp age`.

# %%
sec2_4_bayes = sp.bayes_regress("sbp ~ age", data=swiss, prior_mean=[105, 0.55], prior_var=[100, 0.09],
                                sigma2_prior=(0.02, 0.02), draws=20000, burnin=5000, seed=20414)
print(sec2_4_bayes.summary())

# %% [markdown]
# ## Section 2.5 — hierarchical and non-hierarchical priors (Figure 2.4)
#
# Patients with pain (`pain == 1`): α = 100, σ = 20 fixed, β on 0 to 1.2.
# Non-hierarchical prior β ~ N(0.55, 0.3); hierarchical prior with the
# population slope fixed at μ_b = 0.85, σ_b = 0.1, so β ~ N(0.85, 0.1) and
# no prior on α. The OLS fit of the subgroup is the frequentist anchor.

# %%
pain = swiss[swiss["pain"] == 1]
beta = np.round(np.arange(0, 1201) / 1000, 3)
sec2_5_nonhier = grid_posterior(beta, logpost_beta(pain, beta))
sec2_5_hier = grid_posterior(beta, logpost_beta(pain, beta, prior=(0.85, 0.1)))
sec2_5_ols = sp.regress("sbp ~ age", data=pain)
print(sec2_5_nonhier, sec2_5_hier, sec2_5_ols.params, sep="\n")

# %%
PARITY_MCMC = {"sec2_4_bayes": True}
