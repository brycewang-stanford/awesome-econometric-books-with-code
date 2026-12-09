# %% [markdown]
# # Chapter 3 — Metropolis–Hastings: counts of polyps
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 3. Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# | Book | StatsPAI | Stata 18 reference |
# |---|---|---|
# | Poisson rate λ with a Gamma(3, scale 0.3) prior: conjugate posterior | `scipy.stats.gamma` (closed form) | `invgammap()` |
# | `poisson y [fw=f]` (the maximum of the likelihood) | `sp.poisson("y ~ 1", data=d)` on the expanded rows | `poisson y [fw=f]` |
# | `mcmcrun` with `mhslogn` (Section 3.4) | `sp.bayes_regress("y ~ 1", model="poisson", prior_mean=0, prior_var=100)` | `bayes, prior({y:_cons}, normal(0,100)): poisson y` |
# | negative binomial (Section 3.8), maximum of the likelihood | `sp.nbreg("y ~ 1", data=d)` | `nbreg y [fw=f]` |
# | zero-truncated generalized Poisson for the women, `mcmcrun` on the book's `logpost` (Section 3.8) | `sp.bayes_custom` on the same log posterior | `bayesmh y [fw=f], likelihood(llf(...))` |
#
# **How the numbers compare with the book's.** The data are 1,179 people
# with 1–10 polyps (`f` is the frequency of each count; male and female
# rows together, as in the book). The conjugate posterior is the exact
# answer the book's samplers approximate (book: mean 2.01). The book's
# Metropolis–Hastings sampler puts the Gamma(3, 0.3) prior on λ; StatsPAI's
# Poisson regression takes a normal prior on log λ, so the MCMC comparison
# uses log λ ~ N(0, 100) on both sides (🎲, 20,000 draws after 5,000
# burn-in) — a different, vaguer prior than the book's.
#
# **Not covered.** Section 3.5 (acceptance rates for different proposal
# scales: StatsPAI does not let the user set the proposal of its samplers);
# the figures.
#
# Original code for this chapter: [`chapter3.do`](original/bas/do/chapter3.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats

from bas_data import read
from basfit import Fit, scalars

polyp = read("polyp")
d = polyp.loc[polyp.index.repeat(polyp["f"].astype(int)), ["gender", "y"]].reset_index(drop=True)
print(len(d), d["y"].mean())

# %% [markdown]
# ## Section 3.2 — the conjugate posterior of λ
#
# Gamma(shape 3, scale 0.3) prior and Σy = 2,146 polyps in n = 1,179
# people: λ | y ~ Gamma(3 + Σy, scale 1 / (1/0.3 + n)).

# %%
shape = 3 + d["y"].sum()
scale = 1 / (1 / 0.3 + len(d))
post = stats.gamma(shape, scale=scale)
sec3_2_conj = scalars(mean=post.mean(), sd=post.std(), q025=post.ppf(0.025), q975=post.ppf(0.975))
print(sec3_2_conj)

# %% [markdown]
# ## The maximum of the likelihood
#
# Stata: `poisson y [fw=f]`.

# %%
sec3_3_mle = sp.poisson("y ~ 1", data=d)
print(sec3_3_mle.summary())

# %% [markdown]
# ## Section 3.4 — Metropolis–Hastings
#
# Prior log λ ~ N(0, 100). Stata: `bayes, prior({y:_cons}, normal(0,100))
# rseed(3340) mcmcsize(20000) burnin(5000): poisson y [fw=f]`.

# %%
sec3_4_bayes = sp.bayes_regress("y ~ 1", data=d, model="poisson", prior_mean=0, prior_var=100,
                                draws=20000, burnin=5000, seed=3340)
print(sec3_4_bayes.summary())
print("posterior mean of lambda:", np.exp(sec3_4_bayes.params["Intercept"]))

# %% [markdown]
# ## Section 3.8 — negative binomial
#
# Stata: `nbreg y [fw=f]` (the maximum of the likelihood of the book's
# second model).

# %%
sec3_8_nbreg = sp.nbreg("y ~ 1", data=d)
print(sec3_8_nbreg.summary())

# %% [markdown]
# ## Section 3.8 — zero-truncated generalized Poisson: the posterior
#
# The book's `logpost` for the 390 women: θ = μ/(1 + αμ), log likelihood
# Σ f [y log θ + (y − 1) log(1 + αy) − θ(1 + αy) − log(1 − e^(−θ))], priors
# μ ~ Gamma(3, scale 0.3) and α ~ Gamma(0.5, scale 2). `sp.bayes_custom`
# samples (log μ, log α), the Jacobians added to the prior; Stata's
# `bayesmh` takes the same log likelihood as an `llf()` expression with
# frequency weights. Posterior means of μ and α over 100,000 draws in
# both, compared within three Monte Carlo standard errors.

# %%
fem = polyp[(polyp["gender"] == "Female") & (polyp["f"] > 0)]
yf, ff = fem["y"].to_numpy(float), fem["f"].to_numpy(float)


def gp_logpost(th):
    mu, alpha = np.exp(th)
    theta = mu / (1 + alpha * mu)
    ay = 1 + alpha * yf
    loglik = ff @ (yf * np.log(theta) + (yf - 1) * np.log(ay) - theta * ay - np.log(-np.expm1(-theta)))
    logprior = stats.gamma.logpdf(mu, 3, scale=0.3) + stats.gamma.logpdf(alpha, 0.5, scale=2)
    return loglik + logprior + th.sum()                     # + log|d(mu, alpha)/d(log mu, log alpha)|


gp = sp.bayes_custom(gp_logpost, {"lmu": np.log(1.0), "lalpha": np.log(0.1)}, draws=100000, burnin=5000,
                     seed=2789102)
gdr = np.exp(gp.draws.rename(columns={"lmu": "mu", "lalpha": "alpha"}))
summ3 = pd.concat({c: sp.mcmc_summary(gdr[c].to_numpy()).iloc[0] for c in gdr}, axis=1).T
sec3_8_gp_bayes = Fit(summ3["mean"].astype(float), summ3["sd"].astype(float), int(ff.sum()))
mcse3_8 = summ3["ts_se"].astype(float).to_dict()
summ3[["mean", "sd", "ts_se", "q2.5", "q50", "q97.5"]]

# %%
PARITY_MCMC = {"sec3_4_bayes": True, "sec3_8_gp_bayes": mcse3_8}
