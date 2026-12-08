# %% [markdown]
# # Chapter 4 — Gibbs sampling: shoulder pain
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 4. Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# | Book | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `reg y age`, y = log(pain / (10 − pain)) | `sp.regress("y ~ age", data=d)` | `regress y age` |
# | hand-written Gibbs sampler for (α, β, τ), Section 4.2 | `sp.bayes_regress("y ~ x", prior_mean=0, prior_var=[100, 0.01], sigma2_prior=(8, 8))` | `bayes, prior(...): regress y x` |
# | Laplace regression (Section 4.6), posterior mode = least absolute deviations | `sp.qreg(d, formula="y ~ x")` | `qreg y x` |
# | Laplace regression by griddy Gibbs / slice sampling | `sp.bayes_regress("y ~ x", model="quantile", quantile=0.5, ...)` | `bayesmh y, likelihood(llf(...))` |
#
# **How the numbers compare with the book's.** The book's Gibbs sampler
# (x = age − 55) has priors α ~ N(0, precision 0.01), β ~ N(0, precision
# 100) and τ = 1/σ² ~ Gamma(4, rate 4): its full conditional of τ is
# Gamma(16, ·) with n = 24. These are `prior_var=[100, 0.01]` and
# σ² ~ InvGamma(4, 4), `sigma2_prior=(8, 8)`, exactly the book's model.
# The Laplace model's scale gets an InvGamma(1, 1) prior on both sides
# (`scale_prior=(2, 2)`; the book: σ ~ Uniform(0, 5)), so that posterior
# is the book's model with another prior on the scale. MCMC results are
# compared within Monte Carlo error (🎲), 20,000 draws after 5,000 burn-in.
#
# **Not covered.** The griddy-Gibbs, slice and ARS samplers as such
# (StatsPAI does not let the user choose the sampler; the posterior they
# target is the 🎲 comparison above); the figures.
#
# Original code for this chapter: [`chapter4.do`](original/bas/do/chapter4.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

from bas_data import read

d = read("shoulder")
d["y"] = np.log(d["pain"] / (10 - d["pain"]))
d["x"] = d["age"] - 55

# %% [markdown]
# ## Section 4.2 — the regression (Figure 4.1)

# %%
sec4_2_ols = sp.regress("y ~ age", data=d)
print(sec4_2_ols.summary())

# %% [markdown]
# ## Section 4.2 — Gibbs sampler
#
# Stata: `bayes, prior({y:_cons}, normal(0,100)) prior({y:x},
# normal(0,0.01)) prior({sigma2}, igamma(4,4)) rseed(569014)
# mcmcsize(20000) burnin(5000): regress y x`.

# %%
sec4_2_gibbs = sp.bayes_regress("y ~ x", data=d, prior_mean=0, prior_var=[100, 0.01], sigma2_prior=(8, 8),
                                draws=20000, burnin=5000, seed=569014)
print(sec4_2_gibbs.summary())
print("posterior mean of sd:", np.sqrt(sec4_2_gibbs.draws["sigma2"]).mean()
      if hasattr(sec4_2_gibbs, "draws") and "sigma2" in getattr(sec4_2_gibbs, "draws", {}) else "")

# %% [markdown]
# ## Section 4.6 — Laplace regression: the posterior mode under flat priors
#
# The Laplace (double exponential) likelihood is maximised by the least
# absolute deviations fit. Stata: `qreg y x`.

# %%
sec4_6_lad = sp.qreg(d, formula="y ~ x")
print(sec4_6_lad.params, sec4_6_lad.std_errors)

# %% [markdown]
# ## Section 4.6 — Laplace regression by MCMC
#
# Likelihood ¼σ⁻¹ exp(−|y − α − βx| / (2σ)) (the asymmetric Laplace at
# the median), priors α ~ N(0, 100), β ~ N(0, 0.01), σ ~ InvGamma(1, 1).
# Stata: `bayesmh y x, likelihood(llf(ln(0.25) - ln({sig}) -
# 0.5*abs(y - {y:})/{sig})) prior(...)`.

# %%
sec4_6_laplace = sp.bayes_regress("y ~ x", data=d, model="quantile", quantile=0.5, prior_mean=0,
                                  prior_var=[100, 0.01], scale_prior=(2, 2),
                                  draws=20000, burnin=5000, seed=4606)
print(sec4_6_laplace.summary())

# %%
PARITY_MCMC = {"sec4_2_gibbs": True, "sec4_6_laplace": True}
