# %% [markdown]
# # Chapter 10 — Model selection: Bayes factors for neural tube defects
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 10. Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# Three outcome categories in two groups: counts (439, 326, 83) in the
# reference group and (151, 171, 73) in the other. The category
# probabilities have a Dirichlet(25, 20, 5) prior and the log odds ratio θ
# a N(0.7, sd 0.5) prior. Four models for the second group: M1 the same
# probabilities, M2 odds ratios (1, e^θ), M3 (e^{θ/2}, e^θ), M4 (e^θ,
# e^θ). The book estimates each marginal likelihood by direct simulation:
# the average likelihood over 500,000 draws from the prior.
#
# | Book | Python | Stata 18 reference |
# |---|---|---|
# | marginal likelihood of M1 by simulation | the closed form (Dirichlet–multinomial) | `lngamma()` arithmetic |
# | the four marginal likelihoods by simulation (Section 10.2) | NumPy draws, seed 546109 | the book's code, `set seed 546109` |
#
# **Comparison.** M1's marginal likelihood has a closed form,
# B(a + n)/B(a), compared exactly (✅). The four simulated log marginal
# likelihoods use different random numbers on the two sides and are
# compared within three Monte Carlo standard errors (🎲); the standard
# error of log m̂ is sd(w)/(√R · mean(w)), w the likelihood of each draw
# (delta method). StatsPAI is not involved: it has no Dirichlet–multinomial
# marginal likelihood; `sp.bayes_factor` compares fitted
# `sp.bayes_regress` models only.
#
# **Not covered.** The OpenBUGS runs of the chapter (priors, harmonic-mean
# and product-space estimates of the Bayes factor, reversible jump) and
# the DIC comparisons.
#
# Original code for this chapter: [`chapter10.do`](original/bas/do/chapter10.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from scipy.special import gammaln

from basfit import Fit, scalars

a = np.array([25.0, 20.0, 5.0])
n0 = np.array([439.0, 326.0, 83.0])
n1 = np.array([151.0, 171.0, 73.0])

# %% [markdown]
# ## M1 in closed form

# %%
def log_beta(v):
    return gammaln(v).sum() - gammaln(v.sum())

sec10_2_m1exact = scalars(logm1=log_beta(a + n0 + n1) - log_beta(a))
print(sec10_2_m1exact)

# %% [markdown]
# ## Section 10.2 — the four marginal likelihoods by direct simulation

# %%
R = 500_000
rng = np.random.default_rng(546109)
g = rng.gamma(a, size=(R, 3))
p = g / g.sum(axis=1, keepdims=True)
theta = rng.normal(0.7, 0.5, R)
logp = np.log(p) @ n0


def loglik(or2, or3):
    q = p * np.column_stack([np.ones(R), or2, or3])
    q /= q.sum(axis=1, keepdims=True)
    return logp + np.log(q) @ n1


models = {"logm1": logp + np.log(p) @ n1,
          "logm2": loglik(np.ones(R), np.exp(theta)),
          "logm3": loglik(np.exp(theta / 2), np.exp(theta)),
          "logm4": loglik(np.exp(theta), np.exp(theta))}
est, se = {}, {}
for k, lp in models.items():
    w = np.exp(lp - lp.max())
    est[k] = lp.max() + np.log(w.mean())
    se[k] = w.std(ddof=1) / np.sqrt(R) / w.mean()
sec10_2_ml = Fit(pd.Series(est), pd.Series(se))
print(sec10_2_ml)
print("log BF31, BF32, BF34:", est["logm3"] - est["logm1"], est["logm3"] - est["logm2"],
      est["logm3"] - est["logm4"])

# %%
PARITY_MCMC = {"sec10_2_ml": se}
