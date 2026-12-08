# %% [markdown]
# # Chapter 12 — Writing Stata programs: the Bayesian lasso
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 12. Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# The chapter writes `bayeslasso`, a Gibbs sampler for Park and Casella's
# Bayesian lasso, and applies it to the diabetes data (442 patients,
# disease progression `Y` on ten standardised baseline measurements).
#
# | Book | StatsPAI | Stata 18 reference |
# |---|---|---|
# | least squares on the standardised measurements (the λ → 0 limit, Figure 12.4) | `sp.regress` | `regress` |
# | `bayeslasso Y AGE-S6, mu(175 0.0004) phi(0.01 0.05) omega(0.04 25)` | `sp.bayes_shrink(..., prior="lasso", lam_prior=(0.04, 0.04))` | the book's `BLASSO` Mata sampler |
#
# **Comparison.** The book's sampler is Park and Casella's Gibbs sampler:
# βⱼ | σ², τⱼ² ~ N(0, σ² τⱼ²), so βⱼ | σ has a Laplace prior with scale σ/λ,
# as in `sp.bayes_shrink(prior="lasso")`. The priors are matched: λ² ~
# gamma(0.04, scale 25) (`lam_prior=(0.04, 0.04)`, shape and rate); the
# precision 1/σ² ~ gamma(0.01, scale 0.05), i.e. σ² ~ inverse-gamma(0.01,
# 20) (`sigma2_prior=(0.02, 40)`); the measurements are standardised as
# the book does (`egen std()`, sd with n − 1), so `standardize=False`. The
# one prior that differs is the intercept's (the book: N(175, precision
# 0.0004)); it is not compared. The Stata reference is the book's own
# Mata sampler (`BLASSO`, copied unchanged into `stata/ch12.do`; the
# installation has no `bayesselect`), 20,000 draws after 1,000 burn-in;
# its Monte Carlo standard errors are batch means (50 batches). The ten
# slopes' posterior means are compared within three Monte Carlo standard
# errors of the difference (🎲).
#
# **Not covered.** The simulated example of Section 12.3, the fixed-λ
# runs (Figure 12.4) and the timing comparisons.
#
# Original code for this chapter: [`chapter12.do`](original/bas/do/chapter12.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bas_data import read
from basfit import Fit, mcse

db = read("diabetes")
X = ["AGE", "SEX", "BMI", "BP", "S1", "S2", "S3", "S4", "S5", "S6"]
z = db.copy()
z[X] = (z[X] - z[X].mean()) / z[X].std(ddof=1)

# %% [markdown]
# ## Least squares on the standardised measurements
#
# Stata: `egen` `std()` of each measurement (sd with n − 1), then
# `regress Y AGE-S6`.

# %%
sec12_4_ols = sp.regress("Y ~ " + " + ".join(X), data=z)
print(sec12_4_ols.summary())

# %% [markdown]
# ## Section 12.4 — the Bayesian lasso

# %%
bl = sp.bayes_shrink("Y ~ " + " + ".join(X), data=z, prior="lasso", lam_prior=(0.04, 0.04),
                     sigma2_prior=(0.02, 40), standardize=False,
                     draws=20000, burnin=1000, seed=12012)
print(bl.summary())
b = pd.Series(bl.params, dtype=float)
mc = mcse(bl)
sec12_4_lasso = Fit(b[X], pd.Series(np.nan, index=X))
mcse12_4 = {k: mc[k] for k in X}

# %%
PARITY_MCMC = {"sec12_4_lasso": mcse12_4}
