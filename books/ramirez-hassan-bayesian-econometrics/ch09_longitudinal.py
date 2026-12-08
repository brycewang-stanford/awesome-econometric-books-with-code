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
# # Chapter 9 — Longitudinal/panel data models
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 9 (data
# at commit `349106c` of the BSTApp repository). Stata reference:
# [`stata/ch09.do`](stata/ch09.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | (ML anchor) | `sp.mixed(method="ml")` | `mixed ..., mle` |
# | `MCMCpack::MCMChregress` | `sp.bayes_mixed(family="normal")` | blocked Gibbs sampler in Mata |
# | `glm(family = binomial)` | `sp.logit` | `logit` |
# | `MCMCpack::MCMChlogit` | `sp.bayes_mixed(family="logit")` | `bayes: melogit` (not run, see below) |
# | (pooled anchor) | `sp.poisson` | `poisson` |
# | hand-written hierarchical Poisson sampler | `sp.bayes_mixed(family="poisson")` | `bayes: mepoisson` |
#
# **Priors.** MCMCpack's random-effect prior `r`, `R` is
# D ~ IW(r, r R): with r = 5 and R = 1 in §9.1 that is σ²_u ~ IG(2.5, 2.5),
# `re_prior=(5, 1.0)` in StatsPAI and `igamma(2.5, 2.5)` in Stata. The
# fixed effects have MCMCpack's default N(0, 10⁶) prior (the book's `b0`,
# `B0` are not passed to `MCMChregress`).
#
# **Models that differ from the book's.** `MCMChlogit` (§9.2) and the
# book's hierarchical Poisson sampler (§9.3) add an observation-level
# normal error to the linear index; StatsPAI's and Stata's mixed logit and
# Poisson models have none. §9.3 is therefore compared on the model both
# StatsPAI and Stata fit (random intercept and random slope, no
# observation-level error); the simulated data still contain that error.
#
# Original code for this chapter: [`sec91.R`](original/chapters/sec91.R),
# [`sec92.R`](original/chapters/sec92.R), [`sec93.R`](original/chapters/sec93.R)
# ([sources and licence](original/README.md)).

# %%
import time
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from bhfit import Fit, mcmc_part, scalars, sim_poisson_panel
from bst_data import read

warnings.filterwarnings("ignore")
SEED = 10101

# %% [markdown]
# ## 9.1 — Normal model: public capital and state output
#
# 48 US states × 17 years (`8PublicCap`): log gross state product on log
# public capital, log private capital, log employment and unemployment,
# with a state random intercept. Maximum likelihood (Stata `mixed lgsp
# lpcap lpc lemp unemp || id:, mle`) and the book's Bayesian model (10,000
# draws after 2000 here; the book keeps 10,000 after 5000). Stata's
# `bayes: mixed` samples the fixed effects by adaptive Metropolis–Hastings
# and mixed poorly here (efficiency about 0.003 for the constant; its `gibbs`
# option is limited to `regress` and `mvreg`), so the Stata-side reference
# is a blocked Gibbs sampler in Mata with the same priors (fixed and random
# effects drawn jointly, then the two variances; [`stata/bh_gibbs.do`](stata/bh_gibbs.do)).

# %%
pc = read("8PublicCap")
pc = pc.assign(lgsp=np.log(pc["gsp"]), lpcap=np.log(pc["pcap"]), lpc=np.log(pc["pc"]), lemp=np.log(pc["emp"]))
x91 = ["lpcap", "lpc", "lemp", "unemp"]
m91 = sp.mixed(pc, y="lgsp", x_fixed=x91, group="id", method="ml")
ex9_1_ml = m91
ex9_1_ml_var = scalars(var_cons=m91.variance_components["var(_cons)"],
                       var_resid=m91.variance_components["var(Residual)"])
print(m91.summary())

# %%
b91 = sp.bayes_mixed("lgsp ~ " + " + ".join(x91), data=pc, group="id", prior_var=1e6,
                     sigma2_prior=(0.001, 0.001), re_prior=(5, 1.0), draws=10000, burnin=2000, seed=SEED)
ex9_1, mcse9_1 = mcmc_part(b91, ["Intercept"] + x91 + ["sigma2", "var(Intercept)"],
                           {"sigma2": "e.lgsp:sigma2", "var(Intercept)": "id:U0:sigma2"})
print(b91.summary())

# %% [markdown]
# ## 9.2 — Logit model: doctor visits
#
# 32,837 observations of 9197 individuals (`9VisitDoc`). The book starts
# MCMChlogit at the pooled logit, which is the anchor here (Stata `logit
# DocVis Age Male Sport LogInc GoodHealth BadHealth`). The hierarchical
# logit with a random intercept and a random slope on `Sozh` has 18,394
# random effects; StatsPAI fits it (a short chain below), Stata's
# `bayes: melogit` was not run (hours for a usable chain), so it is not
# compared.

# %%
vd = read("9VisitDoc")
x92 = ["Age", "Male", "Sport", "LogInc", "GoodHealth", "BadHealth"]
f92 = "DocVis ~ " + " + ".join(x92)
ex9_2_glm = sp.logit(f92, data=vd)
print(ex9_2_glm.params)

# %%
t0 = time.time()
b92 = sp.bayes_mixed(f92, data=vd, group="id", random=["Sozh"], family="logit", prior_var=1, re_prior=(5, 1.0),
                     draws=1000, burnin=500, seed=SEED)
print(b92.summary(), f"\n({time.time() - t0:.0f} s)")

# %% [markdown]
# ## 9.3 — Poisson model (simulated panel)
#
# 1000 observations of 50 units with a random intercept and a random slope
# on w1 (simulated with NumPy, see [`bhfit.py`](bhfit.py)). The pooled
# Poisson regression is the anchor (Stata `poisson y x1 x2 x3`). Bayesian
# model: β ~ N(0, I) (the book's `B0`), D ~ IW(4, 4 I). Stata:
# `bayes, prior({y:}, normal(0, 1)) prior({U:Sigma,m}, iwishart(2, 4, 4*I(2))): mepoisson y x1 x2 x3 || id: w1, covariance(unstructured)`.

# %%
pp = sim_poisson_panel()
ex9_3_glm = sp.poisson("y ~ x1 + x2 + x3", data=pp)
b93 = sp.bayes_mixed("y ~ x1 + x2 + x3", data=pp, group="id", random=["w1"], family="poisson", prior_var=1,
                     re_prior=(4, 1.0), draws=10000, burnin=2000, seed=SEED)
print(ex9_3_glm.params, b93.summary(), sep="\n\n")

# %%
# Stata's random effects are {U0} (intercept) and {U1} (slope on w1): Sigma_1_1 is var(Intercept).
ex9_3, mcse9_3 = mcmc_part(b93, ["Intercept", "x1", "x2", "x3", "var(Intercept)", "cov(Intercept,w1)", "var(w1)"],
                           {"var(Intercept)": "id:U:Sigma_1_1", "cov(Intercept,w1)": "id:U:Sigma_2_1",
                            "var(w1)": "id:U:Sigma_2_2"})

# %%
PARITY_MCMC = {"ex9_1": mcse9_1, "ex9_3": mcse9_3}
