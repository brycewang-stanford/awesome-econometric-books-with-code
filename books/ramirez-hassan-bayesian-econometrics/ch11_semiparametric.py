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
# # Chapter 11 — Semi-parametric and non-parametric models
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 11 (data
# at commit `349106c` of the BSTApp repository). Stata reference:
# [`stata/ch11.do`](stata/ch11.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | (ML anchor for the mixture of regressions) | `sp.fmm(..., k=2)` | `fmm 2: regress` |
# | finite and Dirichlet-process Gaussian mixtures (hand-written Gibbs, `brms`) | `sp.bayes_mixture` | — |
# | `splines::bs` + `lm` | B-spline basis in SciPy + `sp.regress` | `regress` on the same basis |
# | `MCMCpack::MCMCregress` on the basis | `sp.bayes_regress(model="normal")` | `bayes, gibbs: regress` |
#
# **How the book's numbers compare.** The book's mixture samplers run on
# simulated data and on the marijuana-consumption data; the Bayesian
# mixtures are shown, not compared (no Stata `bayes:` counterpart with the
# same priors). Its spline basis is R's `bs()` with all 21 sample
# quantiles of age as knots (boundary values included, the first 22
# columns kept); here the basis has the distinct interior 5% quantiles as
# knots and drops one column for the constant, built once in
# [`bhfit.spline_design`](bhfit.py) and read by Stata from CSV. So the
# spline coefficients are not the book's; the model and the comparison are.
#
# Original code for this chapter: [`sec11_1.R`](original/chapters/sec11_1.R),
# [`sec11_2.R`](original/chapters/sec11_2.R) ([sources and licence](original/README.md)).

# %%
import re
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from bhfit import Fit, spline_design
from bst_data import read

warnings.filterwarnings("ignore")
SEED = 10101

# %% [markdown]
# ## 11.1 — Mixture of two regressions: marijuana consumption in Colombia
#
# 1156 consumers: log monthly consumption on the log prices of marijuana,
# cocaine and crack, education, age, age², dealer, sex and health. Two-class
# finite mixture by maximum likelihood (Stata `fmm 2: regress LogMarijuana ...`).

# %%
mj = read("MarijuanaColombia")
xm = [c for c in mj.columns if c != "LogMarijuana"]
fm = sp.fmm("LogMarijuana ~ " + " + ".join(xm), data=mj, k=2, seed=SEED)


def stata_fmm_name(t):
    t = re.sub(r"^LogMarijuana:(\d)\.Class#_cons$", r"LogMarijuana:\1.Class", t)
    t = re.sub(r"^LogMarijuana:(\d)\.Class#(.+)$", r"LogMarijuana:\1.Class#c.\2", t)
    return t.replace(":1.Class", ":1bn.Class").replace("#1.Class", "#1bn.Class")


ex11_1_fmm = Fit(fm.params.rename(stata_fmm_name), fm.std_errors.rename(stata_fmm_name), fm.n_obs)
print(fm.summary())

# %% [markdown]
# The book's Bayesian mixtures (finite with two components, and a Dirichlet
# process mixture) of the same regression, with StatsPAI's
# `sp.bayes_mixture` (a short chain):

# %%
bmix = sp.bayes_mixture("LogMarijuana ~ " + " + ".join(xm), data=mj, components=2, draws=2000, burnin=500,
                        seed=SEED)
print(bmix.summary())

# %% [markdown]
# ## 11.2 — Cubic B-spline regression in age
#
# Log consumption on a cubic B-spline in age plus the other covariates
# (without age and age²). OLS and the book's `MCMCregress` with
# β ~ N(0, 1000 I), σ² ~ IG(0.0005, 0.0005). Stata: `regress LogMarijuana bs1-bs22 ...`;
# `bayes, gibbs prior({LogMarijuana:}, normal(0, 1000)) prior({sigma2}, igamma(0.0005, 0.0005)): regress ...`.

# %%
sd = spline_design()
bsc = [c for c in sd.columns if c.startswith("bs")]
z = ["LogPriceMarijuana", "LogPriceCocaine", "LogPriceCrack", "YearsEducation", "Dealer", "Female",
     "PhysicalHealthGood", "MentalHealthGood"]
f112 = "LogMarijuana ~ " + " + ".join(bsc + z)
ex11_2_ols = sp.regress(f112, data=sd)
ex11_2 = sp.bayes_regress(f112, data=sd, model="normal", prior_var=1000, sigma2_prior=(0.001, 0.001),
                          draws=10000, burnin=2000, seed=SEED)
print(ex11_2.summary())

# %% [markdown]
# The fitted age profile (other covariates at their means) with a 95%
# credible band from the posterior draws:

# %%
draws = ex11_2.draws if isinstance(ex11_2.draws, pd.DataFrame) else pd.DataFrame(ex11_2.draws)
ages = sd.drop_duplicates("Age")[["Age"] + bsc].reset_index(drop=True)
cols = [c for c in bsc if c in draws.columns]
if cols:
    prof = ages[cols].to_numpy() @ draws[cols].to_numpy().T
    band = pd.DataFrame({"Age": ages["Age"], "mean": prof.mean(1), "lo": np.quantile(prof, 0.025, 1),
                         "hi": np.quantile(prof, 0.975, 1)})
    print(band.iloc[::5].round(3))

# %%
PARITY_MCMC = {"ex11_2": True}
