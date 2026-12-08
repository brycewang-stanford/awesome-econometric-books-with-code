# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 13 — The negative binomial family
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Section 13.4, with StatsPAI. Stata reference run:
# [`stata/ch13.do`](stata/ch13.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `nbreg los hmo white type2 type3, irr` | `sp.nbreg("los ~ hmo + white + type2 + type3", data=d)` |
# | `glm ..., family(nbinomial ml)` | `sp.glm(..., family="negative_binomial")` (α estimated) |
# | `glm ..., family(nbinomial 0.09414)` (α fixed) | no StatsPAI option |
# | `glm ..., link(nbinomial)` (canonical link) | no StatsPAI option |
#
# Stata's `glm, family(nbinomial ml)` first finds α by maximum likelihood
# (`nbreg`) and then fits the GLM with α held fixed, so its coefficients
# are `nbreg`'s and its standard errors are conditional on α.
#
# The simulated negative binomial data, and the 100 replications of the
# book's `NegbinSim`, are drawn in Python ([`hhsim.py`](hhsim.py)) and read
# by the Stata run from CSV.
#
# **Not covered:** the GLM with α fixed at 0.09414 for the Doll data and
# the four canonical-link negative binomial models (`link(nbinomial)`,
# α = 1, scaled and clustered): `sp.glm` neither fixes α nor has the
# canonical negative binomial link; the Hilbe command `negbin` (not
# distributed); the plot of the length-of-stay counts.
#
# Original code for this chapter: [`negbin.do`](original/negbin.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp

PARITY_NOTES = {
    "ex13_4_glm": "StatsPAI problem: sp.glm(family='negative_binomial') stops before the maximum of the likelihood (it updates alpha between IRLS rounds): alpha agrees (0.44576), but white -0.127089 against Stata's (nbreg's) -0.129065 and log likelihood -4797.47705 against -4797.47660; same on StatsPAI main",
    "ex13_4_sim": "as ex13_4_glm (StatsPAI's NB GLM short of the maximum; smaller gap with 10,000 observations)",
}

from glm4_data import read
from hhfit import gfit, order, scalars
from hhsim import data

# %% [markdown]
# ## 13.4 Negative binomial examples
#
# Length of stay in the Medicare data by `nbreg` and as a negative binomial
# GLM with α estimated.

# %%
medpar = read("medpar")
f = "los ~ hmo + white + type2 + type3"
nb = sp.nbreg(f, data=medpar)
ex13_4_nbreg = order(nb)
ex13_4_nbreg_alpha = nb.model_info["dispersion"]
glm = sp.glm(f, data=medpar, family="negative_binomial")
ex13_4_glm = gfit(glm)
ex13_4_glm_alpha = glm.diagnostics["NB alpha"]
nb.summary()

# %% [markdown]
# 10,000 simulated negative binomial counts with α = 0.5 and
# log μ = 2 + 0.75 x1 − 1.25 x2.

# %%
sim = data("negbin")
fit = sp.glm("nby ~ x1 + x2", data=sim, family="negative_binomial")
ex13_4_sim = gfit(fit)
ex13_4_sim_alpha = fit.diagnostics["NB alpha"]
fit.summary()

# %% [markdown]
# The book's `NegbinSim`: 100 replications; the mean Pearson and deviance
# dispersions (both near 1 when the model is right).

# %%
mc = data("negbin_mc")
rows = []
for r, g in mc.groupby("rep"):
    m = sp.glm("nby ~ x1 + x2", data=g, family="negative_binomial")
    rows.append([m.diagnostics["Pearson chi2"] / m.df_resid, m.diagnostics["Deviance"] / m.df_resid])
mean = pd.DataFrame(rows, columns=["pearson", "deviance"]).mean()
ex13_4_mc = scalars(**mean)
mean
