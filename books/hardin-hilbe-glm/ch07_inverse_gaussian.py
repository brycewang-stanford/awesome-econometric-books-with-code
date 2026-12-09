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
# # Chapter 7 — The inverse Gaussian family
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Sections 7.5–7.6, with StatsPAI. Stata reference run:
# [`stata/ch07.do`](stata/ch07.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm xig x1 x2, family(igaussian)` | `sp.glm("xig ~ x1 + x2", data=d, family="inverse_gaussian")` |
# | `glm los admitype i.codes, family(igaussian) link(log)` | `sp.glm("los ~ admitype + C(codes)", ..., link="log")` |
#
# The 25,000 inverse Gaussian draws of Section 7.5 are made in Python
# ([`hhsim.py`](hhsim.py), NumPy's `wald` generator) and read by the Stata
# run from CSV, so both fit identical data; the estimates differ from the
# book's by sampling noise.
#
# The fits are compared on coefficients, standard errors, N, deviance and
# Pearson chi2: Stata reports the inverse Gaussian log likelihood with the
# dispersion set to 1, StatsPAI at the estimated dispersion.
#
# The canonical link of the inverse Gaussian is 1/μ² (Stata's and R's
# default); it is also `sp.glm`'s default for `family="inverse_gaussian"`
# from StatsPAI 1.48.0 on (`link="power(-2)"`; through 1.47 the default was
# 1/μ).
#
# **Not covered:** the density plots of Section 7.2.
#
# Original code for this chapter: [`igauss.do`](original/igauss.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from glm4_data import read
from hhfit import gfit
from hhsim import data

# %% [markdown]
# ## 7.5 Example: the canonical inverse Gaussian
#
# `x1`, `x2` are absolute standard normals, η = 1 + 0.5 x1 + 0.25 x2 and the
# mean is 1/√η (the canonical link); the outcome is inverse Gaussian with
# shape 4.

# %%
ig = data("igauss")
fit = sp.glm("xig ~ x1 + x2", data=ig, family="inverse_gaussian")
ex7_5 = gfit(fit, ll=False)
fit.summary()

# %% [markdown]
# ## 7.6 Noncanonical links
#
# Length of stay in the Arizona Medicare data, on admission type and
# diagnostic group: log link with `codes` linear and as a factor, identity
# link, and the canonical link.

# %%
medpar1 = read("medpar1")
ex7_6_log = gfit(sp.glm("los ~ admitype + codes", data=medpar1, family="inverse_gaussian", link="log"), ll=False)
f = "los ~ admitype + C(codes)"
fit = sp.glm(f, data=medpar1, family="inverse_gaussian", link="log")
ex7_6_log_codes = gfit(fit, ["admitype"], ll=False)
ex7_6_identity = gfit(sp.glm(f, data=medpar1, family="inverse_gaussian", link="identity"), ["admitype"], ll=False)
ex7_6_canonical = gfit(sp.glm(f, data=medpar1, family="inverse_gaussian"), ["admitype"], ll=False)
fit.summary()
