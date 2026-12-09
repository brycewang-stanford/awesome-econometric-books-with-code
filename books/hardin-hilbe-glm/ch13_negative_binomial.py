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
# | `glm ..., family(nbinomial 0.09414)` (α fixed) | `sp.glm(..., family="negative_binomial", nb_alpha=0.09414)` |
# | `glm ..., family(nbinomial 1) link(nbinomial)` (canonical link) | `sp.glm(..., family="negative_binomial", link="nbinomial", nb_alpha=1)` |
#
# Stata's `glm, family(nbinomial ml)` first finds α by maximum likelihood
# (`nbreg`) and then fits the GLM with α held fixed, so its coefficients
# are `nbreg`'s and its standard errors are conditional on α.
#
# The simulated negative binomial data, and the 100 replications of the
# book's `NegbinSim`, are drawn in Python ([`hhsim.py`](hhsim.py)) and read
# by the Stata run from CSV.
#
# StatsPAI 1.48.0 holds α fixed (`nb_alpha=`) and has the canonical
# negative binomial link (`link="nbinomial"`, with a known α).
#
# **Not covered:** the canonical-link model with α estimated
# (`family(nbinomial ml) link(nbinomial)`): `sp.glm`'s canonical link needs
# a known α; the Hilbe command `negbin` (not distributed); the plot of the
# length-of-stay counts.
#
# Original code for this chapter: [`negbin.do`](original/negbin.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp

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
# Deaths of British doctors by smoking and age group, person-years as
# exposure, with α held at 0.09414.
#
# ```stata
# use doll
# glm deaths smokes a2-a5, family(nbinomial 0.09414) exposure(pyears) eform nolog
# ```

# %%
doll = read("doll")
ex13_4_doll = gfit(sp.glm("deaths ~ smokes + a2 + a3 + a4 + a5", data=doll, family="negative_binomial",
                          nb_alpha=0.09414, exposure="pyears"))
ex13_4_doll.params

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

# %% [markdown]
# ## 13.2.3 The canonical link
#
# The canonical negative binomial link η = ln(αμ/(1 + αμ)) with α = 1, then
# with the Pearson-scaled and the provider-clustered standard errors.
#
# ```stata
# glm los white type2 type3, family(nbinomial 1) link(nbinomial) eform nolog
# glm los white type2 type3, family(nbinomial 1) link(nbinomial) scale(x2) eform nolog noheader
# glm los white type2 type3, family(nbinomial 1) link(nbinomial) vce(cluster provnum) eform nolog noheader
# ```

# %%
fc = "los ~ white + type2 + type3"
canon = dict(data=medpar, family="negative_binomial", link="nbinomial", nb_alpha=1.0)
ex13_2_canon = gfit(sp.glm(fc, **canon))
ex13_2_canon_x2 = gfit(sp.glm(fc, scale="x2", **canon))
ex13_2_canon_cluster = gfit(sp.glm(fc, cluster="provnum", **canon))
ex13_2_canon.params
