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
# # Chapter 7 — Spatial Point Pattern Analysis (the regressions)
#
# Bivand, Pebesma and Gómez-Rubio, *Applied Spatial Data Analysis with R*
# (2nd ed., 2013), Chapter 7: the asthma case–control study of North
# Derbyshire (Diggle and Rowlingson 1994), 215 cases and 1,076 controls, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | Book (R) | StatsPAI | Stata 18 |
# |---|---|---|
# | `glm(y ~ HayFeverf, family="binomial")` | `sp.logit` | `logit` |
#
# The factors are entered as 0/1 indicators with the book's base levels
# (`HayFever = 0`, `Gender = 1`, `smoking = 0`), which is what R's treatment
# contrasts do.
#
# **Not covered:** the chapter's point-pattern methods — K and G functions,
# envelopes, kernel intensity and relative risk, `ppm`, the Diggle–Rowlingson
# raised-incidence models of `splancs::tribble`. Stata 18 has none of them,
# so there is no reference; StatsPAI 1.48.0 has `sp.ripley` (G, F, K, L),
# but without the edge corrections of the book's spatstat estimates, and
# nothing for the others. Also not covered: the GAM with `s(x1, x2)` (mgcv's thin-plate spline, and the
# point coordinates are in the `.shp` geometry, which the data helper does
# not read).
#
# Original code for this chapter: [`sppa.R`](original/sppa.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np

import statspai as sp
from asdar_data import read
from asdarfit import to_stata

d = read("sppa/spasthma.shp")
d["y"] = (d["Asthma"] == "case").astype(int)                   # sppa.R:942
d["hayfever"] = (d["HayFever"] == 1).astype(int)
for k in (1, 2, 3):
    d[f"dist{k}"] = np.sqrt(d[f"d2source{k}"])
d["droads"] = np.sqrt(d["roaddist2"])
d["smoking"] = (d["Nsmokers"] > 0).astype(int)
d["gender2"] = (d["Gender"] == 2).astype(int)
to_stata(d.drop(columns=["Asthma"]), "spasthma")
d["y"].value_counts()

# %% [markdown]
# ## The logistic model behind the relative-risk weights (sppa.R:1226)
#
# `glmasthma <- glm(y ~ HayFeverf, family="binomial")`; the book uses its
# linear predictor to weight the control intensity.

# %%
ex7_1_glm = sp.logit("y ~ hayfever", data=d)
ex7_1_glm.summary()

# %% [markdown]
# ## The parametric part of the GAM (not in the book)
#
# The book's `gam(y ~ dist1 + dist2 + dist3 + droads + Genderf + Age +
# HayFeverf + smoking + s(x1, x2))` on the children with `Gender` 1 or 2
# (sppa.R:959), without the spatial smooth. It checks the recodes of the
# covariates; its estimates are not the book's, which include `s(x1, x2)`.

# %%
g = d[d["Gender"].isin([1, 2])]
ex7_2b_glm_param = sp.logit("y ~ dist1 + dist2 + dist3 + droads + gender2 + Age + hayfever + smoking",
                            data=g)
ex7_2b_glm_param.summary()

# %%
PARITY_NOTES = {}
