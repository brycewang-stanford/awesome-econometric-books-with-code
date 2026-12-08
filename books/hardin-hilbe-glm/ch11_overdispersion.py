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
# # Chapter 11 — The problem of overdispersion
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Sections 11.1–11.2, with StatsPAI. Stata reference run:
# [`stata/ch11.do`](stata/ch11.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm y x1 x2 x3, family(binomial d)` | `sp.glm("cbind(y, f) ~ x1 + x2 + x3", family="binomial")` with `f = d − y` |
# | `glm ..., scale(x2)` | `sp.glm(..., scale="x2")` |
# | `glm ..., irls scale(x2)` | `sp.glm(..., information="expected", scale="x2")` |
# | `glm ..., link(loglog)` | the clog-log model of the other outcome, signs reversed (see Chapter 10) |
#
# The simulated data of Section 11.1, and the 100 replications of the
# book's `GlogitSim` program, are drawn in Python ([`hhsim.py`](hhsim.py))
# and read by the Stata run from CSV, so both sides fit the same numbers;
# they differ from the book's by sampling noise.
#
# **Not covered:** Newey–West standard errors with Anderson weights after
# a log-log GLM (`glm ..., irls nwest(anderson 2)`; StatsPAI's GLM has no
# Newey–West option with these weights) and Williams' procedure
# (`williams`, user-written, not on SSC; StatsPAI has none).
#
# Original code for this chapter: [`overdis.do`](original/overdis.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from glm4_data import read
from hhfit import gfit, scalars
from hhsim import data

# %% [markdown]
# ## 11.1 Overdispersion
#
# 10,000 grouped binomial outcomes with 50 to 95 trials, generated from
# logit(p) = 1 + 0.5 x1 − 0.75 x2 + 0.25 x3; the correct model, then with
# `x1` left out (the Pearson dispersion rises above 1).

# %%
od = data("overdis")
od["f"] = od["d"] - od["y"]
od["f1"] = od["d"] - od["y1"]
fit = sp.glm("cbind(y, f) ~ x1 + x2 + x3", data=od, family="binomial")
ex11_1 = gfit(fit, ll=False)
omit = sp.glm("cbind(y, f) ~ x2 + x3", data=od, family="binomial")
ex11_1_omit = gfit(omit, ll=False)
fit.diagnostics["Pearson chi2"] / fit.df_resid, omit.diagnostics["Pearson chi2"] / omit.df_resid

# %% [markdown]
# An outcome generated with an x2 × x3 interaction, fitted with and
# without it.

# %%
ex11_1_int = gfit(sp.glm("cbind(y1, f1) ~ x1 + x2 + x3 + x23", data=od, family="binomial"), ll=False)
ex11_1_noint = gfit(sp.glm("cbind(y1, f1) ~ x1 + x2 + x3", data=od, family="binomial"), ll=False)

# %% [markdown]
# The book's `GlogitSim`: 100 replications of the correct model; the mean
# estimates and the mean Pearson dispersion.

# %%
mc = data("overdis_mc")
mc["f"] = mc["d"] - mc["y"]
rows = []
for r, g in mc.groupby("rep"):
    m = sp.glm("cbind(y, f) ~ x1 + x2 + x3", data=g, family="binomial")
    rows.append([m.params["x1"], m.params["x2"], m.params["x3"], m.params["Intercept"],
                 m.diagnostics["Pearson chi2"] / m.df_resid])
mean = pd.DataFrame(rows, columns=["x1", "x2", "x3", "cons", "disp"]).mean()
ex11_1_mc = scalars(**mean)
mean

# %% [markdown]
# ## 11.2 Scaling of standard errors
#
# The heart data by IRLS with standard errors scaled by the Pearson
# dispersion; then the data collapsed to covariate patterns (`die` deaths
# out of `cases`) and fitted as grouped binomial data, unscaled and
# scaled, and with the log-log link.

# %%
heart = read("heart01")
x = ["anterior", "hcabg", "kk2", "kk3", "kk4", "age2", "age3", "age4"]
f = "death ~ " + " + ".join(x)
ex11_2_x2 = gfit(sp.glm(f, data=heart, family="binomial", information="expected", scale="x2"), ll=False)

# egen grp = group(anterior-age4): one row per covariate pattern of the
# variables from anterior to age4 in the data set, rows with a missing one dropped
pattern = ["anterior", "hcabg", "kk1", "kk2", "kk3", "kk4", "age1", "age2", "age3", "age4"]
h = heart.dropna(subset=pattern)
grp = (h.groupby(pattern)
        .agg(cases=("death", "size"), die=("death", "sum"))
        .reset_index())
grp["live"] = grp["cases"] - grp["die"]
g = "cbind(die, live) ~ " + " + ".join(x)
fit = sp.glm(g, data=grp, family="binomial")
ex11_2_grouped = gfit(fit, ll=False)
ex11_2_grouped_x2 = gfit(sp.glm(g, data=grp, family="binomial", scale="x2"), ll=False)
gl = "cbind(live, die) ~ " + " + ".join(x)
ex11_2_grouped_loglog = gfit(sp.glm(gl, data=grp, family="binomial", link="cloglog", scale="x2"),
                             ll=False, negate=True)
fit.summary()
