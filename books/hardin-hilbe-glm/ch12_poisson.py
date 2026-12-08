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
# # Chapter 12 — The Poisson family
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Sections 12.3–12.6, with StatsPAI. Stata reference run:
# [`stata/ch12.do`](stata/ch12.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm los hmo white type2 type3, family(poisson) eform` | `sp.glm("los ~ hmo + white + type2 + type3", data=d, family="poisson")` (IRRs are `exp` of the coefficients) |
# | `glm ..., irls scale(x2)` | `sp.glm(..., information="expected", scale="x2")` |
# | `glm ..., cluster(provnum)` | `sp.glm(..., cluster="provnum")` |
# | `glm ..., exposure(pyears)` | `sp.glm(..., exposure="pyears")` |
# | `streg age i.drug, nohr distribution(exponential)` | `sp.survreg(..., dist="exponential")` (signs reversed: AFT vs proportional hazards) |
# | `test age=0` / `test 2.drug=-1.5, accumulate` | `sp.test(fit, ["age = 0", "C(drug)[T.2] = -1.5"])` |
# | `lrtest Unconstrained` | `sp.lrtest(restricted, full)` |
#
# **Not covered:** the same constrained model fitted with
# `constraints(1 2)` (`sp.glm` has no linear constraints; the offset
# version of Section 12.6 is the same model and is compared).
#
# Original code for this chapter: [`poisson.do`](original/poisson.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from glm4_data import read
from hhfit import Fit, gfit

# %% [markdown]
# ## 12.3 Poisson regression: examples
#
# Length of stay in the Medicare data: model-based, Pearson-scaled and
# hospital-clustered standard errors.

# %%
medpar = read("medpar")
f = "los ~ hmo + white + type2 + type3"
fit = sp.glm(f, data=medpar, family="poisson")
ex12_3 = gfit(fit)
ex12_3_x2 = gfit(sp.glm(f, data=medpar, family="poisson", information="expected", scale="x2"), ll=False)
ex12_3_cluster = gfit(sp.glm(f, data=medpar, family="poisson", cluster="provnum"))
np.exp(fit.params)

# %% [markdown]
# Doll and Hill's smoking and coronary deaths, with person-years as the
# exposure; then smoking effects by age band.

# %%
doll = read("doll")
f = "deaths ~ smokes + a2 + a3 + a4 + a5"
ex12_3_doll = gfit(sp.glm(f, data=doll, family="poisson", exposure="pyears"))
ex12_3_doll_x2 = gfit(sp.glm(f, data=doll, family="poisson", exposure="pyears",
                             information="expected", scale="x2"), ll=False)
doll["sa12"] = doll["smokes"] * (doll["a1"] + doll["a2"])
doll["sa34"] = doll["smokes"] * (doll["a3"] + doll["a4"])
doll["sa5"] = doll["smokes"] * doll["a5"]
fit = sp.glm("deaths ~ sa12 + sa34 + sa5 + a2 + a3 + a4 + a5", data=doll, family="poisson",
             exposure="pyears", information="expected", scale="x2")
ex12_3_doll_sa = gfit(fit, ll=False)
fit.summary()

# %% [markdown]
# ## 12.4 Example: testing overdispersion in the Poisson model
#
# The regression of z = ((y − μ)² − y) / (μ√2) on a constant, and the
# Lagrange multiplier statistic (Σμ² − Σy)² / (2 Σμ²).

# %%
pois = sp.glm("los ~ hmo + white + type2 + type3", data=medpar, family="poisson")
mu = pois.predict(data=medpar)
medpar["z"] = ((medpar["los"] - mu) ** 2 - medpar["los"]) / (mu * np.sqrt(2))
ex12_4_z = sp.regress("z ~ 1", data=medpar)
mu2 = float(np.sum(mu ** 2))
ex12_4_lm = (mu2 - float(medpar["los"].sum())) ** 2 / (2 * mu2)
ex12_4_lm

# %% [markdown]
# ## 12.5 Using the Poisson model for survival analysis
#
# The cancer trial: deaths with the study time as exposure, and the
# exponential survival model, which has the same estimates (with the
# signs reversed between the proportional-hazards and the accelerated
# failure-time metrics).

# %%
cancer = read("cancer")
first = ["age", "C(drug)[T.2]", "C(drug)[T.3]"]
full = sp.glm("died ~ age + C(drug)", data=cancer, family="poisson", exposure="studytime")
ex12_5 = gfit(full, first)
# sp.survreg's formula does not take C(): the drug dummies are made by hand
cancer["drug2"] = (cancer["drug"] == 2).astype(int)
cancer["drug3"] = (cancer["drug"] == 3).astype(int)
expo = sp.survreg("studytime ~ age + drug2 + drug3", data=cancer, event="died", dist="exponential")
ex12_5_streg = Fit(-pd.Series(expo.params, dtype=float), pd.Series(expo.std_errors, dtype=float), int(expo.nobs))
full.summary()

# %% [markdown]
# ## 12.6 Using offsets to compare models
#
# The joint Wald test of age = 0 and 2.drug = −1.5; the same constraints
# imposed through an offset, and the likelihood-ratio test.

# %%
ex12_6_test = sp.test(full, ["age = 0", "C(drug)[T.2] = -1.5"])
cancer["offvar"] = 0 * cancer["age"] - 1.5 * cancer["drug2"] + np.log(cancer["studytime"])
restricted = sp.glm("died ~ drug3", data=cancer, family="poisson", offset="offvar")
ex12_6_offset = gfit(restricted)
ex12_6_lr = sp.lrtest(restricted, full).chi2
ex12_6_test, ex12_6_lr
