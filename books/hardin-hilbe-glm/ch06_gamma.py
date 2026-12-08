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
# # Chapter 6 — The gamma family
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Sections 6.2–6.6, with StatsPAI. Stata reference run:
# [`stata/ch06.do`](stata/ch06.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm y i.pa i.cg i.va [fw=number], family(gamma) irls` | `sp.glm("y ~ C(pa) + C(cg) + C(va)", data=d, family="gamma", weights="number", weights_as="frequency", information="expected")` |
# | `glm ..., family(gamma) link(log)` | `sp.glm(..., family="gamma", link="log")` |
# | `glm ..., scale(1)` | `sp.glm(..., scale=1.0)` |
# | `streg age i.drug, nohr distribution(exponential)` | `sp.survreg(..., dist="exponential")` (accelerated failure time; the proportional-hazards coefficients are their negatives) |
#
# The fits are compared on coefficients, standard errors, N, deviance and
# Pearson chi2, not on the log likelihood: Stata's `glm` reports the gamma
# log likelihood with the dispersion set to 1 (Σ −y/μ − ln μ), StatsPAI
# the full gamma density at the estimated dispersion, and Stata's IRLS
# fits report none.
#
# **StatsPAI difference:** with frequency weights StatsPAI 1.47.0 counts
# the 123 rows, not the 8,942 claims they stand for, in N and in the
# degrees of freedom of the Pearson dispersion, so its standard errors are
# 9 times too large (fixed on StatsPAI's main branch, unreleased).
#
# **Not covered:** Anscombe residuals (`predict, anscombe`; StatsPAI has
# none) and their plot; `lgamma`, a user-written command for the
# log-gamma model, which is not on SSC (the GLM with a log link is the same
# model).
#
# Original code for this chapter: [`gamma.do`](original/gamma.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp

PARITY_NOTES = {
    "ex6_2_irls": "StatsPAI difference: with weights_as='frequency' StatsPAI 1.47.0 uses the 123 rows, not the 8,942 weighted observations, for N and for the degrees of freedom of the Pearson dispersion; standard errors 9.1 times Stata's (coefficients, deviance and Pearson chi2 match). Fixed on StatsPAI main",
    "ex6_3": "StatsPAI difference: as ex6_2_irls (frequency weights counted as rows)",
}

from glm4_data import read
from hhfit import Fit, gfit

# %% [markdown]
# ## 6.2 Example: reciprocal link
#
# Car insurance claims: average claim on policyholder age, car group and
# vehicle age, weighted by the number of claims, by IRLS.

# %%
claims = read("claims")
f = "y ~ C(pa) + C(cg) + C(va)"
kw = dict(data=claims, family="gamma", weights="number", weights_as="frequency")
fit = sp.glm(f, information="expected", **kw)
ex6_2_irls = gfit(fit, ll=False)
fit.summary()

# %% [markdown]
# ## 6.3 ML estimation
#
# The same model by Newton–Raphson (observed information).

# %%
ex6_3 = gfit(sp.glm(f, **kw), ll=False)

# %% [markdown]
# ## 6.4 Log-gamma models
#
# Survival times of the cancer trial: `glm studytime age i.drug,
# family(gamma) link(log)`, by IRLS and by Newton–Raphson.

# %%
cancer = read("cancer")
f = "studytime ~ age + C(drug)"
first = ["age", "C(drug)[T.2]", "C(drug)[T.3]"]
ex6_4_irls = gfit(sp.glm(f, data=cancer, family="gamma", link="log", information="expected"), first, ll=False)
fit = sp.glm(f, data=cancer, family="gamma", link="log")
ex6_4 = gfit(fit, first, ll=False)
fit.summary()

# %% [markdown]
# ## 6.5 Identity-gamma models

# %%
ex6_5_irls = gfit(sp.glm(f, data=cancer, family="gamma", link="identity", information="expected"), first, ll=False)
ex6_5 = gfit(sp.glm(f, data=cancer, family="gamma", link="identity"), first, ll=False)

# %% [markdown]
# ## 6.6 Using the gamma model for survival analysis
#
# With the scale fixed at 1 the log-gamma GLM is the exponential survival
# model: the same coefficients as `streg ..., distribution(exponential)`
# with opposite signs (Stata's `streg` reports the proportional-hazards
# metric, `sp.survreg` the accelerated-failure-time metric).

# %%
ex6_6_scale1 = gfit(sp.glm(f, data=cancer, family="gamma", link="log", scale=1.0), first, ll=False)
cancer["event"] = 1
# sp.survreg's formula does not take C(): the drug dummies are made by hand
cancer["drug2"] = (cancer["drug"] == 2).astype(int)
cancer["drug3"] = (cancer["drug"] == 3).astype(int)
expo = sp.survreg("studytime ~ age + drug2 + drug3", data=cancer, event="event", dist="exponential")
b = pd.Series(expo.params, dtype=float)
se = pd.Series(expo.std_errors, dtype=float).reindex(b.index)
ex6_6_streg = Fit(-b, se, int(expo.nobs))
expo.summary()
