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
# # Chapter 4 — Analysis of fit: marginal effects
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Section 4.7, with StatsPAI. Stata reference run:
# [`stata/ch04.do`](stata/ch04.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm outwork age i.kids, family(binomial)` | `sp.glm("outwork ~ age + C(kids)", data=d, family="binomial")` |
# | `margins, dydx(*) atmeans` | `sp.margins(fit, data=d, method="mem")` |
# | `margins, dydx(*)` | `sp.margins(fit, data=d)` (average marginal effects) |
# | `margins, dydx(kids)` | `sp.margins(fit, data=d, variables=["kids"])` |
#
# For a factor variable (`i.kids`, `i.outwork`) both sides give the
# discrete change from the base level, not a derivative.
#
# Original code for this chapter: [`gof.do`](original/gof.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from glm4_data import read
from hhfit import gfit, mg

rwm = read("rwm1984")

# %% [markdown]
# ## 4.7.1 Marginal effects for a logistic GLM
#
# `glm outwork age i.kids, family(binomial)`: marginal effects at the means
# and average marginal effects.

# %%
logit = sp.glm("outwork ~ age + C(kids)", data=rwm, family="binomial")
ex4_7_logit = gfit(logit, ["age", "C(kids)[T.1]"])
ex4_7_logit_mem = mg(sp.margins(logit, data=rwm, method="mem"), ["age", "1.kids"])
ex4_7_logit_ame = mg(sp.margins(logit, data=rwm), ["age", "1.kids"])
sp.margins(logit, data=rwm, method="mem")

# %% [markdown]
# ## 4.7.1 Marginal effects for a Poisson GLM
#
# `glm docvis i.outwork age, family(poisson)`.

# %%
pois = sp.glm("docvis ~ C(outwork) + age", data=rwm, family="poisson")
ex4_7_pois = gfit(pois, ["C(outwork)[T.1]", "age"])
ex4_7_pois_mem = mg(sp.margins(pois, data=rwm, method="mem"), ["1.outwork", "age"])
ex4_7_pois_ame = mg(sp.margins(pois, data=rwm), ["1.outwork", "age"])
sp.margins(pois, data=rwm)

# %% [markdown]
# ## 4.7.2 Discrete change for GLMs
#
# `glm docvis i.outwork i.kids, family(poisson)`, then the discrete change
# of `kids` at the means and averaged over the sample; the same for the
# logistic model of `outwork`.

# %%
pois2 = sp.glm("docvis ~ C(outwork) + C(kids)", data=rwm, family="poisson")
ex4_7_pois2 = gfit(pois2, ["C(outwork)[T.1]", "C(kids)[T.1]"])
ex4_7_pois2_kids_mem = mg(sp.margins(pois2, data=rwm, variables=["kids"], method="mem"))
ex4_7_pois2_kids_ame = mg(sp.margins(pois2, data=rwm, variables=["kids"]))
ex4_7_logit_kids_ame = mg(sp.margins(logit, data=rwm, variables=["kids"]))
ex4_7_logit_kids_mem = mg(sp.margins(logit, data=rwm, variables=["kids"], method="mem"))
sp.margins(pois2, data=rwm, variables=["kids"])
