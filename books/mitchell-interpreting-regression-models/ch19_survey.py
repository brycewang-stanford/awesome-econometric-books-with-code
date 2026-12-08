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
# # Chapter 19 — Complex survey data
#
# Mitchell (2021), Chapter 19, with StatsPAI: NHANES II (`webuse
# nhanes2`) with its sampling weights, strata and primary sampling units.
# `sp.svyglm` fits the models; its result carries no coefficient
# covariance matrix, so `sp.margins`, `sp.lincom` and `sp.test` refuse it,
# and the chapter's `margins` after `svy:` are not reproduced. Stata
# reference run: [`stata/ch19.do`](stata/ch19.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `svyset psu [pweight=finalwgt], strata(strata)` | `sp.svydesign(df, weights="finalwgt", strata="strata", cluster="psu", nest=True)` |
# | `svy: regress bpsystol c.age##i.female` | `sp.svyglm("bpsystol ~ age * C(female)", design)` |
# | `svy: logit highbp c.age##i.female` | `sp.svyglm(..., family="binomial")`, with the weights scaled to mean 1 (see below) |
# | `svy, subpop(female): regress ...` | `sp.svyglm(..., subpop=df["female"] == 1)` |
# | `margins` after `svy:` | not available |

# %%
import statspai as sp

import ivrm_data
from ivrmfit import order

d = ivrm_data.load("nhanes2")
design = sp.svydesign(d, weights="finalwgt", strata="strata", cluster="psu", nest=True)
T = ["age", "C(female)[T.1]", "age:C(female)[T.1]"]

# %% [markdown]
# ## 19.2 Linear regression with survey data
#
# Systolic blood pressure by age and gender.

# %%
fit = sp.svyglm("bpsystol ~ age * C(female)", design)
sec19_2_svyreg = order(fit, T)
fit.tidy()

# %% [markdown]
# The same model for women only, as a subpopulation (the design keeps all
# the PSUs for the variance).

# %%
fit = sp.svyglm("bpsystol ~ age", design, subpop=d["female"] == 1)
sec19_2_subpop = order(fit, ["age"])

# %% [markdown]
# ## 19.3 Logistic regression with survey data
#
# High blood pressure by age and gender. With the NHANES weights as they
# are (2,000 to 80,000), `sp.svyglm(family="binomial")` diverges
# (coefficients near 1e10): its IRLS starting values use the raw weights.
# Logistic coefficients and their linearized standard errors do not
# depend on the scale of the weights, so the weights are divided by their
# mean.

# %%
d["w1"] = d["finalwgt"] / d["finalwgt"].mean()
design1 = sp.svydesign(d, weights="w1", strata="strata", cluster="psu", nest=True)
fit = sp.svyglm("highbp ~ age * C(female)", design1, family="binomial")
sec19_3_svylogit = order(fit, T)
fit.tidy()

# %%
PARITY_NOTES = {"sec19_2_subpop": "StatsPAI 1.48.0 difference: coefficients and standard errors agree, but "
                                  "sp.svyglm(subpop=) sets nobs to the 5436 rows of the subpopulation, while "
                                  "Stata's e(N) is the 10351 rows of the design (e(N_sub) holds 5436)"}
