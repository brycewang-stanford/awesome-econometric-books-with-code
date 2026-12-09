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
# `sp.svyglm` fits the models; its result carries the design-based
# covariance matrix, so `sp.margins`, `sp.lincom` and `sp.test` work after
# it. Stata reference run: [`stata/ch19.do`](stata/ch19.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `svyset psu [pweight=finalwgt], strata(strata)` | `sp.svydesign(df, weights="finalwgt", strata="strata", cluster="psu", nest=True)` |
# | `svy: regress bpsystol c.age##i.female` | `sp.svyglm("bpsystol ~ age * C(female)", design)` |
# | `svy: logit highbp c.age##i.female` | `sp.svyglm(..., family="binomial")` |
# | `svy, subpop(female): regress ...` | `sp.svyglm(..., subpop=df["female"] == 1)` |
# | `margins female, dydx(age)` after `svy:` | `sp.margins(fit, d, variables=["age"], at={"female": 0})`, one level at a time |

# %%
import statspai as sp

import ivrm_data
from ivrmfit import grid, mg, order, points, slopes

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
# The slope of age for each gender, and predicted blood pressure at ages 30
# and 50 (`margins female, dydx(age)`, `margins, at(age=(30 50) female=(0 1))`).

# %%
sec19_2_slopes = mg(slopes(fit, d, "age", grid(female=[0, 1])))
sec19_2_at = mg(points(fit, d, grid(age=[30, 50], female=[0, 1])))

# %% [markdown]
# The same model for women only, as a subpopulation (the design keeps all
# the PSUs for the variance).

# %%
fit = sp.svyglm("bpsystol ~ age", design, subpop=d["female"] == 1)
sec19_2_subpop = order(fit, ["age"])

# %% [markdown]
# ## 19.3 Logistic regression with survey data
#
# High blood pressure by age and gender, with the NHANES weights as they
# are (2,000 to 80,000).

# %%
fit = sp.svyglm("highbp ~ age * C(female)", design, family="binomial")
sec19_3_svylogit = order(fit, T)
fit.tidy()

# %% [markdown]
# **`sp.margins` after a binomial `sp.svyglm` is on the wrong scale.** It
# returns the slope of the linear index (the logit coefficient), not of the
# probability, without a warning; see the parity notes.

# %%
sec19_3_slopes = mg(slopes(fit, d, "age", grid(female=[0, 1])))

# %%
PARITY_NOTES = {
    "sec19_2_subpop": "StatsPAI 1.48.0 difference: coefficients and standard errors agree, but "
                      "sp.svyglm(subpop=) sets nobs to the 5436 rows of the subpopulation, while "
                      "Stata's e(N) is the 10351 rows of the design (e(N_sub) holds 5436)",
    "sec19_3_slopes": "StatsPAI problem: sp.margins after sp.svyglm(family=\"binomial\") works on the linear "
                      "index, not the probability, and says nothing: dy/dx of age is 0.0370 for men (the "
                      "logit coefficient) against Stata's 0.00839; the coefficients themselves agree "
                      "(sec19_3_svylogit)",
}
