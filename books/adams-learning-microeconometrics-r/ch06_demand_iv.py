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
# # Chapter 6 — Demand Estimation with IV
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm_iv(Y, X)` (the book's OLS with bootstrap) | `sp.regress` | `regress` |
# | `lm_iv(Y, X, Z)` (the book's IV with bootstrap) | `sp.ivreg("y ~ [x1 + x2 ~ z1 + z2]")` | `ivregress 2sls y (x1 x2 = z1 z2)` |
#
# The book's `lm_iv` reports the *mean* and standard deviation of 500
# bootstrap replications rather than the estimate and its analytic
# standard error; here the estimates and the usual standard errors are
# compared.
#
# **Skipped.** The Apple Cinnamon Cheerios study (6.5–6.6) uses
# `dominicks.csv`, the Kilts Center's Dominick's scanner data prepared by
# the author; it is not in the book's repositories and is not reproduced.
#
# Original code for this chapter:
# [`LMMwR.R`, lines 1350–1500](original/LMMwR.R#L1350-L1500)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from adm_data import sim
from admfit import scalars

rng = np.random.default_rng(60606)

# %% [markdown]
# ## 6.3 Estimating demand in Hotelling's model — simulation
#
# R: 1,000 markets; quality `v ~ 3 + N(0,1)`, costs `cL ~ 3 + N(0,1)` and
# `cR ~ 9 + N(0,1)`, `beta = 0.25`. The Nash equilibrium prices and the
# left firm's share, keeping markets with positive prices and a share
# strictly inside (0, 1).

# %%
N, beta = 1000, 0.25
dr = sim("ch06_hotelling", pd.DataFrame({"ev": rng.normal(size=N), "ecl": rng.normal(size=N),
                                         "ecr": rng.normal(size=N)}))
v, cL, cR = 3 + dr.ev, 3 + dr.ecl, 9 + dr.ecr
pL = (v + 1 + beta * cR + 2 * beta * cL) / (3 * beta)
pR = (-v - 1 + beta * cL + 2 * beta * cR) / (3 * beta)
xL = (v + 1 - beta * pL + beta * pR) / 2
d = pd.DataFrame({"cL1": cL, "cR1": cR, "pL1": pL, "pR1": pR, "xL1": xL, "v1": v})
d = d[(pL > 0) & (pR > 0) & (xL > 0) & (xL < 1)].copy()
d["dc"], d["dp"] = d.cL1 - d.cR1, d.pL1 - d.pR1
print(len(d))

# %% [markdown]
# ### Cost shifters
#
# R: the reduced form `lm(xL1 ~ I(cL1 - cR1))`, the first stage
# `lm(I(pL1 - pR1) ~ I(cL1 - cR1))`, and their ratio (the Wald estimate of
# the price effect); then OLS and IV of the share on both prices with both
# costs as instruments.
#
# In this equilibrium `pL + pR = cL + cR` exactly. The IV estimator is
# still defined (`Z'X` is invertible), but Stata's `ivregress` checks
# collinearity over regressors and instruments together, drops `cR1` and
# stops with "equation not identified"; the do-file computes the same 2SLS
# estimator in Mata.

# %%
sec6_3_lm1 = sp.regress("xL1 ~ dc", data=d)
sec6_3_lm2 = sp.regress("dp ~ dc", data=d)
sec6_3_wald = scalars(ratio=sec6_3_lm1.params["dc"] / sec6_3_lm2.params["dc"])
print(sec6_3_wald.params)

sec6_3_ols = sp.regress("xL1 ~ pL1 + pR1", data=d)
sec6_3_iv = sp.ivreg("xL1 ~ [pL1 + pR1 ~ cL1 + cR1]", data=d)
print(pd.DataFrame({"OLS coef": sec6_3_ols.params, "OLS se": sec6_3_ols.std_errors,
                    "IV coef": sec6_3_iv.params, "IV se": sec6_3_iv.std_errors}))

# %% [markdown]
# ### Demand shifters
#
# R: `lm(pL1 ~ v1)`; in equilibrium the slope is `1/(3*beta)`, so
# `beta = 1/(3*b1)` and the price effect on the share is `-beta/2`.

# %%
sec6_3_lm_v = sp.regress("pL1 ~ v1", data=d)
b_v = 1 / (3 * sec6_3_lm_v.params["v1"])
sec6_3_beta = scalars(beta_hat=b_v, effect=-b_v / 2)
print(sec6_3_beta.params)
