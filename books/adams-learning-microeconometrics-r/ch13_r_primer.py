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
# # Appendix B — Statistical Programming in R
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# The appendix teaches R itself (vectors, lists, loops, functions); only
# its "Statistics" section estimates anything. Its data are simulated:
# `a = 1, ..., 1000`, `c = 2 - 3a + e`, written to `x.csv`.
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(c ~ a, data = x)`, `optim(..., fn = f_ols)` | `sp.regress` | `regress` |
# | `glm(c > -1500 ~ a, family = binomial(link = probit))` | `sp.probit` | `probit` |
#
# Original code for this chapter:
# [`LMMwR.R`, lines 2919–3396](original/LMMwR.R#L2919-L3396)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from adm_data import sim
from admfit import q7, scalars

rng = np.random.default_rng(131313)

# %% [markdown]
# ## B.4 Statistics
#
# R: summary statistics of `a`, the regression of `c` on `a`, and a probit
# of `c > -1500`. That outcome is true for `a` up to about 500, and with
# these draws exactly for `a <= 500`: the data are completely separated and
# the probit has no maximum-likelihood estimate. R's `glm` stops with
# warnings at huge coefficients. Stata's `probit` refuses ("a <= 500
# predicts data perfectly", r(2000)), and so does `sp.probit`, in the same
# words. `perfect_prediction="keep"` fits the model as R does, warns
# ("Complete separation detected ... should not be interpreted") and returns
# the optimizer's stopping point. The probit is therefore shown, not compared.

# %%
x = sim("ch13_x", pd.DataFrame({"a": np.arange(1, 1001, dtype=float), "e": rng.normal(size=1000)}))
x["c"] = 2 - 3 * x.a + x.e
sec13_4_summary = scalars(mean=x.a.mean(), sd=x.a.std(ddof=1),
                          **{f"q{k * 20}": q7(x.a, k / 5) for k in range(1, 6)}, mean_c=x.c.mean())
sec13_4_lm1 = sp.regress("c ~ a", data=x)
x["hi"] = (x.c > -1500).astype(float)
glm1 = sp.probit("hi ~ a", data=x, perfect_prediction="keep")
print(sec13_4_lm1.params, glm1.params)
