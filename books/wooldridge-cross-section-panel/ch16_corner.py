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
# # Chapter 16 — Corner Solution Outcomes and Censored Regression
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch16.do`](stata/ch16.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch16.txt`](original/ch16.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


from scipy.stats import norm
from wcsfit import Fit

mroz = read_data("mroz")
xh = ["nwifeinc", "educ", "exper", "expersq", "age", "kidslt6", "kidsge6"]
F = "hours ~ " + " + ".join(xh)

# %% [markdown]
# ## Example 16.3 — Annual hours of married women
#
# ```stata
# reg hours $x
# tobit hours $x, ll(0)
# gen yhat = normal(xb/se)*xb + se*normalden(xb/se)      // E(y|x)
# reg hours yhat
# tobit hours $x unem city, ll(0)
# ```

# %%
ex16_3_ols = sp.regress(F, data=mroz)
ex16_3_ols_r2 = ex16_3_ols.r2


def tfit(t, xs):
    d = t.detail.set_index("variable")
    src, names = xs + ["Intercept" if "Intercept" in d.index else "const"], xs + ["_cons"]  # const up to 1.47.0
    return Fit(pd.Series(d.coefficient[src].to_numpy(), index=names), pd.Series(d.se[src].to_numpy(), index=names),
               nobs=int(t.model_info.get("n_censored", 0) + t.model_info.get("n_uncensored", 0)))


t = sp.tobit(mroz, formula=F, ll=0)
print(t.summary())
ex16_3_tobit = tfit(t, xh)
ex16_3_sigma = float(t.model_info["sigma"])
ex16_3_ll = t.model_info["log_likelihood"]
xb = t.params["Intercept"] + sum(t.params[v] * mroz[v] for v in xh)
s = ex16_3_sigma
mroz["yhat"] = norm.cdf(xb / s) * xb + s * norm.pdf(xb / s)
ex16_3_fit = sp.regress("hours ~ yhat", data=mroz)
ex16_3_tobit_r2 = ex16_3_fit.r2
more = xh + ["unem", "city"]
t2 = sp.tobit(mroz, formula="hours ~ " + " + ".join(more), ll=0)
ex16_3_more = tfit(t2, more)
ex16_3_more_ll = t2.model_info["log_likelihood"]
print(f"R2: OLS {ex16_3_ols_r2:.4f}, tobit E(y|x) {ex16_3_tobit_r2:.4f}")
