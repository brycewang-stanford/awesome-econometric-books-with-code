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
# # Chapter 20 — Duration Analysis
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch20.do`](stata/ch20.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch20.txt`](original/ch20.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


from wcsfit import Fit

# %% [markdown]
# ## Example 20.5 — Time to return to prison (Weibull)
#
# ```stata
# stset durat, failure(cens = 0)
# streg workprg priors tserved felon alcohol drugs black married educ age, dist(weibull) nohr
# ```
# `sp.survreg` estimates the accelerated-failure-time form; Stata's `nohr`
# proportional-hazard coefficient is −b_AFT/σ, obtained with `sp.nlcom`
# (delta method).

# %%
r = read_data("recid")
r["event"] = (r.cens == 0).astype(float)
xr = ["workprg", "priors", "tserved", "felon", "alcohol", "drugs", "black", "married", "educ", "age"]
m = sp.survreg(data=r, duration="durat", event="event", x=xr, dist="weibull")
print(m.summary())
terms = xr + ["_cons"]
out = [sp.nlcom(m, f"-_b[{t}]/exp(_b[log(sigma)])") for t in terms]
ex20_5 = Fit(pd.Series([o["estimate"] for o in out], index=terms), pd.Series([o["se"] for o in out], index=terms),
             nobs=len(r))
ex20_5_p = float(np.exp(-m.params["log(sigma)"]))
ex20_5_ll = m.model_info["ll_log_time"]
print(pd.DataFrame({"hazard coefficient": ex20_5.params, "se": ex20_5.std_errors}).round(5))
