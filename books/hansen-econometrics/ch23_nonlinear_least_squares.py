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
# # Chapter 23 — Nonlinear Least Squares
#
# Hansen, *Econometrics*, Chapter 23: a Box–Cox regression (AJR), a CES
# production function (Papageorgiou, Saam and Schulte 2017) and a regression
# kink (Reinhart and Rogoff 2010). The do-file
# [`stata/ch23.do`](stata/ch23.do) runs the author's `chapter23.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. `sp.nls` takes the
# model as a Python function of the parameters.
#
# Original code for this chapter: [`chapter23.do`](original/chapter23.do) and
# the figure programs [`figure23_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data
from hfit import Fit

# weak-instrument, collinearity and data-type notices repeat many times
warnings.filterwarnings("ignore")


def stata_names(r, order):
    """nl's parameter names, as exported from e(b) (/name)."""
    labels = [f"__{p}" for p in order]
    return Fit(pd.Series(r.params[order].to_numpy(), index=labels),
               pd.Series(r.std_errors[order].to_numpy(), index=labels), nobs=int(r.nobs))


# %% [markdown]
# ## Box–Cox
#
# ```stata
# nl (risk = {b0} + {b1}*((x^{lambda})-1)/{lambda}), initial(b0 0 b1 1 lambda 1) r
# ```

# %%
ajr = read_data("AJR2001")
ajr["x"] = np.exp(ajr.logmort0)
r = sp.nls(lambda b, d: b["b0"] + b["b1"] * (d.x ** b["lambda_"] - 1) / b["lambda_"], ajr, y="risk",
           start=dict(b0=0.0, b1=1.0, lambda_=1.0), vce="robust")
print(r.summary())
sec23_6_boxcox = stata_names(r, ["b0", "b1", "lambda_"])

# %% [markdown]
# ## CES production function, standard errors clustered by country

# %%
pss = read_data("PSS2017")
pss["y"] = np.log(pss.EG_total)
pss["x1"], pss["x2"] = pss.EC_c, pss.EC_d


def ces(b, d):
    return b["beta"] + (b["nu"] / b["rho"]) * np.log(b["alpha"] * d.x1 ** b["rho"]
                                                      + (1 - b["alpha"]) * d.x2 ** b["rho"])


r = sp.nls(ces, pss, y="y", start=dict(beta=0.0, nu=1.0, rho=0.4, alpha=0.5), cluster="country")
print(r.summary())
sec23_7_ces = stata_names(r, ["beta", "nu", "rho", "alpha"])

# %% [markdown]
# ## A regression kink: public debt and growth

# %%
rr = read_data("RR2010").sort_values("year")
rr["gdp1"], rr["debt1"] = rr.gdp.shift(), rr.debt.shift()
rr = rr[rr.year != 1791]


def kink(b, d):
    u = d.debt1 - b["c"]
    return b["b1"] * u * (d.debt1 < b["c"]) + b["b2"] * u * (d.debt1 > b["c"]) + b["b3"] * d.gdp1 + b["b4"]


r = sp.nls(kink, rr, y="gdp", start=dict(b1=0.03, b2=-0.07, b3=0.28, b4=3.8, c=43.0), vce="robust")
print(r.summary())
sec23_8_kink = stata_names(r, ["b1", "c", "b2", "b3", "b4"])

# %%
PARITY_NOTES = {
    "sec23_8_kink": "the sum of squares is not differentiable in the kink point c, and both optimizers stop "
                    "short of the minimum (3,738.2673 on a grid): StatsPAI 3,738.2688, Stata 3,738.2706",
}
