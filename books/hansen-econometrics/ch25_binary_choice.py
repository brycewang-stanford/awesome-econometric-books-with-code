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
# # Chapter 25 — Binary Choice
#
# Hansen, *Econometrics*, Chapter 25: the probability of marriage for young
# men in the March 2009 CPS, logit and probit with average marginal effects.
# The do-file [`stata/ch25.do`](stata/ch25.do) runs the author's
# `chapter25.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`chapter25.do`](original/chapter25.do),
# [`chapter25.R`](original/chapter25.R) and the figure programs
# [`figure25_*.R`](original/) ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data
from hfit import Fit, mg

cps = read_data("cps09mar")
m = cps[(cps.female == 0) & (cps.age <= 35)].copy()
m["married"] = (m.marital <= 4).astype(float)
m["black"] = (m.race == 2).astype(float)
m["asian"] = (m.race == 4).astype(float)
f = "married ~ age + education + black + asian + hisp + C(region)"
xv = ["age", "education", "black", "asian", "hisp"]


def stata_order(r):
    reg = [t for t in r.params.index if t.startswith("C(region)")]
    const = next(c for c in ("_cons", "Intercept", "const") if c in r.params.index)
    terms = xv + reg + [const]
    labels = xv + reg + ["_cons"]
    return Fit(pd.Series(r.params[terms].to_numpy(), index=labels),
               pd.Series(r.std_errors[terms].to_numpy(), index=labels), nobs=int(r.nobs))


# %%
logit = sp.logit(f, data=m, robust="robust")
print(logit.summary())
sec25_6_logit = stata_order(logit)
sec25_6_logit_ame = mg(sp.margins(logit, m, variables=xv + ["region"]))
probit = sp.probit(f, data=m, robust="robust")
sec25_6_probit = stata_order(probit)
sec25_6_probit_ame = mg(sp.margins(probit, m, variables=xv + ["region"]))
print(sp.margins(probit, m, variables=xv + ["region"]))
