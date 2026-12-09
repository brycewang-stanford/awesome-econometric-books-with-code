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
# # Chapter 16 — Nonlinear Optimization Methods
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 16,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch16.do`](stata/ch16.do) runs the authors' `mus216opt.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Doctor visits of
# young adults (MEPS 2002).
#
# Stata's `ml` takes a program that returns each observation's
# log-likelihood; `sp.mle` takes a Python function that does the same and
# reports observed-information, robust or cluster-robust standard errors.
# Left out: the Newton–Raphson and gradient iterations written in Mata
# (16.2–16.3), the collinearity and simulation checks of 16.6, the `lf1`,
# `lf2`, `d2` and `gf0` evaluators, which return the same estimates with
# analytical derivatives, and the Mata `optimize()` GMM of 16.8 (the same
# estimator as `gmm, onestep` in chapter 13).
#
# Original code for this chapter:
# [`mus216opt.do`](original/mus216opt.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.special import gammaln
from mus_data import read_data
from musfit import Fit

meps = read_data("mus210mepsdocvisyoung")
d = meps[meps.year02 == 1].reset_index(drop=True)
xs = ["private", "chronic", "female", "income"]
y = d.docvis.to_numpy(float)
Xm = np.column_stack([d[v].to_numpy(float) for v in xs] + [np.ones(len(d))])
start = dict.fromkeys(xs + ["_cons"], 0.0)


def eq(res, names, labels):
    return Fit(pd.Series(res.params[names].to_numpy(), index=labels),
               pd.Series(res.std_errors[names].to_numpy(), index=labels), nobs=len(d))


# %% [markdown]
# ## 16.5 — The `ml` command, method `lf`
#
# ```stata
# program lfpois
#     args lnf theta1
#     ...
#     qui replace `lnf' = -`mu' + `y'*`theta1' - `lnyfact'
# end
# ml model lf lfpois (docvis = private chronic female income), vce(robust)
# ml maximize
# ml model lf lfpois (docvis = private chronic female income), vce(cluster age)
# ml model lf lfnb (docvis = private chronic female income) (), vce(robust)
# ml model lf lfnls (docvis = private chronic female income), vce(robust)
# ```

# %%
def lfpois(b, data):
    xb = Xm @ b
    return -np.exp(xb) + y * xb - gammaln(y + 1)


sec16_5_lfpois = sp.mle(lfpois, start=start, data=d, vce="robust")
print(sec16_5_lfpois.summary())
sec16_5_lfpois_cl = sp.mle(lfpois, start=start, data=d, cluster="age")


def lfnb(t, data):
    xb, a = Xm @ t[:-1], t[-1]
    mu = np.exp(xb)
    return (gammaln(y + 1 / a) - gammaln(1 / a) - gammaln(y + 1) - (y + 1 / a) * np.log(1 + a * mu)
            + y * np.log(a) + y * np.log(mu))


nb = sp.mle(lfnb, start={**start, "alpha": 1.0}, data=d, vce="robust")
sec16_5_lfnb = eq(nb, xs + ["_cons", "alpha"], [f"eq1_{v}" for v in xs + ["_cons"]] + ["eq2__cons"])
print(nb.summary())


def lfnls(b, data):
    return -(y - np.exp(Xm @ b)) ** 2


sec16_5_lfnls = sp.mle(lfnls, start=start, data=d, vce="robust")

# %% [markdown]
# ## 16.7 — Method `d0`: default (observed-information) standard errors
#
# ```stata
# ml model d0 d0pois (docvis = private chronic female income)
# ml maximize, nolog
# ```

# %%
sec16_7_d0pois = sp.mle(lfpois, start=start, data=d, vce="oim")
print(sec16_7_d0pois.summary())
