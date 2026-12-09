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
# # Chapter 12 — The Student t likelihood (Figures 12.4, 12.6)
#
# Hansen, *Probability and Statistics for Economists*, Chapter 12, Figures
# 12.4 and 12.6: the Student t model for demeaned log wages of Hispanic
# women with 10 to 15 years of experience, with degrees of freedom $r$ and
# scale $v$. The program `figure12_4.R` starts from the method-of-moments
# values, searches a grid ($r$ = 2.2, 2.4, …, 20; $v$ = 0.100, 0.101, …,
# 0.500), and takes three Newton steps with the analytic gradient and
# Hessian. Do-file [`stata/ch12.do`](stata/ch12.do).
#
# The book's grid search and Newton steps are written in NumPy (and in Mata
# on the Stata side). The maximum likelihood estimate is then obtained two
# ways: with StatsPAI 1.48.0's `sp.mle` (the analogue of `mlexp`; the
# per-observation log likelihood, the analytic scores, standard errors from
# the observed information), compared with Stata's `mlexp`; and as the
# just-identified GMM problem whose moments are the two scores, with
# `sp.gmm` (robust standard errors), compared with Stata's `gmm` on the same
# moments.
#
# Original code for this chapter: the figure programs
# [`figure12_*.R`](original/) ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from hps_data import cps
from hpsfit import est, scalars
from scipy.special import digamma, gammaln, polygamma

warnings.filterwarnings("ignore")

d = cps()
hisp = d[(d.hisp == 1) & (d.female == 1) & (d.experience <= 15) & (d.experience >= 10)].reset_index(drop=True)
y = (hisp.lwage - hisp.lwage.mean()).to_numpy()
hisp["y"] = y
n = len(y)
print(n)

# %% [markdown]
# ## Method-of-moments starting values

# %%
mu4 = np.mean(y ** 4)
v = y.var(ddof=1)
ex12_4_mom = scalars(v2=mu4 * v / (2 * mu4 - 3 * v ** 2), r=(4 * mu4 - 6 * v ** 2) / (mu4 - 3 * v ** 2))
print(ex12_4_mom.params)

# %% [markdown]
# ## The negative log likelihood, its gradient and Hessian (as in the program)

# %%
def like(b):
    r, v = b
    return (n / 2) * np.log(np.pi * v * r) - n * gammaln((1 + r) / 2) + n * gammaln(r / 2) \
        + ((1 + r) / 2) * np.sum(np.log(1 + y ** 2 / (v * r)))


def grad(b):
    r, v = b
    y2 = y ** 2
    gv = n / (2 * v) - ((r + 1) / (2 * r * v ** 2)) * np.sum(y2 / (1 + y2 / (r * v)))
    gr = (n / 2) * (1 / r - digamma((r + 1) / 2) + digamma(r / 2)) + 0.5 * np.sum(np.log(1 + y2 / (r * v))) \
        - ((r + 1) / (2 * v * r ** 2)) * np.sum(y2 / (1 + y2 / (r * v)))
    return np.array([gr, gv])


def hess(b):
    r, v = b
    y2 = y ** 2
    X2 = np.sum(y2 / (1 + y2 / (r * v)))
    X4 = np.sum((y2 / (1 + y2 / (r * v))) ** 2)
    tg = lambda z: polygamma(1, z)
    H = np.zeros((2, 2))
    H[0, 0] = -X4 * (1 + 1 / r) / (r * (r * v) ** 2) / 2 + X2 / v / r ** 3 - n / 2 / r ** 2 \
        - n * tg((r + 1) / 2) / 4 + n * tg(r / 2) / 4
    H[1, 0] = H[0, 1] = X2 / 2 / (r * v) ** 2 - X4 * (1 / r ** 2 + 1 / r ** 3) / 2 / v ** 3
    H[1, 1] = -n / (2 * v * v) + X2 * (1 + 1 / r) / v ** 3 - X4 * (1 / r + 1 / r ** 2) / v ** 4 / 2
    return H


def newt(b):
    return b - np.linalg.solve(hess(b), grad(b))


# %% [markdown]
# ## Figure 12.4 — Grid search and three Newton steps

# %%
rs = np.round(np.arange(2.2, 20.0001, 0.2), 10)
vs = np.round(np.arange(0.1, 0.5000001, 0.001), 10)
ff = np.array([[like((r_, v_)) for v_ in vs] for r_ in rs])
i, j = np.unravel_index(np.argmin(ff), ff.shape)
x0 = np.array([rs[i], vs[j]])
ex12_4_grid = scalars(r0=x0[0], v0=x0[1], like0=ff[i, j])
x3 = newt(newt(newt(x0)))
ex12_4_newton = scalars(r=x3[0], v=x3[1], like=like(x3))
print(ex12_4_grid.params, ex12_4_newton.params, sep="\n")

# %% [markdown]
# ## Maximum likelihood estimate
#
# ```stata
# mlexp (lngamma(({r}+1)/2) - lngamma({r}/2) - 0.5*ln(_pi*{v}*{r})  ///
#        - (({r}+1)/2)*ln(1 + y^2/({v}*{r}))), from(r 4 v 0.2)
# ```

# %%
def scores(theta, data):
    r, v = theta
    y2 = data["y"].to_numpy() ** 2
    q = 1 + y2 / (v * r)
    sr = -1 / (2 * r) + 0.5 * digamma((r + 1) / 2) - 0.5 * digamma(r / 2) - 0.5 * np.log(q) \
        + ((r + 1) / 2) * (y2 / (v * r ** 2)) / q
    sv = -1 / (2 * v) + ((r + 1) / 2) * (y2 / (v ** 2 * r)) / q
    return np.column_stack([sr, sv])


def loglik(theta, data):
    r, v = theta
    y2 = data["y"].to_numpy() ** 2
    return gammaln((r + 1) / 2) - gammaln(r / 2) - 0.5 * np.log(np.pi * v * r) \
        - ((r + 1) / 2) * np.log(1 + y2 / (v * r))


m = sp.mle(loglik, {"r": 4.0, "v": 0.2}, data=hisp, gradient=scores)
ex12_4_mle = est(["r", "v"], m.params, m.std_errors)
print(m.params.values, m.std_errors.values)

# %% [markdown]
# ## The same estimate as a GMM problem in the scores
#
# ```stata
# gmm (-1/(2*{r}) + 0.5*digamma(({r}+1)/2) - 0.5*digamma({r}/2)               ///
#      - 0.5*ln(1 + y^2/({v}*{r})) + (({r}+1)/2)*(y^2/({v}*{r}^2))/(1 + y^2/({v}*{r}))) ///
#     (-1/(2*{v}) + (({r}+1)/2)*(y^2/({v}^2*{r}))/(1 + y^2/({v}*{r}))),           ///
#     onestep winitial(identity) vce(robust)
# ```

# %%
g = sp.gmm(scores, x3, data=hisp, method="onestep", se="robust", param_names=["r", "v"])
ex12_4_gmm = est(["r", "v"], g.params, g.std_errors)
print(g.params.values, g.std_errors.values)
