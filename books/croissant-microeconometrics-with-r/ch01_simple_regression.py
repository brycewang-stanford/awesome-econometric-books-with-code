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
# # Chapter 1 — Simple linear regression model
#
# Croissant, *Microeconometrics with R* (2025), Chapter 1, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `group_by() %>% summarise(mean())` | pandas `groupby().mean()` | `tabstat, by()` |
# | `lm(sr ~ h, prtime)` | `sp.regress("sr ~ h", data=prtime)` | `regress sr h` |
# | `- int / slope`, `1 / slope + ahat` | `sp.nlcom` | `nlcom` |
#
# Not compared: the drawings, the vector-algebra figure, and Section 1.6
# (simulations with R's random number generator, which illustrate the
# sampling distribution of the OLS slope; no estimator is involved).
#
# Original code for this chapter:
# [`simple_regression.qmd`](original/chapters/simple_regression.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mx_data import read_data
from mxfit import scalars, lc, resid, fitted

# %% [markdown]
# ## 1.1 Conditional expectation and covariance
#
# Birth weight of babies of smoking and non-smoking mothers, and the income
# of adoptees by years of education (12 to 15).

# %%
birthwt = read_data("birthwt")
birthwt["smoke"] = (birthwt.cigarettes > 0).astype(float)
cm = birthwt.groupby("smoke").birthwt.mean()
ex1_1_smoke = scalars(nonsmoker=cm[0.0], smoker=cm[1.0], beta=cm[1.0] - cm[0.0])
print(cm)

adoptees = read_data("adoptees")
adoptees = adoptees[(adoptees.educ >= 12) & (adoptees.educ <= 15)]
inc = adoptees.groupby("educ").income.mean()
ex1_1_adoptees = scalars(**{f"educ{int(k)}": v for k, v in inc.items()})
print(inc)

# %% [markdown]
# ## 1.2 Model and data set
#
# Rail and air traffic between Paris and 13 French towns: the share of
# rail `sr` and the threshold value of time `h` (euros per hour) at which
# a traveller is indifferent between train and plane. Towns with a rail
# share of 0.75 or more are dropped.

# %%
prtime = read_data("price_time")
prtime.columns = ["town", "qr", "qa", "pr", "pa", "tr", "ta"]
prtime["sr"] = prtime.qr / (prtime.qr + prtime.qa)
ex1_2_sr = scalars(mean=prtime.sr.mean(), min=prtime.sr.min(), max=prtime.sr.max())
prtime["h"] = (prtime.pa - prtime.pr) / ((prtime.tr - prtime.ta) / 60)
ex1_2_h = scalars(mean=prtime.h.mean(), min=prtime.h.min(), max=prtime.h.max())
prtime = prtime[prtime.sr < 0.75].reset_index(drop=True)
print(prtime.round(3))

# %% [markdown]
# ## 1.3 Computation of the OLS estimator
#
# The moments of the sample (`N` divisor for the standard deviations and
# the covariance, as in the book) and the slope `Sxy / Sxx`.

# %%
N = len(prtime)
xb, yb = prtime.h.mean(), prtime.sr.mean()
Sxx = ((prtime.h - xb) ** 2).sum()
Syy = ((prtime.sr - yb) ** 2).sum()
Sxy = ((prtime.h - xb) * (prtime.sr - yb)).sum()
sx, sy = np.sqrt(Sxx / N), np.sqrt(Syy / N)
sxy = Sxy / N
ex1_3_moments = scalars(N=N, xb=xb, yb=yb, Sxx=Sxx, Syy=Syy, Sxy=Sxy, sx=sx, sy=sy,
                        sxy=sxy, rxy=sxy / (sx * sy))
hbeta = Sxy / Sxx
ex1_3_hand = scalars(slope=hbeta, intercept=yb - hbeta * xb)
ex1_3_hand.params

# %% [markdown]
# ## 1.5 Computation with R
#
# R: `pxt <- lm(sr ~ h, prtime)`. Stata: `regress sr h`.

# %%
ex1_5_lm = sp.regress("sr ~ h", data=prtime)
print(ex1_5_lm.summary())
e = resid(ex1_5_lm)
ex1_5_deviance = scalars(n=ex1_5_lm.nobs, deviance=float((e ** 2).sum()))

# %% [markdown]
# The structural parameters of the uniform distribution of the value of
# time, `a = - alpha / beta` and `b = 1 / beta + a`; the book computes the
# point values, `sp.nlcom` adds delta-method standard errors.

# %%
ex1_5_ahat = lc(sp.nlcom(ex1_5_lm, "-_b[Intercept]/_b[h]"))
ex1_5_bhat = lc(sp.nlcom(ex1_5_lm, "1/_b[h] - _b[Intercept]/_b[h]"))
ex1_5_ahat.params, ex1_5_bhat.params

# %% [markdown]
# Errors for the "true" values `alpha = -0.2`, `beta = 0.032`, and the OLS
# residuals: the residuals sum to zero, are uncorrelated with `x` and the
# fitted values, and have a smaller standard deviation than the errors.

# %%
eps = prtime.sr - (-0.2 + 0.032 * prtime.h)
hat_eps = e
hat_y = fitted(ex1_5_lm)
ex1_5_errors = scalars(sum_eps=eps.sum(), sum_eps_x=(eps * prtime.h).sum(),
                       sum_eps_yhat=(eps * hat_y).sum(), sd_eps=eps.std(ddof=1),
                       sd_hat_eps=hat_eps.std(ddof=1))
ex1_5_errors.params
