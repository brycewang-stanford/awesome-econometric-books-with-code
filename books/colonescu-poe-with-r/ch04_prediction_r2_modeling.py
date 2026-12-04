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
# # Chapter 4 — Prediction, R-squared, and Modeling
#
# Colonescu, *Principles of Econometrics with R*, Chapter 4, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# `predict(m, newdata, interval="confidence" | "prediction")` is
# `m.predict(newdata=..., what="confidence" | "prediction")`, which returns
# the fitted value, its standard error (of the mean, or of the forecast:
# Stata `predict, stdp` / `stdf`) and the t-based interval.
# `tseries::jarque.bera.test()` is `sp.estat(m, "normality")`.
#
# Original code for this chapter:
# [`ch04_prediction-r-squared-and-modeling.R`](original/ch04_prediction-r-squared-and-modeling.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from rp_data import read_data, sim
from rpfit import nl, scalars

food = read_data("food")
m1 = sp.regress("food_exp ~ income", data=food)


def interval(m, newdata, what):
    p = m.predict(newdata=newdata, what=what)
    return p["yhat"].iloc[0], p["se"].iloc[0], p["lower"].iloc[0], p["upper"].iloc[0]


# %% [markdown]
# ## 4.1 Forecasting
#
# The forecast of food expenditure at an income of 2,000 dollars, its
# standard error `sqrt(sighat2 + sighat2/N + (x - xbar)^2 var(b2))` and
# the 95% prediction interval; then `predict(..., interval="confidence")`
# and `interval="prediction"` at the same income.

# %%
x20 = pd.DataFrame({"income": [20]})
yhat, sef, lb, ub = interval(m1, x20, "prediction")
_, sem, lbm, ubm = interval(m1, x20, "confidence")
sec4_1 = scalars(yhatx=yhat, sef=sef, lb=lb, ub=ub, se_mean=sem, lwr_conf=lbm, upr_conf=ubm)
print(sec4_1.params)

# %% [markdown]
# ## 4.2 Goodness of fit
#
# `summary(m1)$r.squared` and the `anova(m1)` table: sums of squares of
# the regression and of the residuals, and the F statistic.

# %%
ehat = np.asarray(m1.residuals())
sse = float((ehat ** 2).sum())
sst = float(((food.food_exp - food.food_exp.mean()) ** 2).sum())
sec4_2 = scalars(rsq=m1.r2, ss_income=sst - sse, ss_resid=sse, F=m1.diagnostics["F-statistic"])
print(sec4_2.params)

# %% [markdown]
# ## 4.3 Linear-log model
#
# `lm(food_exp ~ log(income))`; at an income of 1,000 dollars (`x = 10`)
# the marginal effect `b2/x`, the semi-elasticity `b2/100` and the
# elasticity `b2/y` (`sp.nlcom`, Stata `nlcom`).

# %%
sec4_3 = sp.regress("food_exp ~ np.log(income)", data=food)
b2 = "_b[np.log(income)]"
yx = f"(_cons + {b2}*log(10))"
sec4_3_effects = nl(sp.nlcom(sec4_3, f"{b2}/10"), sp.nlcom(sec4_3, f"{b2}/100"),
                    sp.nlcom(sec4_3, f"{b2}/{yx}"))
print(sec4_3.params, sec4_3_effects.params.values)

# %% [markdown]
# ## 4.4 Residuals and diagnostics
#
# Two artificial data sets whose residuals the book plots: `y = 1 + x + e`
# with `x ~ U(0, 10)` (300 observations) and `y = 15 - 4x^2 + e` with `x ~
# U(-2.5, 2.5)` and `sd(e) = 4` (1,000 observations), both fitted by a
# straight line. The draws come from `rp_data.py`. Then the Jarque–Bera
# test of the residuals of the *food* model.

# %%
s = sim("sim_ch04_resid")
d1 = s.dropna().assign(y=lambda d: 1 + d.x1 + d.e1)
sec4_4_lin = sp.regress("y ~ x1", data=d1)
d2 = s.assign(y=lambda d: 15 - 4 * d.x2 ** 2 + d.e2)
sec4_4_quad = sp.regress("y ~ x2", data=d2)
jb = sp.estat(m1, "normality", print_results=False)
sec4_4_jb = scalars(jb=jb["jarque_bera"], p=jb["jb_pvalue"])
print(sec4_4_jb.params)

# %% [markdown]
# The wheat-yield models for Greenough: linear in `time`, cubic
# (`I(time^3)`) and log-linear.

# %%
wheat = read_data("wa_wheat")
sec4_4_wheat_lin = sp.regress("greenough ~ time", data=wheat)
sec4_4_wheat_cubic = sp.regress("greenough ~ I(time**3)", data=wheat)
sec4_6_wheat_log = sp.regress("np.log(greenough) ~ time", data=wheat)

# %% [markdown]
# ## 4.6 Log-linear models
#
# `lm(log(wage) ~ educ, data=cps4_small)`: the growth rate `100*b2`, the
# natural and corrected predictions at 12 years of education
# (`exp(b1 + 12 b2)` and the same times `exp(sighat2/2)`), the marginal
# effect `b2*yhatn`, the generalized R² of a quadratic and of the
# log-linear model, and the 95% prediction interval for the wage at 12
# years, `exp(lnyhat ± tcr*sef)`.

# %%
cps = read_data("cps4_small")
mod5 = sp.regress("np.log(wage) ~ educ", data=cps)
sig2 = float((np.asarray(mod5.residuals()) ** 2).sum() / mod5.df_resid)
b1, b2 = mod5.params["Intercept"], mod5.params["educ"]
yhatn, yhatc = np.exp(b1 + 12 * b2), np.exp(b1 + 12 * b2 + sig2 / 2)
mod4 = sp.regress("wage ~ I(educ**2)", data=cps)
yhat5 = np.exp(b1 + b2 * cps.educ + sig2 / 2)
lnyhat, sef, lo, hi = interval(mod5, pd.DataFrame({"educ": [12]}), "prediction")
sec4_6 = mod5
sec4_6_quad = mod4
sec4_6_pred = scalars(g=100 * b2, yhatn=yhatn, yhatc=yhatc, DyDx=b2 * yhatn,
                      rg4=np.corrcoef(cps.wage, mod4.fitted_values())[0, 1] ** 2,
                      rg5=np.corrcoef(cps.wage, yhat5)[0, 1] ** 2,
                      sef=sef, lowb=np.exp(lo), upb=np.exp(hi))
print(sec4_6_pred.params)

# %% [markdown]
# ## 4.7 The log-log model
#
# The demand for chicken, `lm(log(q) ~ log(p), data=newbroiler)`, and the
# generalized R² of the corrected prediction `exp(b1 + b2 log(p) +
# sighat2/2)`.

# %%
broiler = read_data("newbroiler")
sec4_7 = sp.regress("np.log(q) ~ np.log(p)", data=broiler)
s2 = float((np.asarray(sec4_7.residuals()) ** 2).sum() / sec4_7.df_resid)
yhatc = np.exp(sec4_7.params.iloc[0] + sec4_7.params.iloc[1] * np.log(broiler.p) + s2 / 2)
sec4_7_rgsq = float(np.corrcoef(broiler.q, yhatc)[0, 1] ** 2)
print(sec4_7.params, sec4_7_rgsq)
