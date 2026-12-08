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
# # Chapter 2 — Introduction to `ml`: normal, probit and Weibull models
#
# Pitblado, Poi and Gould, *Maximum Likelihood Estimation with Stata*
# (5th ed., 2024), Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do), which runs the book's own
# likelihood evaluators (`ml model lf mynormal_lf ...`) and checks each
# against Stata's built-in command for the same model.
#
# The book teaches how to *write* a likelihood for Stata's `ml`. StatsPAI
# has no user-supplied-likelihood interface (no `ml`/`mlexp`), so each model
# the book's evaluators define is fitted with the StatsPAI function for that
# model, and the estimates are checked against the evaluator's maximum.
#
# | Book (Stata `ml`) | Built-in Stata | StatsPAI |
# |---|---|---|
# | `ml model lf mynormal_lf (mpg = weight displacement) /lnsigma` | `regress` (σ with divisor N − k) | `sp.glm(..., family="gaussian", scale=RSS/N)` |
# | `ml model lf myprobit_lf (foreign = mpg weight)` | `probit` | `sp.probit` |
# | `ml model lf myweibull_lf (lneta: studytime died = i.drug age) /lngamma` | `streg ..., distribution(weibull) time` | `sp.survreg(..., dist="weibull")` |
#
# **ML scale.** `ml` reports the ML variance σ̂² = RSS/N and observed-
# information standard errors; OLS divides by N − k. `sp.glm` with the
# Gaussian family and `scale=RSS/N` gives the ML standard errors, and
# `sp.regress` the OLS ones (both are compared).
#
# **Weibull parameterisation.** `myweibull_lf` is the accelerated-failure-
# time form, ln η = xβ, with shape p = exp(lngamma); `sp.survreg` reports
# the same β and log(σ) = −ln p.
#
# **Not covered.** The heteroskedastic normal model of the chapter
# (`(lnsigma: price)`, Stata's `hetregress`): StatsPAI has no regression
# with a model for the variance. The nonlinear model of `mynonlin_lf`
# (`y = θ1 + θ2·X3^θ3`): the book's data for it are not among its files.
#
# Original code for this chapter:
# [`mynormal_lf.ado`](original/mynormal_lf.ado),
# [`mynormal1_lf.ado`](original/mynormal1_lf.ado),
# [`myprobit_lf.ado`](original/myprobit_lf.ado),
# [`myweibull_lf.ado`](original/myweibull_lf.ado)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from ml5_data import read
from mlfit import fit

# %% [markdown]
# ## Linear regression by maximum likelihood
#
# ```stata
# sysuse auto
# ml model lf mynormal_lf (mpg = weight displacement) /lnsigma
# ml maximize
# ```

# %%
auto = read("auto")
ex2_2_ols = sp.regress("mpg ~ weight + displacement", data=auto)
resid = np.asarray(ex2_2_ols.residuals() if callable(ex2_2_ols.residuals)
                   else ex2_2_ols.residuals)
N = ex2_2_ols.nobs
sigma2_ml = float(resid @ resid) / N                     # ML variance, divisor N
ex2_1_normal = sp.glm("mpg ~ weight + displacement", data=auto, family="gaussian",
                     scale=sigma2_ml)
ex2_1_lnsigma = np.log(np.sqrt(sigma2_ml))
ex2_1_sigma = np.sqrt(sigma2_ml)                   # mynormal1_lf: /sigma
print(ex2_1_normal.summary())
print(f"lnsigma = {ex2_1_lnsigma:.6f}, sigma = {ex2_1_sigma:.6f}")

# %% [markdown]
# The same model by OLS (Stata: `regress mpg weight displacement`): the
# same coefficients, standard errors larger by √(N/(N − k)) = √(74/71).

# %%
print(ex2_2_ols.summary())

# %% [markdown]
# ## Probit
#
# ```stata
# ml model lf myprobit_lf (foreign = mpg weight)
# ml maximize
# ```

# %%
ex2_3_probit = sp.probit("foreign ~ mpg + weight", data=auto)
print(ex2_3_probit.summary())

# %% [markdown]
# ## Weibull regression (accelerated failure time)
#
# ```stata
# sysuse cancer
# ml model lf myweibull_lf (lneta: studytime died = i.drug age) /lngamma
# ml maximize
# ```
#
# `i.drug` (base level 1) is written as two indicator columns, in Stata's
# order.

# %%
cancer = read("cancer")
cancer["drug2"] = (cancer["drug"] == 2).astype(float)
cancer["drug3"] = (cancer["drug"] == 3).astype(float)
wb = sp.survreg("studytime ~ drug2 + drug3 + age", data=cancer, event="died", dist="weibull")
ex2_4_weibull = fit(wb, drop=["log(sigma)"])
ex2_4_lngamma = -float(wb.params["log(sigma)"])   # ln p = -ln sigma
print(wb.summary())
print(f"lngamma = {ex2_4_lngamma:.6f}, p = {np.exp(ex2_4_lngamma):.6f}")
