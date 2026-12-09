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
# 1.48.0 adds `sp.mle`, a user-written log likelihood (the counterpart of
# `ml model lf` and `mlexp`); the chapter's models are fitted both with the
# StatsPAI function for the model and, at the end, with the book's
# likelihoods written for `sp.mle`.
#
# | Book (Stata `ml`) | Built-in Stata | StatsPAI |
# |---|---|---|
# | `ml model lf mynormal_lf (mpg = weight displacement) /lnsigma` | `regress` (σ with divisor N − k) | `sp.glm(..., family="gaussian", scale=RSS/N)` |
# | `ml model lf myprobit_lf (foreign = mpg weight)` | `probit` | `sp.probit` |
# | `ml model lf myweibull_lf (lneta: studytime died = i.drug age) /lngamma` | `streg ..., distribution(weibull) time` | `sp.survreg(..., dist="weibull")` |
# | `ml model lf mynormal_lf (mpg = weight displacement) (lnsigma:)` | — | `sp.mle(loglik, start)` |
# | `ml model lf mynormal_lf (mpg = weight displacement) (lnsigma: price)` | `hetregress mpg weight displacement, het(price)` | `sp.mle(...)`; `sp.hetregress(..., method="ml")` |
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
# **Not covered.** The nonlinear model of `mynonlin_lf`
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
from mlfit import fit, table
from ml5_data import read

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

# %% [markdown]
# ## The book's likelihood written for `sp.mle`
#
# ```stata
# ml model lf mynormal_lf (mpg: mpg = weight displacement) (lnsigma:)
# ml maximize
# ```
#
# `mynormal_lf` returns each observation's ln φ((y − xβ)/σ) − ln σ with
# ln σ as its own equation; written in Python, `sp.mle` maximises the same
# sum and reports observed-information standard errors, for ln σ too. The
# parameters are named `equation_variable`, as the do-file exports them.

# %%
y = auto["mpg"].to_numpy(float)
X = np.column_stack([auto["weight"], auto["displacement"], np.ones(len(auto))])
LN2PI = np.log(2 * np.pi)


def mynormal_lf(theta, data=None):
    """ln φ((y − xβ)/σ) − ln σ; theta = (β, ln σ)."""
    lnsigma = theta[3]
    z = (y - X @ theta[:3]) / np.exp(lnsigma)
    return -0.5 * LN2PI - 0.5 * z**2 - lnsigma


start = {"mpg_weight": 0.0, "mpg_displacement": 0.0, "mpg__cons": y.mean(),
         "lnsigma__cons": np.log(y.std())}
ex2_5_mle_normal = sp.mle(mynormal_lf, start)
print(ex2_5_mle_normal.summary())

# %% [markdown]
# ## Heteroskedastic normal regression
#
# ```stata
# ml model lf mynormal_lf (mpg: mpg = weight displacement) (lnsigma: price)
# ml maximize
# hetregress mpg weight displacement, het(price)
# ```
#
# The same evaluator with an equation for ln σ: ln σᵢ = γ·priceᵢ + γ₀.
# `price` runs in the thousands, so γ is of order 1e-5; with numerical
# derivatives `sp.mle` stops short of this maximum (log likelihood
# −195.13918 against −195.13887) while it reports convergence. The scores,
# which the book's `mynormal_lf1` evaluator also supplies to `ml`, are
# passed as `gradient=`, and `sp.mle` then reaches Stata's maximum.

# %%
P = np.column_stack([auto["price"], np.ones(len(auto))])


def mynormal_het_lf(theta, data=None):
    lnsigma = P @ theta[3:]
    z = (y - X @ theta[:3]) / np.exp(lnsigma)
    return -0.5 * LN2PI - 0.5 * z**2 - lnsigma


def mynormal_het_scores(theta, data=None):
    sigma = np.exp(P @ theta[3:])
    z = (y - X @ theta[:3]) / sigma
    return np.column_stack([X * (z / sigma)[:, None], P * (z**2 - 1)[:, None]])


start_het = {**{k: v for k, v in start.items() if k != "lnsigma__cons"},
             "lnsigma_price": 0.0, "lnsigma__cons": np.log(y.std())}
ex2_6_hetnormal = sp.mle(mynormal_het_lf, start_het, gradient=mynormal_het_scores)
print(ex2_6_hetnormal.summary())

PARITY_NOTES = {
    "ex2_6_hetnormal": "Same estimates (to 2e-8). The standard errors differ by up to 1.0e-4 "
                       "(relative; se of lnsigma:_cons 0.198954 against 0.198967): both sides "
                       "take the Hessian by numerical differences, sp.mle of the scores and "
                       "ml (method lf) of the log likelihood.",
}

# %% [markdown]
# Stata's `hetregress` (and `sp.hetregress`) model ln σ² = 2 ln σ: the
# same coefficients, and twice the variance equation.

# %%
het = sp.hetregress(auto, "mpg", ["weight", "displacement"], het=["price"], method="ml")
names = {"weight": "mpg_weight", "displacement": "mpg_displacement", "Intercept": "mpg__cons",
         "lnsigma2:price": "lnsigma2_price", "lnsigma2:Intercept": "lnsigma2__cons"}
ex2_7_hetregress = table({names[k]: v for k, v in het.params.items()},
                         {names[k]: v for k, v in het.std_errors.items()}, nobs=het.nobs)
print(ex2_7_hetregress)
