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
# # Chapter 8 — Modeling count outcomes: Poisson, negative binomial and zero-inflated models
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# Data: `absenteeism` (865 employees' days absent). `is_manager` is coded
# 0/1, so entering it as a number gives the same model as the book's
# factor (`is_manager1`).
#
# | Book's code (R) | StatsPAI | Stata |
# |---|---|---|
# | `glm(days_absent ~ tenure + is_manager + performance_rating, family = "poisson")` | `sp.poisson(...)` | `poisson days_absent tenure is_manager performance_rating` |
# | `glm(..., family = "quasipoisson")` | `sp.glm(..., family="poisson", scale="x2")` | `glm ..., family(poisson) scale(x2)` |
# | `MASS::glm.nb(...)` | `sp.nbreg(...)` | `nbreg ...` |
# | `lmtest::lrtest(poisson, nb)`, `AIC(...)` | log likelihoods, `.diagnostics["AIC"]` | `e(chi2_c)`, `estat ic` |
# | `predict(nb, new_employees, type = "response")` | `.predict(new)` | `predict, n` |
# | `AER::dispersiontest(poisson)` | `sp.dispersiontest(...)` | `regress` of ((y − μ)² − y)/μ on a constant |
# | `performance::check_zeroinflation(...)` | `sp.check_zeroinflation(...)` | `predict, pr(0)`, summed |
# | `pscl::zeroinfl(y ~ x \| x, dist = "poisson" / "negbin")` | `sp.zip_model(..., inflate=[...])`, `sp.zinb(...)` | `zip` / `zinb ..., inflate(...)` |
#
# `glm.nb` reports θ = 1/α; Stata and StatsPAI report α. The book's
# `exp(confint(...))` gives profile-likelihood intervals; StatsPAI and
# Stata give Wald intervals.
#
# Stata has no command for `AER::dispersiontest` or
# `performance::check_zeroinflation`; the do-file computes both from their
# definitions after `poisson` / `nbreg` (`regress` on the auxiliary
# variable, `predict, pr(0)`).
#
# **Not covered.** The book's Python aside fits
# `statsmodels`' GLM with a `NegativeBinomial()` family, which fixes
# α = 1 and is not the `glm.nb` model, so it is not ported.
#
# Original code for this chapter:
# [`poisson_nb.qmd`, lines 85–645](original/poisson_nb.qmd#L85-L645)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd

import statspai as sp
from hrpa_data import read
from mpfit import Fit, scalars

d = read("absenteeism")
f = "days_absent ~ tenure + is_manager + performance_rating"
x = ["tenure", "is_manager", "performance_rating"]
print(d.days_absent.describe(), (d.days_absent == 0).mean())

# %% [markdown]
# ## Poisson model and incidence rate ratios
#
# ```r
# absent_poisson_model <- glm(formula = days_absent ~ tenure + is_manager + performance_rating,
#                             data = absenteeism, family = "poisson")
# exp(coef(absent_poisson_model))
# ```

# %%
ex8_1 = sp.poisson(f, data=d)
print(ex8_1.summary())
print(np.exp(ex8_1.params))

# %% [markdown]
# ## Overdispersion test
#
# ```r
# library(AER)
# dispersiontest(absent_poisson_model)
# ```
#
# Cameron and Trivedi's test of Var(y) = μ against Var(y) = c·μ, c > 1:
# z is the t statistic of the mean of ((y − μ̂)² − y)/μ̂, and the
# dispersion estimate is 1 plus that mean.

# %%
disp = sp.dispersiontest(ex8_1)
print(disp)
ex8_1_disp = scalars(z=disp["statistic"], dispersion=disp["estimate"])
ex8_1_disp

# %% [markdown]
# ## Quasi-Poisson: the same coefficients, standard errors scaled by √φ
#
# ```r
# absent_quasi_poisson_model <- glm(formula = ..., family = "quasipoisson")
# ```
#
# φ is the Pearson χ² over the residual degrees of freedom.

# %%
ex8_2 = sp.glm(f, data=d, family="poisson", scale="x2")
print(ex8_2.summary())

# %% [markdown]
# ## Negative binomial model
#
# ```r
# absent_nb_model <- glm.nb(formula = days_absent ~ tenure + is_manager + performance_rating,
#                           data = absenteeism)
# exp(coef(absent_nb_model)); absent_nb_model$theta
# ```
#
# StatsPAI and Stata maximise the likelihood in (β, α) jointly. `glm.nb`
# alternates between IRLS for β at fixed θ and a θ step, and reports the
# IRLS standard errors at the final θ, which ignore the covariance of β̂
# and θ̂. For this model the two agree at the printed precision.

# %%
ex8_3 = sp.nbreg(f, data=d)
print(ex8_3.summary())
alpha_nb = ex8_3.diagnostics["Dispersion (alpha)"]
ex8_3_theta = scalars(alpha_nb=alpha_nb, theta=1 / alpha_nb)
ex8_3_theta

# %% [markdown]
# ## Poisson against negative binomial: likelihood ratio test and AIC
#
# ```r
# lmtest::lrtest(absent_poisson_model, absent_nb_model)
# AIC(absent_poisson_model, absent_nb_model)
# ```
#
# `lrtest` refers the statistic to χ²(1); Stata's `nbreg` uses the
# boundary-corrected χ̄²(01), whose p-value is half as large. Only the
# statistic is compared.

# %%
ll_p, ll_nb = ex8_1.diagnostics["Log-Likelihood"], ex8_3.diagnostics["Log-Likelihood"]
ex8_4 = scalars(lr=2 * (ll_nb - ll_p), aic_poisson=ex8_1.diagnostics["AIC"], aic_nb=ex8_3.diagnostics["AIC"])
ex8_4

# %% [markdown]
# ## Expected days absent for three new employees
#
# ```r
# new_employees <- data.frame(tenure = c(2, 25, 15), is_manager = as.factor(c(0, 1, 0)),
#                             performance_rating = c(4, 3, 3))
# predict(absent_nb_model, new_employees, type = "response")
# ```

# %%
new_employees = pd.DataFrame({"tenure": [2, 25, 15], "is_manager": [0, 1, 0], "performance_rating": [4, 3, 3]})
p = np.asarray(ex8_3.predict(new_employees))
ex8_5 = scalars(mu1=p[0], mu2=p[1], mu3=p[2])
ex8_5

# %% [markdown]
# ## Checking for zero-inflation
#
# ```r
# check_zeroinflation(absent_poisson_model)
# check_zeroinflation(absent_nb_model)
# ```
#
# The observed zeros against the sum of the predicted probabilities of a
# zero. The Poisson model predicts 1.7 zeros where there are 56; the
# negative binomial model predicts 49.

# %%
ex8_6_zicheck_poisson = scalars(**{k: sp.check_zeroinflation(ex8_1)[k] for k in ("observed_zeros", "predicted_zeros", "ratio")})
ex8_6_zicheck_nb = scalars(**{k: sp.check_zeroinflation(ex8_3)[k] for k in ("observed_zeros", "predicted_zeros", "ratio")})
print(ex8_6_zicheck_poisson, ex8_6_zicheck_nb, sep="\n")

# %% [markdown]
# ## Zero-inflated Poisson and zero-inflated negative binomial models
#
# ```r
# zip_model <- zeroinfl(days_absent ~ tenure + is_manager + performance_rating |
#                         tenure + is_manager + performance_rating, data = absenteeism, dist = "poisson")
# zinb_model <- zeroinfl(..., dist = "negbin")
# ```
#
# In `pscl` and Stata the inflation equation is a logit for the
# probability of a structural zero. Each equation is one example.
#
# The ZINB likelihood here has two local maxima (log likelihoods
# −2811.6132 and −2811.3288). StatsPAI and Stata both reach the
# higher one (inflation intercept 2.48). The inflation equation is flat
# there (the SE of `is_manager` is 1.65), and the two optimizers stop
# about 3e-4 apart in relative terms on it (⚠️); the count equation and
# α agree to 2e-5.

# %%
def equations(res):
    """Count and inflation equations of a StatsPAI zero-inflated result."""
    print(res.summary())
    par, se = res.params, res.std_errors
    infl = par.index.str.startswith("inflate:")
    count = ~infl & (par.index != "ln_alpha")
    clean = lambda t: t.removeprefix("inflate:")
    return (Fit(par[count].rename(clean), se[count].rename(clean)),
            Fit(par[infl].rename(clean), se[infl].rename(clean)))


ex8_6, ex8_6_inflate = equations(sp.zip_model(f, data=d, inflate=x))
zinb = sp.zinb(f, data=d, inflate=x)
print("log likelihood:", zinb.diagnostics["Log-Likelihood"])
ex8_7, ex8_7_inflate = equations(zinb)
ex8_7_alpha = zinb.diagnostics["alpha_dispersion"]
print(ex8_7_alpha, zinb.diagnostics["AIC"])

# %%
_TIGHT = "Stata run with tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12); at its default rule "
PARITY_NOTES = {
    "ex8_7": _TIGHT + "performance_rating is -0.0347685 instead of -0.0347678",
    "ex8_7_inflate": _TIGHT + "is_manager is -0.358865 instead of -0.358755 (standard error 1.65)",
    "ex8_7_alpha": _TIGHT + "alpha is 0.625199 instead of 0.625201",
}
