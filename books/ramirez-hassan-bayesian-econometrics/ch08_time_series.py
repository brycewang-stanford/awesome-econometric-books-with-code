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
# # Chapter 8 — Time series models
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 8 (data
# at commit `349106c` of the BSTApp repository). Stata reference:
# [`stata/ch08.do`](stata/ch08.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `lm(diff(i3) ~ diff(inf) + diff(def))` | `sp.regress` | `regress` |
# | `dlm::dlmMLE`, `dlm::dlmGibbsDIG` | `sp.dlm(method="mle"/"gibbs")` | — (`sspace` cannot load data on a state) |
# | Gibbs for regression with AR(1) errors | `sp.arima(..., exog=...)` (ML anchor) | `arima ..., ar(1)` |
# | `arima`, `bayesforecast::stan_sarima` | `sp.arima`, `sp.bayes_arima` | `arima` |
# | `stochvol::svsample` | `sp.stochvol` | — |
# | VAR by OLS; `bvartools` | `sp.var`; `sp.bvar` | `var` |
#
# **What is compared.** The maximum-likelihood and OLS anchors (✅). The
# Bayesian time-series samplers have no Stata `bayes:` counterpart with the
# same priors (`bayes:` does not support `arima` or state-space models,
# and `bayes: var`'s Minnesota/conjugate priors are parameterised
# differently from `bvartools`), so they are run and shown, not compared.
#
# Original code for this chapter: [`sec81.R`](original/chapters/sec81.R),
# [`sec82.R`](original/chapters/sec82.R), [`sec83.R`](original/chapters/sec83.R),
# [`sec84.R`](original/chapters/sec84.R) ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from bhfit import Fit, scalars, sim_ar2, sim_sv
from bst_data import read

warnings.filterwarnings("ignore")
SEED = 10101

# %% [markdown]
# ## 8.1 — Dynamic linear model: interest rate, inflation and deficit
#
# 49 years of US data (`16INTDEF`): the change in the 3-month T-bill rate
# on the changes in inflation and in the deficit. OLS anchor (the book's
# `lm`), then the regression with random-walk coefficients, by maximum
# likelihood and by Gibbs sampling (shown). Stata: `regress di3 dinf ddef`.

# %%
idf = read("16INTDEF")
idf = idf.assign(di3=idf["i3"].diff(), dinf=idf["inf"].diff(), ddef=idf["def"].diff()).dropna().reset_index(drop=True)
ex8_1_ols = sp.regress("di3 ~ dinf + ddef", data=idf)
print(ex8_1_ols.params)

# %%
dlm_ml = sp.dlm("di3 ~ dinf + ddef", data=idf, method="mle")
dlm_g = sp.dlm("di3 ~ dinf + ddef", data=idf, method="gibbs", draws=2000, burnin=500, seed=SEED)
print(dlm_ml.summary(), dlm_g.summary(), sep="\n\n")

# %% [markdown]
# ## 8.2 — Regression with AR(1) errors and ARMA processes
#
# The book's Gibbs sampler for the interest-rate regression with AR(1)
# errors, anchored here by its maximum-likelihood fit (Stata
# `arima di3 dinf ddef, ar(1)`), and an AR(2) process simulated with
# NumPy (T = 200, μ = 0.5, φ = (0.5, 0.3), σ = 0.5; Stata `arima y, ar(1/2)`).
# Both sides use the exact Gaussian likelihood with observed-information (OIM)
# standard errors (`vce="oim"`; Stata reports OIM after `technique(nr)`).
# The book's Bayesian AR(2) (Stan via `bayesforecast`) is shown with
# `sp.bayes_arima`.

# %%
exog = idf[["dinf", "ddef"]].rename(columns=str)
a1 = sp.arima(idf["di3"].to_numpy(), order=(1, 0, 0), exog=exog.to_numpy(), vce="oim")
ren = {"const": "_cons", "x1": "dinf", "x2": "ddef"}
ex8_2_reg = Fit(a1.params[list(ren)].rename(ren), a1.std_errors[list(ren)].rename(ren), len(idf))
ex8_2_reg_ar = Fit(pd.Series({"L.ar": a1.params["ar.L1"]}), pd.Series({"L.ar": a1.std_errors["ar.L1"]}))
ex8_2_reg_sigma = scalars(sigma_e=np.sqrt(a1.params["sigma2"]))
print(a1.params)

# %%
ar2 = sim_ar2()
a2 = sp.arima(ar2["y"].to_numpy(), order=(2, 0, 0), vce="oim")
ex8_2_ar2 = Fit(pd.Series({"L.ar": a2.params["ar.L1"], "L2.ar": a2.params["ar.L2"], "_cons": a2.params["const"]}),
                pd.Series({"L.ar": a2.std_errors["ar.L1"], "L2.ar": a2.std_errors["ar.L2"],
                           "_cons": a2.std_errors["const"]}), len(ar2))
ex8_2_ar2_sigma = scalars(sigma_e=np.sqrt(a2.params["sigma2"]))
bar2 = sp.bayes_arima(ar2["y"].to_numpy(), order=(2, 0, 0), draws=5000, burnin=1000, seed=SEED)
print(a2.params, bar2.summary(), sep="\n\n")

# %% [markdown]
# ## 8.3 — Stochastic volatility (simulated, T = 1250)
#
# A regression whose log variance follows a stationary AR(1)
# (μ = −10, φ = 0.95, σ = 0.3), with the book's priors μ ~ N(0, 100),
# (φ + 1)/2 ~ Beta(5, 1.5), σ² ~ Gamma(1/2, 1/2) and β ~ N(0, 10⁴), the
# coefficients estimated jointly with the volatility (the book's
# `svsample(designmatrix = X)`, no constant; `sp.stochvol(covariates=)`).
# Stata has no stochastic-volatility command: shown, not compared.

# %%
sv = sim_sv()
svfit = sp.stochvol("y", data=sv, covariates=["x1", "x2"], beta_prior=(0.0, 10_000.0), mu_prior=(0.0, 100.0),
                    phi_prior=(5.0, 1.5), sigma_prior=1.0, draws=3000, burnin=1000, seed=SEED)
print(svfit.summary())

# %% [markdown]
# ## 8.4 — Vector autoregression: US fiscal data
#
# First differences of total tax revenue, government spending and GDP
# (`18USAfiscal`, quarterly), the last four kept back for forecasting as
# in the book; VAR(1) with a constant by OLS (Stata `var dttr dgs dgdp if
# t <= 302, lags(1)`). The book's Bayesian VARs (`bvartools`, an
# independent normal–Wishart prior and a Minnesota prior) and their impulse
# responses are shown with `sp.bvar`: the book's independent
# normal–Wishart prior (b₀ = 0, c₀ = 100, a₀ = 3, scale V₀/a₀ with
# V₀ = 1/5, in `bvartools`' arguments) by Gibbs sampling, and the Minnesota
# prior, whose Σ StatsPAI fixes. Shown, not compared: Stata's `bayes: var`
# has Minnesota-type priors only.

# %%
fis = read("18USAfiscal")
dfis = fis[["ttr", "gs", "gdp"]].diff().iloc[1:302].reset_index(drop=True)
dfis.columns = ["dttr", "dgs", "dgdp"]
v1 = sp.var(dfis, variables=["dttr", "dgs", "dgdp"], lags=1)


def var_eq(res, eq):
    keep = [t for t in res.params.index if t.startswith(eq + ":")]
    nm = lambda t: t.split(":", 1)[1].replace("L1.", "L.")  # noqa: E731
    return Fit(res.params[keep].rename(nm), res.std_errors[keep].rename(nm), res.n_obs)


ex8_4_ttr, ex8_4_gs, ex8_4_gdp = (var_eq(v1, e) for e in ["dttr", "dgs", "dgdp"])
print(v1.summary())

# %%
bv = sp.bvar(dfis, lags=1, prior="normal-wishart", prior_mean=0.0, coef_prior_var=100.0, sigma_df=3,
             sigma_scale=(1 / 5) / 3, draws=10_000, burnin=1000, seed=SEED)
print(bv.summary())
bv_minn = sp.bvar(dfis, lags=1)
print(bv_minn.summary())
