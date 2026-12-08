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
# # Chapter 16 — Estimating the single index model
#
# Zivot, *Introduction to Computational Finance and Financial Econometrics
# with R*, Chapter 16, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch16.do`](stata/ch16.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `cov(siRetS)`, `cov2cor` | pandas `.cov()`, `sp.pwcorr` | `correlate, covariance` |
# | plug-in β̂ = cov/var, α̂, σ̂²_ε (divisor n − 2), R² | arithmetic on those estimates | arithmetic |
# | least squares, `lm(BA ~ SP500)` (outlined in the next edition, `quarto/16-…qmd`) | `sp.regress("BA ~ SP500", data)` | `regress BA SP500` |
#
# Data: monthly simple returns of BA, JWN, MSFT, SBUX and the S&P 500,
# February 1998 to May 2012 (172 months).
#
# **How the book's numbers compare.** The plug-in estimates are the book's;
# they equal the least-squares coefficients, which `sp.regress` and Stata's
# `regress` also report with standard errors.
#
# **Not covered.** The simulated single index model of §16.1 (`set.seed(123)`,
# R's `rnorm` draws, only plotted); the plots.
#
# Original code for this chapter:
# [`ch16-Single-Index-Model.R`](original/ch16-Single-Index-Model.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from zcffit import monthly, scalars, simple, vector

assets = ["BA", "JWN", "MSFT", "SBUX"]
R = simple(monthly("ba", "jwn", "msft", "sbux", "sp500", smpl="1998-01::2012-05"))[assets + ["SP500"]]
n = len(R)
R.head(3)

# %% [markdown]
# ## 16.4 — Covariances and correlations with the S&P 500
#
# ```r
# covmatHat = cov(siRetS); cormatHat = cov2cor(covmatHat)
# ```

# %%
C = R.cov()
Rho = sp.pwcorr(R, output="dataframe")
ex16_4_cov = scalars(**vector("cov_", C.loc[assets, "SP500"]), var_SP500=C.loc["SP500", "SP500"],
                     **vector("cor_", Rho.loc[assets, "SP500"]))
ex16_4_cov

# %% [markdown]
# ## 16.4 — Plug-in estimates
#
# ```r
# betaHat = covAssetsSp500/sig2hat["SP500"]; alphaHat = muhat[assetNames] - betaHat*muhat["SP500"]
# sig2eHat[aName] = crossprod(eHat)/(length(eHat) - 2); R2 = 1 - sig2eHat/sig2hat[assetNames]
# ```

# %%
mu = R.mean()
beta = C.loc[assets, "SP500"] / C.loc["SP500", "SP500"]
alpha_ = mu[assets] - beta * mu["SP500"]
e = R[assets] - alpha_ - np.outer(R["SP500"], beta)
sig2e = (e ** 2).sum() / (n - 2)
r2 = 1 - sig2e / R[assets].var()
ex16_4_plugin = scalars(**vector("beta_", beta), **vector("alpha_", alpha_), **vector("sig2e_", sig2e),
                        **vector("R2_", r2))
ex16_4_plugin

# %% [markdown]
# ## Least squares with `sp.regress`
#
# The same estimates from `lm()`-style regressions, with their standard
# errors (homoskedastic, as `lm()` and `regress` report them).

# %%
fits = {a: sp.regress(f"{a} ~ SP500", data=R) for a in assets}
ex16_4_ols_ba, ex16_4_ols_jwn, ex16_4_ols_msft, ex16_4_ols_sbux = (fits[a] for a in assets)
pd.DataFrame({a: [f.params["SP500"], f.std_errors["SP500"], f.params["Intercept"], f.std_errors["Intercept"]]
              for a, f in fits.items()}, index=["beta", "se(beta)", "alpha", "se(alpha)"])
