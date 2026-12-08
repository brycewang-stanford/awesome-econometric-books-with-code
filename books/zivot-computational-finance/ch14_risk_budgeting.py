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
# # Chapter 14 — Portfolio risk budgeting
#
# Zivot, *Introduction to Computational Finance and Financial Econometrics
# with R*, Chapter 14, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch14.do`](stata/ch14.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `(sigma.mat%*%x)/sig.px`, `x*MCR`, `CR/sig.px` (volatility risk budget) | none: NumPy | Mata |
# | `abs(W0*(mu.vec + MCR.vol.x*qnorm(alpha)))` (VaR risk budget) | none: NumPy | Mata |
#
# StatsPAI has no risk-budgeting functions (marginal, component and
# percent contributions to volatility or VaR); the arithmetic is NumPy
# against Mata, and the gap is in the problem file.
#
# Inputs: the three-asset example of Chapters 11–12 (MSFT, NORD, SBUX),
# equal weights, W0 = $100,000, α = 0.05.
#
# **Not covered.** The plots.
#
# Original code for this chapter:
# [`ch14-Risk-Budgeting.R`](original/ch14-Risk-Budgeting.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from scipy.stats import norm
from zcffit import scalars, vector

assets = ["MSFT", "NORD", "SBUX"]
mu = pd.Series([0.0427, 0.0015, 0.0285], index=assets)
S = pd.DataFrame([[0.0100, 0.0018, 0.0011], [0.0018, 0.0109, 0.0026], [0.0011, 0.0026, 0.0199]],
                 index=assets, columns=assets)
sig = np.sqrt(pd.Series(np.diag(S), index=assets))
W0, alpha = 100000, 0.05
x = pd.Series(1 / 3, index=assets)

# %% [markdown]
# ## 14.2 — Risk budget for volatility
#
# ```r
# MCR.vol.x = (sigma.mat%*%x)/sig.px; CR.vol.x = x*MCR.vol.x; PCR.vol.x = CR.vol.x/sig.px
# delta.vol.px = (MCR.vol.x["MSFT",] - MCR.vol.x["SBUX",])*0.1
# x1 = x + c(0.1, 0, -0.1); sig.px1 = sqrt(t(x1)%*%sigma.mat%*%x1)
# ```

# %%
mu_px, sig_px = float(x @ mu), float(np.sqrt(x @ S @ x))
mcr = S @ x / sig_px
cr, pcr = x * mcr, x * mcr / sig_px
x1 = x + pd.Series([0.1, 0, -0.1], index=assets)
sig_px1 = float(np.sqrt(x1 @ S @ x1))
dvol = (mcr["MSFT"] - mcr["SBUX"]) * 0.1
ex14_2_vol = scalars(mu_px=mu_px, sig_px=sig_px, **vector("mcr_", mcr), **vector("cr_", cr), **vector("pcr_", pcr),
                     cr_sum=cr.sum(), pcr_sum=pcr.sum(), delta=dvol, approx=sig_px + dvol, sig_px1=sig_px1,
                     change=sig_px1 - sig_px)
ex14_2_vol

# %% [markdown]
# ## 14.2 — Risk budget for normal VaR
#
# ```r
# VaR.px = abs(W0*(mu.px + sig.px*qnorm(alpha))); MCR.VaR.x = abs(W0*(mu.vec + MCR.vol.x*qnorm(alpha)))
# CR.VaR.x = x*MCR.VaR.x; PCR.VaR.x = CR.VaR.x/VaR.px; VaR.vec = abs(W0*(mu.vec + sig.vec*qnorm(alpha)))
# ```

# %%
z = norm.ppf(alpha)
var_px = abs(W0 * (mu_px + sig_px * z))
mcr_v = (W0 * (mu + mcr * z)).abs()
cr_v, pcr_v = x * mcr_v, x * mcr_v / var_px
var_vec = (W0 * (mu + sig * z)).abs()
dvar = (mcr_v["MSFT"] - mcr_v["SBUX"]) * 0.1
var_px1 = abs(W0 * (float(x1 @ mu) + sig_px1 * z))
ex14_2_var = scalars(var_px=var_px, **vector("var_", var_vec), **vector("mcr_", mcr_v), **vector("cr_", cr_v),
                     **vector("pcr_", pcr_v), cr_sum=cr_v.sum(), pcr_sum=pcr_v.sum(), delta=dvar,
                     approx=var_px + dvar, var_px1=var_px1, change=var_px1 - var_px)
ex14_2_var

# %% [markdown]
# ## 14.3 — Beta and correlation with the portfolio
#
# ```r
# rho.x = MCR.vol.x/sig.vec; beta.x = MCR.vol.x/sig.px
# ```

# %%
ex14_3_beta = scalars(**vector("cor_", mcr / sig), **vector("beta_", mcr / sig_px))
ex14_3_beta
