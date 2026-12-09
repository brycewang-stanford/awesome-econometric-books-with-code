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
# # Chapter 3 — Multivariate volatility models
#
# Daníelsson, *Financial Risk Forecasting* (Wiley, 2011), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R (book) | StatsPAI / Python | Stata |
# |---|---|---|
# | EWMA covariance loop, λ = 0.94 | the same recursion in NumPy (`sp.rolling_var(method="ewma")` gives the variance of one series or portfolio, not the correlations) | the same recursion in Mata |
# | `rmgarch::gogarchfit` | — | — |
# | `rmgarch::dccfit` | — | `mgarch dcc` |
#
# The data are the returns of stocks A and B, each demeaned. The EWMA
# recursion starts from the sample covariance matrix (divisor n − 1, R's
# `cov`). The book prints the first and the last six correlations; these are
# compared.
#
# **Not covered.** GO-GARCH (Listing 3.5) and DCC (Listing 3.7): StatsPAI
# 1.48.0 has no multivariate GARCH (Stata has `mgarch dcc` but no GO-GARCH); the
# plot of Listing 3.9.
#
# Original code for this chapter: [`ch03.R`](original/ch03.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from frf_data import read
from frffit import vec

# %% [markdown]
# ## Listing 3.3 — EWMA correlations
#
# ```r
# EWMA = matrix(nrow=TT, ncol=3); lambda = 0.94; S = cov(y); EWMA[1,] = c(S)[c(1,4,2)]
# for (i in 2:dim(y)[1]) { S = lambda*S + (1-lambda)*y[i-1,] %*% t(y[i-1,]); EWMA[i,] = c(S)[c(1,4,2)] }
# EWMArho = EWMA[,3]/sqrt(EWMA[,1]*EWMA[,2]); print(head(EWMArho)); print(tail(EWMArho))
# ```

# %%
y = np.diff(np.log(read("stocks")[["A", "B"]].to_numpy()), axis=0)
y = y - y.mean(axis=0)
lam = 0.94
S = np.cov(y, rowvar=False)
rho = np.empty(len(y))
rho[0] = S[0, 1] / np.sqrt(S[0, 0] * S[1, 1])
for i in range(1, len(y)):
    S = lam * S + (1 - lam) * np.outer(y[i - 1], y[i - 1])
    rho[i] = S[0, 1] / np.sqrt(S[0, 0] * S[1, 1])
ex3_3_ewma_head = vec("r", rho[:6])
ex3_3_ewma_tail = vec("r", rho[-6:])
print(rho[:6], rho[-6:], sep="\n")
