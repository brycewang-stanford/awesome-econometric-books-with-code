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
# # Chapter 5 — Implementing risk forecasts
#
# Daníelsson, *Financial Risk Forecasting* (Wiley, 2011), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R (book) | StatsPAI / Python | Stata |
# |---|---|---|
# | historical simulation: `sort`, `ceiling(n*p)` | NumPy | `sort`, the `op`-th observation |
# | `sd(y1)`, `cov(y)` | `sp.sumstats`, `np.cov` | `summarize`, `correlate, covariance` |
# | `integrate(q*dnorm(q), -Inf, -VaR)` | `scipy.integrate.quad` | Mata `Quadrature()` (lower limit −40) |
# | EWMA variance loop, λ = 0.94 | NumPy | Mata |
# | `ugarchfit` GARCH(1,1), no mean, and σ²ₜ₊₁ | `sp.garch(100*y1, mean=False)`, `.forecast(1)` | `arch, noconstant arch(1) garch(1)`, `predict, variance` |
#
# The data are the log returns of the three simulated stocks (N = 5676),
# p = 0.01 and a portfolio value of 1000. StatsPAI has no VaR/ES helpers for
# historical simulation, the normal or EWMA; these are a few lines of NumPy,
# compared with Stata as plain numbers. The GARCH model is fitted to the
# returns in percent on both sides (Stata's `arch` does not converge well on
# returns with a variance of about 4e-5); ω is then on that scale and the VaR
# is converted back. rugarch starts the variance recursion differently, so
# the book's GARCH VaR differs from these in the third digit.
#
# **Not covered.** The Student-t VaR of Listing 5.13 (`QRM::fit.st`, a
# maximum-likelihood fit of a location-scale t): StatsPAI has no such fit
# (Stata can do it with `mlexp`; the numbers are in the notes on StatsPAI).
#
# Original code for this chapter: [`ch05.R`](original/ch05.R)
# ([sources and licence](original/README.md)).

# %%
import math

import numpy as np
import pandas as pd
import statspai as sp
from scipy.integrate import quad
from scipy.stats import norm
from frf_data import read
from frffit import arch_fit, scalars, vec

# %% [markdown]
# ## Listings 5.1–5.7 — Historical simulation VaR and ES
#
# ```r
# p = read.csv('stocks.csv'); y = apply(log(p),2,diff); portfolio_value = 1000; p = 0.01
# y1 = y[,1]; ys = sort(y1); op = ceiling(length(y1)*p); VaR1 = -ys[op]*portfolio_value
# w = matrix(c(0.3,0.2,0.5)); yp = y %*% w; yps = sort(yp); VaR2 = -yps[op]*portfolio_value
# ES1 = -mean(ys[1:op])*portfolio_value
# ```

# %%
y = np.diff(np.log(read("stocks")[["A", "B", "C"]].to_numpy()), axis=0)
value, p = 1000, 0.01
y1 = y[:, 0]
ys = np.sort(y1)
op = math.ceil(len(y1) * p)
ex5_3_hs = -ys[op - 1] * value
w = np.array([0.3, 0.2, 0.5])
yps = np.sort(y @ w)
ex5_5_hs_port = -yps[op - 1] * value
ex5_7_es_hs = -ys[:op].mean() * value
print(op, ex5_3_hs, ex5_5_hs_port, ex5_7_es_hs)

# %% [markdown]
# ## Listings 5.9–5.11 — Normal VaR, one asset and the portfolio
#
# ```r
# sigma = sd(y1); VaR3 = -sigma * qnorm(p) * portfolio_value
# sigma = sqrt(t(w) %*% cov(y) %*% w)[1]; VaR4 = -sigma * qnorm(p)*portfolio_value
# ```

# %%
sd1 = sp.sumstats(pd.DataFrame({"y1": y1}), vars=["y1"], stats=["sd"], output="numeric").loc["y1", "Std. Dev."]
ex5_9_normal = -sd1 * norm.ppf(p) * value
ex5_11_port_normal = -np.sqrt(w @ np.cov(y, rowvar=False) @ w) * norm.ppf(p) * value
print(ex5_9_normal, ex5_11_port_normal)

# %% [markdown]
# ## Listings 5.15–5.17 — Normal ES, closed form and by integration
#
# ```r
# ES2 = sigma*dnorm(qnorm(p))/p * portfolio_value          # sigma = sd(y1)
# VaR = -qnorm(p); integrand = function(q){q*dnorm(q)}
# ES = -sigma*integrate(integrand,-Inf,-VaR)$value/p*portfolio_value
# ```

# %%
ex5_15_es_normal = sd1 * norm.pdf(norm.ppf(p)) / p * value
integral, _ = quad(lambda q: q * norm.pdf(q), -np.inf, norm.ppf(p))
ex5_17_es_int = -sd1 * integral / p * value
print(ex5_15_es_normal, ex5_17_es_int)

# %% [markdown]
# ## Listing 5.19 — Moving-average normal VaR (window 20), last six days
#
# ```r
# WE=20; for (t in seq(length(y1)-5,length(y1))){ t1=t-WE+1; window=y1[t1:t]
#   sigma=sd(window); VaR6 = -sigma * qnorm(p) * portfolio_value; print(VaR6) }
# ```

# %%
WE, n = 20, len(y1)
ma = [-np.std(y1[t - WE:t], ddof=1) * norm.ppf(p) * value for t in range(n - 5, n + 1)]
ex5_19_ma = vec("v", ma)
print(ma)

# %% [markdown]
# ## Listings 5.21–5.23 — EWMA VaR, one asset and three assets
#
# ```r
# lambda = 0.94; s11 = var(y1); for (t in 2:length(y1)) s11 = lambda*s11 + (1-lambda)*y1[t-1]^2
# VaR7 = -qnorm(p) * sqrt(s11) * portfolio_value
# s = cov(y); for (t in 2:dim(y)[1]) s = lambda*s + (1-lambda)*y[t-1,] %*% t(y[t-1,])
# sigma = sqrt(t(w) %*% s %*% w)[1]; VaR8 = -sigma * qnorm(p) * portfolio_value
# ```

# %%
lam = 0.94
s11 = np.var(y1, ddof=1)
for t in range(1, n):
    s11 = lam * s11 + (1 - lam) * y1[t - 1] ** 2
ex5_21_ewma = -norm.ppf(p) * np.sqrt(s11) * value
s = np.cov(y, rowvar=False)
for t in range(1, n):
    s = lam * s + (1 - lam) * np.outer(y[t - 1], y[t - 1])
ex5_23_ewma_port = -np.sqrt(w @ s @ w) * norm.ppf(p) * value
print(ex5_21_ewma, ex5_23_ewma_port)

# %% [markdown]
# ## Listing 5.25 — GARCH(1,1) VaR
#
# ```r
# res = ugarchfit(spec = spec, data = y1, solver = "hybrid")   # garchOrder c(1,1), no mean
# sigma2 = omega + alpha * tail(y1,1)^2 + beta * tail(res@fit$var,1)
# VaR9 = -sqrt(sigma2) * qnorm(p) * portfolio_value
# ```
#
# Fitted to `100*y1`; `forecast(1)` is σ²ₜ₊₁ = ω + αε²ₜ + βσ²ₜ on that scale.

# %%
g = sp.garch(100 * y1, mean=False, vce="oim")
ex5_25_garch = arch_fit(g)
ex5_25_garch_ll = g.log_likelihood
sigma2 = float(g.forecast(1)[0]) / 100 ** 2
ex5_25_var = -np.sqrt(sigma2) * norm.ppf(p) * value
print(g.summary())
print("GARCH VaR:", ex5_25_var)

# %% [markdown]
# The Student-t VaR (Listing 5.13) needs a maximum-likelihood fit of a
# location-scale t, which StatsPAI does not have; SciPy's fit is shown for
# reference only (not compared).

# %%
from scipy.stats import t as tdist

nu, loc, scale = tdist.fit(y1 * 100)
print("SciPy t fit (not compared): nu", nu, "sigma", scale / 100,
      "VaR", -scale / 100 * tdist.ppf(p, nu) * value)
