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
# | historical simulation: `sort`, `ceiling(n*p)` | `sp.value_at_risk(method="historical", type=1, es_rule="order")` | `sort`, the `op`-th observation |
# | normal VaR and ES, `sd(y1)`, `cov(y)` | `sp.value_at_risk(method="normal", zero_mean=True)`, `portfolio_weights=` | `summarize`, `correlate, covariance` |
# | `QRM::fit.st` (Student-t VaR) | `sp.fit_distribution(dist="t")` | `mlexp` with the t log density |
# | `integrate(q*dnorm(q), -Inf, -VaR)` | `scipy.integrate.quad` | Mata `Quadrature()` (lower limit −40) |
# | moving-window and EWMA VaR, λ = 0.94 | `sp.rolling_var(method="normal" \| "ewma")` | Mata |
# | `ugarchfit` GARCH(1,1), no mean, and σ²ₜ₊₁ | `sp.garch(100*y1, mean=False)`, `.forecast(1)` | `arch, noconstant arch(1) garch(1)`, `predict, variance` |
#
# The data are the log returns of the three simulated stocks (N = 5676),
# p = 0.01 and a portfolio value of 1000. StatsPAI reports the VaR and ES on
# the scale of the returns (a negative number); the book's VaR is a positive
# loss on the portfolio, `-VaR * 1000`. The GARCH model is fitted to the
# returns in percent on both sides (Stata's `arch` does not converge well on
# returns with a variance of about 4e-5); ω is then on that scale and the VaR
# is converted back. rugarch starts the variance recursion differently, so
# the book's GARCH VaR differs from these in the third digit.
#
# Original code for this chapter: [`ch05.R`](original/ch05.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from scipy.integrate import quad
from scipy.stats import norm
from scipy.stats import t as tdist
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
#
# `type=1` is the book's `ys[ceiling(n*p)]` and `es_rule="order"` its
# `-mean(ys[1:op])`, the mean of the `op` smallest returns.

# %%
y = np.diff(np.log(read("stocks")[["A", "B", "C"]].to_numpy()), axis=0)
value, p = 1000, 0.01
y1 = y[:, 0]
w = np.array([0.3, 0.2, 0.5])
hs = sp.value_at_risk(y1, alpha=p, method="historical", type=1, es_rule="order")
ex5_3_hs = -hs.var * value
ex5_7_es_hs = -hs.es * value
hs_port = sp.value_at_risk(y, alpha=p, method="historical", type=1, portfolio_weights=w)
ex5_5_hs_port = -hs_port.var * value
print(hs.n_tail, ex5_3_hs, ex5_5_hs_port, ex5_7_es_hs)

# %% [markdown]
# ## Listings 5.9–5.11 — Normal VaR, one asset and the portfolio
#
# ```r
# sigma = sd(y1); VaR3 = -sigma * qnorm(p) * portfolio_value
# sigma = sqrt(t(w) %*% cov(y) %*% w)[1]; VaR4 = -sigma * qnorm(p)*portfolio_value
# ```
#
# `zero_mean=True`: the VaR is `sd * qnorm(p)` with the sample standard
# deviation, as in the book; the portfolio's is that of `y %*% w`, which is
# `sqrt(t(w) %*% cov(y) %*% w)`.

# %%
nv = sp.value_at_risk(y1, alpha=p, method="normal", zero_mean=True)
ex5_9_normal = -nv.var * value
ex5_11_port_normal = -sp.value_at_risk(y, alpha=p, method="normal", zero_mean=True,
                                       portfolio_weights=w).var * value
print(ex5_9_normal, ex5_11_port_normal)

# %% [markdown]
# ## Listing 5.13 — Student-t VaR
#
# ```r
# library(QRM); scy1 = (y1)*100; res = fit.st(scy1)
# sigma1 = unname(res$par.ests['sigma']/100); nu = unname(res$par.ests['nu'])
# VaR5 = - sigma1 * qt(df=nu,p=p) * portfolio_value
# ```
#
# `sp.fit_distribution(dist="t")` is the maximum-likelihood fit of a
# location-scale t (`m`, `s`, `df`), as `QRM::fit.st`; Stata maximises the
# same log density with `mlexp`. The book's VaR ignores the location `m`.

# %%
tf = sp.fit_distribution(100 * y1, dist="t")
sigma1, nu = tf.params["s"] / 100, tf.params["df"]
ex5_13_t = scalars(mu=tf.params["m"], scale=sigma1, nu=nu, ll=tf.loglik,
                   VaR=-sigma1 * tdist.ppf(p, nu) * value)
print(tf.params, tf.se, sep="\n")
print(ex5_13_t)

# %% [markdown]
# ## Listings 5.15–5.17 — Normal ES, closed form and by integration
#
# ```r
# ES2 = sigma*dnorm(qnorm(p))/p * portfolio_value          # sigma = sd(y1)
# VaR = -qnorm(p); integrand = function(q){q*dnorm(q)}
# ES = -sigma*integrate(integrand,-Inf,-VaR)$value/p*portfolio_value
# ```
#
# `sp.value_at_risk(method="normal", zero_mean=True)` gives the closed form
# as its `es`; the integral is the book's own check of it.

# %%
ex5_15_es_normal = -nv.es * value
sd1 = nv.sd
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
#
# `sp.rolling_var` forecasts day t from the window ending on day t − 1. The
# book's last window ends on the last day, a forecast for the day after the
# sample: a placeholder return (0, not used by any forecast) is appended so
# that this forecast is made too.

# %%
WE = 20
mv = sp.rolling_var(np.append(y1, 0.0), window=WE, alpha=p, method="normal", zero_mean=True)
ma = -mv.forecasts["var"].to_numpy()[-6:] * value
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
#
# `init="full"` starts the EWMA variance at the sample variance of the whole
# series, as the book does; the last forecast is the book's `s11` after the
# loop. With `portfolio_weights=`, the EWMA of the covariance matrix started
# at `cov(y)` gives the portfolio variance `t(w) %*% s %*% w`.

# %%
lam = 0.94
ew = sp.rolling_var(y1, window=1, alpha=p, method="ewma", lam=lam, init="full")
ex5_21_ewma = -ew.forecasts["var"].iloc[-1] * value
ew_port = sp.rolling_var(y, window=1, alpha=p, method="ewma", lam=lam, init="full",
                         portfolio_weights=w)
ex5_23_ewma_port = -ew_port.forecasts["var"].iloc[-1] * value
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
