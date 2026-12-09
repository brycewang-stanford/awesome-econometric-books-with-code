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
# # Chapter 3 — ARIMA models
#
# Shumway and Stoffer (5th ed.), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R (astsa) | Stata | StatsPAI |
# |---|---|---|
# | `sarima(x, p, d, q)` | `arima x, arima(p,d,q)` | `sp.arima(x, order=(p, d, q))` |
# | `sarima(x, p,d,q, P,D,Q,S)` | `arima x, arima(p,d,q) sarima(P,D,Q,S)` | `sp.arima(x, order=..., seasonal_order=...)` |
# | `sarima(y, p,0,q, xreg=X)` | `arima y X, arima(p,0,q)` | `sp.arima(y, order=..., exog=X)` |
# | `sarima.for(x, h, ...)` | `predict, y dynamic()` | `.forecast(h)` |
# | `ar.mle(x, order=2)` | `arima x, ar(1/2)` | `sp.arima(x, order=(2, 0, 0))` |
# | `ar.ols(x, order=2, demean=FALSE, intercept=TRUE)` | `regress x L.x L2.x` | `sp.regress` |
# | `acf2(x, H)` | `corrgram`, `pac x, yw` | `sp.corrgram(x, lags=H, pac="yw")` |
#
# All ARIMA fits are exact maximum likelihood. `sarima` includes a constant
# (a drift after differencing) unless `no.constant=TRUE` or $d + D > 1$, and
# so do the do-file and the script. Stata's `arima` stops its default
# iterations a little short of the maximum, so the do-file uses
# Newton–Raphson with tight tolerances (and the default OPG standard
# errors); StatsPAI's `vce` default is OPG as well. `sarima` reports
# Hessian-based standard errors, so the book's standard errors differ
# slightly from both.
#
# **ψ-weights and theoretical ACFs.** Stata has no command for the ψ- and
# π-weights or the ACF of a given ARMA model. The do-file fits `arima` to a
# dummy series with every ARMA coefficient fixed by `constraint` (only σ is
# free) and reads the ψ-weights from `irf`; the π-weights are the ψ-weights
# of the inverted model, and the ACF and PACF follow from the ψ-weights in
# Mata ([`stata/parmaw.ado`](stata/parmaw.ado)). StatsPAI:
# `sp.arma_to_ma`, `sp.arma_to_ar`, `sp.arma_acf`.
#
# Left out: the simulated paths of 3.2, 3.5, 3.12 and 3.42, the bootstrap of
# Example 3.36 and the polynomial of Example 3.35.
#
# Original code for this chapter:
# [`textRcode.md`, Chapter 3](original/textRcode.md#chapter-3)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm as normal

from ss_data import frame, series, sim_path
from ssfit import Fit, acf_fit, arima_fit, scalars, vector

# %% [markdown]
# ## Example 3.7 — Parameter redundancy
#
# An ARMA(1,1) fitted to 150 iid $N(5, 1)$ draws: the AR and MA estimates
# nearly cancel.
#
# ```r
# x = rnorm(150, mean=5)
# sarima(x, p=1, q=1, details=FALSE)
# ```

# %%
rng = np.random.default_rng(8675309)
x37 = 5 + rng.standard_normal(150)
pd.DataFrame({"x": x37}).to_csv(sim_path("ex3_7"), index=False, float_format="%.17g")
ex3_7 = arima_fit(sp.arima(x37, order=(1, 0, 1)))
print(ex3_7.summary())

# %% [markdown]
# ## Example 3.8 — ψ- and π-weights of an ARMA(1,1), and of a random walk
#
# ```r
# ARMAtoMA(ar = .9, ma = .5, 10)   # first 10 psi-weights
# ARMAtoAR(ar = .9, ma = .5, 10)   # first 10 pi-weights
# ARMAtoMA(ar=1, ma=0, 20)
# ```

# %%
ex3_8_psi = vector("psi", sp.arma_to_ma(ar=.9, ma=.5, lag_max=10))
ex3_8_pi = vector("pi", sp.arma_to_ar(ar=.9, ma=.5, lag_max=10))
ex3_8_rw = vector("psi", sp.arma_to_ma(ar=1, lag_max=20))
print(ex3_8_psi.params.round(4).to_dict(), ex3_8_pi.params.round(4).to_dict(), sep="\n")

# %% [markdown]
# ## Examples 3.11 and 3.12 — ψ-weights of an ARMA(1,1) and an AR(2)
#
# ```r
# ARMAtoMA(ar=.9, ma=.5, 50)
# psi = ts(c(1, ARMAtoMA(ar=c(1.5, -.75), ma=0, 50)), start=0, freq=12)
# z = c(1,-1.5,.75); (a = polyroot(z)[1]); Arg(a); (theta = Arg(a)/(2*pi)); 1/theta
# ```

# %%
ex3_11_psi = vector("psi", sp.arma_to_ma(ar=.9, ma=.5, lag_max=50))
ex3_12_psi = vector("psi", sp.arma_to_ma(ar=[1.5, -.75], lag_max=50))
roots312 = sp.arma_roots(ar=[1.5, -.75])
z312 = roots312[roots312["imag"] > 0].iloc[0]
ex3_12_root = scalars(re=z312["real"], im=z312["imag"], arg=2 * np.pi * z312["frequency"],
                      period=1 / z312["frequency"])
print(roots312)

# %% [markdown]
# ## Example 3.15 — ACF and PACF of an AR(2)
#
# ```r
# ACF  = ts(ARMAacf(ar=c(1.5,-.75), lag=24), start=0, freq=12)
# PACF = ts(c(NA, ARMAacf(ar=c(1.5,-.75), lag=24, pacf=TRUE)), start=0, freq=12)
# ```
# The PACF of an AR(2) is zero beyond lag 2: StatsPAI returns about 1e-15
# there and Stata's Durbin–Levinson recursion 1e-14, so only lags 1 and 2
# are compared.

# %%
ex3_15_acf = vector("acf", sp.arma_acf(ar=[1.5, -.75], lag_max=24).iloc[1:])
pacf315 = sp.arma_acf(ar=[1.5, -.75], lag_max=24, pacf=True)
ex3_15_pacf = vector("pacf", pacf315.iloc[:2])
print(ex3_15_acf.params.round(3).to_dict(), pacf315.round(3).to_dict(), sep="\n")

# %% [markdown]
# ## Example 3.17 — Preliminary analysis of the Recruitment series
#
# ```r
# acf2(rec, 48)
# (regr = ar.ols(rec, order=2, demean=FALSE, intercept=TRUE))
# ```

# %%
rec = series("rec")
ex3_17_acf = acf_fit(rec, 48, pacf=True)
drec = pd.DataFrame({"rec": rec.to_numpy()})
drec["L1"], drec["L2"] = drec.rec.shift(1), drec.rec.shift(2)
ex3_17 = sp.regress("rec ~ L1 + L2", data=drec.dropna())
print(ex3_17.summary())

# %% [markdown]
# ## Example 3.27 — Yule–Walker estimation of the Recruitment series
#
# ```r
# rec.yw = ar.yw(rec, order=2)
# rec.yw$x.mean; rec.yw$ar; sqrt(diag(rec.yw$asy.var.coef)); rec.yw$var.pred
# ```
# `sp.ar_yw(rec, order_max=2, aic=False)`: like `ar.yw`, it scales the
# innovation variance by $n / (n - p - 1)$, and its standard errors are
# those of $\hat\sigma^2 \Gamma_p^{-1} / n$.

# %%
yw = sp.ar_yw(rec.to_numpy(), order_max=2, aic=False)
names = ["ar1", "ar2"]
ex3_27 = Fit(pd.Series(yw.params.to_numpy(), index=names), pd.Series(yw.se.to_numpy(), index=names))
ex3_27_var = scalars(mean=yw.x_mean, var_pred=yw.var_pred)
print(ex3_27.summary(), ex3_27_var.params.to_string(), sep="\n")  # book: 1.3316, -.4445 (.0422); 62.26, 94.80

# %% [markdown]
# ## Example 3.30 — Maximum likelihood for the Recruitment series
#
# ```r
# rec.mle = ar.mle(rec, order=2)
# ```

# %%
ex3_30 = arima_fit(sp.arima(rec.to_numpy(), order=(2, 0, 0)))
print(ex3_30.summary())  # book: 62.26, 1.3513, -.4613; var 89.34

# %% [markdown]
# ## Example 3.32 — Conditional least squares for an MA(1) of the differenced log varve
#
# ```r
# x = diff(log(varve))
# ## Gauss-Newton Estimation
# for (j in 1:niter){ ... w[t] = x[t] - para[j]*w[t-1]; z[t] = w[t-1] - para[j]*z[t-1] ...
#                     para[j+1] = para[j] + Szw[j]/Sz[j] }
# ```
# The book's Gauss–Newton steps minimise the conditional sum of squares;
# `sp.arima(..., method="condition")` and Stata's `arima, condition` find
# the minimiser (x_t = w_t + θ w_{t−1}, the sign of Stata and `sp.arima`).

# %%
dlv = np.diff(np.log(series("varve").to_numpy()))
css332 = sp.arima(dlv, order=(0, 0, 1), trend="n", method="condition")
ex3_32_css = scalars(theta=css332.params["ma.L1"])
print(css332.params)

# %% [markdown]
# ## Example 3.38 — Exponentially weighted moving average
#
# ```r
# set.seed(666)
# x = sarima.sim(d = 1, ma = -0.8, n = 100)
# (x.ima = HoltWinters(x, beta=FALSE, gamma=FALSE))
# ```
# `HoltWinters` starts the level at $x_1$ and chooses $\alpha$ by the sum of
# squared one-step errors; `sp.tssmooth(method="exponential", s0=x1)` and
# Stata's `tssmooth exponential, s0(x1)` do the same. The IMA(1,1) path is
# drawn in NumPy (burn-in 50) and written for the do-file. Stata's search
# stops at an α 8e-5 (relative) short of the minimiser that `sp.tssmooth`
# finds.

# %%
rng = np.random.default_rng(666)
e = rng.standard_normal(151)
x338 = np.cumsum(e[1:] - .8 * e[:-1])[50:]
pd.DataFrame({"x": x338}).to_csv(sim_path("ex3_38"), index=False, float_format="%.17g")
ewma = sp.tssmooth(x338, method="exponential", s0=x338[0])
ex3_38 = scalars(a=ewma.params["alpha"])
print(ewma.summary())

# %% [markdown]
# ## Example 3.39 — IMA(1,1) and ARIMA(1,1,1) for the log varve series
#
# ```r
# sarima(log(varve), 0, 1, 1)
# sarima(log(varve), 1, 1, 1, no.constant=TRUE)
# ```
# ```stata
# arima D.lvarve, ma(1)
# arima D.lvarve, ar(1) ma(1) noconstant
# ```

# %%
lvarve = np.log(series("varve").to_numpy())
ex3_39_ima = arima_fit(sp.arima(lvarve, order=(0, 1, 1), trend="c"), lost=1)
ex3_39_arima = arima_fit(sp.arima(lvarve, order=(1, 1, 1)), lost=1)
print(ex3_39_ima.summary(), ex3_39_arima.summary(), sep="\n")

# %% [markdown]
# ## Example 3.40 — Mortality regression with autocorrelated errors
#
# ```r
# trend = time(cmort); temp = tempr - mean(tempr); temp2 = temp^2
# summary(fit <- lm(cmort~trend + temp + temp2 + part, na.action=NULL))
# acf2(resid(fit), 52)
# sarima(cmort, 2,0,0, xreg=cbind(trend, temp, temp2, part))
# ```

# %%
mort = pd.DataFrame({"cmort": series("cmort").to_numpy(), "trend": series("cmort").index.to_numpy(),
                     "tempr": series("tempr").to_numpy(), "part": series("part").to_numpy()})
mort["temp"] = mort.tempr - mort.tempr.mean()
mort["temp2"] = mort.temp ** 2
xreg = ["trend", "temp", "temp2", "part"]
ols = sp.regress("cmort ~ trend + temp + temp2 + part", data=mort)
ex3_40_acf = acf_fit(np.asarray(ols.residuals()), 52, pacf=True)
ex3_40 = arima_fit(sp.arima(mort.cmort.to_numpy(), order=(2, 0, 0), exog=mort[xreg].to_numpy()),
                   exog=[f"x{j}" for j in range(1, 5)])
print(ex3_40.summary())

# %% [markdown]
# ## Example 3.41 — The lynx regression with AR(2) errors
#
# ```r
# pp = ts.intersect(L=Lynx, L1=lag(Lynx,-1), H1=lag(Hare,-1), dframe=TRUE)
# summary( fit <- lm(L~ L1 + L1:H1, data=pp, na.action=NULL) )
# acf2(resid(fit))
# sarima(pp$L, 2,0,0, xreg=cbind(L1=pp$L1, LH1=pp$L1*pp$H1))
# ```

# %%
lynx = pd.DataFrame({"L": series("Lynx").to_numpy(), "H": series("Hare").to_numpy()})
lynx["L1"], lynx["H1"] = lynx.L.shift(1), lynx.H.shift(1)
lynx["LH1"] = lynx.L1 * lynx.H1
lynx = lynx.dropna().reset_index(drop=True)
lols = sp.regress("L ~ L1 + LH1", data=lynx)
ex3_41_acf = acf_fit(np.asarray(lols.residuals()), 20, pacf=True)
ex3_41 = arima_fit(sp.arima(lynx.L.to_numpy(), order=(2, 0, 0), exog=lynx[["L1", "LH1"]].to_numpy()),
                   exog=["x1", "x2"])
print(ex3_41.summary())

# %% [markdown]
# ## Example 3.45 — Seasonal ARIMA for carbon dioxide
#
# ```r
# acf2(diff(diff(cardox,12)))
# sarima(cardox, d=1,q=1, D=1,Q=1,S=12)
# sarima(cardox, 1,1,1, 0,1,1,12)
# sarima.for(cardox, 60, 1,1,1, 0,1,1,12)
# ```
# ```stata
# arima cardox, arima(0,1,1) sarima(0,1,1,12) noconstant
# arima cardox, arima(1,1,1) sarima(0,1,1,12) noconstant
# tsappend, add(60)
# predict f, y dynamic(782)
# ```
# With $d + D = 2$ there is no constant. The forecast standard errors are
# StatsPAI's; the do-file computes them from the $\psi$-weights of the
# fitted model, $\hat\sigma (\sum_{j<h} \psi_j^2)^{1/2}$.

# %%
cardox = series("cardox").to_numpy()
dd = pd.Series(cardox).diff(12).diff().dropna().to_numpy()
ex3_45_acf = acf_fit(dd, 38, pacf=True)
ex3_45_ima = arima_fit(sp.arima(cardox, order=(0, 1, 1), seasonal_order=(0, 1, 1, 12)), lost=13)
fit45 = sp.arima(cardox, order=(1, 1, 1), seasonal_order=(0, 1, 1, 12))
ex3_45 = arima_fit(fit45, lost=13)
fc = fit45.forecast(60)
ex3_45_fcast = Fit(pd.Series(fc["forecast"].to_numpy(), index=[f"h{j}" for j in range(1, 61)]),
                   pd.Series(((fc["upper"] - fc["forecast"]) / normal.ppf(0.975)).to_numpy(),
                             index=[f"h{j}" for j in range(1, 61)]))
print(ex3_45_ima.summary(), ex3_45.summary(), sep="\n")
print(fc.iloc[[0, 11, 59]])

# %% [markdown]
# ## Example 3.43 — ACF and PACF of a mixed seasonal model
#
# ```r
# phi  = c(rep(0,11),.8)
# ACF  = ts(ARMAacf(ar=phi, ma=-.5, 50), start=0, freq=12)
# PACF = ts(c(0, ARMAacf(ar=phi, ma=-.5, 50, pacf=TRUE)), start=0, freq=12)
# ```
# The PACF halves at each lag and is below 4e-8 after lag 36; there the
# two Durbin–Levinson recursions differ by rounding (6e-16, absolute), which
# is a large relative difference, so lags 1–36 of the PACF are compared.

# %%
phi343 = [0] * 11 + [.8]
ex3_43_acf = vector("acf", sp.arma_acf(ar=phi343, ma=-.5, lag_max=50).iloc[1:])
ex3_43_pacf = vector("pacf", sp.arma_acf(ar=phi343, ma=-.5, lag_max=50, pacf=True).iloc[:36])
print(ex3_43_acf.params.round(3).head(14).to_dict())
