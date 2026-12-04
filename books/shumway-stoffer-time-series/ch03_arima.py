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
# Left out: the simulated pictures (3.2, 3.5, 3.12, 3.42), the theoretical
# ACFs and $\psi$-weights of Examples 3.8–3.15 and 3.43 (no StatsPAI
# function), the Gauss–Newton conditional least squares of Example 3.32
# (`sp.arima` has exact likelihood only; the MA(1) of the same series is
# fitted by maximum likelihood in Example 3.39), the bootstrap of
# Example 3.36, the simple exponential smoothing of Example 3.38
# (`HoltWinters`; StatsPAI has no exponential smoothing) and the
# polynomial of Example 3.35.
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
# The Yule–Walker equations are solved from the sample autocorrelations of
# `sp.corrgram`; `ar.yw` scales the innovation variance by
# $n / (n - p - 1)$ and its standard errors are those of
# $\hat\sigma^2 \Gamma_p^{-1} / n$.

# %%
def yule_walker(x, p):
    x = np.asarray(x, float)
    n = len(x)
    cg = sp.corrgram(x, lags=p, pac="yw")
    rho = np.r_[1.0, cg["AC"].to_numpy()]
    R = np.array([[rho[abs(i - j)] for j in range(p)] for i in range(p)])
    phi = np.linalg.solve(R, rho[1:])
    c0 = np.mean((x - x.mean()) ** 2)
    var_pred = c0 * np.prod(1 - cg["PAC"].to_numpy() ** 2) * n / (n - (p + 1))
    se = np.sqrt(np.diag(np.linalg.inv(R * c0) * var_pred / n))
    names = [f"ar{j}" for j in range(1, p + 1)]
    return Fit(pd.Series(phi, index=names), pd.Series(se, index=names)), scalars(mean=x.mean(), var_pred=var_pred)


ex3_27, ex3_27_var = yule_walker(rec, 2)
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
