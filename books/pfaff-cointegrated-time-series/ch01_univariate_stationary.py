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
# # Chapter 1 — Univariate analysis of stationary time series
#
# Pfaff, *Analysis of Integrated and Cointegrated Time Series with R* (2nd
# ed., 2008), Chapter 1, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# autocorrelations of a simulated AR(1), the roots of an estimated AR(2), and
# the Box–Jenkins analysis of the US unemployment rate (listings 1-1 to
# 1-4). Stata reference: [`stata/ch01.do`](stata/ch01.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `acf(y)`, `pacf(y)` | `sp.corrgram(y, lags=20)` | `corrgram y, lags(20)` |
# | `arima(y, order=c(2,0,0), include.mean=FALSE)` | `sp.arima(y, order=(2,0,0), trend="n")` | `arima y, ar(1/2) noconstant` |
# | `arima(y, order=c(p,0,q))` | `sp.arima(y, order=(p,0,q))` | `arima y, arima(p,0,q)` |
# | `Box.test(res, lag=20, type="Ljung-Box")` | `sp.ljungbox(res, lags=20)` | `wntestq e, lags(20)` |
# | `shapiro.test(res)` | `sp.swilk(res)` | `swilk e` |
# | `auto.arima(y, max.p=3, max.q=3, ic="aic")` | AIC of `sp.arima` over the grid | AIC of `arima` over the grid (`estat ic`) |
# | `predict(arma11, n.ahead=10)` | `.forecast(10)` | `predict f, dynamic(100)`; `predict m, mse dynamic(100)` |
#
# **The book's numbers.** Listings 1-1 and 1-2 simulate with R's random
# numbers, which NumPy cannot reproduce: the draws here (seed 123456) are
# NumPy's, written to a CSV that the do-file reads, so StatsPAI and Stata
# see the same series but neither sees the book's. The unemployment
# results (1-3, 1-4) use the book's data. R's `pacf` is the Yule–Walker
# partial autocorrelation; `sp.corrgram` and Stata's `corrgram` report the
# regression-based one, which differs slightly.
#
# **Not covered.** The figures (series, correlograms, unit circle,
# `tsdiag`). `forecast::auto.arima` searches stepwise; the grid below fits
# all 16 models with p, q ≤ 3 and picks the smallest AIC. `sp.arima(auto=True)`
# chooses by AICc and has no `ic=` option, so it is shown but not compared.
#
# Original code for this chapter: [`Rcode-1-1.R`](original/inst/book-ex/Rcode-1-1.R),
# [`Rcode-1-2.R`](original/inst/book-ex/Rcode-1-2.R),
# [`Rcode-1-3.R`](original/inst/book-ex/Rcode-1-3.R) and
# [`Rcode-1-4.R`](original/inst/book-ex/Rcode-1-4.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from urca_data import read, sim_path
from pffit import Fit, scalars

Z975 = stats.norm.ppf(0.975)


def arma_fit(a, ar=0, ma=0, const=True) -> Fit:
    """An sp.arima result named as Stata's arima stores it (pall): y:_cons,
    ARMA:L.ar ..., ARMA:L.ma ..., sigma:_cons (sigma = sqrt(sigma2), delta method)."""
    p, s = a.params, a.std_errors
    names, b, se = [], [], []
    if const:
        names.append("y__cons"); b.append(p["const"]); se.append(s["const"])
    for j in range(1, ar + 1):
        names.append(f"ARMA_L{'' if j == 1 else j}.ar"); b.append(p[f"ar.L{j}"]); se.append(s[f"ar.L{j}"])
    for j in range(1, ma + 1):
        names.append(f"ARMA_L{'' if j == 1 else j}.ma"); b.append(p[f"ma.L{j}"]); se.append(s[f"ma.L{j}"])
    sig = np.sqrt(p["sigma2"])
    names.append("sigma__cons"); b.append(sig); se.append(s["sigma2"] / (2 * sig))
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), int(a.n))


def arma_ic(a) -> Fit:
    return scalars(ll=a.log_likelihood, aic=a.aic)


# %% [markdown]
# ## 1.1 — Autocorrelations of a simulated AR(1) (listing 1-1)
#
# $y_t = 0.9\,y_{t-1} + \varepsilon_t$, 100 observations after a burn-in of
# 100.
#
# ```stata
# corrgram y, lags(20)
# ```

# %%
rng = np.random.default_rng(123456)
e = rng.standard_normal(200)
y = np.zeros(200)
for t in range(1, 200):
    y[t] = 0.9 * y[t - 1] + e[t]
ar1 = y[100:]
pd.DataFrame({"y": ar1}).to_csv(sim_path("ch01_ar1"), index=False, float_format="%.17g")
cg = sp.corrgram(ar1, lags=20)
ex1_1_acf = scalars(**{f"ac{k}": cg.loc[k, "AC"] for k in cg.index},
                    **{f"pac{k}": cg.loc[k, "PAC"] for k in cg.index},
                    **{f"Q{k}": cg.loc[k, "Q"] for k in cg.index})
print(cg.head(10).round(4))

# %% [markdown]
# ## 1.2 — An AR(2) and its roots (listing 1-2)
#
# $y_t = 0.6\,y_{t-1} - 0.28\,y_{t-2} + \varepsilon_t$, 1,000 observations
# from zero, fitted by maximum likelihood without a mean. The roots of
# $1 - \hat\phi_1 z - \hat\phi_2 z^2$ lie outside the unit circle.
#
# ```stata
# arima y, ar(1/2) noconstant
# ```

# %%
eps = rng.standard_normal(1000)
y2 = np.zeros(1000)
for t in range(1000):
    y2[t] = eps[t] + (0.6 * y2[t - 1] if t >= 1 else 0) - (0.28 * y2[t - 2] if t >= 2 else 0)
pd.DataFrame({"y": y2}).to_csv(sim_path("ch01_ar2"), index=False, float_format="%.17g")
a2 = sp.arima(y2, order=(2, 0, 0), trend="n", vce="oim")
ex1_2_ar2 = arma_fit(a2, ar=2, const=False)
roots = np.roots([-a2.params["ar.L2"], -a2.params["ar.L1"], 1])
print(a2.params.round(4).to_dict(), "\nroots:", roots.round(4), "moduli:", np.abs(roots).round(4))

# %% [markdown]
# ## 1.3 — Box–Jenkins for US unemployment (listing 1-3)
#
# The log unemployment rate of the extended Nelson–Plosser data,
# 1890–1988. ARMA(2,0) with its residual diagnostics, ARMA(3,0) with the
# likelihood-ratio test against ARMA(2,0), and ARMA(1,1).
#
# ```stata
# arima y, ar(1/2) vce(oim)
# predict e20, residuals
# wntestq e20, lags(20)
# swilk e20
# arima y, ar(1/3) vce(oim)
# arima y, arima(1,0,1) vce(oim)
# ```
#
# Standard errors are the observed-information ones (R's `arima`; Stata's
# `vce(oim)`).

# %%
un = read("npext")["unemploy"].dropna().to_numpy()
fits = {}
for name, (p, q) in {"arma20": (2, 0), "arma30": (3, 0), "arma11": (1, 1)}.items():
    fits[name] = sp.arima(un, order=(p, 0, q), vce="oim")
    globals()[f"ex1_3_{name}"] = arma_fit(fits[name], ar=p, ma=q)
    globals()[f"ex1_3_{name}_ic"] = arma_ic(fits[name])
for name in ("arma20", "arma11"):
    res = np.asarray(fits[name].residuals, float)
    lb = sp.ljungbox(res, lags=20)
    sw = sp.swilk(pd.DataFrame({"e": res}))
    globals()[f"ex1_3_{name}_diag"] = scalars(Q=lb["statistic"].iloc[0], pQ=lb["p_value"].iloc[0], W=sw.loc["e", "W"])
lr = 2 * (fits["arma30"].log_likelihood - fits["arma20"].log_likelihood)
ex1_3_lrtest = scalars(chi2=lr, p=stats.chi2.sf(lr, 1))
print(fits["arma11"].summary())

# %% [markdown]
# The information criterion over all ARMA(p, q), p, q ≤ 3:
#
# ```stata
# forvalues p = 0/3 {
#     forvalues q = 0/3 {
#         arima y, arima(`p',0,`q')
#         estat ic
#     }
# }
# ```
#
# The ARMA(3,2) likelihood is highest where an MA root lies on the unit
# circle (log likelihood −44.03, against −47.16 at the best invertible
# point). Stata's `arima` stops at the boundary point; `sp.arima` by
# default reports the invertible one, as R does, and warns that the other
# is higher. For this one model `boundary="adopt"` reports Stata's point.
# (ARMA(2,2) also has a higher boundary point, −45.85, but there Stata
# stops at the invertible maximum, −47.28, as the default does.) The model
# with the smallest AIC, ARMA(2,3), is the same either way.

# %%
aic = {}
for p in range(4):
    for q in range(4):
        aic[f"p{p}q{q}"] = sp.arima(un, order=(p, 0, q),
                                      boundary="adopt" if (p, q) == (3, 2) else "interior").aic
ex1_3_aic_grid = scalars(**{k: v for k, v in aic.items() if k != "p3q2"})
ex1_3_aic_p3q2 = aic["p3q2"]
best = min(aic, key=aic.get)
print(pd.Series(aic).round(3).sort_values().head(5), "\nsmallest AIC:", best)
print("sp.arima(auto=True) (AICc, stepwise):", sp.arima(un, auto=True, max_p=3, max_q=3).order)

# %% [markdown]
# ## 1.4 — Forecasts of the ARMA(1,1) (listing 1-4)
#
# Ten years ahead with ±2 standard errors.
#
# ```stata
# tsappend, add(10)
# predict f, y dynamic(1989)
# predict m, mse dynamic(1989)
# ```

# %%
fc = fits["arma11"].forecast(10)
fse = (fc["upper"] - fc["forecast"]) / Z975
ex1_4_fc = Fit(pd.Series(fc["forecast"].to_numpy(), index=[f"h{h}" for h in range(1, 11)]),
               pd.Series(fse.to_numpy(), index=[f"h{h}" for h in range(1, 11)]))
f, s_ = fc["forecast"].to_numpy(), fse.to_numpy()
print(pd.DataFrame({"forecast": f, "se": s_, "lower": f - 2 * s_, "upper": f + 2 * s_}, index=range(1989, 1999)).round(4))
