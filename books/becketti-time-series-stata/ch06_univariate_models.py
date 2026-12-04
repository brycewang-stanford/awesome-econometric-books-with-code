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
# # Chapter 6 — Univariate time-series models
#
# Becketti, *Introduction to Time Series Using Stata* (rev. ed., 2020),
# Chapter 6, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# `bj-1.do` (AR roots), `gdp-1.do` (a trend line for real GDP), `gdp-2.do`
# (correlograms of simulated processes), `gdp-3.do` (ARIMA models of GDP
# growth) and `gdp-4.do` (comparing forecasts). The Holt–Winters smooths of
# `gdp-1.do` and `gdp-4.do` are in Chapter 3's script, with the other
# `tssmooth` filters. Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `arima y, arima(1,0,2)` | `sp.arima(y, order=(1, 0, 2))` |
# | `arima y x, ar(1)` | `sp.arima(y, order=(1, 0, 0), exog=x)` |
# | `estat ic` | `.log_likelihood`, `.aic`, `.bic` |
# | `predict yhat` (one step) | `.fitted_values` |
# | `predict r, residual` | `.residuals` |
# | `corrgram x, lags(20)` / `ac` / `pac` | `sp.corrgram(x, lags=20)` |
# | `wntestq r` | `sp.ljungbox(r, lags)` |
# | `wntestb r` | `sp.cumulative_periodogram_test(r)` |
#
# `predict, dynamic()`, `predict, structural` and `predict, t0()` have no
# StatsPAI method: they are computed below from StatsPAI's estimates and
# residuals (the recursions of an AR(1) and an MA(2) model are short).
#
# Stata's `arima` stops its default iterations about 1e-4 (relative) short of
# the maximum of the likelihood; the do-file uses Newton–Raphson with tight
# tolerances (and keeps the default OPG standard errors), which reaches it.
#
# Original code for this chapter: [`bj-1.do`](original/bj-1.do),
# [`gdp-1.do`](original/gdp-1.do), [`gdp-2.do`](original/gdp-2.do),
# [`gdp-3.do`](original/gdp-3.do), [`gdp-4.do`](original/gdp-4.do) and
# [`qroots.ado`](original/qroots.ado)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read_data, sim_path, tq
from bkfit import Fit, scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)


def arima_fit(r, exog=()) -> Fit:
    """ARIMA estimates in the order of Stata's e(b): regressors, AR, MA, sigma; the mean last."""
    p, s = r.params, r.std_errors
    arma = [k for k in p.index if k.startswith("ar.L")] + [k for k in p.index if k.startswith("ma.L")]
    sig = float(np.sqrt(p["sigma2"]))
    names = list(exog) + arma + ["sig"] + (["const"] if "const" in p.index else [])
    b = [p[k] for k in exog] + [p[k] for k in arma] + [sig] + ([p["const"]] if "const" in p.index else [])
    se = ([s[k] for k in exog] + [s[k] for k in arma] + [s["sigma2"] / (2 * sig)]
          + ([s["const"]] if "const" in p.index else []))
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(r.n))


def ic(r) -> Fit:
    return scalars(ll=r.log_likelihood, aic=r.aic, bic=r.bic)


# %% [markdown]
# ## 6.1 — AR(2) roots (`bj-1.do`)
#
# The book's `qroots` program solves $a r^2 + b r + c = 0$ for the AR(2)
# $y_t = 0.9 y_{t-1} - 0.85 y_{t-2}$ (`a=0.85, b=-0.9, c=1`): the roots are
# complex and their modulus is above one, so the process is stationary.

# %%
a, b, c = 0.85, -0.9, 1.0
roots = np.roots([a, b, c])
sec6_1_qroots = scalars(disc=b ** 2 - 4 * a * c, re=roots[0].real, im=abs(roots[0].imag), mod=abs(roots[0]))
print(roots, abs(roots))

# %% [markdown]
# ## 6.2 — A trend line for real GDP (`gdp-1.do`)
#
# ```stata
# generate lrgdp = log(gdp2005)
# regress lrgdp date
# display 400 * _b[date]
# ```

# %%
q = read_data("quarterly")
q["lrgdp"] = f32(np.log(q.gdp2005))
sec6_2_trend = sp.regress("lrgdp ~ date", data=q)
sec6_2_growth = 400 * sec6_2_trend.params["date"]
print(sec6_2_trend.summary())

# %% [markdown]
# ## 6.3 — Correlograms of known processes (`gdp-2.do`)
#
# 120 draws of white noise and of AR(1), AR(2), MA(1), MA(2) and ARMA(1,1)
# processes built from it; the autocorrelations and partial
# autocorrelations to lag 20 are those `ac` and `pac` plot.

# %%
rng = np.random.default_rng(95)
n = 120
eps = rng.standard_normal(n)
sim = pd.DataFrame({"t": np.arange(1, n + 1, dtype=float), "epsilon": eps})
sim.to_csv(sim_path("gdp2"), index=False, float_format="%.17g")


def recursion(start, coef, ma=()):
    x = np.full(n, np.nan)
    x[: len(start)] = start
    for t in range(len(start), n):
        x[t] = sum(cf * x[t - j - 1] for j, cf in enumerate(coef)) + eps[t] + sum(
            m * eps[t - j - 1] for j, m in enumerate(ma))
    return x


procs = {
    "epsilon": eps,
    "ar1_9": recursion(eps[:1], [0.9]),
    "ar1_7": recursion(eps[:1], [0.7]),
    "ar2": recursion(eps[:2], [0.9, -0.1]),
    "ma1": np.r_[np.nan, eps[1:] - 0.9 * eps[:-1]],
    "ma2": np.r_[np.nan, np.nan, eps[2:] - 0.9 * eps[1:-1] + 0.1 * eps[:-2]],
    "arma11": recursion(eps[:1], [0.7], [-0.5]),
}
for name, x in procs.items():
    cg = sp.corrgram(pd.Series(x).dropna(), lags=20)
    globals()[f"sec6_3_{name}"] = scalars(**{f"ac{k}": cg.loc[k, "AC"] for k in cg.index},
                                          **{f"pac{k}": cg.loc[k, "PAC"] for k in cg.index})
print(sp.corrgram(pd.Series(procs["ar2"]), lags=10))

# %% [markdown]
# ## 6.4 — ARIMA models of GDP growth (`gdp-3.do`)
#
# ```stata
# generate growth = lrgdp - L.lrgdp
# arima growth, arima(1,0,2)
# estat ic
# arima growth, arima(1,0,1)
# estat ic
# arima growth, ar(1)
# arima growth, ma(1 2)
# arima growth, ar(1 2)
# arima growth, ma(1 2 3)
# arima growth, ma(1 2)
# predict resid, residual
# wntestq resid
# wntestb resid
# ```

# %%
q["growth"] = f32(q.lrgdp - q.lrgdp.shift(1))
gq = q.dropna(subset=["growth"]).reset_index(drop=True)
growth = gq.growth.to_numpy()
models = {"arma12": (1, 0, 2), "arma11": (1, 0, 1), "ar1": (1, 0, 0), "ma2": (0, 0, 2), "ar2": (2, 0, 0),
          "ma3": (0, 0, 3)}
fits = {k: sp.arima(growth, order=o) for k, o in models.items()}
for k, r in fits.items():
    globals()[f"sec6_4_{k}"] = arima_fit(r)
sec6_4_arma12_ic = ic(fits["arma12"])
sec6_4_arma11_ic = ic(fits["arma11"])
sec6_4_arma12_annual = 400 * fits["arma12"].params["const"]
print(fits["arma12"].summary())

# psi weights of the two models of the book's first table
p = fits["arma12"].params
psi = [p["ar.L1"] + p["ma.L1"]]
psi.append(p["ar.L1"] * psi[0] + p["ma.L2"])
psi += [p["ar.L1"] * psi[1], p["ar.L1"] ** 2 * psi[1]]
p2 = fits["arma11"].params
psi2 = [p2["ar.L1"] + p2["ma.L1"]]
psi2 += [p2["ar.L1"] * psi2[0], p2["ar.L1"] ** 2 * psi2[0], p2["ar.L1"] ** 3 * psi2[0]]
sec6_4_psi = scalars(**{f"m1_{j + 1}": v for j, v in enumerate(psi)}, **{f"m2_{j + 1}": v for j, v in enumerate(psi2)})

resid = pd.Series(fits["ma2"].residuals)
lb = sp.ljungbox(resid, 40).iloc[-1]
sec6_4_wntestq = scalars(Q=lb["statistic"], p=lb["p_value"])
bart = sp.cumulative_periodogram_test(resid.to_numpy())
print(bart)
sec6_4_wntestb = scalars(stat=bart.statistic, p=bart.pvalue)

# %% [markdown]
# ### Predictions of the AR(1) and MA(2) models
#
# ```stata
# arima growth, ar(1)
# predict arxb                          // one step ahead
# predict arst, structural              // the mean
# predict ardy, dynamic(tq(2008q1))     // dynamic from 2008q1 on
# predict art0, t0(tq(2008q1))          // one step, the filter started in 2008q1
# arima growth, ma(1 2)
# predict maxb
# predict mady, dynamic(tq(2008q1))
# ```
#
# The predictions are compared from 2007q1 on (the book lists them), at an
# annual rate (`400 *`).

# %%
dates = gq.date.to_numpy()
t08 = int(np.flatnonzero(dates == tq(2008, 1))[0])
show = dates > tq(2006, 4)


def ar1_paths(r, y, t0):
    mu, phi = r.params["const"], r.params["ar.L1"]
    xb = np.asarray(r.fitted_values, float)
    dy = xb.copy()
    dy[t0:] = mu + phi ** np.arange(1, len(y) - t0 + 1) * (y[t0 - 1] - mu)
    st = np.full(len(y), mu)
    tz = np.full(len(y), np.nan)
    tz[t0] = mu
    tz[t0 + 1:] = mu + phi * (y[t0:-1] - mu)
    return xb, st, dy, tz


def ma2_dynamic(r, t0):
    mu, t1, t2 = r.params["const"], r.params["ma.L1"], r.params["ma.L2"]
    xb, e = np.asarray(r.fitted_values, float), np.asarray(r.residuals, float)
    dy = xb.copy()
    dy[t0] = mu + t1 * e[t0 - 1] + t2 * e[t0 - 2]
    dy[t0 + 1] = mu + t2 * e[t0 - 1]
    dy[t0 + 2:] = mu
    return xb, dy


axb, ast, ady, at0 = ar1_paths(fits["ar1"], growth, t08)
mxb, mdy = ma2_dynamic(fits["ma2"], t08)
for name, path in {"arxb": axb, "arst": ast, "ardy": ady, "art0": at0, "maxb": mxb, "mady": mdy}.items():
    v = 400 * path[show]
    v = v[~np.isnan(v)]                      # t0(): nothing before 2008q1
    globals()[f"sec6_4_{name}"] = scalars(**{f"p{j}": x for j, x in enumerate(v, 1)})
print(pd.DataFrame({"growth": 400 * growth[show], "arxb": 400 * axb[show], "ardy": 400 * ady[show],
                    "maxb": 400 * mxb[show], "mady": 400 * mdy[show]}).round(2))

# %% [markdown]
# ## 6.5 — Comparing forecasts (`gdp-4.do`)
#
# Models fitted to 1947q2–2002q1 and used to forecast 2002q2–2012q1.
#
# ```stata
# generate growth = 400*D.lrgdp
# regress lrgdp date if date<tq(2002q2)
# arima growth if date<tq(2002q2), ar(1)
# predict ardg, dynamic(tq(2002q2))
# arima growth if date<tq(2002q2), ma(1 2)
# predict madg, dynamic(tq(2002q2))
# arima lrgdp date, arima(1,0,2)
# arima growth paych if date<tq(2002q2), ar(1)      // ARMAX: payroll growth
# predict armax, dynamic(tq(2002q2))
# ```

# %%
q["g400"] = f32(400 * (q.lrgdp - q.lrgdp.shift(1)))
T02 = tq(2002, 2)
sec6_5_trend = sp.regress("lrgdp ~ date", data=q[q.date < T02])
est = q[(q.date < T02)].dropna(subset=["g400"]).reset_index(drop=True)
full = q.dropna(subset=["g400"]).reset_index(drop=True)
t0 = len(est)
ar1 = sp.arima(est.g400.to_numpy(), order=(1, 0, 0))
ma2 = sp.arima(est.g400.to_numpy(), order=(0, 0, 2))
sec6_5_ar1, sec6_5_ma2 = arima_fit(ar1), arima_fit(ma2)
h = len(full) - t0
mu, phi = ar1.params["const"], ar1.params["ar.L1"]
ardg = mu + phi ** np.arange(1, h + 1) * (full.g400[t0 - 1] - mu)
e = np.asarray(ma2.residuals, float)
m0, th1, th2 = ma2.params["const"], ma2.params["ma.L1"], ma2.params["ma.L2"]
madg = np.r_[m0 + th1 * e[-1] + th2 * e[-2], m0 + th2 * e[-1], np.full(h - 2, m0)]
sec6_5_ardg = scalars(**{f"h{j}": v for j, v in enumerate(ardg, 1)})
sec6_5_madg = scalars(**{f"h{j}": v for j, v in enumerate(madg, 1)})

lev = sp.arima(q.lrgdp.to_numpy(), order=(1, 0, 2), exog=q[["date"]].to_numpy())
sec6_5_levels = arima_fit(lev, exog=["x1"])
print(lev.summary())

# ARMAX: quarterly growth of payroll employment (the last month of each quarter)
mo = read_data("monthly").sort_values("date").reset_index(drop=True)
mo["paych"] = 400 * (mo.payroll - mo.payroll.shift(3)) / mo.payroll.shift(3)
mo["paych"] = f32(mo.paych)
mo = mo[((mo.date % 12) + 1) % 3 == 0]
mo["qdate"] = (mo.date // 3).astype(int)
qm = q.merge(mo[["qdate", "paych"]].rename(columns={"qdate": "date"}), on="date", how="left")
xest = qm[qm.date < T02].dropna(subset=["g400", "paych"]).reset_index(drop=True)
armax = sp.arima(xest.g400.to_numpy(), order=(1, 0, 0), exog=xest[["paych"]].to_numpy())
sec6_5_armax = arima_fit(armax, exog=["x1"])
xfull = qm.dropna(subset=["g400", "paych"]).reset_index(drop=True)
b0, b1, ph = armax.params["const"], armax.params["x1"], armax.params["ar.L1"]
struct = b0 + b1 * xfull.paych.to_numpy()
k0 = len(xest)
dyn = struct[k0:] + ph ** np.arange(1, len(xfull) - k0 + 1) * (xfull.g400[k0 - 1] - struct[k0 - 1])
sec6_5_armax_dyn = scalars(**{f"h{j}": v for j, v in enumerate(dyn, 1)})
print(pd.DataFrame({"growth": full.g400[t0:t0 + 4].to_numpy(), "AR(1)": ardg[:4], "MA(2)": madg[:4],
                    "ARMAX": dyn[:4]}).round(2))
