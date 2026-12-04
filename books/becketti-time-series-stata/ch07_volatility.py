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
# # Chapter 7 — Modeling time-series volatility
#
# Becketti, *Introduction to Time Series Using Stata* (rev. ed., 2020),
# Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# `garch-1.do` (the volatility of the TED spread and of GDP growth),
# `garch-2.do` (ARCH models of GDP growth) and `garch-3.do` (ARCH and GARCH
# models of CPI inflation). Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `estat archlm, lags(1 2 3 4)` | `sp.estat(fit, "archlm", lags=k)` |
# | `arch y, ar(1) arch(1 2)` | `sp.garch(y, p=0, q=2, ar=1, vce="opg")` |
# | `predict v, variance` | `.sigma2` |
# | `arima y, arima(2,0,1)` | `sp.arima(y, order=(2, 0, 1))` |
#
# **Not covered.** `sp.garch` writes the mean equation as a constant with
# AR(k) disturbances; it has no MA terms. The book's ARCH models with an
# MA(2) mean (`arch growth, ma(1 2) arch(...)`, three models) and every
# model of `garch-3.do` with an ARMA(2,1) mean (`arch inflation,
# arima(2,0,1) arch(1 2 3)`, the three GARCH variants and the two EGARCH
# models) cannot be fitted; they are listed in the notes on StatsPAI.
#
# Stata's `arima` and `arch` stop their default iterations short of the
# maximum of the likelihood; the do-file uses Newton–Raphson with tight
# tolerances (OPG standard errors, the default of both commands).
#
# Original code for this chapter: [`garch-1.do`](original/garch-1.do),
# [`garch-2.do`](original/garch-2.do) and [`garch-3.do`](original/garch-3.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read_data, tm, td_to_timestamp
from bkfit import Fit, scalars, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)


def arima_fit(r) -> Fit:
    p, s = r.params, r.std_errors
    arma = [k for k in p.index if k.startswith("ar.L")] + [k for k in p.index if k.startswith("ma.L")]
    sig = float(np.sqrt(p["sigma2"]))
    names = arma + ["sig", "const"]
    return Fit(pd.Series([p[k] for k in arma] + [sig, p["const"]], index=names),
               pd.Series([s[k] for k in arma] + [s["sigma2"] / (2 * sig), s["const"]], index=names),
               nobs=int(r.n))


def arch_fit(r) -> Fit:
    """sp.garch estimates named and ordered as Stata's arch stores them:
    mean, AR, ARCH, GARCH, then the variance constant."""
    p, s = r.params, r.std_errors
    keys = ["mu"] + [k for k in p.index if k.startswith("ar[")] + [k for k in p.index if k.startswith("alpha[")] \
        + [k for k in p.index if k.startswith("beta[")] + ["omega"]
    names = [k.replace("[", "").replace("]", "") for k in keys]
    return Fit(pd.Series(p[keys].to_numpy(), index=names), pd.Series(s[keys].to_numpy(), index=names), nobs=int(r.n))


def archlm(fit, lags) -> Fit:
    out = {}
    for k in lags:
        r = sp.estat(fit, "archlm", lags=k, print_results=False)
        out[f"chi2_{k}"], out[f"p_{k}"] = r["statistic"], r["pvalue"]
    return scalars(**out)


# %% [markdown]
# ## 7.1 — Volatility of the TED spread and of GDP growth (`garch-1.do`)
#
# ```stata
# use daily
# generate ted = 100*(libor3m - otr3m)
# keep if !missing(ted)
# summarize D.ted, detail
# generate dted = D.ted
# egen sddted = sd(dted), by(year)
# use quarterly
# generate growth = 400*(lrgdp - L.lrgdp)
# egen sdgrowth = sd(growth), by(year)
# egen qsdgrowth = sd(growth), by(quint)       // half-decades
# ```
#
# `daily` is `tsset` by calendar day, so `D.ted` is missing after every
# weekend and holiday; `sp.lag(..., time="date")` keeps those gaps.

# %%
dly = read_data("daily")
dly["ted"] = f32(100 * (dly.libor3m - dly.otr3m))
dly = dly.dropna(subset=["ted"]).reset_index(drop=True)
dly["dted"] = dly.ted - sp.lag(dly, "ted", 1, time="date")
sec7_1_dted = summ(dly, ["dted"])
dly["year"] = td_to_timestamp(dly.date).year.to_numpy()
sd_year = dly.groupby("year").dted.std()
sec7_1_sddted = scalars(**{f"y{y}": v for y, v in sd_year.items()})
print(sd_year.round(2))

q = read_data("quarterly")
q["lrgdp"] = f32(np.log(q.gdp2005))
q["growth"] = f32(400 * (q.lrgdp - q.lrgdp.shift(1)))
q["year"] = 1960 + np.floor(q.date / 4)
decade = 10 * np.trunc(q.year / 10)
q["quint"] = np.where(q.year - decade < 5, decade, decade + 5)
sec7_1_sdgrowth = scalars(**{f"y{int(y)}": v for y, v in q.groupby("year").growth.std().dropna().items()})
sec7_1_qsdgrowth = scalars(**{f"q{int(y)}": v for y, v in q.groupby("quint").growth.std().dropna().items()})

# %% [markdown]
# ## 7.2 — ARCH models of GDP growth (`garch-2.do`)
#
# ```stata
# arima growth, ar(1)
# regress L(0/1).growth
# display = _b[_cons]/(1 - _b[L1.growth])
# estat archlm, lags(1)
# estat archlm, lags(1 2 3 4)
# arch growth, ar(1) arch(1)
# arch growth, ar(1) arch(1 2)
# arch growth, ar(1) arch(1 2 3)
# arima growth, ma(1 2)
# arch growth, ar(1) arch(1 2)
# predict variance, variance
# ```

# %%
gq = q.dropna(subset=["growth"]).reset_index(drop=True)
growth = gq.growth.to_numpy()
sec7_2_arima_ar1 = arima_fit(sp.arima(growth, order=(1, 0, 0)))
gq["L_growth"] = gq.growth.shift(1)
sec7_2_ols = sp.regress("growth ~ L_growth", data=gq)
sec7_2_mean = sec7_2_ols.params["Intercept"] / (1 - sec7_2_ols.params["L_growth"])
sec7_2_archlm = archlm(sec7_2_ols, [1, 2, 3, 4])
for k in (1, 2, 3):
    r = sp.garch(growth, p=0, q=k, ar=1, vce="opg")
    globals()[f"sec7_2_arch{k}"] = arch_fit(r)
    if k == 2:
        arch2 = r
print(pd.DataFrame({"b": sec7_2_arch2.params, "se": sec7_2_arch2.std_errors}))
sec7_2_arima_ma2 = arima_fit(sp.arima(growth, order=(0, 0, 2)))
v = np.asarray(arch2.sigma2, float)
sec7_2_variance = scalars(first=v[0], second=v[1], mean=v.mean(), max=v.max(), last=v[-1])

# %% [markdown]
# ## 7.3 — CPI inflation (`garch-3.do`)
#
# ```stata
# use monthly
# drop if date<tm(1960m1)
# generate lcpi = log(cpi)
# generate inflation = 1200*D.lcpi
# regress L(0/8)D.lcpi
# estat archlm, lags(1,2,3,4)
# arima inflation, arima(2,0,1)
# ```

# %%
mo = read_data("monthly")
mo = mo[mo.date >= tm(1960, 1)].reset_index(drop=True)
mo["lcpi"] = f32(np.log(mo.cpi))
mo["D_lcpi"] = mo.lcpi - mo.lcpi.shift(1)
mo["inflation"] = f32(1200 * mo.D_lcpi)
for k in range(1, 9):
    mo[f"L{k}_D_lcpi"] = mo.D_lcpi.shift(k)
sec7_3_ols = sp.regress("D_lcpi ~ " + " + ".join(f"L{k}_D_lcpi" for k in range(1, 9)), data=mo)
sec7_3_archlm = archlm(sec7_3_ols, [1, 2, 3, 4])
infl = mo.inflation.dropna().to_numpy()
sec7_3_arma21 = arima_fit(sp.arima(infl, order=(2, 0, 1)))
print(sp.regtable(sec7_3_ols))
print(sec7_3_archlm.params)
