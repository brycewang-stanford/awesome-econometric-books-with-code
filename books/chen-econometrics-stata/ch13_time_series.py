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
# # Chapter 13 — Stationary Time Series
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 13 (第13章 平稳时间序列),
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch13.do`](stata/ch13.do), the author's
# `Chapter_13.do`.
#
# The chapter forecasts China's GDP with autoregressions, fits an
# autoregressive distributed lag model of the Great Wall frontier, a VAR of
# US inflation and unemployment, a trend model and monthly seasonal dummies.
#
# `sp.lag(data, x, k, time=)` is Stata's `L(k).x` (missing across gaps);
# `sp.corrgram` is `corrgram`; `sp.estat(r, "ic")` is `estat ic`;
# `sp.var` is `var` / `varbasic`, and its methods `irf`, `lag_exclusion`,
# `lm_test`, `stability`, `granger_table` and `forecast` are `irf create`,
# `varwle`, `varlmar`, `varstable`, `vargranger` and `fcast compute`;
# `sp.varsoc` is `varsoc`. Stata's `gen` and `predict` store floats, hence
# the `f32` round trips.
#
# Original code for this chapter: [`Chapter_13.do`](original/Chapter_13.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import Fit, nl, scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)


def gdp() -> pd.DataFrame:
    g = read_data("gdp_china")
    g["lny"] = f32(np.log(g.y))
    g["dlny"] = f32(g.lny - sp.lag(g, "lny", 1, time="year"))
    for k in (1, 2, 3):
        g[f"L{k}_dlny"] = sp.lag(g, "dlny", k, time="year")
    return g


# %% [markdown]
# ## 13.1 — China's GDP growth and its autocorrelations
#
# ```stata
# gen lny=log(y)
# gen dlny=d.lny
# gen g=(y-l.y)/l.y
# corrgram dlny
# ```

# %%
g = gdp()
g["g"] = f32((g.y - sp.lag(g, "y", 1, time="year")) / sp.lag(g, "y", 1, time="year"))
cg = sp.corrgram(g.dlny.dropna())
sec13_1_corrgram = scalars(**{f"{k}{j}": cg.loc[j, c] for j in cg.index
                              for k, c in (("ac", "AC"), ("pac", "PAC"), ("q", "Q"))})
print(cg.round(4))

# %% [markdown]
# ## 13.2 — An AR(1) forecast of 2013
#
# ```stata
# reg dlny l.dlny if year<2013, r
# predict dlny1
# dis exp(lny[35]+dlny1[36])
# dis y[36]-exp(lny[35]+dlny1[36])
# ```


# %%
def ar_forecast(r, name: str) -> Fit:
    """predict (a float variable) for 2013, and the implied level of GDP."""
    p = f32(r.predict(g))[35]
    yhat = np.exp(g.lny[34] + p)
    return scalars(**{name: p, "yhat": yhat, "err": g.y[35] - yhat})


est = g[g.year < 2013]
sec13_2_ar1 = sp.regress("dlny ~ L1_dlny", data=est, robust="hc1")
sec13_2_fcast = ar_forecast(sec13_2_ar1, "dlny1")
print(sec13_2_fcast.params.round(4))

# %% [markdown]
# ## 13.3 — Choosing the lag length; an AR(2) forecast
#
# ```stata
# quietly reg dlny l.dlny if year<2013, r
# estat ic
# reg dlny l(1/2).dlny if year<2013, r
# estat ic
# reg dlny l(1/3).dlny if year<2013, r
# estat ic
# ```
# Each regression uses its own sample (33, 32 and 31 years), as in the book.


# %%
def ic(r) -> Fit:
    s = sp.estat(r, "ic", print_results=False)
    return scalars(N=s["n"], ll=s["ll"], aic=s["AIC"], bic=s["BIC"])


sec13_3_ic_ar1 = ic(sec13_2_ar1)
sec13_3_ar2 = sp.regress("dlny ~ L1_dlny + L2_dlny", data=est, robust="hc1")
sec13_3_ic_ar2 = ic(sec13_3_ar2)
sec13_3_ar3 = sp.regress("dlny ~ L1_dlny + L2_dlny + L3_dlny", data=est, robust="hc1")
sec13_3_ic_ar3 = ic(sec13_3_ar3)
sec13_3_fcast = ar_forecast(sec13_3_ar2, "dlny2")
print(pd.DataFrame({k: globals()[f"sec13_3_ic_{k}"].params for k in ("ar1", "ar2", "ar3")}).round(3))

# %% [markdown]
# ## 13.4 — An ADL model of the Great Wall frontier
#
# ```stata
# tsset decade
# reg border l(1/2).border l.drought diff age rival wall unified, r
# dis -.6333046/(1-1.518284+.5586965)       // long-run effect of drought
# ```
# The long-run multiplier is computed with `sp.nlcom`, which also gives its
# delta-method standard error (`nlcom` in the do-file).

# %%
b = read_data("border")
for k in (1, 2):
    b[f"L{k}_border"] = sp.lag(b, "border", k, time="decade")
b["L1_drought"] = sp.lag(b, "drought", 1, time="decade")
sec13_4_adl = sp.regress("border ~ L1_border + L2_border + L1_drought + diff + age + rival + wall + unified",
                         data=b, robust="hc1")
sec13_4_lrm = nl(sp.nlcom(sec13_4_adl, "_b[L1_drought] / (1 - _b[L1_border] - _b[L2_border])"))
print(sec13_4_adl.summary())
print(f"long-run effect of drought: {sec13_4_lrm.params['est1']:.3f} ({sec13_4_lrm.std_errors['est1']:.3f})")

# %% [markdown]
# ## 13.7 — Univariate VARs and their impulse responses
#
# ```stata
# varbasic dlny if year<2013, lags(1) irf
# varbasic dlny if year<2013, irf          // default lags(1/2)
# ```
# `varbasic` saves the simple (`irf`) and orthogonalized (`oirf`) impulse
# responses for 8 steps.


# %%
def var_eq(v, eq: str, order) -> Fit:
    """One equation of an sp.var fit, terms in Stata's order (L1.x, L2.x, ..., L1.z, ...)."""
    keys = [f"{eq}:{t}" for t in order] + [f"{eq}:_cons"]
    return Fit(v.params[keys].set_axis(order + ["_cons"]), v.std_errors[keys].set_axis(order + ["_cons"]),
               nobs=int(v.n_obs))


vg = g[g.year < 2013].dropna(subset=["dlny"])
for p in (1, 2):
    v = sp.var(vg, variables=["dlny"], lags=p)
    globals()[f"sec13_7_var{p}"] = var_eq(v, "dlny", [f"L{j}.dlny" for j in range(1, p + 1)])
    irf = v.irf(periods=8, orthogonal=False)["irf"]["dlny -> dlny"]
    oirf = v.irf(periods=8)["irf"]["dlny -> dlny"]
    globals()[f"sec13_7_var{p}_irf"] = scalars(**{f"{k}{s}": x[s] for s in range(9)
                                                  for k, x in (("irf", irf), ("oirf", oirf))})
print(sec13_7_var2_irf.params.round(4).to_dict())

# %% [markdown]
# ## 13.11 — A VAR of inflation and unemployment
#
# ```stata
# varsoc dinf unem
# var dinf unem, lags(1/2)
# varwle
# varlmar
# varstable, graph
# vargranger
# irf create iu, set(macro) replace
# irf create ui, order(unem dinf) replace
# ```

# %%
m = read_data("macro_swatson").sort_values("quarter").reset_index(drop=True)
md = m.dropna(subset=["dinf"])
soc = sp.varsoc(md, ["dinf", "unem"], maxlag=4)
for p in range(5):
    vals = dict(ll=soc.loc[p, "LL"], fpe=soc.loc[p, "FPE"], aic=soc.loc[p, "AIC"], hqic=soc.loc[p, "HQIC"],
                sbic=soc.loc[p, "SBIC"])
    if p > 0:
        vals["lr"] = soc.loc[p, "LR"]
    globals()[f"sec13_11_varsoc{p}"] = scalars(**vals)
print(soc.round(4))

var2 = sp.var(md, variables=["dinf", "unem"], lags=2)
order = ["L1.dinf", "L2.dinf", "L1.unem", "L2.unem"]
sec13_11_var_dinf = var_eq(var2, "dinf", order)
sec13_11_var_unem = var_eq(var2, "unem", order)
print(var2.summary())

w = var2.lag_exclusion().set_index(["equation", "lag"])["chi2"]
sec13_11_varwle = scalars(**{f"{e.lower()}{k}": w[(e, k)] for e in ("dinf", "unem", "All") for k in (1, 2)})
lm = var2.lm_test(2)
sec13_11_varlmar = scalars(lag1=lm.chi2.iloc[0], lag2=lm.chi2.iloc[1])
st = var2.stability()
sec13_11_varstable = scalars(mod1=st.modulus[0], mod2=st.modulus[1], mod3=st.modulus[2], mod4=st.modulus[3],
                             re1=st.real[0], re4=st.real[3])
gr = var2.granger_table().set_index(["equation", "excluded"])["chi2"]
sec13_11_vargranger = scalars(dinf_unem=gr[("dinf", "unem")], unem_dinf=gr[("unem", "dinf")])
print(var2.granger_table())

# Orthogonalized IRFs, 8 steps: Cholesky order dinf, unem ("iu") and unem, dinf ("ui")
for name, vars_ in (("iu", ["dinf", "unem"]), ("ui", ["unem", "dinf"])):
    oirf = sp.var(md, variables=vars_, lags=2).irf(periods=8)["irf"]
    globals()[f"sec13_11_oirf_{name}"] = scalars(**{f"{i}_{r}_s{s}": oirf[f"{i} -> {r}"][s]
                                                    for i in ("dinf", "unem") for r in ("dinf", "unem")
                                                    for s in range(9)})
print(pd.DataFrame(sp.var(md, variables=["dinf", "unem"], lags=2).irf(periods=8)["irf"]).round(5))

# %% [markdown]
# ## 13.11 — Forecasts from 1999q1
#
# ```stata
# varbasic dinf unem if quarter<tq(1999q1), lags(1/2) nograph
# fcast compute f_, step(13)
# ```
# Stata's `fcast compute` standard errors include the uncertainty of the
# estimated coefficients (`param_uncertainty=True`).

# %%
TQ1999Q1 = 4 * (1999 - 1960)
vb = sp.var(md[md.quarter < TQ1999Q1], variables=["dinf", "unem"], lags=2)
sec13_11_vb_dinf = var_eq(vb, "dinf", order)
sec13_11_vb_unem = var_eq(vb, "unem", order)
fc = vb.forecast(13, param_uncertainty=True)
print(fc.round(5))

# %%
for v in ("dinf", "unem"):
    idx = [f"h{h}" for h in range(1, 14)]
    globals()[f"sec13_11_fcast_{v}"] = Fit(pd.Series(fc[v].to_numpy(float), index=idx),
                                           pd.Series(fc[f"{v}_se"].to_numpy(float), index=idx))

# %% [markdown]
# ## 13.12 — Trends
#
# ```stata
# set obs 100
# gen t=_n
# gen t2=t^2
# corr t t2
# reg lny l(1/2).lny t if year<2013, r
# predict lny3
# dis exp(lny3[36])
# ```

# %%
tt = pd.DataFrame({"t": np.arange(1, 101, dtype=float)})
tt["t2"] = f32(tt.t ** 2)
sec13_12_corr = float(sp.pwcorr(tt, vars=["t", "t2"], output="dataframe", stars=False).loc["t", "t2"])

g["t"] = np.arange(1, len(g) + 1, dtype=float)
for k in (1, 2):
    g[f"L{k}_lny"] = sp.lag(g, "lny", k, time="year")
sec13_12_trend = sp.regress("lny ~ L1_lny + L2_lny + t", data=g[g.year < 2013], robust="hc1")
lny3 = f32(sec13_12_trend.predict(g))[35]
sec13_12_fcast = scalars(lny3=lny3, yhat=np.exp(lny3), err=g.y[35] - np.exp(lny3))
print(f"corr(t, t^2) = {sec13_12_corr:.4f}; forecast of 2013 GDP {np.exp(lny3):.1f} (actual {g.y[35]:.1f})")

# %% [markdown]
# ## 13.13 — Seasonal adjustment with monthly dummies
#
# ```stata
# gen month=month((dofm(time)))
# tab month,gen(m)
# reg airpassengers m2-m12
# predict air_sa,r
# sum airpassengers
# gen airpassengers_sa = air_sa+r(mean)
# ```

# %%
a = read_data("airpassengers")
a["month"] = (a.time % 12) + 1          # time is a Stata monthly date (%tm)
for k in range(1, 13):
    a[f"m{k}"] = (a.month == k).astype(float)
sec13_13_seasonal = sp.regress("airpassengers ~ " + " + ".join(f"m{k}" for k in range(2, 13)), data=a)
a["air_sa"] = f32(sec13_13_seasonal.residuals())
sec13_13_mean = float(a.airpassengers.mean())
a["airpassengers_sa"] = f32(a.air_sa + sec13_13_mean)
s = sp.sumstats(a, vars=["airpassengers_sa"], stats=["mean", "sd", "min", "max"], output="numeric")
sec13_13_sa = scalars(mean=s.loc["airpassengers_sa", "Mean"], sd=s.loc["airpassengers_sa", "Std. Dev."],
                      min=s.loc["airpassengers_sa", "Min"], max=s.loc["airpassengers_sa", "Max"])
print(sec13_13_seasonal.summary())
