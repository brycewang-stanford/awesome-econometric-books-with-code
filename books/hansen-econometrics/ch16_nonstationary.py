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
# # Chapter 16 — Non-Stationary Time Series
#
# Hansen, *Econometrics*, Chapter 16: nine macroeconomic series, their
# autoregressive orders, unit-root and stationarity tests, and the
# cointegration of interest rates. With
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); the do-file
# [`stata/ch16.do`](stata/ch16.do) runs the author's `chapter16.do` and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `sp.unitroot` covers `dfuller` and `kpss`; `sp.vec` / `sp.johansen` count
# lagged differences, so Stata's `lags(4)` is `lags=3`.
#
# Original code for this chapter: [`chapter16.do`](original/chapter16.do),
# [`chapter16_DF.R`](original/chapter16_DF.R),
# [`chapter16_EG.R`](original/chapter16_EG.R),
# [`chapter16_Johansen.R`](original/chapter16_Johansen.R) and the figure
# programs [`figure16_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data, f32
from hfit import Fit

# weak-instrument, collinearity and data-type notices repeat many times
warnings.filterwarnings("ignore")

q = read_data("FRED-QD").sort_values("time").reset_index(drop=True)
m = read_data("FRED-MD").sort_values("time").reset_index(drop=True)
tq = (1961 - 1960) * 4          # tq(1961q1)
tm = (1961 - 1960) * 12         # tm(1961m1)


def arseries(tag, data, y, maxp, start, dflags, klags, notime=False):
    d = data.assign(y=f32(y))
    for k in range(1, maxp + 1):
        d[f"L{k}"] = d.y.shift(k)
    s = d[d.time >= start]
    aic = []
    for p in range(1, maxp + 1):
        rhs = [f"L{k}" for k in range(1, p + 1)] + ([] if (notime and p == 1) else ["time"])
        fit = sp.regress("y ~ " + " + ".join(rhs), data=s)
        a = sp.estat(fit, "ic", print_results=False)["AIC"]
        globals()[f"sec16_1_{tag}_aic{p}"] = a
        aic.append(a)
    adf = sp.unitroot(d, "y", test="adf", trend="ct", lags=dflags)
    globals()[f"sec16_13_{tag}_Zt"] = adf.statistic
    globals()[f"sec16_13_{tag}_rho"] = Fit(pd.Series({"L1": adf.rho}),
                                           pd.Series({"L1": adf.se}))
    k = sp.unitroot(d, "y", test="kpss", trend="ct", lags=klags)
    globals()[f"sec16_15_{tag}_kpss"] = k.statistic
    globals()[f"sec16_15_{tag}_kpss0"] = sp.unitroot(d, "y", test="kpss", trend="ct", lags=0).statistic
    return {"series": tag, "AR order (AIC)": int(np.argmin(aic)) + 1, "ADF": adf.statistic, "KPSS": k.statistic}


# %% [markdown]
# ## AR orders, ADF and KPSS for nine series
#
# ```stata
# reg Y L(1/p).Y time if time>=tq(1961q1)
# dfuller Y, lags(k) trend regress
# kpss Y, maxlag(M)
# ```
# (The author's do-file omits the time trend in the first unemployment
# regression; so does this one.)

# %%
rows = [
    arseries("y1", q, np.log(q.gdpc1), 8, tq, 2, 18),
    arseries("y2", q, np.log(q.pcndx), 8, tq, 3, 18),
    arseries("y3", m, np.log(m.excausx), 12, tm, 10, 26),
    arseries("y4", m, m.gs10, 12, tm, 11, 26),
    arseries("y5", m, np.log(m.oilpricex), 12, tm, 1, 26),
    arseries("y6", m, m.unrate, 12, tm, 6, 26, notime=True),
    arseries("y7", m, np.log(m.cpiaucsl), 12, tm, 11, 26),
    arseries("y8", m, np.log(m.sp500), 12, tm, 6, 26),
    arseries("y9", q, q.civpart, 8, tq, 0, 18),
]
print(pd.DataFrame(rows).round(3).to_string(index=False))

# %% [markdown]
# ## The term spread and cointegration of interest rates
#
# ```stata
# gen spread = gs10 - tb3ms
# dfuller spread, lags(7)
# reg tb3ms gs10                       // Engle-Granger
# vec tb3ms gs10, lags(4) trend(rconstant)
# vecrank tb3ms tb6ms gs1 gs5 gs10, lags(4) trend(rconstant)
# ```

# %%
q["spread"] = f32(q.gs10 - q.tb3ms)
sec16_23_spread_Zt = sp.unitroot(q, "spread", test="adf", trend="c", lags=7).statistic
sec16_23_spread_kpss = sp.unitroot(q, "spread", test="kpss", trend="ct", lags=18).statistic
eg = sp.regress("tb3ms ~ gs10", data=q)
sec16_23_eg_reg = eg
sec16_23_eg_Zt = sp.unitroot(np.asarray(eg.residuals()), test="adf", trend="c", lags=7).statistic

soc = sp.varsoc(q, ["tb3ms", "gs10"], maxlag=8)
for lag, row in soc.iterrows():
    for c in ["FPE", "AIC", "HQIC", "SBIC"]:
        globals()[f"sec16_24_soc_L{int(lag)}_{c}"] = float(row[c])
vec = sp.vec(q, ["tb3ms", "gs10"], lags=3, trend="rc")
print(vec.summary())
names, b, se = [], [], []
for eq in ["D_tb3ms", "D_gs10"]:
    t = vec.coefs[eq]
    for term in ["L._ce1", "LD.tb3ms", "L2D.tb3ms", "L3D.tb3ms", "LD.gs10", "L2D.gs10", "L3D.gs10"]:
        names.append(f"{eq}:{term}")
        b.append(t.loc[term, "coef"])
        se.append(t.loc[term, "se"])
sec16_24_vec = Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=vec.n_obs)
sec16_24_beta_gs10 = float(vec.beta.loc["gs10", "_ce1"])
sec16_24_beta_cons = float(vec.beta.loc["_cons", "_ce1"])
sec16_24_ll = float(getattr(vec, "log_likelihood", np.nan))
j2 = sp.johansen(q, ["tb3ms", "gs10"], lags=3, trend="rc")
sec16_24_trace0, sec16_24_trace1 = (float(v) for v in j2.test_stats)
j5 = sp.johansen(q, ["tb3ms", "tb6ms", "gs1", "gs5", "gs10"], lags=3, trend="rc")
print(j5.summary() if hasattr(j5, "summary") else j5)
for r, v in enumerate(j5.test_stats):
    globals()[f"sec16_25_trace{r}"] = float(v)
