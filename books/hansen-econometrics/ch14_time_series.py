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
# # Chapter 14 — Time Series
#
# Hansen, *Econometrics*, Chapter 14, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch14.do`](stata/ch14.do) runs the author's `chapter14.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: FRED-QD.
#
# `reg ..., r` is `robust="hc1"`; `newey ..., lag(5)` is
# `robust="hac", hac_lags=5, hac_small=True`.
#
# Original code for this chapter: [`chapter14.do`](original/chapter14.do) and
# the figure programs [`figure14_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data, f32
from hfit import nl

q = read_data("FRED-QD").sort_values("time").reset_index(drop=True)
q["gdp"] = f32(100 * (q.gdpc1 / q.gdpc1.shift() - 1))
q["c"] = q.pcndx
q["cg"] = f32(100 * (q.c / q.c.shift() - 1))
q["inf"] = f32(100 * (q.cpiaucsl / q.cpiaucsl.shift() - 1))
q["dinf"] = f32(q["inf"] - q["inf"].shift())
q["ret"] = f32(100 * (q.sp500 / q.sp500.shift() - 1))
for v in ["gdp", "cg", "dinf", "unrate", "ret"]:
    for k in range(1, 9):
        q[f"L{k}{v}"] = q[v].shift(k)
tq = lambda y, quarter: (y - 1960) * 4 + quarter - 1


def lags(v, p):
    return [f"L{k}{v}" for k in range(1, p + 1)]


def ols(dep, rhs, data, nw=False):
    f = f"{dep} ~ " + (" + ".join(rhs) if rhs else "1")
    d = data.dropna(subset=[dep] + rhs)
    if nw:
        return sp.regress(f, data=d, robust="hac", hac_lags=5, hac_small=True)
    return sp.regress(f, data=d, robust="hc1")


def ic(m, name):
    r = sp.estat(m, "ic", print_results=False)
    globals()[f"{name}_aic"], globals()[f"{name}_bic"] = r["AIC"], r["BIC"]


# %% [markdown]
# ## Autoregressions for GDP growth, 1980q1 on

# %%
s = q[q.time >= tq(1980, 1)]
for p in range(5):
    m = ols("gdp", lags("gdp", p), s)
    globals()[f"sec14_22_gdp{p}"] = m
    ic(m, f"sec14_22_gdp{p}")
    globals()[f"sec14_22_gdp{p}_nw"] = ols("gdp", lags("gdp", p), s, nw=True)
print(pd.Series({p: globals()[f"sec14_22_gdp{p}_aic"] for p in range(5)}, name="AIC").round(2))

# %% [markdown]
# ## Consumption growth: is it unpredictable?

# %%
cg = ols("cg", lags("cg", 4), q)
sec14_26_cg = cg
sec14_26_cg_F = sp.test(cg, " ".join(lags("cg", 4)))["statistic"]

# %% [markdown]
# ## The change in inflation, AR(0) to AR(8)

# %%
s = q[q.time >= tq(1961, 3)]
for p in range(9):
    m = ols("dinf", lags("dinf", p), s)
    globals()[f"sec14_28_dinf{p}"] = m
    ic(m, f"sec14_28_dinf{p}")
    globals()[f"sec14_28_dinf{p}_nw"] = ols("dinf", lags("dinf", p), s, nw=True)

# %% [markdown]
# ## Distributed lags of unemployment and long-run multipliers

# %%
sec14_37_static = ols("dinf", ["unrate"], q)
sec14_37_static_nw = ols("dinf", ["unrate"], q, nw=True)
dl = ols("dinf", lags("unrate", 4), q)
sec14_37_dl = dl
dlnw = ols("dinf", lags("unrate", 4), q, nw=True)
sec14_37_dl_nw = dlnw
total = " + ".join(lags("unrate", 4))
sec14_37_dl_sum = nl(sp.nlcom(dlnw, total))
lr = f"({total}) / (1 - {' - '.join(lags('dinf', 4))})"
adl = ols("dinf", lags("unrate", 4) + lags("dinf", 4), q)
sec14_39_adl = adl
sec14_39_adl_F = sp.test(adl, " ".join(lags("unrate", 4)))["statistic"]
sec14_39_adl_lr = nl(sp.nlcom(adl, lr))
adlnw = ols("dinf", lags("unrate", 4) + lags("dinf", 4), q, nw=True)
sec14_39_adl_nw = adlnw
sec14_39_adl_nw_F = sp.test(adlnw, " ".join(lags("unrate", 4)))["statistic"]
sec14_39_adl_nw_lr = nl(sp.nlcom(adlnw, lr))
print(adlnw.summary())

# %% [markdown]
# ## Do stock returns Granger-cause GDP growth?

# %%
g = ols("gdp", lags("gdp", 2) + lags("ret", 2), q[q.time >= tq(1980, 1)])
sec14_44_granger = g
sec14_44_granger_F = sp.test(g, " ".join(lags("ret", 2)))["statistic"]
print(f"F = {sec14_44_granger_F:.3f}")
