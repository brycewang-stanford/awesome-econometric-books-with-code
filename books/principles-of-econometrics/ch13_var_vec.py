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
# # Chapter 13 — Vector Error Correction and Vector Autoregressive Models
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 13,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch13.do`](stata/ch13.do) runs Adkins and Hill's
# `chap13.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `sp.var` is Stata's `var`; its `irf`, `fevd` and `lm_test` are `irf create`
# (orthogonalized responses, Cholesky order as listed), the FEVD and
# `varlmar`; `sp.varsoc` is `varsoc`.
#
# Original code for this chapter: [`chap13.do`](original/chap13.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import read_data
from poefit import Fit


def with_lags(d: pd.DataFrame, spec: dict) -> pd.DataFrame:
    """Lags and differences on a running index: {"y": 3} adds y_1..y_3, dy, dy_1..dy_3."""
    d = d.copy()
    d["t_"] = np.arange(len(d), dtype=float)
    for v, k in spec.items():
        d[f"d{v}"] = d[v] - sp.lag(d, v, 1, time="t_")
        for j in range(1, k + 1):
            d[f"{v}_{j}"] = sp.lag(d, v, j, time="t_")
            d[f"d{v}_{j}"] = sp.lag(d, f"d{v}", j, time="t_")
    return d.drop(columns="t_")


def adf(s, trend="c", lags=0):
    return sp.unitroot(pd.Series(np.asarray(s, float)).dropna().reset_index(drop=True),
                       test="adf", trend=trend, lags=lags).statistic


# %% [markdown]
# ## Example 13.1 — Are Australian and US GDP cointegrated? An error correction model
#
# ```stata
# dfuller aus, regress lags(1)
# reg aus usa, noconst
# dfuller ehat, lags(0) noconst
# regress D.aus L.ehat
# ```

# %%
gdp = read_data("gdp")
ex13_1_aus_tau, ex13_1_usa_tau = adf(gdp.aus, "c", 1), adf(gdp.usa, "c", 3)
ex13_1_coint = sp.regress("aus ~ usa - 1", data=gdp)
gdp["ehat"] = np.asarray(ex13_1_coint.residuals()).astype("float32").astype(float)
gdp = with_lags(gdp, {"ehat": 1, "aus": 1, "usa": 1})
ex13_1_adf = sp.regress("dehat ~ ehat_1 - 1", data=gdp)
ex13_1_eg_tau = adf(gdp.ehat, "n", 0)
ex13_1_ecm_aus = sp.regress("daus ~ ehat_1", data=gdp)
ex13_1_ecm_usa = sp.regress("dusa ~ ehat_1", data=gdp)
print(sp.regtable(ex13_1_ecm_aus, ex13_1_ecm_usa, model_labels=["D.aus", "D.usa"]))

# %% [markdown]
# ## Example 13.2 — A VAR for consumption and income
#
# Both series have unit roots and are not cointegrated, so the VAR is in
# first differences:
# ```stata
# var D.consn D.y, lags(1)
# varlmar
# varsoc D.consn D.y, maxlag(5)
# irf create ...       // orthogonalized IRF and FEVD, 12 steps
# ```

# %%
fred = with_lags(read_data("fred5"), {"consn": 4, "y": 4})
for v in ("consn", "y"):
    for p in range(1, 4):
        lags = " + ".join(f"d{v}_{j}" for j in range(1, p + 1))
        m = sp.regress(f"d{v} ~ {lags} + {v}_1", data=fred)
        for k in range(1, 4):
            globals()[f"ex13_2_{v}_adf{p}_bg{k}"] = sp.estat(m, "bgodfrey", lags=k, print_results=False)["statistic"]
ex13_2_consn_tau, ex13_2_consn_tau_trend = adf(fred.consn, "c", 3), adf(fred.consn, "ct", 3)
ex13_2_y_tau, ex13_2_y_tau_trend = adf(fred.y, "c", 1), adf(fred.y, "ct", 1)
ex13_2_coint = sp.regress("consn ~ y", data=fred)
fred["ehat"] = np.asarray(ex13_2_coint.residuals()).astype("float32").astype(float)
fred = with_lags(fred, {"ehat": 1})
ex13_2_adf = sp.regress("dehat ~ ehat_1 + dehat_1 - 1", data=fred)
ex13_2_eq_c = sp.regress("dconsn ~ dconsn_1 + dy_1", data=fred)
ex13_2_eq_y = sp.regress("dy ~ dconsn_1 + dy_1", data=fred)

dv = fred.dropna(subset=["dconsn", "dy"]).rename(columns={"dconsn": "dc"})
var1 = sp.var(dv, variables=["dc", "dy"], lags=1)
print(var1.summary())
for eq, tag in (("dc", "c"), ("dy", "y")):
    keys = [f"{eq}:L1.dc", f"{eq}:L1.dy", f"{eq}:_cons"]
    short = ["L1.dc", "L1.dy", "_cons"]
    globals()[f"ex13_2_var_{tag}"] = Fit(var1.params[keys].set_axis(short), var1.std_errors[keys].set_axis(short),
                                         nobs=int(var1.n_obs))
lm = var1.lm_test(2)
ex13_2_lm1, ex13_2_lm2 = float(lm.chi2.iloc[0]), float(lm.chi2.iloc[1])
lm4 = sp.var(dv, variables=["dc", "dy"], lags=4).lm_test(2)
ex13_2_var4_lm1, ex13_2_var4_lm2 = float(lm4.chi2.iloc[0]), float(lm4.chi2.iloc[1])
soc = sp.varsoc(dv, ["dc", "dy"], maxlag=5)
for p in range(6):
    for k in ("aic", "hqic", "sbic"):
        globals()[f"ex13_2_soc{p}_{k}"] = float(soc.loc[p, k.upper()])
print(soc.round(4))

irf = var1.irf(periods=12)["irf"]
fevd = var1.fevd(12)
names = {"dc": "consn", "dy": "y"}
for imp in ("dc", "dy"):
    for res in ("dc", "dy"):
        nm = f"{names[imp]}_{names[res]}"
        for s in range(13):
            globals()[f"ex13_2_oirf_{nm}_s{s}"] = float(irf[f"{imp} -> {res}"][s])
            if s > 0:
                row = fevd[(fevd.shock == imp) & (fevd.response == res) & (fevd.period == s)]
                globals()[f"ex13_2_fevd_{nm}_s{s}"] = float(row.fevd.iloc[0])

fig, axes = plt.subplots(2, 2, figsize=(10, 6))
for ax, key in zip(axes.ravel(), irf):
    ax.plot(range(13), irf[key], marker="o")
    ax.axhline(0, color="gray", lw=0.8)
    ax.set_title(key)
plt.tight_layout()
plt.show()
