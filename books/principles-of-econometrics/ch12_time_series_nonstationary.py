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
# # Chapter 12 — Regression with Time-Series Data: Nonstationary Variables
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 12,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch12.do`](stata/ch12.do) runs Adkins and Hill's
# `chap12.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `sp.unitroot(test="adf" | "dfgls" | "pp")` is `dfuller`, `dfgls` and
# `pperron`; `trend="c"` is the default constant, `"ct"` Stata's `trend`,
# `"n"` its `noconstant`.
#
# Original code for this chapter: [`chap12.do`](original/chap12.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import read_data
from poefit import Fit, summ


def with_lags(d: pd.DataFrame, spec: dict) -> pd.DataFrame:
    """Add lags and differences on a running index t: {"ffr": 4} adds ffr_1..ffr_4,
    the difference dffr and its lags dffr_1..dffr_4."""
    d = d.copy()
    d["t_"] = np.arange(len(d), dtype=float)
    for v, k in spec.items():
        d[f"d{v}"] = d[v] - sp.lag(d, v, 1, time="t_")
        for j in range(1, k + 1):
            d[f"{v}_{j}"] = sp.lag(d, v, j, time="t_")
            d[f"d{v}_{j}"] = sp.lag(d, f"d{v}", j, time="t_")
    return d


def adf(series, trend="c", lags=0):
    return sp.unitroot(pd.Series(np.asarray(series, float)).dropna().reset_index(drop=True),
                       test="adf", trend=trend, lags=lags)


# %% [markdown]
# ## Example 12.1 — GDP and US interest rates: levels and changes
#
# ```stata
# summarize gdp D.gdp if date <= q(2000q3)
# summarize infn ffr br D.infn D.ffr D.br if tin(1954m8,1985m10)
# ```

# %%
def stata_date(days):
    """Stata daily dates (days since 1 Jan 1960) as timestamps."""
    return pd.Timestamp("1960-01-01") + pd.to_timedelta(np.asarray(days), unit="D")


gdp = with_lags(read_data("gdp5"), {"gdp": 2})
early = stata_date(gdp.dateid01) <= pd.Timestamp("2000-09-30")
ex12_1_gdp_early = summ(gdp[early], ["gdp", "dgdp"])
ex12_1_gdp_late = summ(gdp[~early], ["gdp", "dgdp"])
us = with_lags(read_data("usdata5"), {"ffr": 4, "br": 4, "infn": 1})
v6 = ["infn", "ffr", "br", "dinfn", "dffr", "dbr"]
ex12_1_us_early, ex12_1_us_late = summ(us.iloc[:375], v6), summ(us.iloc[375:], v6)
fig, axes = plt.subplots(2, 2, figsize=(11, 6))
for ax, v in zip(axes.ravel(), ["ffr", "dffr", "br", "dbr"]):
    ax.plot(us[v].to_numpy())
    ax.set_title(v)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Example 12.2 — A deterministic trend: wheat yield and rainfall at Toodyay
#
# Regressing the detrended variables on each other (Frisch–Waugh–Lovell)
# reproduces the coefficients of the regression with the trend.

# %%
toody = read_data("toody5")
toody["l_y"], toody["sq_rain"] = np.log(toody.y), toody.rain ** 2
ex12_2_trend = sp.regress("l_y ~ year", data=toody)
ex12_2_rain = sp.regress("rain ~ year", data=toody)
ex12_2 = sp.regress("l_y ~ t + rain + sq_rain", data=toody)
f32 = lambda r: np.asarray(r).astype("float32").astype(float)   # predict stores floats
det = pd.DataFrame({"e_ly": f32(sp.regress("l_y ~ t", data=toody).residuals()),
                    "e_rain": f32(sp.regress("rain ~ t", data=toody).residuals()),
                    "e_rain2": f32(sp.regress("sq_rain ~ t", data=toody).residuals())})
ex12_2_detrended = sp.regress("e_ly ~ e_rain + e_rain2 - 1", data=det)
print(sp.regtable(ex12_2, ex12_2_detrended))

# %% [markdown]
# ## Example 12.3 — A spurious regression of two independent random walks

# %%
spur = read_data("spurious")
ex12_3 = sp.regress("rw1 ~ rw2", data=spur)
ex12_3_bg = sp.estat(ex12_3, "bgodfrey", lags=1, print_results=False)["statistic"]
print(f"R2 = {ex12_3.r2:.3f}, t = {ex12_3.tvalues['rw2']:.2f}, BG LM = {ex12_3_bg:.1f}")

# %% [markdown]
# ## Examples 12.4–12.5 — Dickey–Fuller tests
#
# ```stata
# reg D.ffr L.ffr D.L(1/2).ffr
# dfuller ffr, lags(2) regress
# dfuller gdp, trend lags(2) regress
# ```

# %%
for v in ("ffr", "br"):
    globals()[f"ex12_4_{v}"] = sp.regress(f"d{v} ~ {v}_1 + d{v}_1 + d{v}_2", data=us)
    r = adf(us[v], "c", 2)
    globals()[f"ex12_4_{v}_tau"], globals()[f"ex12_4_{v}_p"] = r.statistic, r.pvalue
    print(f"{v}: tau = {r.statistic:.4f}, MacKinnon p = {r.pvalue:.4f}")
gdp["t"] = np.arange(1, len(gdp) + 1, dtype=float)
ex12_5 = sp.regress("dgdp ~ t + gdp_1 + dgdp_1 + dgdp_2", data=gdp)
r = adf(gdp.gdp, "ct", 2)
ex12_5_tau, ex12_5_p = r.statistic, r.pvalue

# %% [markdown]
# ## Example 12.6 — Wheat yield; DF-GLS and Phillips–Perron tests
#
# ```stata
# dfuller l_y, trend lags(0) regress
# dfgls ffr, maxlag(4)
# pperron ffr, regress
# ```

# %%
toody["t_"] = np.arange(len(toody), dtype=float)
toody["dl_y"] = toody.l_y - sp.lag(toody, "l_y", 1, time="t_")
toody["l_y_1"] = sp.lag(toody, "l_y", 1, time="t_")
ex12_6 = sp.regress("dl_y ~ t + l_y_1", data=toody)
ex12_6_tau = adf(toody.l_y, "ct", 0).statistic
for v in ("ffr", "br"):
    s = us[v]
    for k in range(1, 5):
        globals()[f"ex12_6_dfgls_{v}_lag{k}"] = sp.unitroot(s, test="dfgls", trend="ct", lags=k).statistic
    pp = sp.unitroot(s, test="pp", trend="c")
    globals()[f"ex12_6_pp_{v}_zt"], globals()[f"ex12_6_pp_{v}_zrho"] = pp.statistic, pp.z_rho
    print(f"{v}: DF-GLS tau(1..4) =", [round(globals()[f"ex12_6_dfgls_{v}_lag{k}"], 3) for k in range(1, 5)],
          f"PP Zt = {pp.statistic:.3f}")

# %% [markdown]
# ## Example 12.7 — The changes are stationary

# %%
for v in ("ffr", "br"):
    globals()[f"ex12_7_{v}_tau"] = adf(us[f"d{v}"], "n", 1).statistic

# %% [markdown]
# ## Example 12.8 — Are the bond rate and the funds rate cointegrated?
#
# The Engle–Granger test: a Dickey–Fuller test on the residuals of the
# cointegrating regression (with its own critical values).

# %%
ex12_8 = sp.regress("br ~ ffr", data=us)
us["ehat"] = np.asarray(ex12_8.residuals()).astype("float32").astype(float)
us = with_lags(us.drop(columns="t_"), {"ehat": 2})
ex12_8_adf = sp.regress("dehat ~ ehat_1 + dehat_1 + dehat_2 - 1", data=us)
ex12_8_tau = adf(us.ehat, "n", 2).statistic
print(f"Engle-Granger tau = {ex12_8_tau:.4f}")

# %% [markdown]
# ## Example 12.9 — An error correction model, estimated by nonlinear least squares

# %%
us["Db"] = us.dbr
us["Db_1"], us["Db_2"] = us.dbr_1, us.dbr_2
ecm_vars = ["br_1", "ffr_1", "Db_1", "Db_2", "dffr", "dffr_1", "dffr_2", "dffr_3", "dffr_4"]
ecm = sp.nls("Db ~ -{alpha}*(br_1 - {beta1} - {beta2}*ffr_1) + {gamma1}*Db_1 + {gamma2}*Db_2"
             " + {delta0}*dffr + {delta1}*dffr_1 + {delta2}*dffr_2 + {delta3}*dffr_3 + {delta4}*dffr_4",
             data=us.dropna(subset=ecm_vars + ["Db"]),
             start={"alpha": 0.05, "beta1": 1, "beta2": 0.8, "gamma1": 0, "gamma2": 0,
                    "delta0": 0, "delta1": 0, "delta2": 0, "delta3": 0, "delta4": 0})
print(ecm.summary())
# (compare.py sets aside a parameter called "alpha"; compared under other names)
ex12_9 = Fit(ecm.params.rename(lambda k: f"{k}_"), ecm.std_errors.rename(lambda k: f"{k}_"), nobs=int(ecm.nobs))
p = ecm.params
us["ehat2"] = (us.br_1 - p["beta1"] - p["beta2"] * us.ffr_1).astype("float32").astype(float)
us = with_lags(us.drop(columns="t_"), {"ehat2": 2})
ex12_9_adf = sp.regress("dehat2 ~ ehat2_1 + dehat2_1 + dehat2_2 - 1", data=us)

# %% [markdown]
# ## Example 12.10 — Consumption and income since 1985

# %%
ci = read_data("cons_inc")
ci = ci.iloc[[i for i in range(len(ci)) if ci.dateid01.iloc[i] >= 9131]].reset_index(drop=True)  # 1985q1
ci = with_lags(ci, {"cons": 1, "y": 1})
ci["t"] = ci.t.astype(float)
ex12_10_adf_cons = sp.regress("dcons ~ t + cons_1 + dcons_1", data=ci)
for v in ("cons", "y"):
    globals()[f"ex12_10_{v}_tau"] = adf(ci[v], "ct", 1).statistic
ex12_10_coint = sp.regress("cons ~ t + y", data=ci)
ex12_10_eg_tau = adf(np.asarray(ex12_10_coint.residuals()).astype("float32"), "n", 1).statistic
for v in ("cons", "y"):
    globals()[f"ex12_10_d{v}_tau"] = adf(ci[f"d{v}"], "c", 0).statistic
ex12_10_diff = sp.regress("dcons ~ dy + dcons_1", data=ci)
print(f"Engle-Granger tau for consumption and income: {ex12_10_eg_tau:.4f}")

_gls = ("Stata's dfgls, maxlag(4) fits every lag order on the common sample of the longest "
        "(lag 4, which agrees); sp.unitroot fits each order on its own sample, and has no option "
        "for the common one (the GLS detrending uses the whole series, so trimming it is not the same)")
PARITY_NOTES = {f"ex12_6_dfgls_{v}_lag{k}": _gls for v in ("ffr", "br") for k in (1, 2, 3)}
