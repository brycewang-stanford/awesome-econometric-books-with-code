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
# # Chapter 12 — Regression with Time Series Data
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 12, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Returns on a company stock and market returns* (Microsoft and
# the S&P 500) and *Electricity consumption and temperature* (Arizona), and
# the simulated series of the chapter. The authors' code:
# [`ch12-stock-returns-risk.do`](original/ch12-stock-returns-risk/ch12-stock-returns-risk.do),
# [`ch12-arizona-electricity.do`](original/ch12-electricity-temperature/ch12-arizona-electricity.do),
# [`ch12-randomwalk-simul.do`](original/ch12-time-series-simulations/ch12-randomwalk-simul.do),
# [`ch12-serialcorr-simul.do`](original/ch12-time-series-simulations/ch12-serialcorr-simul.do).
# Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# `newey ..., lag(12)` is `sp.regress(..., robust="newey", hac_lags=12)`;
# `pperron` is `sp.unitroot(test="pp")`. The data are sorted by month with no
# gaps, so Stata's `L.` and `D.` operators are `shift(1)` and `diff()`.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bk_sim import draws
from bkfit import scalars, stata_order, stats

# %% [markdown]
# ## Case study 12.1 — Returns on a company stock and market returns
#
# Monthly data: the last trading day of each month.

# %%
daily = read("stock-prices-daily.dta").sort_values("date").reset_index(drop=True)
# keep if month!=month[_n+1]   (the last day of each month)
monthly = daily[daily["month"] != daily["month"].shift(-1)].reset_index(drop=True)
ex12_1_years = scalars(**{f"n_{int(k)}": v for k, v in monthly["year"].value_counts().sort_index().items()})


def pp(series):
    """``pperron``: Z(t), Z(rho) and the MacKinnon p-value of Z(t)."""
    r = sp.unitroot(pd.Series(np.asarray(series, float)).dropna().reset_index(drop=True), test="pp", trend="c")
    return {"Zt": r.statistic, "Zrho": r.z_rho, "p": r.pvalue}


for p in ("MSFT", "SP500"):
    monthly[f"r_{p}"] = 100 * (monthly[f"p_{p}"] - monthly[f"p_{p}"].shift(1)) / monthly[f"p_{p}"].shift(1)
ex12_1_pperron = scalars(**{f"{k}_{v}": x for v in ("p_MSFT", "p_SP500", "r_MSFT", "r_SP500")
                            for k, x in pp(monthly[v]).items()})
ex12_1_summ = scalars(**{f"{s}_{v}": stats(monthly[v], s).params[s] for v in ("r_MSFT", "r_SP500")
                         for s in ("min", "max", "mean", "sd", "N")})
print(pd.Series(ex12_1_pperron.params).round(3))

# %%
# regress r_MSFT r_SP500, robust  -- monthly, percent change
ex12_1_monthly_pct = sp.regress("r_MSFT ~ r_SP500", data=monthly, robust="hc1")
for p in ("MSFT", "SP500"):
    monthly[f"dlnp_{p}"] = np.log(monthly[f"p_{p}"]) - np.log(monthly[f"p_{p}"].shift(1))
ex12_1_monthly_log = sp.regress("dlnp_MSFT ~ dlnp_SP500", data=monthly, robust="hc1")

# the same with daily data
for p in ("MSFT", "SP500"):
    daily[f"r_{p}"] = 100 * (daily[f"p_{p}"] - daily[f"p_{p}"].shift(1)) / daily[f"p_{p}"].shift(1)
    daily[f"dlnp_{p}"] = np.log(daily[f"p_{p}"]) - np.log(daily[f"p_{p}"].shift(1))
ex12_1_daily_pct = sp.regress("r_MSFT ~ r_SP500", data=daily, robust="hc1")
ex12_1_daily_log = sp.regress("dlnp_MSFT ~ dlnp_SP500", data=daily, robust="hc1")
print(sp.esttab(ex12_1_monthly_pct, ex12_1_monthly_log, ex12_1_daily_pct, ex12_1_daily_log))

fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(monthly["r_SP500"], monthly["r_MSFT"], s=8)
b = ex12_1_monthly_pct.params
xs = np.linspace(monthly["r_SP500"].min(), monthly["r_SP500"].max(), 2)
ax.plot(xs, b["Intercept"] + b["r_SP500"] * xs, color="C2")
ax.set(xlabel="S&P 500 index monthly returns (percent)", ylabel="Microsoft stock monthly returns (percent)")
plt.show()

# %% [markdown]
# ## Case study 12.2 — Electricity consumption and temperature
#
# Monthly residential electricity consumption in Arizona and cooling and
# heating degree days in Phoenix, 2001–2017.

# %%
elec = read("electricity_resid_AZ.csv")
d = pd.to_datetime(elec["MY"], format="%b-%y")             # date(mystring, "MY", 2020)
elec = pd.DataFrame({"year": d.dt.year, "month": d.dt.month, "Q": elec["Q"].astype(float)})
elec["lnQ"] = np.log(elec["Q"])

clim = read("climate_Phoenix_AZ.csv")
d = pd.to_datetime(clim["DATE"], format="%Y-%m")
clim = pd.DataFrame({"year": d.dt.year, "month": d.dt.month, "cd": clim["CLDD"], "hd": clim["HTDD"],
                     "dx70": clim["DX70"], "dx90": clim["DX90"]}).astype(float)
days = clim["month"].map(lambda m: 28 if m == 2 else 31 if m in (1, 3, 5, 7, 8, 10, 12) else 30)
for x in ("cd", "hd", "dx70", "dx90"):
    clim[f"{x}avg"] = clim[x] / days
ex12_2_climate = scalars(**{f"{s}_{v}": stats(clim[v], s).params[s] for v in ("cdavg", "hdavg", "dx70avg", "dx90avg")
                            for s in ("N", "mean", "sd", "min", "max")})

# merge 1:1 ym; keep if year>=2001 & year<=2017; tsset ym
az = clim.merge(elec, on=["year", "month"], how="outer")
az = az[(az["year"] >= 2001) & (az["year"] <= 2017)].sort_values(["year", "month"]).reset_index(drop=True)
ym = az["year"] * 12 + az["month"]
assert (ym.diff().dropna() == 1).all()                     # no gaps: L. is shift(1)
ex12_2_summ = scalars(**{f"{s}_{v}": stats(az[v], s).params[s] for v in ("Q", "lnQ", "cdavg", "hdavg")
                         for s in ("N", "min", "max", "mean", "p50", "sd")})
print(az[["Q", "lnQ", "cdavg", "hdavg"]].describe().T.round(3))

# %%
az["dlnQ"] = az["lnQ"].diff()
az["dcd"] = az["cdavg"].diff()
az["dhd"] = az["hdavg"].diff()
# newey dlnQ dcd dhd, lag(12); newey dlnQ dcd dhd i.month, lag(12)
ex12_2_newey = sp.regress("dlnQ ~ dcd + dhd", data=az, robust="newey", hac_lags=12)
rhs = "dcd + dhd + C(month)"
ex12_2_newey_month = stata_order(sp.regress(f"dlnQ ~ {rhs}", data=az, robust="newey", hac_lags=12), rhs)
# regress dlnQ dcd dhd i.month
ex12_2_ols_month = stata_order(sp.regress(f"dlnQ ~ {rhs}", data=az), rhs)
# regress dlnQ dcd dhd dlnQlag i.month
az["dlnQlag"] = az["dlnQ"].shift(1)
rhs = "dcd + dhd + dlnQlag + C(month)"
ex12_2_lagdep = stata_order(sp.regress(f"dlnQ ~ {rhs}", data=az), rhs)
# correlate dlnQ L.dlnQ
ok = az[["dlnQ", "dlnQlag"]].dropna()
ex12_2_autocorr = scalars(r=ok["dlnQ"].corr(ok["dlnQlag"]), N=len(ok))
print(pd.DataFrame({m: f.params[["dcd", "dhd"]] for m, f in
                    [("newey", ex12_2_newey), ("newey, months", ex12_2_newey_month),
                     ("OLS, months", ex12_2_ols_month), ("lagged dlnQ", ex12_2_lagdep)]}).round(4))

# %%
# Distributed lags: regress dlnQ dcd ldcd l2dcd dhd ldhd l2dhd i.month
for v in ("dcd", "dhd"):
    az[f"l{v}"], az[f"l2{v}"] = az[v].shift(1), az[v].shift(2)
rhs = "dcd + ldcd + l2dcd + dhd + ldhd + l2dhd + C(month)"
ex12_2_dlag = stata_order(sp.regress(f"dlnQ ~ {rhs}", data=az), rhs)
# The cumulative effect: regress dlnQ L2.dcd L2.dhd L(0/1).ddcd L(0/1).ddhd i.month
for v in ("dcd", "dhd"):
    az[f"{v}_cumul"] = az[v].shift(2)
    az[f"d{v}"] = az[v].diff()
    az[f"ld{v}"] = az[f"d{v}"].shift(1)
rhs = "dcd_cumul + dhd_cumul + ddcd + lddcd + ddhd + lddhd + C(month)"
ex12_2_cumul = stata_order(sp.regress(f"dlnQ ~ {rhs}", data=az), rhs)
print(pd.DataFrame({"coef": ex12_2_dlag.params, "se": ex12_2_dlag.std_errors}).head(6).round(4))
print(pd.DataFrame({"coef": ex12_2_cumul.params, "se": ex12_2_cumul.std_errors}).head(2).round(4))

# %% [markdown]
# ## Simulated time series
#
# Five random walks, a serially uncorrelated series and an AR(1) with
# ρ = 0.8, from shared draws (see `bk_sim.py`). The book only plots them;
# the summary statistics and the AR(1) estimate check the construction.

# %%
e = draws("ch12_series")
rw = e[[f"e{i}" for i in range(1, 6)]].copy()
rw.iloc[0] = 0                                  # y = 0 at t = 1, then y[t-1] + e[t]
rw = rw.cumsum()
ex12_3_rw = scalars(**{f"{s}_y{i}": stats(rw[f"e{i}"], s).params[s] for i in range(1, 6)
                       for s in ("mean", "sd", "min", "max")})
y2 = np.zeros(100)
for t in range(1, 100):
    y2[t] = 0.8 * y2[t - 1] + e["u2"].iloc[t]
ser = pd.DataFrame({"y1": e["u1"], "y2": y2})
ser["y2lag"] = ser["y2"].shift(1)
ex12_3_serial = scalars(**{f"{s}_{v}": stats(ser[v], s).params[s] for v in ("y1", "y2")
                           for s in ("mean", "sd", "min", "max")})
ex12_3_ar1 = sp.regress("y2 ~ y2lag", data=ser)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
axes[0].plot(rw.to_numpy())
axes[0].set(title="Random walks", xlabel="Time period")
axes[1].plot(ser["y1"], label="no serial correlation")
axes[1].plot(ser["y2"], label="serial correlation 0.8")
axes[1].legend()
plt.show()

# %%
PARITY_NOTES = {}
