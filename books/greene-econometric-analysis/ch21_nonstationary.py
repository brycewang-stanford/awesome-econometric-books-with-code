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
# # Chapter 21 — Nonstationary data
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 21, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch21.do`](stata/ch21.do).
#
# Greene publishes no code for this chapter. The examples use the
# quarterly money, output and price deflator data (Table F21.1,
# 1950–1983); the ids number the examples of this port, not Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `dfuller x, trend lags(4) regress` | `sp.unitroot(df, "x", test="adf", trend="ct", lags=4)` |
# | `pperron x, trend lags(4)` | `sp.unitroot(df, "x", test="pp", trend="ct", lags=4)` |
# | `kpss x, maxlag(4)` (SSC) | `sp.unitroot(df, "x", test="kpss", trend="ct", lags=4)` |
# | `regress y x`, `dfuller e, noconstant lags(4)` | `sp.engle_granger(df, [y, x...], lags=4)` |
# | `vecrank y x z, lags(2) trend(constant)` | `sp.johansen(df, [y, x, z], lags=1, trend="c")` |
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read
from grfit import scalars

# %% [markdown]
# ## 21.1 — Unit root tests for ln money, ln output and ln prices (Table F21.1)
#
# Augmented Dickey–Fuller with a constant, a trend and 4 lagged
# differences; Phillips–Perron (Newey–West, 4 lags) — its Z(t) and Z(ρ);
# and KPSS (trend stationarity under the null, Bartlett window of 4).
# Stata: `dfuller lnY, trend lags(4)`, `pperron lnY, trend lags(4)`, `kpss lnY, maxlag(4)`.

# %%
mon = read("F21.1")
for v in ["Y", "M1", "P"]:
    mon["ln" + v] = np.log(mon[v])
for v in ["lnY", "lnM1", "lnP"]:
    adf = sp.unitroot(mon, v, test="adf", trend="ct", lags=4)
    pp = sp.unitroot(mon, v, test="pp", trend="ct", lags=4)
    kp = sp.unitroot(mon, v, test="kpss", trend="ct", lags=4)
    globals()[f"sec21_1_{v}"] = scalars(adf=adf.statistic, pp_zt=pp.statistic, pp_zrho=pp.z_rho, kpss=kp.statistic)
    print(v, globals()[f"sec21_1_{v}"].params.round(4).to_dict())

# %% [markdown]
# ## 21.2 — Is there a money demand relation? Engle–Granger
#
# ln M1 on ln output and ln prices, then the ADF test (4 lags, no
# constant) of the residuals. Stata: `regress lnM1 lnY lnP`,
# `predict e, residuals`, `dfuller e, noconstant lags(4)`.

# %%
sec21_2_ols = sp.regress("lnM1 ~ lnY + lnP", data=mon)
eg = sp.engle_granger(mon, ["lnM1", "lnY", "lnP"], lags=4)
sec21_2_eg = eg.test_stats
print(eg)

# %% [markdown]
# ## 21.3 — Johansen's trace test
#
# A VAR in levels with 2 lags (one lagged difference in the error
# correction form) and an unrestricted constant: the trace statistics
# for rank ≤ 0, 1, 2. Stata: `vecrank lnM1 lnY lnP, lags(2) trend(constant)`.

# %%
jo = sp.johansen(mon, ["lnM1", "lnY", "lnP"], lags=1, trend="c")
sec21_3 = scalars(**{f"r{r}": s for r, s in enumerate(jo.test_stats)})
print(jo.summary(), sec21_3, sep="\n")
