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
# # Chapter 6 — Time series
#
# Arthur Turrell, *Coding for Economists*,
# [Time series](https://aeturrell.github.io/coding-for-economists/time-series.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# Most of the chapter is pandas date handling (resampling, rolling means,
# leads and lags) on data read live from the ONS, FRED and Yahoo Finance
# APIs, which change with every revision and cannot be pinned. The
# statistics below use the data sets that can be pinned.
#
# | Example | Book | StatsPAI | Stata |
# |---|---|---|---|
# | `sec6_1_ccf` | `ccf_stats` (SciPy `correlate`) | `sp.xcorr` | `xcorr` |
# | `sec6_2_boxcox` | `stats.boxcox(data)` | `sp.boxcox` | `boxcox, model(lhsonly)` |
# | `sec6_3_adf` | `arch.unitroot.ADF` (AIC lags) | `sp.unitroot` | AIC search + `dfuller` |
# | `sec6_4_adf_ct`, `sec6_4_adf_reg` | `ADF(trend="ct", lags=5)` | `sp.unitroot`, `sp.regress` | `dfuller, trend lags(5)`, `regress` |
# | `sec6_5_kpss` | `arch.unitroot.KPSS` | `sp.unitroot(test="kpss")` | `kpss` (SSC) |
# | `sec6_6_*` | `seasonal_decompose(period=7)` | `sp.classical_decompose` | `tssmooth ma` + seasonal means |
# | — | `STL(robust=True)` | `sp.stl` (shown, no Stata counterpart) | — |
# | — | `ExponentialSmoothing(trend=True, seasonal=7)` | `sp.ets("AAA")` (shown; Stata has no ETS) | — |
# | `sec6_8_ucm` | `UnobservedComponents("smooth trend", seasonal=7)` | `sp.statespace` | `ucm, model(strend) seasonal(7)` |
# | `sec6_7_granger` | `grangercausalitytests(maxlag=1)` | `sp.granger_causality` | `regress` + `test` |
#
# Change-point detection with **ruptures** (on ONS productivity data and
# a simulated signal) has no StatsPAI or Stata counterpart and is left out.
#
# Original code for this chapter:
# [`time-series.ipynb`](original/time-series.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import tc_data
from tcfit import Fit, scalars, series

# %% [markdown]
# ## Cross-correlation
#
# Yearly sunspot numbers and the log of Canadian lynx trappings,
# 1821–1934. The book's `ccf_stats` is the sample cross-correlation
# $\sum_t \tilde x_{t+k} \tilde y_t / (n\, s_x s_y)$ for $|k| \le 17$
# ($10 \log_{10}(n/2)$); `sp.xcorr` computes the same, as Stata's `xcorr`.

# %%
lynx = tc_data.load("lynx")
spot = tc_data.load("sunspot.year")
ls = lynx.merge(spot, on="time", suffixes=("_lynx", "_sunspots")).set_index("time")
lag_max = int(10 * np.log10(len(ls) / 2))
cc = sp.xcorr(ls["value_sunspots"], np.log(ls["value_lynx"]), lags=lag_max)
sec6_1_ccf = series(cc.table["xcorr"], "lag")
cc.table.loc[10:14]

# %% [markdown]
# ## Box–Cox
#
# The maximum likelihood $\lambda$ for 1,000 exponential draws (seed 78557).

# %%
draws = tc_data.load("ts_draws")
sec6_2_boxcox = sp.boxcox("v ~ 1", data=draws).lambda_
sec6_2_boxcox

# %% [markdown]
# ## Unit roots
#
# The default premium, the yield on BAA minus AAA corporate bonds
# (monthly, 1919–2018, arch's example data). The augmented Dickey–Fuller
# test with a constant and the lag order chosen by AIC on the common
# sample. StatsPAI searches up to Schwert's $\lfloor 12 (T/100)^{1/4}
# \rfloor = 22$ lags; arch rounds up (23). Stata has no automatic choice,
# so the do-file runs the 23 regressions and picks the AIC minimum.

# %%
dflt = tc_data.load("default")
premium = (dflt["BAA"] - dflt["AAA"]).rename("default")
adf = sp.unitroot(premium, test="adf")
sec6_3_adf = scalars(stat=adf.statistic, p=adf.pvalue, lags=adf.lags)
adf

# %% [markdown]
# With a constant and a trend and five lags, and the test regression
# itself: the change in the premium on its lagged level, five lagged
# changes, a constant and a trend (arch's `adf.regression`).

# %%
adf_ct = sp.unitroot(premium, test="adf", trend="ct", lags=5)
sec6_4_adf_ct = scalars(stat=adf_ct.statistic, p=adf_ct.pvalue)
reg = pd.DataFrame({"d": premium.diff(), "l1": premium.shift(1)})
for j in range(1, 6):
    reg[f"dl{j}"] = premium.diff().shift(j)
reg["trend"] = np.arange(1, len(reg) + 1)
sec6_4_adf_reg = sp.regress("d ~ l1 + dl1 + dl2 + dl3 + dl4 + dl5 + trend", reg)
adf_ct

# %% [markdown]
# KPSS (null: stationarity around a constant). arch's default bandwidth is
# Hobijn, Franses and Ooms' automatic choice; StatsPAI offers the fixed
# $\lfloor 4 (T/100)^{1/4} \rfloor = 7$ lags of the original paper, which
# is compared with `kpss, maxlag(7)`.

# %%
kpss = sp.unitroot(premium, test="kpss")
sec6_5_kpss = scalars(stat=kpss.statistic, lags=kpss.lags)
kpss

# %% [markdown]
# ## Seasonal decomposition
#
# Daily new COVID-19 cases in the United States (New York Times counts,
# pinned), April 2020 to January 2021, in logs. Classical additive
# decomposition with a weekly period: a centred 7-day moving average for
# the trend, and the mean detrended value of each day of the week
# (centred to sum to zero) for the seasonal part.

# %%
covid = pd.read_csv(tc_data.path("covid_us.csv"), index_col=["date"], parse_dates=["date"])
covid["new_cases"] = covid["cases"].diff()
covid = np.log(covid.loc["2020-04-01":"2021-02-01", ["new_cases"]])
dec = sp.classical_decompose(covid["new_cases"], period=7)
sec6_6_seasonal = series(dec.seasonal[:7], "day")
sec6_6_trend = series(dec.trend[~np.isnan(dec.trend)], "t")
pd.DataFrame({"trend": dec.trend, "seasonal": dec.seasonal}, index=covid.index).iloc[3:10]

# %% [markdown]
# STL (robust to outliers), shown for completeness: Stata has no STL.

# %%
stl = sp.stl(covid["new_cases"], period=7, robust=True)
pd.DataFrame({"trend": stl.trend, "seasonal": stl.seasonal}, index=covid.index).head()

# %% [markdown]
# Exponential smoothing with an additive trend and an additive weekly
# season (the book's statsmodels `ExponentialSmoothing`), shown with
# `sp.ets`; Stata has no ETS model to compare with (`tssmooth shwinters`
# minimises the in-sample squared errors from other starting values).

# %%
ets = sp.ets(covid["new_cases"].to_numpy(), model="AAA", period=7)
ets

# %% [markdown]
# The unobserved-components model: a smooth trend (a random walk in the
# slope only), a stochastic weekly seasonal and an irregular term, the
# three variances by maximum likelihood with an exact diffuse start
# (statsmodels' `UnobservedComponents("smooth trend", seasonal=7)`, Stata's
# `ucm, model(strend) seasonal(7)`). StatsPAI has no `ucm` wrapper; its
# general state-space estimator takes the model's matrices. The states are
# the level, the slope and six seasonal terms.

# %%
y = covid["new_cases"].to_numpy()
m = 8
F = np.zeros((m, m))
F[0, 0] = F[0, 1] = F[1, 1] = 1          # level_t = level + slope; slope_t = slope
F[2, 2:] = -1                            # seasonal_t = -(sum of the last six)
for i in range(3, m):
    F[i, i - 1] = 1
G = np.zeros((1, m))
G[0, 0] = G[0, 2] = 1


def build(th):
    Q = np.zeros((m, m))
    Q[1, 1], Q[2, 2] = np.exp(th[0]), np.exp(th[1])
    return {"F": F, "G": G, "Q": Q, "R": np.array([[np.exp(th[2])]])}


ucm = sp.statespace(y, build, start=np.log([1e-3, 1e-3, 0.05]), init="exact",
                    param_names=["ln_var_slope", "ln_var_seasonal", "ln_var_irregular"],
                    transform=lambda th: {"var_slope": np.exp(th[0]), "var_seasonal": np.exp(th[1]),
                                          "var_irregular": np.exp(th[2])})
tr = ucm.transformed
sec6_8_ucm = Fit(tr["estimate"], tr["se"])
sec6_8_ucm_loglik = ucm.loglik
tr

# %% [markdown]
# ## Granger causality
#
# Quarterly growth of US real GDP and real consumption (statsmodels'
# `macrodata`): does consumption growth Granger-cause GDP growth with one
# lag? The book prints statsmodels' four tests. Its F test (`ssr_ftest`)
# is the F test of the VAR equation with the residual variance on
# $T - m$ degrees of freedom: `sp.var(se_df="r")`, Stata's `var, small
# dfk` (and `test` after `regress`). Called on the data, `sp.granger_causality`
# fits the VAR with Stata's default divisor $T$: its `chi2` is Stata's
# `vargranger` after `var`, and its `F_stat`, $W/q$, is `vargranger` after
# `var, small`; that F is $T/(T-m)$ times the book's.

# %%
macro = tc_data.load("macrodata")[["realgdp", "realcons"]].pct_change().dropna()
var_r = sp.var(macro, variables=["realgdp", "realcons"], lags=1, se_df="r")
g_book = sp.granger_causality(var_result=var_r, caused="realgdp", causing="realcons")
sec6_7_granger_f = scalars(F=g_book["F_stat"], p=g_book["p_value"])
g = sp.granger_causality(data=macro, caused="realgdp", causing="realcons", lags=1)
sec6_7_granger_wald = scalars(chi2=g["chi2"], p=g["chi2_p_value"])
sec6_7_granger_small = scalars(F=g["F_stat"], p=g["p_value"])
pd.DataFrame({"book (ssr_ftest)": [g_book["F_stat"], g_book["p_value"]],
              "default F_stat": [g["F_stat"], g["p_value"]],
              "default chi2": [g["chi2"], g["chi2_p_value"]]}, index=["statistic", "p"])
