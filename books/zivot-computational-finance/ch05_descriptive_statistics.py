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
# # Chapter 5 — Descriptive statistics for financial data
#
# Zivot, *Introduction to Computational Finance and Financial Econometrics
# with R*, Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `quantile(x, probs)` (type 7), `median`, `IQR` | `sp.sumstats(df, stats=["p1", "p5", "p25", ...], percentile_method="linear")` | type-7 quantile in Mata (`q7()` in `stata/zcf_setup.do`) |
# | `mean`, `var`, `sd`, `skewness`, `kurtosis` (PerformanceAnalytics) | `sp.sumstats(df, stats=["mean", "variance", "sd", "skewness", "kurtosis"])` | `summarize, detail` |
# | `acf(x, lag.max=5)` | `sp.corrgram(x, lags=5)` | `corrgram x, lags(5)` |
# | `cov`, `cor` | `sp.pwcorr`; covariance with pandas | `correlate, covariance` |
# | `acf(cbind(x, y))` cross-lag correlations | `sp.xcorr(x, y, lags=1)` (lag +1 is `cor(x[t+1], y[t])`) | sums of products (divisor n) |
# | `rollapply(x, 24, mean)`, `sd`, `cor` | `sp.rolling("y ~ 1", window=24)` (intercept = mean, RMSE = sd); `sp.rolling("y ~ x")` (R² gives the correlation) | moving windows in Mata |
#
# **How the book's numbers compare.** Same data and definitions:
# PerformanceAnalytics' `skewness()` and `kurtosis()` are the moment ratios
# (divisor n) that `summarize, detail` and `sp.sumstats` report, and its
# kurtosis is excess kurtosis, so 3 is subtracted on both sides. R's default
# `quantile()` (type 7) is `percentile_method="linear"` in `sp.sumstats`;
# Stata's `summarize, detail` uses another rule, so the Stata side computes
# type 7 itself.
#
# **Not covered.** Histograms, smoothed histograms (`density`), the empirical
# CDF plot, QQ plots and box plots; the simulated GWN series of §5.1.3 and
# §5.1.6 (R's `rnorm` draws, only plotted); the rolling statistics of that
# simulated series (the rolling statistics of MSFT and the S&P 500 are
# compared).
#
# Original code for this chapter:
# [`ch05-Descriptive-Statistics-for-Financial-Data.R`](original/ch05-Descriptive-Statistics-for-Financial-Data.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from zcffit import daily, monthly, scalars, simple, vector


def stats_of(df, names):
    """``sp.sumstats`` as numbers, with R's type-7 quantiles."""
    return sp.sumstats(df, stats=names, output="numeric", percentile_method="linear")


smpl = "1998-01::2012-05"
R = simple(monthly("msft", "sp500", smpl=smpl))       # 172 monthly simple returns
Rd = simple(daily("msft", "sp500", smpl=smpl))        # daily simple returns
R.head()

# %% [markdown]
# ## 5.1.3 — Empirical CDF at zero, quantiles, median and IQR, historical VaR
#
# ```r
# Fhat.0 = sum(msftMonthlyRetS <= 0)/nrow(msftMonthlyRetS)
# apply(msftSp500MonthlyRetS, 2, quantile); apply(..., quantile, probs=c(0.01, 0.05))
# median; IQR; msftVaR = -W*quantile(msftMonthlyRetS, probs=c(0.01, 0.05))   # W = 100000
# ```

# %%
ex5_1_fhat0 = float((R["MSFT"] <= 0).mean())
q = stats_of(R, ["min", "p25", "p50", "p75", "max", "p1", "p5", "iqr"])
cols = {"min": "Min", "p25": "P25", "p50": "Median", "p75": "P75", "max": "Max", "p1": "P1", "p5": "P5"}
ex5_1_quant = scalars(**{f"{c}_{v}": q.loc[v, col] for v in ["MSFT", "SP500"] for c, col in cols.items()})
ex5_1_iqr = scalars(iqr_MSFT=q.loc["MSFT", "IQR"], iqr_SP500=q.loc["SP500", "IQR"])
W = 100000
ex5_1_var = scalars(var01_MSFT=-W * q.loc["MSFT", "P1"], var05_MSFT=-W * q.loc["MSFT", "P5"],
                    var01_SP500=-W * q.loc["SP500", "P1"], var05_SP500=-W * q.loc["SP500", "P5"])
q

# %% [markdown]
# ## 5.1.5 — Shape of the distribution: monthly and daily returns
#
# ```r
# rbind(mean, var, sd, skewness, kurtosis)     # PerformanceAnalytics: excess kurtosis
# 20*statsDaily["Mean", ]; sqrt(20)*statsDaily["Std Dev", ]
# ```

# %%
def shape(df):
    s = stats_of(df, ["mean", "variance", "sd", "skewness", "kurtosis"])
    out = {}
    for v in ["MSFT", "SP500"]:
        out.update({f"mean_{v}": s.loc[v, "Mean"], f"var_{v}": s.loc[v, "Variance"], f"sd_{v}": s.loc[v, "Std. Dev."],
                    f"skew_{v}": s.loc[v, "Skewness"], f"ekurt_{v}": s.loc[v, "Kurtosis"] - 3})
    return out


ex5_1_shape_m = scalars(**shape(R))
sd_ = shape(Rd)
ex5_1_shape_d = scalars(**sd_)
ex5_1_scale = scalars(mean20_MSFT=20 * sd_["mean_MSFT"], mean20_SP500=20 * sd_["mean_SP500"],
                      sd20_MSFT=np.sqrt(20) * sd_["sd_MSFT"], sd20_SP500=np.sqrt(20) * sd_["sd_SP500"])
ex5_1_shape_m

# %% [markdown]
# ## 5.2 — Sample autocorrelations of MSFT returns
#
# ```r
# acf(coredata(msftMonthlyRetS), lag.max=5, plot=FALSE)
# acf(coredata(msftDailyRetS), lag.max=5, plot=FALSE)
# ```

# %%
ex5_2_acf_m = scalars(**vector("ac", sp.corrgram(R["MSFT"], lags=5)["AC"].to_numpy()))
ex5_2_acf_d = scalars(**vector("ac", sp.corrgram(Rd["MSFT"], lags=5)["AC"].to_numpy()))
ex5_2_acf_m

# %% [markdown]
# ## 5.3 — Covariance, correlation and cross-lag correlations
#
# ```r
# cov(sp500MonthlyRetS, msftMonthlyRetS); cor(...); the same for daily returns
# Chat = acf(coredata(msftSp500MonthlyRetS), type="correlation", lag.max=5)
# Chat$acf[1,,]; Chat$acf[2,,]
# ```
#
# `Chat$acf[2, i, j]` is the correlation of series i at t + 1 with series j
# at t: the diagonal holds the lag-1 autocorrelations, the off-diagonal the
# cross-lag correlations, which `sp.xcorr(MSFT, SP500)` gives at lags +1 and −1.

# %%
def covcor(df):
    c = sp.pwcorr(df, output="dataframe")
    return scalars(cov=df["SP500"].cov(df["MSFT"]), cor=c.loc["SP500", "MSFT"], var_MSFT=df["MSFT"].var(),
                   var_SP500=df["SP500"].var())


ex5_3_cov_m = covcor(R)
ex5_3_cov_d = covcor(Rd)
xc = sp.xcorr(R["MSFT"], R["SP500"], lags=1).table["xcorr"]
ac_sp = sp.corrgram(R["SP500"], lags=1)["AC"].iloc[0]
ex5_3_xcorr = scalars(c0_12=xc.loc[0], c1_11=ex5_2_acf_m.params["ac1"], c1_12=xc.loc[1], c1_21=xc.loc[-1],
                      c1_22=ac_sp)
ex5_3_xcorr

# %% [markdown]
# ## 5.4 — Rolling 24-month means, standard deviations and correlations
#
# ```r
# roll.muhat = rollapply(roll.data, width=24, FUN=mean, align="right")
# roll.sigmahat = rollapply(roll.data, width=24, FUN=sd, align="right")
# roll.rhohat = rollapply(roll.data, width=24, FUN=rhohat, by.column=FALSE)
# apply(na.omit(roll.muhat), 2, range)
# ```
#
# `sp.rolling` fits a regression in every 24-month window: with only a
# constant the coefficient is the window's mean and the RMSE its standard
# deviation; regressing MSFT on the S&P 500, the correlation is
# sign(β)·√R². The book's ranges (min and max over the windows) are compared.

# %%
Rr = R.reset_index(drop=True)
out = {}
for v in ["MSFT", "SP500"]:
    w = sp.rolling(f"{v} ~ 1", data=Rr, window=24)
    out.update({f"mumin_{v}": w["Intercept"].min(), f"mumax_{v}": w["Intercept"].max(),
                f"sdmin_{v}": w["rmse"].min(), f"sdmax_{v}": w["rmse"].max()})
w = sp.rolling("MSFT ~ SP500", data=Rr, window=24)
rho = np.sign(w["SP500"]) * np.sqrt(w["r2"])
ex5_4_roll = scalars(**out, rhomin=rho.min(), rhomax=rho.max(), nwin=len(w))
ex5_4_roll
