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
# # Chapter 13 — Tactical asset allocation
#
# Pfaff, *Financial Risk Modelling and Portfolio Optimization with R*
# (2nd ed., 2016), Chapter 13 (listings `C13R1`, `C13R2`, `C13R10`,
# `C13R11`, `C13R14`, `C13R15`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# | R (urca, vars, fGarch, forecast) | StatsPAI | Stata |
# |---|---|---|
# | `ur.df(y, type = "drift", selectlags = "AIC")` | `sp.unitroot(d, y, test="adf", trend="c", lags=1)` | `dfuller y, lags(1)` |
# | `ur.df(diff(y), selectlags = "AIC")` | `sp.unitroot(..., trend="n", lags=1)` | `dfuller D.y, noconstant lags(1)` |
# | `ur.ers(y)` (DF-GLS, constant, `lag.max = 4`) | `sp.unitroot(test="dfgls", trend="c", lags=4)` | `dfgls y, maxlag(4) notrend` (lag 4) |
# | `ca.jo(x, type = "eigen", K = 2, ecdet = "none")` | `sp.johansen(d, vars, lags=1, trend="c", test="maxeig")` | `vecrank vars, lags(2) trend(constant) max` |
# | `predict(vec2var(vec, r = 1), n.ahead = 1, ci = 0.5)` | `sp.vec(d, vars, lags=1, rank=1).forecast(1, alpha=0.5, sigma_df="unbiased")` | `vec vars, rank(1) lags(2)` + `fcast compute` |
# | `garchFit(~garch(1,1))` | `sp.garch(y, vce="oim")` | `arch y, arch(1) garch(1)` |
# | `forecast(arima(x, order = c(1, 1, 1)), h = 1)` | `sp.arima(x, order=(1, 1, 1)).forecast(1)` | `arima x, arima(1,1,1) noconstant` + `predict, y` |
#
# **How the numbers compare with the book's.** `ur.df` with
# `selectlags = "AIC"` searches the lags 1 … `lags`, and its default is
# `lags = 1`: the only candidate is one lagged difference, so every ADF
# regression of `C13R1` has exactly one lag (urca fits it on the sample
# that drops two observations, as `dfuller, lags(1)` does). As in
# Chapter 8, fGarch starts the GARCH variance recursion differently from
# Stata's `arch`; `sp.garch` follows Stata and is compared with it.
#
# **The back tests.** The VECM forecasts of `C13R2` are recomputed for all
# 27 expanding windows. The rolling ARIMA forecasts of `C13R15` (393
# windows of 260 weeks for each of six indices) are recomputed for every
# 50th window, and the GARCH forecasts of the entropy-pooling back test
# (`C13R11`, inside `C13R12`) for its first window.
#
# **Not covered.** The Black–Litterman posterior and its back test
# (`BLCOP`, `C13R3`–`C13R6`); copula opinion pooling with a multivariate
# skewed-t market (`mvFit(method = "st")`, `COPPosterior`, `C13R7`–`C13R9`);
# the skewed-t simulation and entropy pooling of `C13R12`–`C13R13`
# (`mstFit`, `rmst`, `tangencyPortfolio`); the GPD-based ES (`evir::gpd`,
# `C13R16`) and the linear-programming allocation (`Rglpk`,
# `C13R17`–`C13R19`): no StatsPAI function (see the notes on StatsPAI).
# Plots.
#
# Original code for this chapter:
# [`C13R1.R`](original/inst/BookEx/C13R1.R),
# [`C13R2.R`](original/inst/BookEx/C13R2.R),
# [`C13R10.R`](original/inst/BookEx/C13R10.R),
# [`C13R11.R`](original/inst/BookEx/C13R11.R),
# [`C13R12.R`](original/inst/BookEx/C13R12.R),
# [`C13R14.R`](original/inst/BookEx/C13R14.R),
# [`C13R15.R`](original/inst/BookEx/C13R15.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from frapo_data import read
from pffit import scalars, arch_fit, eustock_monthly, wednesdays, returnseries

PARITY_NOTES = {
    "ex13_15_arima": "40 of 48 forecasts agree. StatsPAI difference in 5 windows (HSI_201, "
                     "SP500_251, GDAX_251, SP500_301, SP500_351): sp.arima stops at a lower local "
                     "maximum of the ARIMA(1,1,1) likelihood (by 0.13-0.88 log-likelihood units) than "
                     "Stata's multi-start search, which finds one near phi = -theta, with abs(phi) 0.95-0.997; "
                     "R's arima stops low too. In 3 windows (HSI_51, FTSE100_301, CAC40_351) Stata's "
                     "best point has theta = 1 (MA unit root), outside the invertible region sp.arima "
                     "and R keep to",
}

ASSETS = ["DAX", "SMI", "CAC", "FTSE"]

# %% [markdown]
# ## Listing 13.1 — month-end index levels: unit roots and cointegration
#
# ```r
# AssetsM <- aggregate(as.zoo(EuStockMarkets), as.yearmon, tail, 1)
# AssetsMsub <- window(AssetsM, start = start(AssetsM), end = "Jun 1996")
# ADF <- lapply(AssetsMsub, ur.df, type = "drift", selectlags = "AIC")
# ERS <- lapply(AssetsMsub, ur.ers)
# DADF <- lapply(diff(AssetsMsub), ur.df, selectlags = "AIC")
# DERS <- lapply(diff(AssetsMsub), ur.ers)
# VEC <- ca.jo(AssetsMsub, ecdet = "none", spec = "transitory")
# ```
#
# 87 month ends (June 1991 – July 1998); the sub-sample to June 1996 has 61.

# %%
am = eustock_monthly(read("EuStockMarkets")).reset_index(drop=True)
sub = am.iloc[:61].copy()
dsub = sub.diff().iloc[1:].reset_index(drop=True)
print(len(am), len(sub))

adf, ers, dadf, ders = {}, {}, {}, {}
for v in ASSETS:
    adf[v] = sp.unitroot(sub, v, test="adf", trend="c", lags=1).statistic
    ers[v] = sp.unitroot(sub, v, test="dfgls", trend="c", lags=4).statistic
    dadf[v] = sp.unitroot(dsub, v, test="adf", trend="n", lags=1).statistic
    ders[v] = sp.unitroot(dsub, v, test="dfgls", trend="c", lags=4).statistic
ex13_1_adf = scalars(**adf)
ex13_1_ers = scalars(**ers)
ex13_1_dadf = scalars(**dadf)
ex13_1_ders = scalars(**ders)
print(pd.DataFrame({"ADF": adf, "DF-GLS": ers, "ADF of diff.": dadf, "DF-GLS of diff.": ders}).round(4))

# %% [markdown]
# Johansen's maximum-eigenvalue test, K = 2 (one lagged difference),
# unrestricted constant: the four eigenvalues and the statistics for
# r = 0, 1, 2, 3.

# %%
jo = sp.johansen(sub, ASSETS, lags=1, trend="c", test="maxeig")
ex13_1_jo = scalars(**{f"lambda{j}": v for j, v in enumerate(jo.eigenvalues, 1)},
                    **{f"max{j}": v for j, v in enumerate(jo.test_stats)})
print(jo.summary())

# %% [markdown]
# ## Listing 13.2 — VECM forecasts in expanding windows and the return views
#
# ```r
# vec <- ca.jo(data, ecdet = "none", spec = "transitory"); m <- vec2var(vec, r = 1)
# fcst <- predict(m, n.ahead = 1, ci = 0.5)
# PView <- LU[, 1] > Lobs; NView <- LU[, 2] < Lobs
# RE[PView] <- (LU[PView, 1] / Lobs[PView, 1] - 1); RE[NView] <- (LU[NView, 1] / Lobs[NView, 1] - 1)
# ```
#
# 27 windows end in months 61 … 87. In each window the one-step forecast
# of each index has a 50% band; a view is a forecast whose band lies
# entirely above (or below) the last observed level, and the return view
# is then the expected return in percent (otherwise 0). Note that `LU`
# holds the lower and upper band and the book's `RE` takes its first
# column, the lower band, for a positive and for a negative view alike,
# not the point forecast; the same is done here. Terms: `<asset>_<month>`.
#
# **The width of the band.** `vars::vec2var` divides the residual
# cross-products by T, as `sp.vec(...).forecast()` does by default
# (`sigma_df="ml"`); Stata's `fcast compute` after `vec` divides by
# T − d. The book's bands are therefore a little narrower than Stata's
# (standard error of the DAX forecast in month 61: 80.4647 in R and
# StatsPAI's default, 84.8972 in Stata). The comparison with Stata uses
# `sigma_df="unbiased"`; with `sigma_df="ml"` the numbers are the book's.

# %%
fcst, fse, re = {}, {}, {}
for k in range(61, 88):
    data = am.iloc[:k]
    f = sp.vec(data, ASSETS, lags=1, rank=1, trend="c").forecast(1, alpha=0.5, sigma_df="unbiased")
    last = data.iloc[-1]
    for v in ASSETS:
        lo, up = float(f[f"{v}_lower"].iloc[0]), float(f[f"{v}_upper"].iloc[0])
        fcst[f"{v}_{k}"] = float(f[v].iloc[0])
        fse[f"{v}_{k}"] = float(f[f"{v}_se"].iloc[0])
        r = 0.0
        if lo > last[v]:
            r = (lo / last[v] - 1) * 100
        if up < last[v]:
            r = (lo / last[v] - 1) * 100
        re[f"{v}_{k}"] = r
ex13_2_fcst = scalars(**fcst)
ex13_2_se = scalars(**fse)
ex13_2_re = scalars(**re)
print(pd.DataFrame({v: [re[f"{v}_{k}"] for k in range(82, 88)] for v in ASSETS}, index=range(82, 88)).round(3))

# %% [markdown]
# ## Listings 13.10–13.11 — weekly FX returns: GARCH(1,1) volatility forecasts
#
# ```r
# FXWeekly <- interpNA(cbind(DumWed, FXDaily), method = "before")[AllWedDays, -1]
# FxRet <- returns(1 / FXWeekly, percentage = TRUE, type = "discrete", trim = TRUE)
# fp <- window(FxRet, start = Speriods[i], end = Eperiods[i])        # 520 weeks
# m <- garchFit(formula = ~ garch(1,1), data = x, trace = FALSE); predict(m, n.ahead = 1)[3]
# ```
#
# The first back-test window (weeks 1–520): a normal GARCH(1,1) of each of
# the seven currencies' weekly returns (the euro price of one unit of the
# foreign currency) and its one-step σ forecast.

# %%
fx = read("ESCBFX")
fxw = wednesdays(fx, fx.index)
fxret = returnseries(1 / fxw)
fp = fxret.iloc[:520]
gfx = {c: sp.garch(fp[c].to_numpy(), p=1, q=1, vce="oim") for c in fp.columns}
ex13_11_garch_aud = arch_fit(gfx["AUD"])
ex13_11_garch_cad = arch_fit(gfx["CAD"])
ex13_11_garch_chf = arch_fit(gfx["CHF"])
ex13_11_garch_gbp = arch_fit(gfx["GBP"])
ex13_11_garch_hkd = arch_fit(gfx["HKD"])
ex13_11_garch_jpy = arch_fit(gfx["JPY"])
ex13_11_garch_usd = arch_fit(gfx["USD"])
ex13_11_fcst = scalars(**{c: float(np.sqrt(g.forecast(1)[0])) for c, g in gfx.items()})
print(len(fxw), len(fxret), ex13_11_fcst, sep="\n")

# %% [markdown]
# ## Listing 13.14 — weekly euro-denominated index levels
#
# ```r
# FXDaily <- window(FXDaily, start = start(FXDaily), end = end(PDaily))
# PWeekly <- interpNA(cbind(DumWed, PDaily), method = "before")[AllWedDays, -1]
# PEWeekly[, "SP500"] <- PWeekly[, "SP500"] / FXWeekly[, "USD"]   # N225 / JPY, FTSE100 / GBP, HSI / HKD
# ```
#
# Every Wednesday between the first and the last Wednesday of the FX
# dates, each index and rate taken on that day or the last trading day
# before it.

# %%
pdaily = read("StockIndexAdjD")
fxd = fx.loc[:pdaily.index[-1]]
pw = wednesdays(pdaily, fxd.index)
fw = wednesdays(fxd, fxd.index)
pe = pw.copy()
for idx, cur in [("SP500", "USD"), ("N225", "JPY"), ("FTSE100", "GBP"), ("HSI", "HKD")]:
    pe[idx] = pw[idx] / fw[cur]
weekly = {"weeks": len(pe)}
for v in pe.columns:
    weekly[f"{v}_first"] = pe[v].iloc[0]
    weekly[f"{v}_last"] = pe[v].iloc[-1]
    weekly[f"{v}_mean"] = pe[v].mean()
ex13_14_weekly = scalars(**weekly)
print(pe.index[[0, -1]], ex13_14_weekly, sep="\n")

# %% [markdown]
# ## Listing 13.15 — ARIMA(1,1,1) return forecasts in rolling windows
#
# ```r
# Forecast <- function(x, order = c(1, 1, 1), ...){
#   mod <- arima(x, order = order, ...); f1 <- forecast(mod, h = 1)$mean; (f1 - tail(x, 1)) * 100 }
# RE <- fapply(PELWeekly, from = spoints, to = epoints, FUN = RetExp)
# ```
#
# Log levels, windows of 260 weeks; every 50th window (starting in weeks
# 1, 51, 101, …). R's `arima` with d = 1 has no constant. Terms:
# `<index>_<first week>`.
#
# **Several maxima.** The ARIMA(1,1,1) likelihood of these short windows
# often has more than one local maximum: besides an ordinary one, one or
# two near the line φ ≈ −θ with |φ| close to 1, where the AR and MA
# factors almost cancel. Which one a program finds depends on where it
# starts. In the first window of the Nikkei in euro, R's `arima` and
# Stata's `arima` (from its default start) stop at log likelihood 473.821
# (φ = 0.35, θ = −0.38, forecast return −0.07%); `sp.arima` reaches 474.490
# (φ = −0.77, θ = 0.82, +0.10%), which Stata confirms when started there.
# The Stata reference therefore tries a 3 × 3 grid of starting values in
# every window and keeps the best fit. 40 of the 48 forecasts then agree.
# In five windows (`HSI_201`, `SP500_251`, `GDAX_251`, `SP500_301`,
# `SP500_351`) Stata finds a higher maximum near φ ≈ −θ, |φ| = 0.95–0.997,
# that `sp.arima` misses (log likelihood lower by 0.13 to 0.88; R's `arima`
# stops at the same lower point or below it), so the forecast returns
# differ. In three (`HSI_51`, `FTSE100_301`, `CAC40_351`) Stata's best
# point has θ = 1, an MA unit root: Stata does not keep the MA part
# invertible, `sp.arima` and R do. The book's numbers come from whichever
# maximum R's `arima` stops at.

# %%
pel = np.log(pe).reset_index(drop=True)
nwin = len(pel) - 259
arima_re = {}
for s0 in range(0, nwin, 50):
    for v in pel.columns:
        x = pel[v].iloc[s0:s0 + 260].to_numpy()
        f1 = float(sp.arima(x, order=(1, 1, 1)).forecast(1)["forecast"].iloc[0])
        arima_re[f"{v}_{s0 + 1}"] = (f1 - x[-1]) * 100
ex13_15_arima = scalars(**arima_re)
print(nwin, pd.Series(arima_re).round(4).head(12), sep="\n")
