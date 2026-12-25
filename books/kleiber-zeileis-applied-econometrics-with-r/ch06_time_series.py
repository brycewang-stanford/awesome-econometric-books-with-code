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
# # Chapter 6 — Time Series
#
# Kleiber and Zeileis, *Applied Econometrics with R* (2008), Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). R code:
# `demo("Ch-TimeSeries", package = "AER")`; Stata reference:
# [`stata/ch06.do`](stata/ch06.do).
#
# Classical decomposition, seasonal ARIMA modelling and forecasting, unit
# roots and cointegration, structural change, and a GARCH model.
#
# Original code for this chapter:
# [`Ch-TimeSeries.R`](original/demo/Ch-TimeSeries.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from kz_data import load
from kzfit import Fit, scalars

# %% [markdown]
# ## 6.1 Infrastructure and "naive" methods
#
# UK driver deaths, 1969–1984 (`UKDriverDeaths`), and its classical
# additive decomposition on the log scale (R: `decompose()`): the trend is
# the centred 2×12 moving average, the seasonal figure the mean detrended
# value of each month, centred to sum to zero.

# %%
ukd = load("UKDriverDeaths")
ukd["dd"] = np.log(ukd["value"])
dec = sp.classical_decompose(ukd["dd"].to_numpy(), period=12)
print([a for a in dir(dec) if not a.startswith("_")][:20])

# %%
seasonal = np.asarray(dec.seasonal)[:12]
trend = np.asarray(dec.trend)
print(np.round(seasonal, 4))
# Stata: tssmooth-free arithmetic: the same moving average and monthly means
sec6_1_seasonal = scalars(**{f"m{j + 1}": v for j, v in enumerate(seasonal)})
ok = ~np.isnan(trend)
sec6_1_trend = scalars(**{f"t{j + 1}": trend[j] for j in np.flatnonzero(ok)})

fig, axes = plt.subplots(2, 1, figsize=(7, 5), sharex=True)
axes[0].plot(ukd["time"], ukd["dd"], color="grey")
axes[0].plot(ukd["time"], trend, "k-")
axes[1].plot(ukd["time"], np.asarray(dec.seasonal), "k-")
plt.show()

# %% [markdown]
# **STL decomposition** (R: `stl(log(UKDriverDeaths), s.window = 13)`):
# `sp.stl` with R's default trend and low-pass windows. Stata has no STL, so
# there is no reference run and the result is shown, not compared.

# %%
dd_stl = sp.stl(ukd["dd"].to_numpy(), 12, seasonal=13)
print(pd.DataFrame({"seasonal": np.asarray(dd_stl.seasonal)[:12]}).T.round(4))
fig, axes = plt.subplots(3, 1, figsize=(7, 6), sharex=True)
for ax, part in zip(axes, ["trend", "seasonal", "remainder"]):
    ax.plot(ukd["time"], np.asarray(getattr(dd_stl, part)), "k-")
    ax.set_ylabel(part)
plt.show()

# %% [markdown]
# **Holt–Winters** with an additive seasonal, fitted up to December 1982
# and forecast 24 months ahead (R: `HoltWinters(dd_past)`;
# `predict(dd_hw, n.ahead = 24)`). StatsPAI's `sp.tssmooth(method=
# "shwinters")` is Stata's `tssmooth shwinters`: the smoothing weights
# minimise the in-sample sum of squared one-step errors from Stata's start
# values. R starts the recursion from a decomposition of the first years and
# minimises with `optim`, so its weights (and the book's forecasts) differ.
# Both programs put β and γ at the boundary 0 (Stata stops at 6e-6), so α,
# the sum of squares and the 24 forecasts are compared.

# %%
past = ukd["year"] < 1983
# Stata: tssmooth shwinters hw = value if year < 1983, additive period(12) forecast(24)
dd_hw = sp.tssmooth(ukd.loc[past, "value"].to_numpy(float), method="shwinters", period=12,
                    seasonal="additive", forecast=24)
print(dd_hw.params, dd_hw.rss)
fc = np.asarray(dd_hw.smoothed)[past.sum():]
sec6_1_hw = scalars(w_level=dd_hw.params["alpha"], rss=dd_hw.rss, **{f"f{j + 1}": v for j, v in enumerate(fc)})

# %% [markdown]
# Not reproduced: the rolling standard deviation and the moving-average
# filter (graphs), and `ar()` on a simulated AR(1) series: StatsPAI 1.48.0's
# `sp.ar_yw` is R's `ar.yw` (Yule–Walker, order by AIC), but Stata has no
# Yule–Walker AR fit and R's random series cannot be redrawn. It is shown
# on a NumPy draw of the same process.

# %%
x_ar = np.zeros(100)
e_ar = np.random.default_rng(1234).standard_normal(100)
for i in range(100):
    x_ar[i] = (0.9 * x_ar[i - 1] if i else 0.0) + e_ar[i]
print(sp.ar_yw(x_ar).summary())

# %% [markdown]
# ## 6.2 Classical model-based analysis
#
# Quarterly UK consumption of non-durables, log scale, up to 1970:
# a seasonal ARIMA(0,1,1)(0,1,1)₄, chosen by BIC over a grid of 36 models.

# %%
u = load("UKNonDurables")
u["lnd"] = np.log(u["value"])
nd = u.loc[u["time"] < 1971, "lnd"].to_numpy()

# R: arima(nd, order = c(0, 1, 1), seasonal = c(0, 1, 1))
# Stata: arima lnd, arima(0,1,1) sarima(0,1,1,4) noconstant
nd_arima = sp.arima(nd, order=(0, 1, 1), seasonal_order=(0, 1, 1, 4), vce="oim")
print(nd_arima.summary())
pa, sa = nd_arima.params, nd_arima.std_errors
sec6_2_arima = Fit(pa[["ma.L1", "ma.S.L4"]], sa[["ma.L1", "ma.S.L4"]])
sec6_2_arima_ll = nd_arima.log_likelihood
sec6_2_arima_sigma2 = float(pa["sigma2"])

# %% [markdown]
# The BIC grid: `AIC(arima(...), k = log(length(nd)))`, R's count of
# parameters including the error variance and R's n (64, before
# differencing).

# %%
grid = [(p, q, P, Q) for Q in (0, 1) for P in (0, 1) for q in (0, 1, 2) for p in (0, 1, 2)]
bic = {}
for p, q, P, Q in grid:
    f = sp.arima(nd, order=(p, 1, q), seasonal_order=(P, 1, Q, 4))
    k = p + q + P + Q + 1
    bic[f"p{p}q{q}P{P}Q{Q}"] = -2 * f.log_likelihood + np.log(len(nd)) * k
bic = pd.Series(bic)
print(bic.idxmin(), bic.min())
sec6_2_bic = scalars(**bic.to_dict())

# %%
# R: predict(nd_arima, n.ahead = 18 * 4); Stata: predict, y dynamic(tq(1971q1))
fc = nd_arima.forecast(horizon=72)
print(fc.head())
sec6_2_forecast = scalars(**{f"h{j + 1}": v for j, v in enumerate(fc.iloc[:, 0].to_numpy())})

fig, ax = plt.subplots()
ax.plot(u["time"], u["lnd"], "k-")
ax.plot(1971 + np.arange(72) / 4, fc.iloc[:, 0], "r-")
plt.show()

# %% [markdown]
# ## 6.3 Stationarity, unit roots and cointegration
#
# Monthly spot prices of black and white pepper in Singapore, log scale
# (`PepperPrice`). `tseries::adf.test` includes a constant and a trend and
# `trunc((n - 1)^(1/3))` lagged differences; `pp.test` the
# Z(t_alpha) statistic with a constant and a trend and the short
# Newey–West lag `trunc(4 (n/100)^(1/4))`; `kpss.test` level stationarity
# with the same lag.

# %%
pepper = load("PepperPrice")
pepper["lblack"] = np.log(pepper["black"])
pepper["lwhite"] = np.log(pepper["white"])
n = len(pepper)
lw = pepper["lwhite"]
k_adf = int(np.trunc((n - 1) ** (1 / 3)))
# Stata: dfuller lwhite, trend lags(6)
adf = sp.unitroot(lw, test="adf", trend="ct", lags=k_adf)
dlw = lw.diff().dropna()
adf_d = sp.unitroot(dlw, test="adf", trend="ct", lags=int(np.trunc((len(dlw) - 1) ** (1 / 3))))
l_short = int(np.trunc(4 * (n / 100) ** 0.25))
# Stata: pperron lwhite, trend lags(5)
pp = sp.unitroot(lw, test="pp", trend="ct", lags=l_short)
# Stata: kpss lwhite, notrend maxlag(5)
kp = sp.unitroot(lw, test="kpss", trend="c", lags=l_short)
for r in (adf, adf_d, pp, kp):
    print(r.summary() if hasattr(r, "summary") else r)
sec6_3_adf = adf.statistic
sec6_3_adf_diff = adf_d.statistic
sec6_3_pp = pp.statistic
sec6_3_kpss = kp.statistic

# %% [markdown]
# Johansen's trace test, constant restricted to the cointegrating relation,
# two lags in levels (R: `ca.jo(log(PepperPrice), ecdet = "const", type =
# "trace")`; Stata: `vecrank lblack lwhite, lags(2) trend(rconstant)`).
# The Phillips–Ouliaris test (R: `po.test(log(PepperPrice))`) is
# StatsPAI 1.48.0's `sp.phillips_ouliaris(test="Zalpha")`, which equals
# `tseries::po.test`. Stata has no Phillips–Ouliaris test, so it is shown,
# not compared.

# %%
jo = sp.johansen(pepper, variables=["lblack", "lwhite"], lags=1, trend="rc", test="trace")
print(jo.summary())
ts = np.asarray(jo.test_stats)
ev = np.asarray(jo.eigenvalues)
sec6_3_johansen = scalars(trace_r0=ts[0], trace_r1=ts[1], ev1=ev[0], ev2=ev[1])

# %%
# R: po.test(log(PepperPrice)) (not compared: no Stata counterpart)
print(sp.phillips_ouliaris(pepper, variables=["lblack", "lwhite"], test="Zalpha"))

# %% [markdown]
# ## 6.4 Time series regression and structural change
#
# The log driver deaths on their first and twelfth lags,
# `dd ~ dd1 + dd12`, 1970–1984.

# %%
ukd["dd1"] = ukd["dd"].shift(1)
ukd["dd12"] = ukd["dd"].shift(12)
dd_dat = ukd.dropna().reset_index(drop=True)
# Stata: regress dd L.dd L12.dd
sec6_4_dd = sp.regress("dd ~ dd1 + dd12", data=dd_dat)
print(sec6_4_dd.params)

# %% [markdown]
# The OLS-based CUSUM test and the supF test (Andrews, 15% to 90%: R's
# `Fstats(..., from = 0.1)`). `sp.structural_break(method="sup-f")` reports
# the F scale; strucchange's statistic is k times it.

# %%
# Stata: estat sbcusum, ols
cus = sp.cusum_test(dd_dat, y="dd", x=["dd1", "dd12"], method="ols")
sec6_4_cusum = cus["statistic"]
supf = sp.structural_break(dd_dat, y="dd", x=["dd1", "dd12"], method="sup-f", min_segment=0.1)
sec6_4_supF = 3 * supf.f_stats
sec6_4_supF_break = float(supf.sup_break) if np.isscalar(supf.sup_break) else supf.sup_break
print(sec6_4_cusum, sec6_4_supF, supf.sup_break)

# %% [markdown]
# Bai–Perron: the global minimum of the residual sum of squares with two
# breaks and segments of at least 10% of the sample (R: `breakpoints(...,
# h = 0.1)`, `coef(dd_bp, breaks = 2)`), then the regression in each
# segment.

# %%
bp = sp.structural_break(dd_dat, y="dd", x=["dd1", "dd12"], method="global", max_breaks=2, min_segment=0.1)
b1, b2 = bp.breaks_by_m[2]
print("breaks after observations", b1, b2, "RSS", bp.rss_by_breaks)
sec6_4_breaks = scalars(b1=b1, b2=b2, rss0=bp.rss_by_breaks[0], rss1=bp.rss_by_breaks[1], rss2=bp.rss_by_breaks[2])
segs = [dd_dat.iloc[:b1], dd_dat.iloc[b1:b2], dd_dat.iloc[b2:]]
seg_fits = [sp.regress("dd ~ dd1 + dd12", data=s) for s in segs]
sec6_4_seg1, sec6_4_seg2, sec6_4_seg3 = seg_fits
print(pd.DataFrame([f.params for f in seg_fits]))

# %% [markdown]
# **Basic structural model** of the log driver deaths (R:
# `StructTS(log(UKDriverDeaths))`, a local linear trend plus a stochastic
# seasonal): `sp.ucm(model="lltrend", seasonal=12)`, Stata's `ucm dd,
# model(lltrend) seasonal(12)`. Both use exact maximum likelihood with a
# diffuse prior on the states; R's `StructTS` starts from a large finite
# prior variance, so the book's variances differ a little. The slope and
# seasonal variances are zero at the maximum (Stata reports 2e-16 and
# 3e-10, StatsPAI 5e-19 and 8e-17), so the log likelihood and the level and
# irregular variances are compared.

# %%
# Stata: ucm dd, model(lltrend) seasonal(12)
dd_struct = sp.ucm(ukd["dd"].to_numpy(float), model="lltrend", seasonal=12)
print(dd_struct.params, dd_struct.log_likelihood)
sec6_4_structts = scalars(ll=dd_struct.log_likelihood, var_level=dd_struct.params["sigma2.level"],
                          var_irregular=dd_struct.params["sigma2.irregular"])

# %% [markdown]
# Not reproduced: the RE fluctuation test for German M1 money demand
# (`efp(type = "RE")`); neither StatsPAI nor Stata has it.

# %% [markdown]
# ## 6.5 ARCH and GARCH models
#
# Daily DEM/GBP exchange-rate returns (`MarkPound`), GARCH(1,1) without a
# mean (R: `tseries::garch`; Stata: `arch MarkPound, noconstant arch(1)
# garch(1)`). The two R and Stata likelihoods start the variance recursion
# differently; StatsPAI follows Stata (`presample="stata"`).

# %%
mp = load("MarkPound")
mp_garch = sp.garch(mp["value"].to_numpy(), p=1, q=1, mean=False, vce="opg")
print(mp_garch.summary())
gp, gs = mp_garch.params, mp_garch.std_errors
sec6_5_garch = Fit(gp[["alpha[1]", "beta[1]", "omega"]].set_axis(["arch", "garch", "omega"]),
                   gs[["alpha[1]", "beta[1]", "omega"]].set_axis(["arch", "garch", "omega"]))

# %%
PARITY_NOTES = {
    "sec6_2_bic": "two of the 36 models, ARIMA(2,1,2)(0,1,0) and (2,1,2)(1,1,0), have several local maxima: "
                  "for the first StatsPAI's BIC is R's (-352.709 vs -352.705), Stata's arima stops at a lower "
                  "likelihood (-350.850); for the second StatsPAI finds a higher likelihood (BIC -351.746) than "
                  "R (-351.552) and Stata (-351.553). The other 34 agree; the chosen model is the same",
    "sec6_4_structts": "the slope and seasonal variances are zero at the maximum, and ucm reports 'convergence not "
                       "achieved'. The do-file sets tighter tolerances than Stata's default, which stops at a log "
                       "likelihood of 171.7018190 (171.7018207 here on both sides) with a level variance 1.3e-4 off",
}
