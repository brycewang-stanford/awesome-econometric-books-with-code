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
# # Chapter 2 — Stationary time-series models
#
# Enders, *Applied Econometric Time Series* (4th ed., 2015), Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do). Example ids carry the page
# of the author's RATS program: `sec2_70_...` follows `AETS4p070.RPF`.
#
# | RATS | StatsPAI | Stata |
# |---|---|---|
# | `corr(number=k,partials=)` | `sp.corrgram` | `corrgram` |
# | `boxjenk(ar=p,ma=q)` | `sp.arima(y, order=(p, 0, q))` | `arima y, ar(1/p) ma(1/q)` |
# | `boxjenk(ar=1,sma=1)` | `seasonal_order=(0, 0, 1, 4)` | `mma(1,4)` |
# | `cor(qstats,dfc=)` / `@regcorrs` | `sp.ljungbox(..., model_df=)` | `wntestq` |
# | `forecast` | `.forecast(h)` | `predict ..., y dynamic()` |
# | `linreg` | `sp.regress` | `regress` |
# | `exclude` | `sp.test` | `test` |
# | `@cusumtests` | `sp.cusum_test` | `estat sbcusum` |
# | `@dmariano` | `sp.dm_test` | computed from the errors |
#
# **Estimator.** RATS's `boxjenk` minimises the conditional sum of squares
# by default, so the printed tables differ from exact maximum likelihood in
# the third digit. Here every ARMA model is fitted by exact maximum
# likelihood on both sides (`sp.arima`; Stata's `arima` with Newton–Raphson
# and tight tolerances), with observed-information standard errors
# (`vce="oim"`, Stata `vce(oim)`).
#
# **Subset ARMA models.** `sp.arima` 1.47 takes the orders as integers: an
# AR with lags 1, 2 and 7 only, or an MA with lags 1 and 7, cannot be
# fitted (Stata `ar(1 2 7)`, `ma(1 7)`). An MA at lag 12 (or 16) alone is a
# seasonal MA(1) of period 12 and is fitted that way. The two other subset
# models are fitted with statsmodels' `SARIMAX` (on which `sp.arima` runs)
# and checked against Stata the same way.
#
# **Not covered.** Worksheet 2.1 (impulse responses of a given ARMA
# polynomial; no estimation); the HEGY seasonal unit-root test (Chapter 4
# rebuilds its regression); the Chow test that uses RATS's conditional sum
# of squares; the bootstrap threshold test `@threshtest` (Chapter 7 does the
# threshold search by hand); the combination weights of the seven forecasts.
# Plots.
#
# Original code for this chapter:
# [`AETS4p070.RPF`](original/TextExamples/AETS4p070.RPF),
# [`AETS4p088(AllSpreadPrograms).RPF`](original/TextExamples/AETS4p088(AllSpreadPrograms).RPF),
# [`AETS4p098.RPF`](original/TextExamples/AETS4p098.RPF),
# [`AETS4p106.RPF`](original/TextExamples/AETS4p106.RPF)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aets_data import frame
from aetsfit import Fit, arima_fit, corrgram_fit, lb, lagged, sarimax, scalars, sm_fit, test_fit

PARITY_NOTES = {
    "sec2_88_eval_arma": "the constant is 0.0026: an absolute difference of 5e-6, from the 50 forecasts of the "
                         "subset ARMA(2,(1,7)) (statsmodels; sp.arima cannot fit it) and Stata's, which differ "
                         "at the 1e-6 level; the slope matches to 1e-6",
    "sec2_88_eval_arma_test": "the same 1e-6 differences in the subset-ARMA forecasts (statsmodels) move the "
                              "small F (0.032) by 2e-4 (relative)",
    "sec2_98_lx": "estimates, standard errors and log likelihood match; sp.arima's n counts the 212 "
                  "undifferenced observations, Stata's e(N) the 207 left after the regular and the seasonal "
                  "difference",
}


def arma(y, p=0, q=0, mean=True, seasonal=None):
    """Exact ML ARMA with observed-information standard errors."""
    return sp.arima(np.asarray(y, float), order=(p, 0, q), seasonal_order=seasonal,
                    trend="c" if mean else "n", vce="oim")


def resid_q(r, lags, df):
    """Ljung-Box Q of the residuals of a fit (``model_df`` = ARMA coefficients)."""
    e = r.residuals if hasattr(r, "residuals") and not hasattr(r, "resid") else r.resid
    return lb(np.asarray(e, float), lags, model_df=df)


# %% [markdown]
# ## Pages 70–76 — Box–Jenkins models of simulated data (`sim_2`)
#
# ```
# corr(number=20,results=acf1,partials=pacf1) y1
# boxjenk(ar=1,noconst) y1 ; @regcorrs(number=24,qstats)
# boxjenk(ar=1,ma=||12||,noconst) y1
# ```
#
# Stata: `corrgram y1, lags(20)`; `arima y1, ar(1) noconstant`;
# `arima y1, ar(1) ma(12) noconstant`; `wntestq` on the residuals.

# %%
sim = frame("sim_2")
sec2_70_acf_y1 = corrgram_fit(sim.y1, 20)
sec2_70_acf_y2 = corrgram_fit(sim.y2, 20)

m = arma(sim.y1, 1, mean=False)
sec2_70_y1_ar1 = arima_fit(m)
sec2_70_y1_ar1_q = resid_q(m, [8, 16, 24], 1)
m = arma(sim.y1, 1, mean=False, seasonal=(0, 0, 1, 12))   # MA at lag 12 only
sec2_70_y1_ar1_ma12 = arima_fit(m)
sec2_70_y1_ar1_ma12_q = resid_q(m, [8, 16, 24], 2)
print(sec2_70_y1_ar1, sec2_70_y1_ar1_ma12, sep="\n\n")

# %% [markdown]
# Table 2.3: the ARMA(1, 1) series `y2` fitted as an AR(1), an ARMA(1, 1)
# and an AR(2).

# %%
for name, (p, q) in {"ar1": (1, 0), "arma11": (1, 1), "ar2": (2, 0)}.items():
    m = arma(sim.y2, p, q, mean=False)
    globals()[f"sec2_70_y2_{name}"] = arima_fit(m)
    globals()[f"sec2_70_y2_{name}_q"] = resid_q(m, [8, 16, 24], p + q)
print(sec2_70_y2_arma11)

# %% [markdown]
# The series `y3`: an AR(2), an AR(2) with an MA term at lag 16 and a
# constant, and the AR(2) on the second half of the sample (observations
# 50–100).

# %%
m = arma(sim.y3, 2, mean=False)
sec2_70_y3_ar2 = arima_fit(m)
sec2_70_y3_ar2_q = resid_q(m, [8, 16, 24], 2)
m = arma(sim.y3, 2, mean=True, seasonal=(0, 0, 1, 16))
sec2_70_y3_ar2_ma16 = arima_fit(m)
m = arma(sim.y3.iloc[49:], 2, mean=False)
sec2_70_y3_ar2_late = arima_fit(m)
sec2_70_y3_ar2_late_q = resid_q(m, [8, 16, 24], 2)
print(sec2_70_y3_ar2_ma16)

# %% [markdown]
# ## Pages 88–96 — The interest-rate spread (`quarterly`)
#
# ```
# set y = r5 - tbill
# cor(number=12,partial=partial,qstats,span=4) y
# box(ar=7,constant) y 1961:4 * ; @bic
# ...
# box(constant,ar=2,ma=||1,7||) y 1961:4 * ; @bic
# ```
#
# Seven models of the spread from 1961Q4 (observation 8) on, Table 2.4:
# coefficients, log likelihood and the Ljung–Box Q of the residuals at 4, 8
# and 12 lags. The AR(1, 2, 7) and the ARMA(2, (1, 7)) are subset models
# (statsmodels, see above). Stata: `arima y if t >= 8, ar(1/7)`, ...,
# `arima y if t >= 8, ar(1 2) ma(1 7)`.

# %%
q = frame("quarterly")
q["y"] = q.r5 - q.tbill
sec2_88_acf = corrgram_fit(q.y, 12)
sec2_88_acf_q = lb(q.y, [4, 8, 12])
ys = q.y.iloc[7:].to_numpy()

for name, (p, qq) in {"ar7": (7, 0), "ar6": (6, 0), "ar2": (2, 0), "arma11": (1, 1), "arma21": (2, 1)}.items():
    m = arma(ys, p, qq)
    globals()[f"sec2_88_{name}"] = arima_fit(m)
    globals()[f"sec2_88_{name}_q"] = resid_q(m, [4, 8, 12], p + qq)

m = sarimax(ys, ar=[1, 2, 7])
sec2_88_ar127 = sm_fit(m)
sec2_88_ar127_q = lb(m.resid, [4, 8, 12], model_df=3)
m = sarimax(ys, ar=[1, 2], ma=[1, 7])
sec2_88_arma217 = sm_fit(m)
sec2_88_arma217_q = lb(m.resid, [4, 8, 12], model_df=4)
print(sec2_88_ar7, sec2_88_arma217, sep="\n\n")

# %% [markdown]
# ### Out-of-sample forecasts
#
# The last 50 quarters (1990Q3–2012Q4) are forecast one step ahead, the
# model re-estimated on all the data up to the quarter before each
# forecast:
#
# ```
# do i = 1,h
#   boxjenk(define=ar7,constant,ar=7,noprint) y * 2012:4-(h+1)+i ; forecast 1 1 ; # ar7 f_ar7
#   box(constant,ar=2,ma=||1,7||,define=arma,noprint) y * 2012:4-(h+1)+i ; forecast 1 1 ; # arma f_arma
# end do
# lin y ; # constant f_ar7 ; TEST(NOZEROS) ; # 1 2 ; # 0 1
# ```
#
# With exact maximum likelihood each window starts at the first quarter.
# Then the forecast-evaluation regressions of the actual spread on each
# forecast with the joint test that the constant is 0 and the slope 1, the
# Granger–Newbold test (the correlation of the sum and the difference of the
# two errors) and the Diebold–Mariano test of equal mean squared error.

# %%
h = 50
yfull = q.y.to_numpy()
n = len(yfull)
f_ar7, f_arma = np.empty(h), np.empty(h)
for i in range(h):
    est = yfull[: n - h + i]
    f_ar7[i] = float(arma(est, 7).forecast(1)["forecast"].iloc[0])
    f_arma[i] = float(sarimax(est, ar=[1, 2], ma=[1, 7]).forecast(1, exog=[[1.0]]).iloc[0])
fc = pd.DataFrame({"y": yfull[n - h:], "f_ar7": f_ar7, "f_arma": f_arma})
fc["e_ar7"] = fc.y - fc.f_ar7
fc["e_arma"] = fc.y - fc.f_arma
sec2_88_fc = scalars(mean_ar7=f_ar7.mean(), mean_arma=f_arma.mean(), mse_ar7=(fc.e_ar7 ** 2).mean(),
                     mse_arma=(fc.e_arma ** 2).mean(), first_ar7=f_ar7[0], first_arma=f_arma[0])

sec2_88_eval_ar7 = sp.regress("y ~ f_ar7", data=fc)
sec2_88_eval_ar7_test = test_fit(sp.test(sec2_88_eval_ar7, ["Intercept=0", "f_ar7=1"]))
sec2_88_eval_arma = sp.regress("y ~ f_arma", data=fc)
sec2_88_eval_arma_test = test_fit(sp.test(sec2_88_eval_arma, ["Intercept=0", "f_arma=1"]))

x, z = fc.e_ar7 + fc.e_arma, fc.e_ar7 - fc.e_arma
r_xz = float(np.corrcoef(x, z)[0, 1])
sec2_88_gn = r_xz / np.sqrt((1 - r_xz ** 2) / (h - 1))

dm = sp.dm_test(fc.e_ar7, fc.e_arma, h=1, power=2, harvey=False)
sec2_88_dm = dm["statistic"]
print(sec2_88_fc, sec2_88_eval_ar7.summary(), sec2_88_gn, dm, sep="\n\n")

# %% [markdown]
# ## Pages 98–102 — Seasonality in the money supply (`quarterly`)
#
# ```
# log m1nsa / lx ; dif lx / dlx ; dif(sdiffs=1,dif=1) lx / sdlx
# cor(number=24,partial=partial,qstats,span=4) dlx
# box(ar=1,sma=1,constant) sdlx 1962:3 * resids
# box(ar=1,sar=1,constant) sdlx 1962:3 * resids
# box(ma=1,sma=1,constant) sdlx 1962:3 * resids
# box(def=eq1,ar=1,sma=1,dif=1,sdiffd=1) lx / resids ; forecast(print) 1 12 2013:1
# ```
#
# Stata: `arima sdlx if t >= 11, ar(1) mma(1,4)`, `... ar(1) mar(1,4)`,
# `... ma(1) mma(1,4)`; `arima lx, arima(1,1,0) sarima(0,1,1,4) noconstant`
# and `predict, y dynamic()` for the forecasts of log M1.

# %%
q["lx"] = np.log(q.m1nsa)
q["dlx"] = q.lx.diff()
q["sdlx"] = q.dlx - q.dlx.shift(4)
sec2_98_acf_dlx = corrgram_fit(q.dlx, 24)
sec2_98_acf_sdlx = corrgram_fit(q.sdlx, 24)
s = q.sdlx.iloc[10:].to_numpy()      # 1962Q3 on
for name, (p, qq, seas) in {"ar1_sma1": (1, 0, (0, 0, 1, 4)), "ar1_sar1": (1, 0, (1, 0, 0, 4)),
                            "ma1_sma1": (0, 1, (0, 0, 1, 4))}.items():
    m = arma(s, p, qq, seasonal=seas)
    globals()[f"sec2_98_{name}"] = arima_fit(m)
    globals()[f"sec2_98_{name}_q"] = resid_q(m, [4, 8, 12], 2)
print(sec2_98_ar1_sma1)

m = sp.arima(q.lx.to_numpy(), order=(1, 1, 0), seasonal_order=(0, 1, 1, 4), trend="n", vce="oim")
sec2_98_lx = arima_fit(m, nobs=getattr(m, "n_used", None))
f = m.forecast(12)
sec2_98_lx_forecast = scalars(**{f"f{j}": v for j, v in enumerate(f["forecast"].to_numpy(float), 1)})
print(sec2_98_lx, f, sep="\n\n")

# %% [markdown]
# ## Pages 106–108 — Parameter instability (`y_break`)
#
# ```
# linreg y_break ; # constant y_break{1}
# rls(cohistory=coh,sehistory=seh) y_break ; # constant y_break{1}
# @CusumTests rresids
# linreg y_break ; # constant y_break{1} d100 d100ylag ; exclude ; # d100 d100ylag
# ```
#
# Stata: `regress y L.y`, `estat sbcusum`, `regress y L.y d100 d100ylag`,
# `test d100 d100ylag`. The CUSUM statistic is the largest absolute value of
# the scaled cumulated recursive residuals.

# %%
yb = frame("y_break")
yb["y"] = yb.y_break
yb["y_l1"] = yb.y.shift(1)
yb["d100"] = (np.arange(1, len(yb) + 1) > 100).astype(float)
yb["d100ylag"] = yb.d100 * yb.y_l1
sec2_106_ar1 = sp.regress("y ~ y_l1", data=yb)
cus = sp.cusum_test(yb.dropna(), "y", ["y_l1"])
sec2_106_cusum = cus["statistic"]
sec2_106_dummy = sp.regress("y ~ y_l1 + d100", data=yb)
sec2_106_dummies = sp.regress("y ~ y_l1 + d100 + d100ylag", data=yb)
sec2_106_dummies_test = test_fit(sp.test(sec2_106_dummies, ["d100=0", "d100ylag=0"]))
print(sec2_106_ar1.summary(), f"CUSUM statistic {sec2_106_cusum:.4f}", sec2_106_dummies.summary(), sep="\n\n")
