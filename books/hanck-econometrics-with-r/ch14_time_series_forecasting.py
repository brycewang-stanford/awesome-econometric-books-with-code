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
# # Chapter 14 — Introduction to Time Series Regression and Forecasting
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/14-ittsraf.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch14.do`](stata/ch14.do).
#
# | R | StatsPAI / pandas | Stata |
# |---|---|---|
# | `dynlm(y ~ L(y) + L(y, 2), start, end)` | columns `y.shift(1)`, `y.shift(2)`; rows of the sample; `sp.regress` | `regress y L.y L2.y if tin(start, end)` |
# | `coeftest(m, vcov. = sandwich)` | `robust="hc0"` | `vce(robust)`, rescaled by $(n-k)/n$ (`hc0.ado`) |
# | `acf(x, lag.max = k)` | `sp.corrgram(x, lags=k)["AC"]` | `corrgram x, lags(k)` |
# | `ur.df(x, type = "trend", lags = 2)` | `sp.unitroot(x, test="adf", trend="ct", lags=2)` | `dfuller x, trend lags(2)` |
# | `arima(y, order = c(2, 0, 0))` | `sp.arima(y, order=(2, 0, 0), trend="c")` | `arima y, ar(1/2)` |
#
# **Standard errors.** `sandwich(m)` is the heteroskedasticity-robust
# variance *without* a degrees-of-freedom correction (HC0); most models of
# this chapter use it. Where the book writes `vcovHC(type = "HC1")`, the
# comparison uses HC1.
#
# The quarterly U.S. macro data (`us_macro_quarterly.xlsx`) and the
# monthly CRSP stock returns (`Stock_Returns_1931_2002.xlsx`) come from the
# book's repository; `NYSESW` is AER's.
#
# Original code for this chapter: [`14-ch14.Rmd`](original/14-ch14.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hk_data import CACHE, aer, book
from hkfit import scalars

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)


def ser(fit):
    """The standard error of the regression, R's summary(m)$sigma."""
    return float(fit.diagnostics["Root MSE"])


# %% [markdown]
# ## 14.1 Using regression models for forecasting
#
# R: the class-size regression of Chapter 4 used to *predict* the score of
# a district with 25 students per teacher.

# %%
CASchools = aer("CASchools")
CASchools["STR"] = CASchools.students / CASchools.teachers
CASchools["score"] = (CASchools.read + CASchools.math) / 2
sec14_1_mod = sp.regress("score ~ STR", data=CASchools)
sec14_1_pred = float(sec14_1_mod.predict(pd.DataFrame({"STR": [25]}))[0])
print(f"predicted score at STR = 25: {sec14_1_pred:.4f}")

# %% [markdown]
# ## 14.2 Time series data and serial correlation
#
# R: the quarterly macro data from 1957:Q1; real GDP from 1960 to 2013 and
# its annualized growth rate $400 \ln(GDP_t / GDP_{t-1})$ (the first
# quarter of 1960 has none, as the series starts there).

# %%
mq = book("us_macro_quarterly.xlsx")
mq.columns = ["Date", "GDPC96", "JAPAN_IP", "PCECTPI", "GS10", "GS1", "TB3MS", "UNRATE", "EXUSUK", "CPIAUCSL"]
mq.index = pd.PeriodIndex.from_fields(year=mq.Date.str[:4].astype(int), quarter=mq.Date.str[-1].astype(int),
                                      freq="Q")
GDP = mq.GDPC96["1960Q1":"2013Q4"]
GDPGrowth = 400 * np.log(GDP / GDP.shift(1))

fig, axs = plt.subplots(1, 2, figsize=(10, 3.5))
axs[0].plot(GDP.index.to_timestamp(), np.log(GDP), color="steelblue")
axs[0].set_title("U.S. Quarterly Real GDP (log)")
axs[1].plot(GDPGrowth.index.to_timestamp(), GDPGrowth, color="steelblue")
axs[1].set_title("U.S. Real GDP Growth Rates")
plt.tight_layout()
plt.show()

# %% [markdown]
# R: `quants(GDP["2011-07::2013-01"])`, the level, logarithm, annualized
# growth rate and its first lag over seven quarters (the growth rates are
# computed within the window, so the first is missing).

# %%
w = GDP["2011Q3":"2013Q1"]
quants = pd.DataFrame({"Level": w, "Logarithm": np.log(w), "AnnualGrowthRate": 400 * np.log(w / w.shift(1))})
quants["1stLagAnnualGrowthRate"] = quants.AnnualGrowthRate.shift(1)
print(quants)
sec14_2_quants = scalars(**{str(q): v for q, v in quants.AnnualGrowthRate.dropna().items()})

# %% [markdown]
# R: `acf(na.omit(GDPGrowth), lag.max = 4)`, the first four sample
# autocorrelations of GDP growth.

# %%
sec14_2_acf_gdp = scalars(**{f"ac{k}": v for k, v in sp.corrgram(GDPGrowth.dropna(), lags=4)["AC"].items()})
print(sec14_2_acf_gdp.params.round(3))

# %% [markdown]
# R: four more series (unemployment, the dollar/pound exchange rate, log
# Japanese industrial production, and the daily percentage changes of the
# NYSE composite index, `Delt(NYSESW)`), and the first ten
# autocorrelations of the stock returns.

# %%
USUnemp = mq.UNRATE["1960Q1":"2013Q4"]
DollarPoundFX = mq.EXUSUK["1960Q1":"2013Q4"]
JPIndProd = np.log(mq.JAPAN_IP["1960Q1":"2013Q4"])
nyse = aer("NYSESW")
nyse.index = pd.to_datetime(nyse.date)
NYSESW = nyse.iloc[:, 1] / nyse.iloc[:, 1].shift(1) - 1

fig, axs = plt.subplots(2, 2, figsize=(10, 6))
for ax, s, t in ((axs[0, 0], USUnemp, "US Unemployment Rate"),
                 (axs[0, 1], DollarPoundFX, "U.S. Dollar / B. Pound Exchange Rate"),
                 (axs[1, 0], JPIndProd, "Japanese Industrial Production (log)")):
    ax.plot(s.index.to_timestamp(), s, color="steelblue")
    ax.set_title(t, fontsize=9)
axs[1, 1].plot(NYSESW.index, NYSESW, color="steelblue", lw=0.5)
axs[1, 1].set_title("New York Stock Exchange Composite Index", fontsize=9)
plt.tight_layout()
plt.show()

cg = sp.corrgram(NYSESW.dropna(), lags=10)
sec14_2_acf_nyse = scalars(**{f"ac{k}": v for k, v in cg["AC"].items()})
print(cg["AC"].round(3))

# %% [markdown]
# ## 14.3 Autoregressions
#
# R: the AR(1) model of GDP growth on 1962–2012, built by hand from the
# series and its first lag (so the sample is 1962:Q2–2012:Q4), with HC1
# standard errors; the forecast for 2013:Q1 and the book's "forecast
# error" (computed as forecast minus actual); $R^2$ and the SER.

# %%
GDPGRSub = GDPGrowth["1962Q1":"2012Q4"]
ar = pd.DataFrame({"GDPGR_level": GDPGRSub, "GDPGR_lags": GDPGRSub.shift(1)}).dropna()
sec14_3_ar1 = sp.regress("GDPGR_level ~ GDPGR_lags", data=ar, robust="hc1")
print(sec14_3_ar1.summary())
fc = sec14_3_ar1.params["Intercept"] + sec14_3_ar1.params["GDPGR_lags"] * GDPGRSub["2012Q4"]
sec14_3_ar1_fc = scalars(forecast=fc, error=fc - GDPGrowth["2013Q1"], r2=sec14_3_ar1.r2, ser=ser(sec14_3_ar1))
print(sec14_3_ar1_fc.params)

# %% [markdown]
# R: the AR(2) model with `dynlm` on the same series (sample 1962:Q4–2012:Q4),
# with HC0 standard errors (`sandwich`); its forecast for 2013:Q1 and the
# forecast error (actual minus forecast).

# %%
g = GDPGRSub["1962Q2":]
ar2 = pd.DataFrame({"y": g, "y1": g.shift(1), "y2": g.shift(2)}).dropna()
sec14_3_ar2 = sp.regress("y ~ y1 + y2", data=ar2, robust="hc0")
print(sec14_3_ar2.summary())
b = sec14_3_ar2.params
fc = b["Intercept"] + b["y1"] * g["2012Q4"] + b["y2"] * g["2012Q3"]
sec14_3_ar2_fc = scalars(forecast=fc, error=GDPGrowth["2013Q1"] - fc, r2=sec14_3_ar2.r2, ser=ser(sec14_3_ar2))
print(sec14_3_ar2_fc.params)

# %% [markdown]
# ## 14.4 Can you beat the market? (Part I)
#
# R: monthly excess returns on the CRSP value-weighted index; AR(1), AR(2)
# and AR(4) models on 1960:1–2002:12 with HC0 standard errors (the book's
# Table 14.3).

# %%
sr = book("Stock_Returns_1931_2002.xlsx")
sr.columns = ["Year", "Month", "ExReturn", "ln_DivYield"]
sr.index = pd.PeriodIndex.from_fields(year=sr.Year.astype(int), month=sr.Month.astype(int), freq="M")
for k in range(1, 5):
    sr[f"ExReturn{k}"] = sr.ExReturn.shift(k)
SR = sr["1960-01":"2002-12"]
sec14_4_ar1 = sp.regress("ExReturn ~ ExReturn1", data=SR, robust="hc0")
sec14_4_ar2 = sp.regress("ExReturn ~ ExReturn1 + ExReturn2", data=SR, robust="hc0")
sec14_4_ar4 = sp.regress("ExReturn ~ ExReturn1 + ExReturn2 + ExReturn3 + ExReturn4", data=SR, robust="hc0")
print(sp.regtable(sec14_4_ar1, sec14_4_ar2, sec14_4_ar4, model_names=["AR(1)", "AR(2)", "AR(4)"]))

# %% [markdown]
# ## 14.5 Additional predictors and the ADL model
#
# R: the term spread (10-year bond minus 3-month bill rate, 1960–2012);
# ADL(2,1) and ADL(2,2) models of GDP growth on 1962:Q1–2012:Q4 with HC0
# standard errors, and their forecasts for 2013:Q1.

# %%
TSpread = (mq.GS10 - mq.TB3MS)["1960Q1":"2012Q4"]
adl = pd.DataFrame({"g": GDPGrowth}).join(TSpread.rename("ts"), how="left")
for k in range(1, 13):
    adl[f"g{k}"] = adl.g.shift(k)
    adl[f"ts{k}"] = adl.ts.shift(k)
A = adl["1962Q1":"2012Q4"]

fig, axs = plt.subplots(1, 2, figsize=(10, 3.5))
t = mq["1960Q1":"2012Q4"].index.to_timestamp()
axs[0].plot(t, mq.TB3MS["1960Q1":"2012Q4"], color="darkred", label="TB3MS")
axs[0].plot(t, mq.GS10["1960Q1":"2012Q4"], color="steelblue", label="TB10YS")
axs[0].legend()
axs[0].set_title("Interest Rates")
axs[1].plot(t, TSpread, color="steelblue")
axs[1].set_title("Term Spread")
plt.tight_layout()
plt.show()

sec14_5_adl21 = sp.regress("g ~ g1 + g2 + ts1", data=A, robust="hc0")
sec14_5_adl22 = sp.regress("g ~ g1 + g2 + ts1 + ts2", data=A, robust="hc0")
print(sp.regtable(sec14_5_adl21, sec14_5_adl22, model_names=["ADL(2,1)", "ADL(2,2)"]))
x = {"g1": GDPGrowth["2012Q4"], "g2": GDPGrowth["2012Q3"], "ts1": TSpread["2012Q4"], "ts2": TSpread["2012Q3"]}
fcs = {}
for name, m in (("adl21", sec14_5_adl21), ("adl22", sec14_5_adl22)):
    b = m.params
    f = b["Intercept"] + sum(b[v] * x[v] for v in b.index if v != "Intercept")
    fcs[f"{name}_forecast"], fcs[f"{name}_error"] = f, GDPGrowth["2013Q1"] - f
sec14_5_forecasts = scalars(**fcs)
print(sec14_5_forecasts.params)

# %% [markdown]
# R: the adjusted $R^2$ and the SER of the AR(2), ADL(2,1) and ADL(2,2)
# models, and the robust (HC0) $F$-test that both lags of the term spread
# are zero.

# %%
sec14_5_fit = scalars(adjr2_ar2=sec14_3_ar2.r2_adj, adjr2_adl21=sec14_5_adl21.r2_adj,
                      adjr2_adl22=sec14_5_adl22.r2_adj, ser_ar2=ser(sec14_3_ar2),
                      ser_adl21=ser(sec14_5_adl21), ser_adl22=ser(sec14_5_adl22))
print(sec14_5_fit.params)
sec14_5_F = sp.test(sec14_5_adl22, "ts1 = 0, ts2 = 0")
print(f"F = {sec14_5_F['statistic']:.4f}, p = {sec14_5_F['pvalue']:.4f}")

# %% [markdown]
# ### Forecast uncertainty and forecast intervals
#
# R: 200 observations of an AR(2) process with coefficients 0.2 and 0.2,
# fitted by maximum likelihood with `arima()`, and a fan chart of the
# forecasts for the next 25 periods (the draws are NumPy's, so the
# numbers differ from the book's).

# %%
rng = np.random.default_rng(1234)
e = rng.standard_normal(300)
y = np.zeros(300)
for t in range(2, 300):
    y[t] = 0.2 * y[t - 1] + 0.2 * y[t - 2] + e[t]
Y = pd.Series(y[100:])  # drop a burn-in of 100
Y.to_frame("Y").to_csv(SIM / "ch14_ar2.csv", index=False)
model = sp.arima(Y, order=(2, 0, 0), trend="c")
p = model.params
sec14_5_arima = scalars(ar1=p["ar.L1"], ar2=p["ar.L2"], mean=p["const"], sigma2=p["sigma2"])
print(sec14_5_arima.params)

plt.plot(np.arange(200), Y, color="black")
h = np.arange(200, 225)
levels = list(range(5, 100, 10))
f = model.forecast(25, level=levels)
for level in levels:
    plt.fill_between(h, f[f"lower_{level}"], f[f"upper_{level}"], color="red", alpha=0.08)
plt.plot(h, f["forecast"], color="red", ls="--")
plt.title("Forecasts from ARIMA(2,0,0) with non-zero mean")
plt.show()

# %% [markdown]
# ## 14.6 Lag length selection using information criteria
#
# R: the BIC, $\ln(SSR/T) + (p+1)\ln(T)/T$, of AR($p$) models of GDP
# growth, $p = 0, \dots, 6$ (each on the observations its lags allow), and
# of ADL($p$,$p$) models with the term spread, $p = 1, \dots, 12$, on
# 1962:Q1–2012:Q4 (from $p = 8$ the earliest lags reach before 1960 and
# the sample shrinks). The book's `p` column counts the slope
# coefficients.


# %%
def bic(fit):
    ssr = float(np.sum(fit.residuals() ** 2))
    t, npar = fit.nobs, len(fit.params)
    return np.log(ssr / t) + npar * np.log(t) / t


lev = GDPGRSub["1962Q2":]
lv = pd.DataFrame({"y": lev, **{f"y{k}": lev.shift(k) for k in range(1, 7)}})
ar_bic = {}
for p_ in range(0, 7):
    rhs = " + ".join(f"y{k}" for k in range(1, p_ + 1)) or "1"
    m = sp.regress(f"y ~ {rhs}", data=lv.dropna(subset=[f"y{k}" for k in range(1, p_ + 1)] + ["y"]))
    ar_bic[f"p{p_}"] = (bic(m), m.r2_adj)
print(pd.DataFrame(ar_bic, index=["BIC", "Adj.R2"]).round(4))
sec14_6_bic_ar = scalars(**{k: v[0] for k, v in ar_bic.items()})

adl_bic = {}
for p_ in range(1, 13):
    rhs = " + ".join([f"g{k}" for k in range(1, p_ + 1)] + [f"ts{k}" for k in range(1, p_ + 1)])
    m = sp.regress(f"g ~ {rhs}", data=A)
    adl_bic[f"p{p_}"] = (bic(m), m.r2_adj, m.nobs)
print(pd.DataFrame(adl_bic, index=["BIC", "Adj.R2", "N"]).round(4))
sec14_6_bic_adl = scalars(**{k: v[0] for k, v in adl_bic.items()})

# %% [markdown]
# ## 14.7 Nonstationarity I: trends
#
# R: four random walks of length 100, without and with a drift of −0.2
# (NumPy draws), and the spurious regression of one random walk on the
# lag of another.

# %%
rng = np.random.default_rng(1)
RWs = np.vstack([np.zeros(4), np.cumsum(rng.standard_normal((100, 4)), axis=0)])
RWsd = np.vstack([np.zeros(4), np.cumsum(rng.standard_normal((100, 4)) - 0.2, axis=0)])
rw = pd.DataFrame(np.hstack([RWs, RWsd]), columns=[f"rw{j}" for j in range(1, 5)] + [f"rwd{j}" for j in range(1, 5)])
rw.to_csv(SIM / "ch14_rw.csv", index=False)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.5))
axs[0].plot(RWs)
axs[0].set_title("Four Random Walks")
axs[1].plot(RWsd)
axs[1].set_title("Four Random Walks with Drift")
plt.show()
sec14_7_spurious = sp.regress("rw2 ~ rw3_1", data=rw.assign(rw3_1=rw.rw3.shift(1)))
print(sec14_7_spurious.summary())

# %% [markdown]
# R: the U.S. unemployment rate regressed on log Japanese industrial
# production, 1962–1985 and 1986–2012, with HC0 standard errors: a
# "significant" relation that flips sign.

# %%
UJ = pd.DataFrame({"USUnemp": USUnemp, "JPIndProd": JPIndProd})
sec14_7_unemp1 = sp.regress("USUnemp ~ JPIndProd", data=UJ["1962Q1":"1985Q4"], robust="hc0")
sec14_7_unemp2 = sp.regress("USUnemp ~ JPIndProd", data=UJ["1986Q1":"2012Q4"], robust="hc0")
print(sp.regtable(sec14_7_unemp1, sec14_7_unemp2, model_names=["1962-1985", "1986-2012"]))

# %% [markdown]
# ### Critical values for the ADF statistic
#
# R: 1,000 random walks of length 1,000 (plus a constant 0.5, and plus a
# linear trend); the $t$-statistic on $Y_{t-1}$ in the Dickey–Fuller
# regressions with an intercept, and with an intercept and a trend; their
# 10%, 5% and 1% quantiles approximate the Dickey–Fuller critical values
# (the book: −2.62, −2.83, −3.39 and −3.11, −3.43, −3.97). The regressions
# are solved with NumPy (a simulation, not compared with Stata); the first
# is checked against `sp.regress`.

# %%
rng = np.random.default_rng(14)
N, n = 1000, 1000
walk = np.vstack([np.zeros(N), np.cumsum(rng.standard_normal((n - 1, N)), axis=0)])
trend = np.arange(1, n + 1)
RWD, RWDT = 0.5 + walk, 0.5 + trend[:, None] + walk


def df_t(Y, with_trend):
    dy, ylag = np.diff(Y, axis=0), Y[:-1]
    out = np.empty(Y.shape[1])
    for i in range(Y.shape[1]):
        cols = [np.ones(n - 1), ylag[:, i]] + ([trend[1:]] if with_trend else [])
        X = np.column_stack(cols)
        beta, ssr, *_ = np.linalg.lstsq(X, dy[:, i], rcond=None)
        s2 = ssr[0] / (n - 1 - X.shape[1])
        out[i] = beta[1] / np.sqrt(s2 * np.linalg.inv(X.T @ X)[1, 1])
    return out


ADFD, ADFDT = df_t(RWD, False), df_t(RWDT, True)
check = sp.regress("dy ~ ylag", data=pd.DataFrame({"dy": np.diff(RWD[:, 0]), "ylag": RWD[:-1, 0]}))
assert abs(check.tvalues["ylag"] - ADFD[0]) < 1e-8
print(pd.DataFrame({"drift": sp.sample_quantile(ADFD, [0.1, 0.05, 0.01], type=7),
                    "drift+trend": sp.sample_quantile(ADFDT, [0.1, 0.05, 0.01], type=7)}, index=["10%", "5%", "1%"]).round(2))

x = np.linspace(-6, 3, 400)
plt.plot(x, stats.norm.pdf(x), color="darkred", label="N(0,1)")
for v, c, lab in ((ADFD, "darkgreen", "Drift"), (ADFDT, "blue", "Drift+Trend")):
    plt.plot(x, stats.gaussian_kde(v)(x), color=c, label=lab)
plt.legend()
plt.show()

# %% [markdown]
# ### Does U.S. GDP have a unit root?
#
# R: log GDP 1962–2012 and the ADF regression with a trend and two lagged
# differences. The book's `dynlm` formula writes the second lagged
# difference as `diff(L(LogGDP), 2)`, which is the two-quarter difference
# $\ln GDP_{t-1} - \ln GDP_{t-3}$, not $\Delta \ln GDP_{t-2}$; the
# coefficient and $t$-statistic on $\ln GDP_{t-1}$ are unaffected (the two
# sets of regressors span the same space), the others are not. Both
# regressions are reproduced: the book's, and the one `ur.df()` runs,
# whose trend starts at 3 rather than 4 (the intercept shifts). The ADF
# statistic is $-2.31$, above the 10% critical value of $-3.13$; `ur.df`
# also reports $\phi_2$ (intercept, trend and $Y_{t-1}$ zero) and
# $\phi_3$ (trend and $Y_{t-1}$ zero), $F$-statistics of the same
# regression.

# %%
LogGDP = np.log(GDP["1962Q1":"2012Q4"]).reset_index(drop=True)
u = pd.DataFrame({"dz": LogGDP.diff(), "trend": np.arange(1, len(LogGDP) + 1, dtype=float),
                  "zlag": LogGDP.shift(1), "dzlag1": LogGDP.diff().shift(1), "dzlag2": LogGDP.diff().shift(2),
                  "d2lag": LogGDP.shift(1) - LogGDP.shift(3)}).dropna()
sec14_7_adf_book = sp.regress("dz ~ trend + zlag + dzlag1 + d2lag", data=u)
u["tt"] = u.trend - 1
sec14_7_adf_urdf = sp.regress("dz ~ zlag + tt + dzlag1 + dzlag2", data=u)
print(sp.regtable(sec14_7_adf_book, sec14_7_adf_urdf, model_names=["dynlm (book)", "ur.df"]))
phi2 = sp.test(sec14_7_adf_urdf, "Intercept = 0, zlag = 0, tt = 0")
phi3 = sp.test(sec14_7_adf_urdf, "zlag = 0, tt = 0")
adf = sp.unitroot(LogGDP, test="adf", trend="ct", lags=2)
print(adf.summary())
sec14_7_adf_stats = scalars(tau3=adf.statistic, phi2=phi2["statistic"], phi3=phi3["statistic"])
print(sec14_7_adf_stats.params)

# %% [markdown]
# ## 14.8 Nonstationarity II: breaks
#
# R: the QLR test for a break in the ADL(2,2) model: for each break date
# $\tau$ from 1970:Q1 to 2005:Q1, interact a post-$\tau$ dummy with the
# intercept and the two lags of the term spread, and compute the HC0
# $F$-statistic that the three interactions are zero; the QLR statistic
# is the largest (6.65 in 1980:Q4, above the 1% critical value of 6.02).

# %%
tdec = A.index.year + (A.index.quarter - 1) / 4
taus = np.arange(1970, 2005.001, 0.25)
Fstats = np.empty(len(taus))
for i, tau in enumerate(taus):
    D = (tdec > tau).astype(float)
    Ai = A.assign(D=D, Dts1=D * A.ts1, Dts2=D * A.ts2)
    m = sp.regress("g ~ g1 + g2 + D + ts1 + ts2 + Dts1 + Dts2", data=Ai, robust="hc0")
    Fstats[i] = sp.test(m, "D = 0, Dts1 = 0, Dts2 = 0")["statistic"]
sec14_8_qlr = scalars(QLR=Fstats.max(), date=taus[Fstats.argmax()])
print(f"QLR = {Fstats.max():.4f} at {taus[Fstats.argmax()]}")
plt.plot(taus, Fstats, color="steelblue")
plt.axhline(4.71, ls="--", color="gray")
plt.axhline(6.02, ls="--", color="gray")
plt.title("Break Test Statistics")
plt.show()

# %% [markdown]
# ### Pseudo out-of-sample forecasting
#
# R: the ADL(2,2) model re-estimated on 1981:Q1 through each quarter from
# 2002:Q4 to 2012:Q3, and the forecast of the next quarter's GDP growth.
# The book's forecast pairs the coefficient on the *first* lag with the
# value two quarters back and vice versa
# (`coef(m) %*% c(1, s[1, 1], s[2, 1], s[1, 2], s[2, 2])`, where `s[1, ]` is
# the earlier quarter); that version reproduces the book's numbers (SER of
# the first fit 2.39, RMSFE 2.67, $t = -1.55$ for a zero mean forecast
# error). The forecast with the lags in the right places follows.

# %%
ends = pd.period_range("2002Q4", "2012Q3", freq="Q")
fc_book, fc_right, sers = [], [], []
for end in ends:
    m = sp.regress("g ~ g1 + g2 + ts1 + ts2", data=adl["1981Q1":str(end)])
    b = m.params
    sers.append(ser(m))
    g_, s_ = adl.g, adl.ts
    fc_book.append(b["Intercept"] + b["g1"] * g_[end - 1] + b["g2"] * g_[end] + b["ts1"] * s_[end - 1]
                   + b["ts2"] * s_[end])
    fc_right.append(b["Intercept"] + b["g1"] * g_[end] + b["g2"] * g_[end - 1] + b["ts1"] * s_[end]
                    + b["ts2"] * s_[end - 1])
actual = GDPGrowth["2003Q1":"2012Q4"].to_numpy()


def poos(fc):
    err = actual - np.array(fc)
    t = sp.ttest(pd.DataFrame({"e": err}), "e")
    return scalars(SER1=sers[0], RMSFE=err.std(ddof=1), mean=err.mean(), t=t.statistic)


sec14_8_poos_book, sec14_8_poos = poos(fc_book), poos(fc_right)
print(pd.DataFrame({"book": sec14_8_poos_book.params, "lags in place": sec14_8_poos.params}).round(4))
plt.plot(ends.to_timestamp() + pd.offsets.QuarterBegin(1), actual, color="steelblue", label="Actual GDP growth rate")
plt.plot(ends.to_timestamp() + pd.offsets.QuarterBegin(1), fc_book, color="black", ls="--",
         label="Forecast (book's code)")
plt.legend()
plt.show()

# %% [markdown]
# ## 14.9 Can you beat the market? (Part II)
#
# R: is the log dividend yield (×100) stationary? `ur.df(..., type =
# "drift", lags = 0)` on 1960:1–2002:12: the Dickey–Fuller $t$-statistic
# $\tau_2$ and $\phi_1$ (intercept and $Y_{t-1}$ zero).

# %%
dy = sr.ln_DivYield["1960-01":"2002-12"].reset_index(drop=True)
dfr = pd.DataFrame({"dz": dy.diff(), "zlag": dy.shift(1)}).dropna()
sec14_9_df = sp.regress("dz ~ zlag", data=dfr)
ur = sp.unitroot(dy, test="adf", trend="c", lags=0)
sec14_9_df_stats = scalars(tau2=ur.statistic, phi1=sp.test(sec14_9_df, "Intercept = 0, zlag = 0")["statistic"])
print(sec14_9_df_stats.params)
plt.plot(sr.index.to_timestamp(), sr.ln_DivYield, color="steelblue")
plt.title("Dividend Yield for CRSP Index")
plt.show()

# %% [markdown]
# R: three ADL models of the excess return with HC0 standard errors: the
# first lag of the change in the log dividend yield; two lags of each; and
# the lagged *level* of the log dividend yield (the book's Table 14.7).

# %%
sr["dDY1"] = sr.ln_DivYield.diff().shift(1)
sr["dDY2"] = sr.ln_DivYield.diff().shift(2)
sr["DY1"] = sr.ln_DivYield.shift(1)
SR = sr["1960-01":"2002-12"]
sec14_9_adl1 = sp.regress("ExReturn ~ ExReturn1 + dDY1", data=SR, robust="hc0")
sec14_9_adl2 = sp.regress("ExReturn ~ ExReturn1 + ExReturn2 + dDY1 + dDY2", data=SR, robust="hc0")
sec14_9_adl3 = sp.regress("ExReturn ~ ExReturn1 + DY1", data=SR, robust="hc0")
print(sp.regtable(sec14_9_adl1, sec14_9_adl2, sec14_9_adl3, model_names=["ADL(1,1)", "ADL(2,2)", "ADL(1,1) level"]))

# %% [markdown]
# R: pseudo out-of-sample forecasts of the excess return, 1993:1–2002:12,
# from model (3) and from the intercept-only model, each re-estimated from
# 1960:1 through the previous month, against always forecasting zero; the
# book's "RMSFE" is the standard deviation of the forecast errors.

# %%
ends = pd.period_range("1992-12", "2002-11", freq="M")
f3, f0 = [], []
for end in ends:
    S = sr["1960-01":str(end)]
    b = sp.regress("ExReturn ~ ExReturn1 + DY1", data=S).params
    f3.append(b["Intercept"] + b["ExReturn1"] * sr.ExReturn[end] + b["DY1"] * sr.ln_DivYield[end])
    f0.append(S.ExReturn.mean())
act = sr.ExReturn["1993-01":"2002-12"].to_numpy()
sec14_9_rmsfe = scalars(adl3=np.std(act - np.array(f3), ddof=1), mean_only=np.std(act - np.array(f0), ddof=1),
                        zero=np.std(act, ddof=1))
print(sec14_9_rmsfe.params)
