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
# # Chapter 25 — Introduction to Time Series Regression and Forecasting
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*, Chapter 25
# (Stock and Watson, Chapter 15): lags and growth rates, autocorrelation,
# AR and ADL models for US GDP growth and inflation, lag selection by AIC and
# BIC, the RMSFE of pseudo out-of-sample forecasts, stochastic trends,
# Dickey–Fuller tests and the QLR test for a break, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata reference:
# [`stata/ch25.do`](stata/ch25.do).
#
# Three slips in the book's code change its numbers; the StatsPAI version
# follows the code, so that its tables match the book, and shows the
# corrected number next to it:
#
# * the AR(1) and AR(2) models of GDP growth call `.fit(vcov_type='HC1')`,
#   an argument statsmodels ignores, so their standard errors are the
#   classical ones, not HC1;
# * the pseudo out-of-sample forecasts of the ADL(4,4) model of inflation
#   multiply the coefficients on lags 1–4 of the unemployment rate by lags
#   2–5;
# * the SER and FPE estimates of the RMSFE in the section on breaks come
#   from the model fitted to 1981:Q1–2017:Q4, although the text says
#   1981:Q1–2002:Q4, and the FPE uses 2 + 1 instead of 4 + 1 parameters.
#
# Original code for this chapter:
# [`Chapter15-TimeSeriesRegression.qmd`](original/Chapter15-TimeSeriesRegression.qmd)
# ([sources and licence](original/README.md)).

# %%
import re
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from dg_data import CACHE, read
from dgfit import Fit, scalars

# Rolling re-estimation and the search over break dates refit one model on
# hundreds of samples; StatsPAI would note each listwise deletion of the
# first lags and count every refit as a new specification.
warnings.filterwarnings("ignore", message=r"(regress: \d+ of \d+ rows dropped|sp\.regress: This is one of"
                                          r"|Sample sizes differ)")


def load(name: str, start: str) -> pd.DataFrame:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # openpyxl: "Unknown extension is not supported"
        d = read(name)
    d.index = pd.period_range(start, periods=len(d), freq="Q")
    return d


dfGrowth = load("GrowthRate.xlsx", "1960Q1")
dfMacro = load("us_macro_quarterly.xlsx", "1957Q1")
df = load("macroseries.csv", "1957Q1")
dfTermSpread = load("TermSpread.csv", "1960Q1")
ts = lambda d: d.index.to_timestamp()

# %% [markdown]
# ## Time series data
#
# Figure 25.1: log real GDP and its annualised growth rate (shaded:
# recessions).

# %%
fig, axes = plt.subplots(2, 1, figsize=(6, 6))
for ax, col, title in [(axes[0], "Y", "The real GDP of the U.S. (log)"),
                       (axes[1], "YGROWTH", "The annual growth rate of the U.S. real GDP")]:
    ax.plot(ts(dfGrowth), dfGrowth[col], color="steelblue")
    ax.fill_between(ts(dfGrowth), dfGrowth[col].min(), dfGrowth[col].max(),
                    where=dfGrowth.RECESSION == 1, color="steelblue", alpha=0.3)
    ax.set_title(title, fontsize=12)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Lags, differences and growth rates — Tables 25.1 and 25.2
#
# `sp.lag` and `sp.diff` are Stata's `L.` and `D.` operators: they read the
# time variable, so a missing quarter gives a missing lag, not the row above.

# %%
dfGrowth["q"] = np.arange(len(dfGrowth))
dfGrowth["GDP"] = np.exp(dfGrowth.Y)
# Stata: gen AnnualRate = 400*D.Y ; gen GDP_lag1 = L.GDP
dfGrowth["AnnualRate"] = 400 * sp.diff(dfGrowth, "Y", time="q")
dfGrowth["GDP_lag1"] = sp.lag(dfGrowth, "GDP", time="q")
tab1 = dfGrowth.loc["2016Q1":"2017Q4", ["GDP", "Y", "AnnualRate", "GDP_lag1"]]
print(tab1.round(2))
sec25_1_gdp = scalars(**{f"gdp{j}": v for j, v in enumerate(tab1.GDP, 1)},
                      **{f"rate{j}": v for j, v in enumerate(tab1.AnnualRate, 1)})

df["q"] = np.arange(len(df))
# Stata: gen Inf = 400*(ln(cpi) - ln(L.cpi)) ; gen Inf_lag1 = L.Inf ; gen Delta_Inf = D.Inf
df["Inf"] = 400 * sp.diff(df.assign(lcpi=np.log(df.cpi)), "lcpi", time="q")
df["Inf_lag1"] = sp.lag(df, "Inf", time="q")
df["Delta_Inf"] = df.Inf - df.Inf_lag1
tab2 = df[["cpi", "Inf", "Inf_lag1", "Delta_Inf"]].tail()
print(tab2.round(3))
sec25_2_inf = scalars(**{f"inf{j}": v for j, v in enumerate(tab2.Inf, 1)},
                      **{f"dinf{j}": v for j, v in enumerate(tab2.Delta_Inf, 1)})

sub = df.loc["1960Q1":"2005Q1"]
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(ts(sub), sub.Inf)
ax.axhline(0, linestyle="--", color="black")
ax.fill_between(ts(sub), -2.5, 15, where=sub.recession == 1, alpha=0.3)
ax.set(xlabel="Date", ylabel="Annual inflation")
plt.show()

# %% [markdown]
# ## Autocorrelation
#
# The first twelve autocorrelations of GDP growth, 1960:Q1–2017:Q4, and of its
# first difference.

# %%
# Stata: corrgram YGROWTH, lags(12)
cg = sp.corrgram(dfGrowth, "YGROWTH", lags=12)
print(cg.round(3))
sec25_3_acf = scalars(**{f"ac{j}": v for j, v in enumerate(cg["AC"], 1)})
dg = pd.DataFrame({"dy": dfGrowth.YGROWTH.diff().dropna().to_numpy()})
# Stata: corrgram D.YGROWTH, lags(12)
sec25_3_acf_diff = scalars(**{f"ac{j}": v for j, v in enumerate(sp.corrgram(dg, "dy", lags=12)["AC"], 1)})

fig, axes = plt.subplots(1, 2, figsize=(8, 3))
for ax, (name, fit) in zip(axes, [("growth", sec25_3_acf), ("change in growth", sec25_3_acf_diff)]):
    ax.bar(range(1, 13), fit.params.to_numpy(), width=0.3)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_title(f"ACF of GDP {name}", fontsize=10)
plt.show()

# %% [markdown]
# ## Autoregressions — Table 25.3
#
# The estimation sample is 1962:Q1–2017:Q3 and the lags are formed inside it,
# so AR(1) uses 222 quarters and AR(2) 221. The book's table prints the
# classical standard errors (see the note at the top); the HC1 version is
# below it.

# %%
mydata = dfGrowth.loc["1962Q1":"2017Q3", ["YGROWTH"]].copy()
mydata["q"] = np.arange(len(mydata))
mydata[["Ylag1", "Ylag2"]] = sp.lag(mydata, "YGROWTH", [1, 2], time="q").to_numpy()


def with_ic(r):
    ic = sp.estat(r, "ic", print_results=False)
    return scalars(r2=r.r2, r2a=r.r2_adj, aic=ic["AIC"], bic=ic["BIC"])


# Stata: regress YGROWTH L.YGROWTH  (and L(1/2).YGROWTH)
sec25_4_ar1 = sp.regress("YGROWTH ~ Ylag1", data=mydata)
sec25_4_ar2 = sp.regress("YGROWTH ~ Ylag1 + Ylag2", data=mydata)
sec25_4_ar1_fit, sec25_4_ar2_fit = with_ic(sec25_4_ar1), with_ic(sec25_4_ar2)
# Stata: regress YGROWTH L(1/2).YGROWTH, robust
sec25_4_ar2_hc1 = sp.regress("YGROWTH ~ Ylag1 + Ylag2", data=mydata, robust="hc1")
print(sp.regtable(sec25_4_ar1, sec25_4_ar2, model_names=["AR(1)", "AR(2)"],
                  stats=["N", "r2", "r2_a", "aic", "bic"]))

# %% [markdown]
# ### The same models by exact maximum likelihood
#
# `sp.arima` maximises the exact Gaussian likelihood (Stata `arima`,
# statsmodels `ARIMA`); the standard errors are the outer product of the
# gradients, the default of both. Stata reports the standard deviation of the
# innovation, statsmodels its variance: below, `sig` is the standard
# deviation and its standard error by the delta method.

# %%
def arima_fit(r, exog=()):
    """ARIMA estimates in the order of Stata's e(b): regressors, AR terms, sigma; the mean last."""
    p, s = r.params, r.std_errors
    ar = [k for k in p.index if k.startswith("ar.L")]
    sig = float(np.sqrt(p["sigma2"]))
    names = list(exog) + ar + ["sig", "const"]
    b = [p[k] for k in exog] + [p[k] for k in ar] + [sig, p["const"]]
    se = [s[k] for k in exog] + [s[k] for k in ar] + [s["sigma2"] / (2 * sig), s["const"]]
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(r.n))


# Stata: arima YGROWTH, ar(1)   /   arima YGROWTH, ar(1/2)
ar1_model = sp.arima(mydata.YGROWTH, order=(1, 0, 0))
ar2_model = sp.arima(mydata.YGROWTH, order=(2, 0, 0))
print(ar2_model.summary())
sec25_5_arima1, sec25_5_arima2 = arima_fit(ar1_model), arima_fit(ar2_model)
sec25_5_arima1_ic = scalars(ll=ar1_model.log_likelihood, aic=ar1_model.aic, bic=ar1_model.bic)
sec25_5_arima2_ic = scalars(ll=ar2_model.log_likelihood, aic=ar2_model.aic, bic=ar2_model.bic)

# %% [markdown]
# ### Table 25.4 — Ten quarters ahead from an AR(2) fitted to 1960:Q1–2017:Q4

# %%
GrowthGDP = dfGrowth.YGROWTH
# Stata: arima YGROWTH, ar(1/2) ; tsappend, add(10) ; predict f, y dynamic(tq(2018q1)) ; predict mse, mse dynamic(...)
m1 = sp.arima(GrowthGDP, order=(2, 0, 0))
forecast_df = m1.forecast(10)
forecast_df.index = pd.period_range("2018Q1", periods=10, freq="Q")
print(forecast_df)
sec25_6_forecast = scalars(**{f"f{j}": v for j, v in enumerate(forecast_df.forecast, 1)},
                           **{f"lo{j}": v for j, v in enumerate(forecast_df.lower, 1)},
                           **{f"hi{j}": v for j, v in enumerate(forecast_df.upper, 1)})

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(ts(dfGrowth), GrowthGDP, label="Observed", color="steelblue", linewidth=1)
ax.plot(ts(forecast_df), forecast_df.forecast, label="Forecast", color="red", linestyle="--")
ax.fill_between(ts(forecast_df), forecast_df.lower, forecast_df.upper, color="red", alpha=0.2,
                label="Confidence interval")
ax.axhline(0, color="black", linestyle="--", linewidth=1)
ax.legend(loc="upper left", frameon=False)
plt.show()

# %% [markdown]
# ### Table 25.5 — AR(1) and AR(4) for the change in inflation, 1962:Q1–2004:Q4
#
# Here the lags are formed on the whole series before the sample is cut, so
# both models use 172 quarters.

# %%
for j in range(1, 5):
    df[f"L{j}_Delta_Inf"] = sp.lag(df, "Delta_Inf", j, time="q")
    df[f"L{j}_u_rate"] = sp.lag(df, "u_rate", j, time="q")
df_subset = df.loc["1962Q1":"2004Q4"].copy()
dinf_lags = " + ".join(f"L{j}_Delta_Inf" for j in range(1, 5))
u_lags = " + ".join(f"L{j}_u_rate" for j in range(1, 5))

# Stata: regress Delta_Inf L1_Delta_Inf, robust  /  regress Delta_Inf L1_Delta_Inf-L4_Delta_Inf, robust
sec25_7_ar1 = sp.regress("Delta_Inf ~ L1_Delta_Inf", data=df_subset, robust="hc1")
sec25_7_ar4 = sp.regress(f"Delta_Inf ~ {dinf_lags}", data=df_subset, robust="hc1")
sec25_7_ar1_fit, sec25_7_ar4_fit = with_ic(sec25_7_ar1), with_ic(sec25_7_ar4)
# Stata: test L2_Delta_Inf L3_Delta_Inf L4_Delta_Inf
sec25_7_ar4_F = sp.test(sec25_7_ar4, "L2_Delta_Inf L3_Delta_Inf L4_Delta_Inf")
print(sp.regtable(sec25_7_ar1, sec25_7_ar4, model_names=["AR(1)", "AR(4)"],
                  stats=["N", "r2", "r2_a", "aic", "bic"]))
print(f"F = {sec25_7_ar4_F['statistic']:.3f}, p = {sec25_7_ar4_F['pvalue']:.5f}")

# %% [markdown]
# ## Autoregressive distributed lag models — Table 25.6
#
# GDP growth on two of its own lags and one or two lags of the term spread
# (10-year minus 3-month Treasury rate), 1962:Q1–2017:Q3, HC1 standard errors.

# %%
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(ts(dfTermSpread), dfTermSpread.GS10, label="10-Year Interest Rate", color="black")
ax.plot(ts(dfTermSpread), dfTermSpread.TB3MS, label="3-Month Interest Rate", color="steelblue")
ax.fill_between(ts(dfTermSpread), 0, dfTermSpread.TB3MS.max(), where=dfTermSpread.RECESSION == 1,
                color="steelblue", alpha=0.3)
ax.legend()
plt.show()

gs = dfGrowth[["YGROWTH"]].join(dfTermSpread[["RSPREAD"]])
mydata = gs.loc["1962Q1":"2017Q3"].dropna().copy()
mydata["q"] = np.arange(len(mydata))
mydata[["Ylag1", "Ylag2"]] = sp.lag(mydata, "YGROWTH", [1, 2], time="q").to_numpy()
mydata[["RSpread_lag1", "RSpread_lag2"]] = sp.lag(mydata, "RSPREAD", [1, 2], time="q").to_numpy()

# Stata: regress YGROWTH L(1/2).YGROWTH L.RSPREAD, robust  /  ... L(1/2).RSPREAD, robust
sec25_8_adl21 = sp.regress("YGROWTH ~ Ylag1 + Ylag2 + RSpread_lag1", data=mydata, robust="hc1")
sec25_8_adl22 = sp.regress("YGROWTH ~ Ylag1 + Ylag2 + RSpread_lag1 + RSpread_lag2", data=mydata, robust="hc1")
sec25_8_adl21_fit, sec25_8_adl22_fit = with_ic(sec25_8_adl21), with_ic(sec25_8_adl22)
# Stata: test L.RSPREAD L2.RSPREAD
sec25_8_adl22_F = sp.test(sec25_8_adl22, "RSpread_lag1 RSpread_lag2")
print(sp.regtable(sec25_8_adl21, sec25_8_adl22, model_names=["ADL(2,1)", "ADL(2,2)"],
                  stats=["N", "r2", "r2_a", "aic", "bic"]))
print(f"F = {sec25_8_adl22_F['statistic']:.3f}, p = {sec25_8_adl22_F['pvalue']:.5f}")

# %% [markdown]
# ### The ADL models as regressions with AR(2) errors
#
# The book also passes the lagged term spread to `ARIMA` as a regressor. That
# is a different model, a regression with AR(2) *errors*, estimated by exact
# maximum likelihood on 1962:Q3–2017:Q3 and 1962:Q4–2017:Q3.

# %%
# Stata: arima YGROWTH RSpread_lag1, ar(1/2)
r = sp.arima("YGROWTH", order=(2, 0, 0), exog=["RSpread_lag1"], data=mydata.iloc[2:])
sec25_9_arimax21 = arima_fit(r, ["RSpread_lag1"])
# Stata: arima YGROWTH RSpread_lag1 RSpread_lag2, ar(1/2)
r = sp.arima("YGROWTH", order=(2, 0, 0), exog=["RSpread_lag1", "RSpread_lag2"], data=mydata.iloc[3:])
sec25_9_arimax22 = arima_fit(r, ["RSpread_lag1", "RSpread_lag2"])
print(r.summary())

# %% [markdown]
# ### Table 25.7 — The ADL(4,4) model of the change in inflation
#
# Four lags of the change in inflation and four lags of the unemployment
# rate, 1962:Q1–2004:Q4.

# %%
# Stata: regress Delta_Inf L1_u_rate
phillips = sp.regress("Delta_Inf ~ L1_u_rate", data=df_subset)
sec25_10_phillips = phillips
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(df_subset.L1_u_rate, df_subset.Delta_Inf, s=15, color="steelblue", label="Data")
xs = np.sort(df_subset.L1_u_rate.to_numpy())
ax.plot(xs, phillips.params["Intercept"] + phillips.params["L1_u_rate"] * xs, color="black", label="Fitted line")
ax.set(xlabel="Lagged unemployment rate", ylabel="Change in inflation")
plt.show()

# Stata: regress Delta_Inf L1_Delta_Inf-L4_Delta_Inf L1_u_rate-L4_u_rate, robust
adl44 = sp.regress(f"Delta_Inf ~ {dinf_lags} + {u_lags}", data=df_subset, robust="hc1")
sec25_10_adl44, sec25_10_adl44_fit = adl44, with_ic(adl44)
# Stata: test L1_u_rate L2_u_rate L3_u_rate L4_u_rate
sec25_10_adl44_F = sp.test(adl44, "L1_u_rate L2_u_rate L3_u_rate L4_u_rate")
print(adl44.summary())
print(f"The F test value is {sec25_10_adl44_F['statistic']:.3f} with a p-value of {sec25_10_adl44_F['pvalue']:.4f}.")

# %% [markdown]
# ## Lag order selection
#
# The book runs `arma_order_select_ic`: AR(p) models without a constant,
# p = 0, …, 8, by exact maximum likelihood on all the observations, and picks
# the order with the smallest AIC and BIC. The same with `sp.arima`:

# %%
def order_select(y, name):
    ic = {}
    for p in range(9):
        # Stata: arima y, ar(1/p) noconstant ; estat ic
        r = sp.arima(y.to_numpy(), order=(p, 0, 0), trend="n")
        ic[p] = (r.aic, r.bic)
    tab = pd.DataFrame(ic, index=["AIC", "BIC"]).T
    print(f"{name}: the lag order selected by AIC is {tab.AIC.idxmin()} and by BIC is {tab.BIC.idxmin()}.")
    return tab


ic_g = order_select(dfGrowth.loc["1962Q1":"2017Q3", "YGROWTH"], "GDP growth")
ic_i = order_select(df_subset.Delta_Inf, "Change in inflation")
sec25_11_ic_growth = scalars(**{f"aic{p}": v for p, v in ic_g.AIC.items()}, **{f"bic{p}": v for p, v in ic_g.BIC.items()})
sec25_11_ic_inflation = scalars(**{f"aic{p}": v for p, v in ic_i.AIC.items()}, **{f"bic{p}": v for p, v in ic_i.BIC.items()})
sec25_11_order = scalars(growth_aic=ic_g.AIC.idxmin(), growth_bic=ic_g.BIC.idxmin(),
                         inflation_aic=ic_i.AIC.idxmin(), inflation_bic=ic_i.BIC.idxmin())

# %% [markdown]
# ## The RMSFE: SER, final prediction error and pseudo out-of-sample forecasts
#
# ### Table 25.8 — AR(2) and ADL(2,2) for GDP growth, forecasts for 2007:Q1–2017:Q3
#
# Each quarter from 2007:Q1 on, the model is re-estimated on 1962:Q1 up to the
# previous quarter and forecasts one quarter ahead.

# %%
def ser(r):
    e = r.residuals()
    return float(np.sqrt((e ** 2).sum() / (r.nobs - len(r.params))))


def fpe(r, p):
    return float(np.sqrt((r.nobs + p + 1) / r.nobs) * ser(r))


def poos(data, formula, regressors, start, end):
    """One-step forecasts for start..end, each from a fit on the data up to t - 1.

    `sp.rolling(recursive=True)` is recursive least squares (Stata's
    `rolling, recursive`); its `window` counts the complete observations
    before `start`. The Stata run loops over `regress ... if t < q`.
    Returns (errors, forecasts)."""
    y = formula.split("~")[0].strip()
    used = re.findall(r"\w+", formula)
    n0 = len(data.loc[:start, used].iloc[:-1].dropna())
    fits = sp.rolling(formula, data=data.loc[:pd.Period(end, "Q") - 1], window=n0, recursive=True)
    err, fc = {}, {}
    for t in pd.period_range(start, end, freq="Q"):
        b = fits.loc[t - 1]
        fc[t] = b["Intercept"] + sum(b[k] * v for k, v in regressors(t).items())
        err[t] = data.loc[t, y] - fc[t]
    return pd.Series(err), pd.Series(fc)


ar_f = "YGROWTH ~ Ylag1 + Ylag2"
adl_f = "YGROWTH ~ Ylag1 + Ylag2 + RSpread_lag1 + RSpread_lag2"
ar_result = sp.regress(ar_f, data=mydata)
adl_result = sp.regress(adl_f, data=mydata)


def lags_of(t):
    return {"Ylag1": mydata.loc[t - 1, "YGROWTH"], "Ylag2": mydata.loc[t - 2, "YGROWTH"],
            "RSpread_lag1": mydata.loc[t - 1, "RSPREAD"], "RSpread_lag2": mydata.loc[t - 2, "RSPREAD"]}


# Every fit starts in 1962:Q1, whose first two quarters have no lags (as `.shift()` inside the book's slice).
e_ar, f_ar = poos(mydata, ar_f, lambda t: {k: v for k, v in lags_of(t).items() if k.startswith("Y")},
                  "2007Q1", "2017Q3")
e_adl, f_adl = poos(mydata, adl_f, lags_of, "2007Q1", "2017Q3")
rmsfe = pd.DataFrame({"RMSFE_POOS": [np.sqrt((e_ar ** 2).mean()), np.sqrt((e_adl ** 2).mean())],
                      "RMSFE_SER": [ser(ar_result), ser(adl_result)],
                      "RMSFE_FPE": [fpe(ar_result, 2), fpe(adl_result, 4)]}, index=["AR(2)", "ADL(2,2)"])
print(rmsfe.round(3))
sec25_12_rmsfe = scalars(**{f"{c}_{m}": rmsfe.loc[i, c] for c in rmsfe for m, i in zip(["ar", "adl"], rmsfe.index)})

fig, ax = plt.subplots(figsize=(7, 5))
ax.plot(ts(mydata), mydata.YGROWTH, label="Actual", color="steelblue")
for f, e, c, lab in [(f_ar, e_ar, "red", "AR(2)"), (f_adl, e_adl, "black", "ADL(2,2)")]:
    w = 1.96 * np.sqrt((e ** 2).mean())
    ax.plot(ts(f), f, color=c, linestyle="--", label=f"Forecast-{lab}")
    ax.fill_between(ts(f), f - w, f + w, color=c, alpha=0.15)
ax.legend(frameon=False)
plt.show()

# %% [markdown]
# ### Table 25.9 — ADL(4,4) for the change in inflation, forecasts for 1990:Q1–2004:Q4
#
# The book's loop pairs the coefficient on lag *j* of the unemployment rate
# with lag *j* + 1 (it reads `L1_u_rate` one quarter back). `book` reproduces
# its numbers; `correct` uses lags 1–4.

# %%
adl44_f = f"Delta_Inf ~ {dinf_lags} + {u_lags}"
d = df_subset


def x_book(t):
    x = {f"L{j}_Delta_Inf": d.loc[t - j, "Delta_Inf"] for j in range(1, 5)}
    x.update({f"L{j}_u_rate": d.loc[t - j, "L1_u_rate"] for j in range(1, 5)})
    return x


def x_correct(t):
    return {k: d.loc[t, k] for k in [f"L{j}_Delta_Inf" for j in range(1, 5)] + [f"L{j}_u_rate" for j in range(1, 5)]}


e_book, f_book = poos(d, adl44_f, x_book, "1990Q1", "2004Q4")
e_corr, _ = poos(d, adl44_f, x_correct, "1990Q1", "2004Q4")
adl44_nr = sp.regress(adl44_f, data=d)
sec25_13_rmsfe = scalars(poos_book=np.sqrt((e_book ** 2).mean()), poos_correct=np.sqrt((e_corr ** 2).mean()),
                         ser=ser(adl44_nr), fpe=fpe(adl44_nr, 8))
print(sec25_13_rmsfe.params.round(3))

inf_fc = d.Inf.shift(1).loc[f_book.index] + f_book  # forecast of inflation = last quarter's + forecast change
w = 1.96 * np.sqrt((e_book ** 2).mean())
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(ts(d), d.Inf, label="Actual")
ax.plot(ts(inf_fc), inf_fc, color="red", label="Forecast")
ax.fill_between(ts(inf_fc), inf_fc - w, inf_fc + w, color="red", alpha=0.2, label="Forecast interval (POOS)")
ax.legend(frameon=False, fontsize=8)
plt.show()

# %% [markdown]
# ## Nonstationarity
#
# Figure 25.12: three series with different kinds of trend, and simulated
# random walks with and without drift. The draws repeat the book's exactly:
# it seeds NumPy's legacy generator with 13 at the top of the chapter.

# %%
dfMacro["LogGDP"] = np.log(dfMacro.GDPC96)
dfMacro["Inflation"] = 400 * np.log(dfMacro.CPIAUCSL).diff()
dfMacro["FXreturn"] = np.log(dfMacro.EXUSUK).diff()
fig, axes = plt.subplots(3, 1, figsize=(6, 6))
for ax, c in zip(axes, ["LogGDP", "Inflation", "FXreturn"]):
    ax.plot(ts(dfMacro), dfMacro[c])
    ax.set_ylabel(c)
plt.show()

np.random.seed(13)
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for drift, ax in zip([0.0, 0.45], axes):
    for _ in range(8):
        ax.plot(range(101), drift * np.arange(101) + np.cumsum(np.random.normal(0, 1, 101)))
    ax.set_title("random walk" + (" with drift 0.45" if drift else ""))
plt.show()

# %% [markdown]
# ### Tables 25.10 and 25.11 — OLS with stochastic trends
#
# A thousand random walks of each length: the AR(1) coefficient (true value 1)
# is biased down and its t statistic is far from normal; regressing one random
# walk with drift on another, independent one gives a "significant" slope that
# does not shrink with the sample (spurious regression). The draws are the
# book's (seed 42, reset for every sample size) and are written to the data
# cache, where the Stata reference run reads them.

# %%
SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)
sizes = [100, 500, 1000]


def draws(n, k):
    """The book's draws: seed 42, then k series of n normals per replication."""
    np.random.seed(42)
    return [[np.random.normal(0, 1, n) for _ in range(k)] for _ in range(1000)]


def save(path, cols):
    if not path.exists():
        pd.DataFrame(cols).to_stata(path, write_index=False, version=118)


def slope(y, x):
    # Stata: regress y x
    r = sp.regress("y ~ x", data=pd.DataFrame({"y": y, "x": x}))
    return r.params["x"], r.tvalues["x"]


ar1_sim, spur_sim = {}, {}
for n in sizes:
    e = draws(n, 1)
    save(SIM / f"ch25_ar1_n{n}.dta", {f"e{r + 1}": e[r][0] for r in range(1000)})
    res = []
    for (er,) in e:
        y = np.cumsum(er)
        ylag = np.r_[0.0, y[:-1]]  # the book: np.roll with the first lag set to 0
        res.append(slope(y, ylag))
    ar1_sim[n] = np.array(res)
    e = draws(n, 2)
    save(SIM / f"ch25_spur_n{n}.dta", {**{f"a{r + 1}": e[r][0] for r in range(1000)},
                                       **{f"b{r + 1}": e[r][1] for r in range(1000)}})
    spur_sim[n] = np.array([slope(np.cumsum(a) + 0.2 * np.arange(n), np.cumsum(b) + 0.5 * np.arange(n))
                            for a, b in e])

for name, sim, true in [("ar1", ar1_sim, 1.0), ("spurious", spur_sim, 0.0)]:
    tab = pd.DataFrame({n: {"Mean Estimate": s[:, 0].mean(), "Mean Bias": s[:, 0].mean() - true,
                            "Mean t-Statistic": s[:, 1].mean()} for n, s in sim.items()}).T
    print(name, "\n", tab.round(3), "\n")
for n in sizes:
    globals()[f"sec25_14_ar1_n{n}"] = scalars(b=ar1_sim[n][:, 0].mean(), t=ar1_sim[n][:, 1].mean())
    globals()[f"sec25_14_spur_n{n}"] = scalars(b=spur_sim[n][:, 0].mean(), t=spur_sim[n][:, 1].mean())

fig, axes = plt.subplots(3, 2, figsize=(8, 6))
for i, n in enumerate(sizes):
    axes[i, 0].hist(ar1_sim[n][:, 0], bins=30, color="steelblue", edgecolor="black")
    axes[i, 1].hist(ar1_sim[n][:, 1], bins=30, color="lightcoral", edgecolor="black")
    axes[i, 0].set_title(f"AR(1) estimate, n = {n}", fontsize=10)
    axes[i, 1].set_title(f"t statistic, n = {n}", fontsize=10)
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Table 25.12 — Dickey–Fuller critical values by simulation
#
# A thousand random walks of length 100 for each deterministic part; the ADF
# regression has up to one lagged difference, chosen by AIC. The book's
# generator carries on from the end of the spurious-regression simulation, so
# its state is rebuilt here first. The percentiles are NumPy's (linear
# interpolation).

# %%
np.random.seed(42)
for _ in range(1000):
    np.random.normal(0, 1, 1000)
    np.random.normal(0, 1, 1000)
adf_e = {k: [np.random.normal(0, 1, 100) for _ in range(1000)] for k in ("c", "ct")}
save(SIM / "ch25_adf.dta", {**{f"c{r + 1}": adf_e["c"][r] for r in range(1000)},
                            **{f"ct{r + 1}": adf_e["ct"][r] for r in range(1000)}})
adf_stats = {}
for k in ("c", "ct"):
    # Stata: dfuller y, lags(p) [trend], p in {0, 1} by AIC
    adf_stats[k] = np.array([sp.unitroot(pd.Series(np.cumsum(e)), trend=k, lags="aic", max_lags=1).statistic
                             for e in adf_e[k]])
crit = pd.DataFrame({"Intercept Only": np.percentile(adf_stats["c"], [1, 5, 10]),
                     "Intercept and Trend": np.percentile(adf_stats["ct"], [1, 5, 10])},
                    index=["1%", "5%", "10%"])
print(crit.round(2))
sec25_15_adfcrit = scalars(c1=crit.iloc[0, 0], c5=crit.iloc[1, 0], c10=crit.iloc[2, 0],
                           ct1=crit.iloc[0, 1], ct5=crit.iloc[1, 1], ct10=crit.iloc[2, 1],
                           c_mean=adf_stats["c"].mean(), ct_mean=adf_stats["ct"].mean())

fig, axes = plt.subplots(1, 2, figsize=(7, 4))
for ax, k, c in zip(axes, ("c", "ct"), ("steelblue", "lightcoral")):
    ax.hist(adf_stats[k], bins=50, color=c, edgecolor="black")
    for q, col in zip(crit[crit.columns[0 if k == "c" else 1]], ("g", "r", "y")):
        ax.axvline(q, color=col, linestyle="--")
    ax.set_title("ADF statistic, " + ("intercept only" if k == "c" else "intercept and trend"), fontsize=10)
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Augmented Dickey–Fuller tests: log GDP and inflation
#
# Up to four lagged differences, chosen by AIC on the common sample; the test
# is then run on every observation the chosen order allows. The p-value is
# MacKinnon's approximation.

# %%
# Stata: dfuller Y, trend lags(2)   (2 = the AIC choice among 0..4)
adf_gdp = sp.unitroot(dfGrowth, "Y", trend="ct", lags="aic", max_lags=4)
# Stata: dfuller Inf, lags(3)  on 1962:Q1-2004:Q4
adf_inf = sp.unitroot(df_subset, "Inf", trend="c", lags="aic", max_lags=4)
for name, u in [("log GDP", adf_gdp), ("inflation", adf_inf)]:
    print(f"{name}: ADF = {u.statistic:.4f}, lags {u.lags}, N = {u.n_obs}, p = {u.pvalue:.4f}")
sec25_16_adf_gdp = scalars(stat=adf_gdp.statistic, lags=adf_gdp.lags, N=adf_gdp.n_obs, p=adf_gdp.pvalue)
sec25_16_adf_inf = scalars(stat=adf_inf.statistic, lags=adf_inf.lags, N=adf_inf.n_obs, p=adf_inf.pvalue)

# %% [markdown]
# ## Structural breaks: the QLR test
#
# ### A break in the intercept and the term-spread coefficients of the ADL(2,2)
#
# Data 1962:Q1–2017:Q4 (lags formed inside, so 222 quarters), candidate break
# dates 1970:Q1–2005:Q4; for each date τ, D = 1 after τ, and the HC1 F
# statistic tests that D and its interactions with the two lags of the term
# spread are zero. The QLR statistic is the largest F.

# %%
mydata = gs.loc["1962Q1":"2017Q4"].dropna().copy()
mydata["q"] = np.arange(len(mydata))
mydata[["Ylag1", "Ylag2"]] = sp.lag(mydata, "YGROWTH", [1, 2], time="q").to_numpy()
mydata[["RSpread_lag1", "RSpread_lag2"]] = sp.lag(mydata, "RSPREAD", [1, 2], time="q").to_numpy()


def qlr(data, base, inter, taus, **fit):
    F = {}
    for tau in taus:
        x = data.assign(D=(data.index > tau).astype(float))
        for v in inter:
            x[f"D_{v}"] = x.D * x[v]
        names = ["D"] + [f"D_{v}" for v in inter]
        # Stata: regress y base D c.D#c.(inter), robust ; test D c.D#c.(inter)
        r = sp.regress(base + " + " + " + ".join(names), data=x, **fit)
        F[tau] = sp.test(r, " ".join(names))["statistic"]
    return pd.Series(F)


taus = pd.period_range("1970Q1", "2005Q4", freq="Q")
F1 = qlr(mydata, adl_f, ["RSpread_lag1", "RSpread_lag2"], taus, robust="hc1")
print(f"The QLR test statistic: {F1.max():.2f}; the break date: {F1.idxmax()}")
sec25_17_qlr_gdp = scalars(qlr=F1.max(), date=(F1.idxmax() - pd.Period("1960Q1", "Q")).n)
sec25_17_qlr_gdp_path = scalars(**{f"F{j}": v for j, v in enumerate(F1, 1)})

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(ts(F1), F1)
for v, lab in [(6.02, "1% critical value"), (4.71, "5% critical value")]:
    ax.axhline(v, linestyle="--", color="red", linewidth=0.5)
    ax.text(ts(F1)[0], v, lab, color="red", fontsize=8, va="bottom")
ax.set(ylim=[0, 8], ylabel="F-statistic", xlabel="time", title=f"QLR statistic = {F1.max():.2f}")
plt.show()

# %% [markdown]
# `sp.structural_break(method="sup-f")` computes the same statistic over its
# own grid of break points (the central 70% of the sample), so it may search
# a few dates more or fewer than the book's 1970:Q1–2005:Q4:

# %%
est = mydata.dropna().reset_index()
sb = sp.structural_break(est, y="YGROWTH", x=["Ylag1", "Ylag2", "RSpread_lag1", "RSpread_lag2"],
                         method="sup-f", min_segment=0.15, break_vars=["const", "RSpread_lag1", "RSpread_lag2"],
                         vce="hc1")
k = int(np.ravel(sb.break_dates)[0])
print(f"sp.structural_break: sup F = {float(np.ravel(sb.f_stats)[0]):.4f}, "
      f"break after {est.loc[k - 1, 'index']} (D = 1 from {est.loc[k, 'index']})")
sec25_17_qlr_gdp_sb = float(np.ravel(sb.f_stats)[0])

# %% [markdown]
# ### A break in the ADL(4,4) model of the change in inflation
#
# Break dates 1970:Q1–1997:Q4, Newey–West standard errors with four lags and
# no small-sample factor (statsmodels' `HAC`; Stata's `newey` multiplies the
# variance by N/(N − K), which the Stata run removes).

# %%
taus = pd.period_range("1970Q1", "1997Q4", freq="Q")
F2 = qlr(df_subset, adl44_f, [f"L{j}_u_rate" for j in range(1, 5)], taus, robust="hac", hac_lags=4)
print(f"The QLR test statistic: {F2.max():.2f}; the break date: {F2.idxmax()}")
sec25_17_qlr_inf = scalars(qlr=F2.max(), date=(F2.idxmax() - pd.Period("1960Q1", "Q")).n)
sec25_17_qlr_inf_path = scalars(**{f"F{j}": v for j, v in enumerate(F2, 1)})

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(ts(F2), F2)
ax.set(ylim=[0, 8], ylabel="F-statistic", xlabel="time", title=f"QLR statistic = {F2.max():.2f}")
plt.show()

# %% [markdown]
# ### Table 25.13 — Pseudo out-of-sample forecasts after the break, 2003:Q1–2017:Q4
#
# The ADL(2,2) is re-estimated from 1981:Q1 each quarter. The book's SER and
# FPE come from the fit to 1981:Q1–2017:Q4 with 2 + 1 parameters in the FPE
# (`book`); the text describes the fit to 1981:Q1–2002:Q4 (`text`, with
# 4 + 1).

# %%
mydata = mydata.loc["1981Q1":"2017Q4"]
e3, f3 = poos(mydata, adl_f, lambda t: {k: mydata.loc[t, k] for k in
                                        ["Ylag1", "Ylag2", "RSpread_lag1", "RSpread_lag2"]},
              "2003Q1", "2017Q4")
r_all = sp.regress(adl_f, data=mydata)
r_pre = sp.regress(adl_f, data=mydata.loc[:"2002Q4"])
sec25_18_rmsfe = scalars(poos=np.sqrt((e3 ** 2).mean()), ser_book=ser(r_all), fpe_book=fpe(r_all, 2),
                         ser_text=ser(r_pre), fpe_text=fpe(r_pre, 4), mean_error=e3.mean())
print(sec25_18_rmsfe.params.round(3))

fig, ax = plt.subplots(figsize=(6, 4))
act = mydata.loc["2003Q1":, "YGROWTH"]
ax.plot(ts(act), act, label="Actual growth rate")
ax.plot(ts(f3), f3, color="red", linestyle="--", label="Forecast growth rate")
ax.fill_between(ts(f3), f3, act, color="steelblue", alpha=0.4, label="Forecast error")
ax.axhline(0, linestyle="--", color="black", linewidth=1)
ax.legend(frameon=False)
plt.show()

# %%
PARITY_NOTES = {
    "sec25_4_ar1": "classical standard errors, as the book prints (its `vcov_type='HC1'` is ignored)",
    "sec25_13_rmsfe": "`poos_book` repeats the book's misaligned unemployment lags; `poos_correct` fixes them",
}
