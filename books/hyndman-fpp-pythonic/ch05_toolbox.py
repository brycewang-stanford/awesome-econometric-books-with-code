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
# # Chapter 5 — The forecaster's toolbox
#
# *Forecasting: Principles and Practice, the Pythonic Way*, Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Book (statsforecast / utilsforecast / statsmodels) | Stata | StatsPAI |
# |---|---|---|
# | `SklearnModel(LinearRegression())` + trend | `regress y t`, `predict, stdf` | `sp.regress(...).predict(what="prediction")` |
# | `HistoricAverage`, `Naive`, `SeasonalNaive(m)`, `RandomWalkWithDrift` | `pbench` (Mata, FPP Table 5.2) | `sp.simple_forecast(y, method=...)` |
# | `acorr_ljungbox(e, boxpierce=True)` | `corrgram` (Q) and `n·Σr²` | `sp.ljungbox(e, lags, method=...)` |
# | log + drift, bias adjustment | `pbench ..., lambda(0) biasadj` | `sp.simple_forecast(y, "drift", boxcox=0, biasadj=True)` |
# | `evaluate(..., metrics=[rmse, mae, mape, mase])` | `pacc` (Mata) | `sp.forecast_accuracy(test, f, train=..., period=m)` |
# | `sf.cross_validation(h, step_size=1, test_size=249)` | Mata loop | `sp.tscv(y, "drift", horizon=h, initial=...)` |
#
# The book's benchmark intervals use the residual standard deviation of
# FPP Table 5.2 (divisor T − K − M). `pbench.ado` codes those formulas
# directly, so each StatsPAI forecast table is checked against them.
#
# **Left out.** The bootstrapped intervals (random paths), the CRPS (the
# book approximates it with 999 quantile levels), and the forecasts from the
# STL decomposition (Section 5.7), which are shown run-only because Stata has
# no STL.
#
# Original code for this chapter: [`05-toolbox.py`](original/05-toolbox.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import fp_data
from fpfit import bench_fit, join, scalars, vector

# %% [markdown]
# ## 5.1 A tidy forecasting workflow — GDP per capita of Sweden
#
# A linear trend, three years ahead, with OLS prediction intervals.
# Stata: `regress y t`, `predict, stdf`.

# %%
gdp = fp_data.read("global_economy", parse_dates=["ds"])[["unique_id", "ds", "GDP", "Population"]]
gdp = gdp.assign(GDP=gdp["GDP"].interpolate(), Population=gdp["Population"].interpolate())
gdp["y"] = gdp["GDP"] / gdp["Population"]
sweden = gdp.loc[gdp["unique_id"] == "Sweden", ["ds", "y"]].reset_index(drop=True)
sweden["trend"] = np.arange(1, len(sweden) + 1.0)
fp_data.save("ch05_sweden", sweden)

trend_fit = sp.regress("y ~ trend", data=sweden)
future = pd.DataFrame({"trend": len(sweden) + np.arange(1, 4.0)})
pi80 = trend_fit.predict(newdata=future, what="prediction", alpha=0.2)
pi95 = trend_fit.predict(newdata=future, what="prediction", alpha=0.05)
sec5_1_sweden = join(
    vector("f", pi80["yhat"]), vector("se", pi80["se"]),
    vector("l80_", pi80["lower"]), vector("u80_", pi80["upper"]),
    vector("l95_", pi95["lower"]), vector("u95_", pi95["upper"]),
)
pi95

# %% [markdown]
# ## 5.2 Some simple forecasting methods
#
# Clay brick production, 1970 Q1 – 2004 Q4. The book only sets the four
# methods up; they are forecast 8 quarters ahead here.

# %%
production = fp_data.read("aus_production_formatted", parse_dates=["ds"])
bricks = production.loc[(production["unique_id"] == "Bricks")
                        & production["ds"].between("1970", "2004-12")].dropna()
fp_data.save("ch05_bricks", bricks[["ds", "y"]])
yb = bricks["y"].to_numpy()
bricks_fc = {m: sp.simple_forecast(yb, method=m, period=4).forecast(8, dist="normal")
             for m in ["mean", "naive", "snaive", "drift"]}
sec5_2_bricks_mean = bench_fit(bricks_fc["mean"])
sec5_2_bricks_naive = bench_fit(bricks_fc["naive"])
sec5_2_bricks_snaive = bench_fit(bricks_fc["snaive"])
sec5_2_bricks_drift = bench_fit(bricks_fc["drift"])
pd.DataFrame({m: f["forecast"].to_numpy() for m, f in bricks_fc.items()}).round(1)

# %% [markdown]
# ### Example: Australian quarterly beer production
#
# Train on 1992 – 2006, forecast the 14 quarters from 2007.

# %%
beers = production.loc[(production["unique_id"] == "Beer") & (production["ds"] >= "1992")]
beers = beers[["ds", "y"]].reset_index(drop=True)
fp_data.save("ch05_beer", beers.assign(train=(beers["ds"] < "2007").astype(int),
                                       train08=(beers["ds"].dt.year <= 2007).astype(int)))
beer_train = beers.loc[beers["ds"] < "2007", "y"].to_numpy()
beer_fc = {m: sp.simple_forecast(beer_train, method=m, period=4).forecast(14, dist="normal")
           for m in ["mean", "naive", "snaive"]}
sec5_2_beer_mean = bench_fit(beer_fc["mean"])
sec5_2_beer_naive = bench_fit(beer_fc["naive"])
sec5_2_beer_snaive = bench_fit(beer_fc["snaive"])

fig, ax = plt.subplots(figsize=(8, 3.5))
ax.plot(beers["ds"], beers["y"], color="black", lw=1)
for m, f in beer_fc.items():
    ax.plot(beers["ds"].iloc[len(beer_train):].to_numpy(), f["forecast"].to_numpy(), label=m)
ax.set(title="Forecasts for quarterly beer production", ylabel="Megalitres")
ax.legend()
plt.show()

# %% [markdown]
# ### Example: Google's daily closing stock price
#
# Trading days of 2015 for training, the 19 trading days of January 2016
# for testing.

# %%
gafa = fp_data.read("gafa_stock", parse_dates=["ds"])
goog = gafa.loc[(gafa["unique_id"] == "GOOG_Close") & gafa["ds"].between("2015", "2016-01-31")]
goog = goog[["ds", "y"]].reset_index(drop=True)
goog["train"] = (goog["ds"].dt.year == 2015).astype(int)
fp_data.save("ch05_goog", goog)
g_train = goog.loc[goog["train"] == 1, "y"].to_numpy()
g_test = goog.loc[goog["train"] == 0, "y"].to_numpy()
goog_fc = {m: sp.simple_forecast(g_train, method=m).forecast(len(g_test), dist="normal")
           for m in ["drift", "mean", "naive"]}
sec5_2_goog_drift = bench_fit(goog_fc["drift"])
sec5_2_goog_mean = bench_fit(goog_fc["mean"])
sec5_2_goog_naive = bench_fit(goog_fc["naive"])
len(g_train), len(g_test)

# %% [markdown]
# ## 5.4 Residual diagnostics — portmanteau tests
#
# The naïve residuals of the 2015 Google prices are the first differences.
# `acorr_ljungbox` reports lags 1–10; Stata's `corrgram` gives the Ljung–Box
# Q, and the Box–Pierce statistic is `n·Σ r²`. The drift residuals are the
# differences less their mean, so their autocorrelations, and both tests,
# are the same.

# %%
e_naive = np.diff(g_train)
lb = sp.ljungbox(e_naive, lags=list(range(1, 11)))
bp = sp.ljungbox(e_naive, lags=list(range(1, 11)), method="box-pierce")
sec5_4_goog_lb = vector("q", lb["statistic"])
sec5_4_goog_bp = vector("q", bp["statistic"])
pd.DataFrame({"lb_stat": lb["statistic"], "lb_pvalue": lb["p_value"],
              "bp_stat": bp["statistic"], "bp_pvalue": bp["p_value"]})

# %% [markdown]
# ## 5.5 Distributional forecasts — naïve intervals for Google

# %%
naive10 = sp.simple_forecast(g_train, method="naive").forecast(10)
sec5_5_goog_naive = bench_fit(naive10)
naive10

# %% [markdown]
# ## 5.6 Forecasting using transformations — egg prices
#
# Drift on log prices, 50 years ahead; the back-transformed median and the
# bias-adjusted mean `exp(f)(1 + σ²_h/2)`.

# %%
eggs = fp_data.read("eggs", parse_dates=["ds"])[["ds", "y"]]
fp_data.save("ch05_eggs", eggs)
ye = eggs["y"].to_numpy()
eggs_median = sp.simple_forecast(ye, method="drift", boxcox=0).forecast(50)
eggs_mean = sp.simple_forecast(ye, method="drift", boxcox=0, biasadj=True).forecast(50)
sec5_6_eggs_median = bench_fit(eggs_median)
sec5_6_eggs_mean = vector("f", eggs_mean["forecast"])
pd.DataFrame({"median": eggs_median["forecast"], "mean": eggs_mean["forecast"]}).head()

# %% [markdown]
# ## 5.7 Forecasting with decomposition — US retail employment (run only)
#
# A robust STL, the seasonally adjusted series forecast with the naïve
# method and the seasonal component with the seasonal naïve method. Stata
# has no STL, so this is not checked.

# %%
emp = fp_data.read("us_employment", parse_dates=["ds"])
retail = emp.loc[(emp["unique_id"] == "Retail Trade") & (emp["ds"] >= "1990"), ["ds", "y"]]
stl = sp.stl(retail["y"].to_numpy(), period=12, robust=True)
seasonal = np.asarray(stl.seasonal)
adj = retail["y"].to_numpy() - seasonal
combined = (sp.simple_forecast(adj, method="naive").forecast(24)["forecast"].to_numpy()
            + sp.simple_forecast(seasonal, method="snaive", period=12).forecast(24)["forecast"].to_numpy())
combined[:6].round(1)

# %% [markdown]
# ## 5.8 Evaluating point forecast accuracy
#
# Beer: train to the end of 2007, ten quarters of test data, MASE with a
# seasonal scale (m = 4). Google: the 19 January days, m = 1. The book's
# `mape` is a fraction; StatsPAI and Stata report percentages.

# %%
def accuracy_fit(train, test, method, period, mase_period):
    f = sp.simple_forecast(train, method=method, period=period).forecast(len(test))["forecast"]
    a = sp.forecast_accuracy(test, f.to_numpy(), train=train, period=mase_period).iloc[0]
    return scalars(rmse=a["RMSE"], mae=a["MAE"], mape=a["MAPE"], mase=a["MASE"])


b_train = beers.loc[beers["ds"].dt.year <= 2007, "y"].to_numpy()
b_test = beers.loc[beers["ds"].dt.year > 2007, "y"].to_numpy()[:10]
sec5_8_beer_drift = accuracy_fit(b_train, b_test, "drift", 4, 4)
sec5_8_beer_mean = accuracy_fit(b_train, b_test, "mean", 4, 4)
sec5_8_beer_naive = accuracy_fit(b_train, b_test, "naive", 4, 4)
sec5_8_beer_snaive = accuracy_fit(b_train, b_test, "snaive", 4, 4)
sec5_8_goog_drift = accuracy_fit(g_train, g_test, "drift", 1, 1)
sec5_8_goog_mean = accuracy_fit(g_train, g_test, "mean", 1, 1)
sec5_8_goog_naive = accuracy_fit(g_train, g_test, "naive", 1, 1)
pd.DataFrame({k: v.params for k, v in {"Drift": sec5_8_beer_drift, "Mean": sec5_8_beer_mean,
              "Naive": sec5_8_beer_naive, "Seasonal naive": sec5_8_beer_snaive}.items()}).T

# %% [markdown]
# ## 5.9 Evaluating distributional forecast accuracy
#
# The quantile scores (the book doubles the pinball loss) and the Winkler
# score of the naïve 80% interval on the first test day.

# %%
nf = goog_fc["naive"].iloc[0]
y1 = g_test[0]


def pinball(q, bound, y):
    return 2 * ((1 - q) * (bound - y) if y < bound else q * (y - bound))


alpha = 0.2
lo, hi = nf["lower_80"], nf["upper_80"]
winkler = hi - lo + (2 / alpha) * max(lo - y1, 0) + (2 / alpha) * max(y1 - hi, 0)
sec5_9_goog_scores = scalars(qs10=pinball(0.1, lo, y1), qs90=pinball(0.9, hi, y1), winkler=winkler)
sec5_9_goog_scores.params

# %% [markdown]
# ## 5.10 Time series cross-validation
#
# Drift forecasts on 2015 from every origin with at least 3 observations.
# `sf.cross_validation(h=H, test_size=249)` keeps the origins whose H
# steps are all observed and `evaluate` pools the H steps into one RMSE.

# %%
cv = sp.tscv(g_train, forecaster="drift", horizon=8, initial=len(g_train) - 249, step=1)
errors = cv.errors.to_numpy()
origins = cv.errors.index.to_numpy()
rmse_h = [np.sqrt(np.mean(errors[origins <= len(g_train) - 1 - H, :H] ** 2)) for H in range(1, 9)]
sec5_10_goog_cv = vector("h", rmse_h)

fig, ax = plt.subplots()
ax.scatter(range(1, 9), rmse_h)
ax.set(title="RMSE as a function of forecast horizon", xlabel="h", ylabel="RMSE")
plt.show()
