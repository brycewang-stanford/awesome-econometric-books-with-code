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
# # Chapter 7 — Time series regression models
#
# *Forecasting: Principles and Practice, the Pythonic Way*, Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | Book (mlforecast / sklearn / statsmodels) | Stata | StatsPAI |
# |---|---|---|
# | `MLForecast(models=LinearRegression())` | `regress` | `sp.regress` |
# | `utilsforecast` `trend`, `fourier(k=K)` | `gen trend`, `sin(2πkt/m)` | `sp.fourier_terms(n, m, K)` |
# | `acorr_ljungbox(e, lags=[10])` | `wntestq e, lags(10)` | `sp.ljungbox(e, 10)` |
# | `adj_r2_score`, `cv_score`, `aic_score`, … | `e(r2_a)`, `predict, hat`, formulas | `r.r2_adj`, the same formulas |
# | `add_prediction_intervals` (OLS intervals) | `predict, stdf` | `r.predict(what="prediction")` |
#
# The book's beer and marathon forecasts carry conformal intervals
# (`PredictionIntervals(n_windows=...)`), which are random-split and not
# compared; the point forecasts are compared with the usual OLS
# prediction intervals.
#
# Original code for this chapter:
# [`07-regression.py`](original/07-regression.py)
# ([sources and licence](original/README.md)).

# %%
import itertools

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import fp_data
from fpfit import interval_fit, join, ols_fit, scalars, vector

# %% [markdown]
# ## 7.1 The linear model — US consumption expenditure

# %%
us_change = fp_data.read("US_change", parse_dates=["ds"]).rename(columns={"y": "Consumption"})
fp_data.save("ch07_us_change", us_change.drop(columns="unique_id"))
fit_income = sp.regress("Consumption ~ Income", data=us_change)
sec7_1_cons_income = ols_fit(fit_income)
predictors = ["Income", "Production", "Savings", "Unemployment"]
fit_full = sp.regress("Consumption ~ " + " + ".join(predictors), data=us_change)
sec7_1_cons_full = ols_fit(fit_full)
fit_full.summary()

# %% [markdown]
# ## 7.3 Evaluating the regression model
#
# Ljung–Box test of the residuals at lag 10.

# %%
lb = sp.ljungbox(np.asarray(fit_full.residuals()), lags=10)
sec7_3_lb10 = scalars(q=lb["statistic"].iloc[0])
lb

# %% [markdown]
# ### Spurious regression — air passengers on rice production in Guinea

# %%
air = fp_data.read("aus_airpassengers", index_col=0)
rice = fp_data.read("guinea_rice", index_col=0)
spurious = air.merge(rice, on="Year")
fp_data.save("ch07_spurious", spurious)
sec7_3_spurious = ols_fit(sp.regress("Passengers ~ Production", data=spurious))
sec7_3_spurious.params

# %% [markdown]
# ## 7.4 Some useful predictors — beer production since 1992
#
# A linear trend with quarterly dummies (first quarter dropped), then a
# trend with Fourier terms (K = 2, without `sin2_4`, which is zero).

# %%
production = fp_data.read("aus_production_formatted", parse_dates=["ds"])
beer = production.loc[(production["unique_id"] == "Beer") & (production["ds"] >= "1992"), ["ds", "y"]]
beer = beer.reset_index(drop=True)
beer["trend"] = np.arange(1, len(beer) + 1.0)
dummies = sp.seasonal_dummies(len(beer), 4).set_axis(["Quarter_2", "Quarter_3", "Quarter_4"], axis=1)
fourier = sp.fourier_terms(len(beer), 4, 2)  # sp.fourier_terms leaves out sin2_4 itself
beer = pd.concat([beer, dummies, fourier], axis=1)
fp_data.save("ch07_beer", beer)
sec7_4_beer_dummies = ols_fit(sp.regress("y ~ trend + Quarter_2 + Quarter_3 + Quarter_4", data=beer))
sec7_4_beer_fourier = ols_fit(sp.regress("y ~ trend + sin1_4 + cos1_4 + cos2_4", data=beer))
pd.DataFrame({"dummies": sec7_4_beer_dummies.params, "se": sec7_4_beer_dummies.std_errors})

# %% [markdown]
# ## 7.5 Selecting predictors
#
# The book's criteria for the four-predictor model, and the same criteria
# over all 16 subsets of the predictors (the table of FPP Section 7.5):
# CV is the leave-one-out mean of `(e/(1-h))²`; AIC, AICc and BIC follow
# the book's formulas with `k + 2` parameters.

# %%
def criteria(cols):
    formula = "Consumption ~ " + (" + ".join(cols) if cols else "1")
    r = sp.regress(formula, data=us_change)
    e = np.asarray(r.residuals())
    T, k = len(e), len(cols)
    X = np.column_stack([np.ones(T)] + [us_change[c].to_numpy() for c in cols])
    h = np.einsum("ij,ji->i", X, np.linalg.pinv(X.T @ X) @ X.T)
    sse = np.sum(e ** 2)
    aic = T * np.log(sse / T) + 2 * (k + 2)
    adj = r.r2_adj if cols else 0.0
    return dict(adjr2=adj, cv=np.mean((e / (1 - h)) ** 2), aic=aic,
                aicc=aic + 2 * (k + 2) * (k + 3) / (T - k - 3),
                bic=T * np.log(sse / T) + (k + 2) * np.log(T))


sec7_5_criteria_full = scalars(**criteria(predictors))
subsets = {}
for mask in range(16):
    cols = [p for b, p in enumerate(predictors) if mask >> b & 1]
    subsets[mask] = criteria(cols)
sec7_5_subsets = join(*[scalars(**{f"m{mask}_{k}": v for k, v in c.items()}) for mask, c in subsets.items()])
table = pd.DataFrame(subsets).T
table.index = [" + ".join(p[:4] for b, p in enumerate(predictors) if m >> b & 1) or "(mean)" for m in table.index]
table.sort_values("aicc").round(3)

# %% [markdown]
# ## 7.6 Forecasting with regression
#
# Beer: trend + Fourier K = 1, eight quarters ahead.

# %%
fb = beer[["y", "trend", "sin1_4", "cos1_4"]]
beer_fit = sp.regress("y ~ trend + sin1_4 + cos1_4", data=fb)
n = len(beer)
future = pd.concat([pd.DataFrame({"trend": n + np.arange(1, 9.0)}),
                    sp.fourier_terms(8, 4, 1, start=n + 1)], axis=1)
sec7_6_beer_fc = interval_fit(beer_fit.predict(newdata=future, what="prediction", alpha=0.2),
                              beer_fit.predict(newdata=future, what="prediction", alpha=0.05))
sec7_6_beer_fc.params.head(8)

# %% [markdown]
# ### Scenario based forecasting
#
# Consumption on Income, Savings and Unemployment; four quarters of an
# increase (Income 1, Savings 0.5) and a decrease (−1, −0.5) scenario.
# Then consumption on income alone, with the average and an extreme
# (12%) income growth.

# %%
def scenario(formula, values):
    r = sp.regress(formula, data=us_change)
    fut = pd.DataFrame({k: [v] * 4 for k, v in values.items()})
    return interval_fit(r.predict(newdata=fut, what="prediction", alpha=0.2),
                        r.predict(newdata=fut, what="prediction", alpha=0.05))


three = "Consumption ~ Income + Savings + Unemployment"
sec7_6_increase = scenario(three, dict(Income=1, Savings=0.5, Unemployment=0))
sec7_6_decrease = scenario(three, dict(Income=-1, Savings=-0.5, Unemployment=0))
sec7_6_average = scenario("Consumption ~ Income", dict(Income=us_change["Income"].mean()))
sec7_6_extreme = scenario("Consumption ~ Income", dict(Income=12))
pd.DataFrame({"increase": sec7_6_increase.params.iloc[:1], "decrease": sec7_6_decrease.params.iloc[:1]})

# %% [markdown]
# ## 7.7 Nonlinear regression — Boston marathon winning times
#
# Men's open division from 1924, minutes. A linear trend, an exponential
# trend (log model) and a piecewise linear trend with knots at 1950 and
# 1980, each forecast four years ahead (the log forecasts exponentiated).

# %%
boston = fp_data.read("boston_marathon", index_col=0)
boston = boston.loc[(boston["unique_id"] == "Men's open division") & (boston["ds"] >= 1924)]
boston = boston.assign(y=boston["Time"] / 60, trend=np.arange(1, len(boston) + 1.0))[["ds", "y", "trend"]]
boston = boston.reset_index(drop=True)
k1 = boston.loc[boston["ds"] == 1950, "trend"].iloc[0]
k2 = boston.loc[boston["ds"] == 1980, "trend"].iloc[0]
boston = boston.assign(logy=np.log(boston["y"]), knot1=(boston["trend"] - k1).clip(lower=0),
                       knot2=(boston["trend"] - k2).clip(lower=0))
fp_data.save("ch07_boston", boston)
fut = pd.DataFrame({"trend": len(boston) + np.arange(1, 5.0)})
fut = fut.assign(knot1=fut["trend"] - k1, knot2=fut["trend"] - k2)
m_lin = sp.regress("y ~ trend", data=boston)
m_log = sp.regress("logy ~ trend", data=boston)
m_pw = sp.regress("y ~ trend + knot1 + knot2", data=boston)
sec7_7_boston_linear = ols_fit(m_lin)
sec7_7_boston_log = ols_fit(m_log)
sec7_7_boston_piecewise = ols_fit(m_pw)
sec7_7_boston_fc = join(vector("lin", m_lin.predict(newdata=fut)),
                        vector("exp", np.exp(m_log.predict(newdata=fut))),
                        vector("pw", m_pw.predict(newdata=fut)))

fig, ax = plt.subplots(figsize=(8, 3.5))
ax.plot(boston["ds"], boston["y"], color="black", lw=1)
for name, m in [("linear", m_lin), ("piecewise", m_pw)]:
    ax.plot(boston["ds"], m.predict(), label=name)
ax.plot(boston["ds"], np.exp(m_log.predict()), label="exponential")
ax.set(title="Boston marathon winning times", ylabel="Minutes")
ax.legend()
plt.show()
