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
# # Chapter 18 — Advanced time series topics
#
# Heiss and Brunner, *Using Python for Introductory Econometrics* (2nd ed.),
# Chapter 18, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch18.do`](stata/ch18.do).
#
# Unit-root tests are `sp.unitroot` (Stata `dfuller`, `dfgls`, `pperron`,
# `kpss`); forecasts with prediction intervals are
# `model.predict(newdata=..., what="prediction")`.
#
# Original code for this chapter: [`18/`](original/18/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hp_data import data, save_draws
from hpfit import Fit, scalars

# %% [markdown]
# ## 18.1 Infinite distributed lag models
#
# ### `Example-18-1.py` — housing investment and residential price inflation
#
# `log(invpc)` is detrended (the residual of its regression on a linear
# trend, as the book's `detrend`), then a geometric (Koyck) and a rational
# distributed lag model, and their long-run propensities.
#
# Stata: `regress linvpc t`, `predict linvpc_det, residuals`, `tsset t`,
# `regress linvpc_det gprice L.linvpc_det`, `regress linvpc_det gprice L.linvpc_det L.gprice`,
# `nlcom` for the long-run propensities.

# %%
hseinv = data("hseinv")
hseinv["linvpc_det"] = sp.regress("linvpc ~ t", data=hseinv).residuals(as_series=True)
hseinv["gprice_lag1"] = hseinv["gprice"].shift(1)
hseinv["linvpc_det_lag1"] = hseinv["linvpc_det"].shift(1)
ex18_1_koyck = sp.regress("linvpc_det ~ gprice + linvpc_det_lag1", data=hseinv)
ex18_1_rational = sp.regress("linvpc_det ~ gprice + linvpc_det_lag1 + gprice_lag1", data=hseinv)
print(sp.regtable(ex18_1_koyck, ex18_1_rational, model_labels=["Koyck", "rational"]))
bk, br = ex18_1_koyck.params, ex18_1_rational.params
lrp_koyck = bk["gprice"] / (1 - bk["linvpc_det_lag1"])
lrp_rational = (br["gprice"] + br["gprice_lag1"]) / (1 - br["linvpc_det_lag1"])
ex18_1_lrp = scalars(koyck=lrp_koyck, rational=lrp_rational)
print(ex18_1_lrp.params)

# %% [markdown]
# ## 18.2 Testing for unit roots
#
# ### `Example-18-4.py` — unit root in log U.S. real GDP
#
# The augmented Dickey–Fuller test with a constant, a linear trend and one
# lagged difference. The book prints `adfuller`'s regression; here it is
# fitted with `sp.regress` (the t statistic of the lagged level is the ADF
# statistic), and `sp.unitroot` gives the statistic and its MacKinnon
# p-value. From StatsPAI 1.48.0 on `sp.unitroot` also returns the ADF
# regression itself (`.regression`, Stata `dfuller, regress`).
#
# Stata: `tsset year`, `generate trend = _n`, `regress D.lgdp L.lgdp LD.lgdp trend`,
# `dfuller lgdp, trend lags(1)`.

# %%
inven = data("inven")
inven["lgdp"] = np.log(inven["gdp"])
inven["dlgdp"] = inven["lgdp"].diff()
inven["lgdp_lag1"] = inven["lgdp"].shift(1)
inven["dlgdp_lag1"] = inven["dlgdp"].shift(1)
inven["trend"] = np.arange(1, len(inven) + 1)
ex18_4 = sp.regress("dlgdp ~ lgdp_lag1 + dlgdp_lag1 + trend", data=inven)
print(ex18_4.summary())
adf = sp.unitroot(inven, "lgdp", test="adf", trend="ct", lags=1)
print(adf.summary())
ex18_4_adf = scalars(statistic=adf.statistic)
ex18_4_adf_pval = adf.pvalue
print(f"ADF = {adf.statistic:.4f} (regression t: {ex18_4.tvalues['lgdp_lag1']:.4f}), "
      f"p = {ex18_4_adf_pval:.4f}")
# the regression table of sp.unitroot (rows L.y, LD.y, trend, const), in Stata's names;
# its trend counts from 0, as dfuller's `_trend`, so the constant differs from ex18_4's
reg = adf.regression
names = ["L.lgdp", "LD.lgdp", "_trend", "_cons"]
ex18_4_adf_reg = Fit(pd.Series(reg["coef"].to_numpy(), index=names),
                     pd.Series(reg["se"].to_numpy(), index=names), int(adf.n_obs))
reg

# %% [markdown]
# ## 18.3 Spurious regression
#
# ### `Simulate-Spurious-Regression-1.py` — two independent random walks
#
# Fifty steps of two independent random walks; regressing one on the other
# gives a "significant" slope.

# %%
np.random.seed(123456)
pvals = np.empty(10000)
draws = np.empty((10000, 2, 51))
for i in range(10000):
    e = stats.norm.rvs(0, 1, size=51)
    e[0] = 0
    a = stats.norm.rvs(0, 1, size=51)
    a[0] = 0
    draws[i, 0], draws[i, 1] = e, a
save_draws("ch18_spurious", draws)
y_all = np.cumsum(draws[:, 0], axis=1)
x_all = np.cumsum(draws[:, 1], axis=1)

sim_data = pd.DataFrame({"y": y_all[0], "x": x_all[0]})
sec18_3_spurious1 = sp.regress("y ~ x", data=sim_data)
print(sec18_3_spurious1.summary())
plt.plot(x_all[0], color="black", linestyle="-", label="x")
plt.plot(y_all[0], color="black", linestyle="--", label="y")
plt.ylabel("x,y")
plt.legend()
plt.show()

# %% [markdown]
# ### `Simulate-Spurious-Regression-2.py` — how often is the slope "significant"?
#
# The same regression in 10,000 replications (the draws above continue the
# first one, as in the book): the share of p-values ≤ 0.05 is far above 5%.
# The p-values come from the closed-form simple regression, vectorized over
# the replications; the first one is the `sp.regress` p-value above.
#
# Stata: the saved draws, the same closed-form regression in Mata.

# %%
xd = x_all - x_all.mean(axis=1, keepdims=True)
b1 = (xd * y_all).sum(axis=1) / (xd ** 2).sum(axis=1)
b0 = y_all.mean(axis=1) - b1 * x_all.mean(axis=1)
u = y_all - b0[:, None] - b1[:, None] * x_all
se_b1 = np.sqrt((u ** 2).sum(axis=1) / (51 - 2) / (xd ** 2).sum(axis=1))
pvals = 2 * stats.t.sf(np.abs(b1 / se_b1), 51 - 2)
assert np.isclose(pvals[0], sec18_3_spurious1.pvalues["x"])
count_pval_smaller = np.count_nonzero(pvals <= 0.05)
count_pval_greater = np.count_nonzero(pvals > 0.05)
sec18_3_spurious2 = scalars(smaller=count_pval_smaller, greater=count_pval_greater)
print(sec18_3_spurious2.params)

# %% [markdown]
# ## 18.5 Forecasting
#
# ### `Example-18-8.py` — forecasting the U.S. unemployment rate
#
# Two models estimated up to 1996, with forecasts and 95% prediction
# intervals for 1997–2003, and the root mean squared and mean absolute
# forecast errors.
#
# Stata: `regress unem unem_1 if year <= 1996`, `predict ..., stdf` for the later years.

# %%
phillips = data("phillips")
phillips.index = pd.date_range(start="1948", periods=len(phillips), freq="YE").year
yt96 = phillips["year"] <= 1996
yf97 = phillips["year"] > 1996
ex18_8_m1 = sp.regress("unem ~ unem_1", data=phillips[yt96])
ex18_8_m2 = sp.regress("unem ~ unem_1 + inf_1", data=phillips[yt96])
print(sp.regtable(ex18_8_m1, ex18_8_m2))


def forecast(model, newdata):
    """Forecasts with 95% prediction intervals (terms yhat1, se1, lo1, hi1, ...)."""
    p = model.predict(newdata=newdata, what="prediction", alpha=0.05)
    out = {}
    for i, row in enumerate(p.itertuples(index=False), start=1):
        out.update({f"yhat{i}": row.yhat, f"se{i}": row.se, f"lo{i}": row.lower, f"hi{i}": row.upper})
    return p, scalars(**out)


pred_1, ex18_8_pred1 = forecast(ex18_8_m1, phillips[yf97])
pred_2, ex18_8_pred2 = forecast(ex18_8_m2, phillips[yf97])
pred_1.index = pred_2.index = phillips.index[yf97]
print(pred_1[["yhat", "lower", "upper"]], pred_2[["yhat", "lower", "upper"]], sep="\n")

e1 = phillips.loc[yf97, "unem"] - pred_1["yhat"]
e2 = phillips.loc[yf97, "unem"] - pred_2["yhat"]
ex18_8_accuracy = scalars(rmse1=np.sqrt(np.mean(e1 ** 2)), rmse2=np.sqrt(np.mean(e2 ** 2)),
                          mae1=np.mean(abs(e1)), mae2=np.mean(abs(e2)))
print(ex18_8_accuracy.params)

plt.plot(phillips.loc[yf97, "unem"], color="black", label="unem")
plt.plot(pred_1["yhat"], color="black", linestyle="--", label="forecast without inflation")
plt.plot(pred_2["yhat"], color="black", linestyle="-.", label="forecast with inflation")
plt.ylabel("unemployment")
plt.xlabel("time")
plt.legend()
plt.show()
