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
# # Chapter 4 — Prediction, Goodness-of-Fit, and Modeling Issues
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 4,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch04.do`](stata/ch04.do) runs Adkins and Hill's
# `chap04.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`chap04.do`](original/chap04.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from poe_data import read_data
from poefit import Fit, lc, mg, nl, summ


def corr(a, b) -> float:
    """Stata's ``correlate a b``: r(rho)."""
    d = pd.DataFrame({"a": np.asarray(a, float), "b": np.asarray(b, float)})
    return float(sp.pwcorr(d, ["a", "b"], output="dataframe", stars=False, decimals=17).loc["a", "b"])


def jarque_bera(e) -> float:
    """Jarque-Bera statistic from Stata's ``summarize, detail`` moments."""
    e = np.asarray(e, float)
    return len(e) / 6 * (stats.skew(e) ** 2 + (stats.kurtosis(e, fisher=False) - 3) ** 2 / 4)


food = read_data("food")

# %% [markdown]
# ## Examples 4.1–4.2 — A prediction interval; R² as a squared correlation
#
# ```stata
# quietly regress food_exp income
# margins, at(income = 20)
# margins, at(income = 20) predict(stdf) nose force
# correlate food_exp yhat
# ```
# `predict(what="prediction")` adds the error variance to the variance of the
# fitted value: Stata's standard error of the forecast, `stdf`.

# %%
m = sp.regress("food_exp ~ income", data=food)
ex4_1_pred = mg(sp.margins_at(m, food, at={"income": [20]}))
pi = m.predict(pd.DataFrame({"income": [20.0]}), what="prediction")
ex4_1_sef = float(pi["se"].iloc[0])
print(pi)
ex4_2_corr = corr(food.food_exp, m.predict())
ex4_2_r2 = m.r2
print(f"corr(y, yhat)^2 = {ex4_2_corr ** 2:.6f} = R^2 = {ex4_2_r2:.6f}")

# %% [markdown]
# ## Example 4.3 — Measuring income in dollars rescales the slope

# %%
food["inc_dollar"] = food.income * 100
ex4_3_m1 = m
ex4_3_m2 = sp.regress("food_exp ~ inc_dollar", data=food)
print(sp.regtable(ex4_3_m1, ex4_3_m2))

# %% [markdown]
# ## Example 4.4 — The linear-log food expenditure model
#
# ```stata
# reg food_exp lincome
# lincom lincome/xbar          // slope at the mean income, then at 10, 20, 30
# ```

# %%
food["lincome"] = np.log(food.income)
ex4_4 = sp.regress("food_exp ~ lincome", data=food)
print(ex4_4.summary())
xbar = float(food.income.mean())
ex4_4_me_xbar = lc(sp.lincom(ex4_4, f"lincome/{xbar!r}"))
for x in (10, 20, 30):
    globals()[f"ex4_4_me_{x}"] = lc(sp.lincom(ex4_4, f"lincome/{x}"))

# %% [markdown]
# ## Example 4.6 — Are the errors normal? The Jarque–Bera test
#
# ```stata
# quietly reg food_exp income
# predict ehat, resid
# summarize ehat, detail      // JB from the skewness and kurtosis
# sktest ehat
# ```

# %%
ehat = np.asarray(m.residuals())
ex4_6_jb = jarque_bera(ehat)
ex4_6_p = stats.chi2.sf(ex4_6_jb, 2)
ex4_6_sk_chi2 = float(sp.sktest(pd.DataFrame({"ehat": ehat}), "ehat")["chi2"].iloc[0])
print(f"Jarque-Bera = {ex4_6_jb:.4f} (p = {ex4_6_p:.4f}); sktest chi2 = {ex4_6_sk_chi2:.4f}")

# %% [markdown]
# ## Example 4.7 — Leverage, studentized residuals, DFBETAS, DFFITS
#
# ```stata
# predict h, leverage
# predict ehatstu, rstudent
# predict ehatstd, rstandard
# predict dfbeta2, dfbeta(income)
# predict dfits, dfits
# predict cooksd, cooksd
# ```
# Compared through their summary statistics (mean, sd, quartiles, range).

# %%
im = sp.influence_measures(m)
infl = pd.DataFrame({"h": im.leverage, "ehatstu": im.rstudent, "ehatstd": im.rstandard,
                     "dfbeta2": im.dfbeta_income, "dfits": im.dfits, "cooksd": im.cooksd})
ex4_7 = summ(infl, list(infl))
print(infl.describe().round(4))
print("observations with leverage above 2k/N:", list(np.flatnonzero(infl.h > 2 * 2 / len(food)) + 1))

# %% [markdown]
# ## Examples 4.8–4.9 — Wheat yield in Greenough: linear, cubic and log-linear trends
#
# ```stata
# reg yield time
# reg yield c.time0#c.time0#c.time0          // time0 = time/100
# margins, dydx(*) at(time0=(0.15 0.30 0.45))
# reg lyield time
# lincom 100*time
# ```

# %%
wheat = read_data("wa_wheat")
wheat["yield_"] = wheat.greenough
wheat["time0"] = wheat.time / 100
ex4_8_lin = sp.regress("yield_ ~ time", data=wheat)
ex4_8_cubic = sp.regress("yield_ ~ I(time0**3)", data=wheat)
ex4_8_slope = mg(pd.concat([sp.margins(ex4_8_cubic, wheat, variables=["time0"], at={"time0": t})
                            for t in (0.15, 0.30, 0.45)]))
wheat["lyield"] = np.log(wheat.yield_)
ex4_9 = sp.regress("lyield ~ time", data=wheat)
ex4_9_growth = lc(sp.lincom(ex4_9, "100*time"))
print(f"estimated growth rate of yield: {ex4_9_growth.params['est']:.3f}% a year")

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.plot(wheat.time, wheat.yield_, "o", ms=4)
ax.plot(wheat.time, ex4_8_lin.predict(), label="linear")
ax.plot(wheat.time, ex4_8_cubic.predict(), label="cubic")
ax.set(xlabel="time", ylabel="yield", title="Wheat yield in Greenough")
ax.legend()
plt.show()

# %% [markdown]
# ## Examples 4.10–4.11 — A log-linear wage equation and predicting the wage
#
# The natural predictor is exp(xb); the corrected one multiplies by
# exp(sigma²/2), the mean of a log-normal error:
# ```stata
# reg lwage educ
# margins, at(educ=12) expression(exp(xb()))
# margins, at(educ=12) expression(exp(xb())*exp(sig2/2))
# ```

# %%
cps = read_data("cps5_small")
cps["lwage"] = np.log(cps.wage)
ex4_10 = sp.regress("lwage ~ educ", data=cps)
print(ex4_10.summary())
ex4_10_jb = jarque_bera(ex4_10.residuals())
sig2 = float((np.asarray(ex4_10.residuals()) ** 2).sum() / (ex4_10.nobs - 2))
ex4_11_natural = mg(sp.margins_at(ex4_10, data=cps, expression="exp(xb())", at={"educ": 12}))
ex4_11_corrected = mg(sp.margins_at(ex4_10, data=cps, expression=f"exp(xb())*exp({sig2!r}/2)",
                                    at={"educ": 12}))
ex4_11_corr = corr(cps.wage, np.exp(ex4_10.predict()))
p12 = ex4_10.predict(pd.DataFrame({"educ": [12.0]}), what="prediction")
tc = stats.t.ppf(0.975, ex4_10.nobs - 2)
ex4_11_lb = float(np.exp(p12.yhat.iloc[0] - tc * p12.se.iloc[0]))
ex4_11_ub = float(np.exp(p12.yhat.iloc[0] + tc * p12.se.iloc[0]))
print(f"wage at 12 years of schooling: natural {ex4_11_natural.params.iloc[0]:.4f}, "
      f"corrected {ex4_11_corrected.params.iloc[0]:.4f}; 95% interval [{ex4_11_lb:.2f}, {ex4_11_ub:.2f}]")

# %% [markdown]
# ## Example 4.12 — A log-log poultry demand model

# %%
broiler = read_data("newbroiler")
broiler["lq"], broiler["lp"] = np.log(broiler.q), np.log(broiler.p)
ex4_12 = sp.regress("lq ~ lp", data=broiler)
s2 = float((np.asarray(ex4_12.residuals()) ** 2).sum() / (ex4_12.nobs - 2))
ex4_12_corr = corr(broiler.q, np.exp(ex4_12.predict()) * np.exp(s2 / 2))
print(ex4_12.summary())
