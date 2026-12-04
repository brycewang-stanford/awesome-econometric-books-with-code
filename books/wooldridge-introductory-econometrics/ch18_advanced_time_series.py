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
# # Chapter 18 — Advanced Time Series Topics
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 18,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch18.do`](stata/ch18.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Data come from the [`wooldridge`](https://pypi.org/project/wooldridge/) package,
# the same files as Stata's `bcuse`. Lags are built with `pandas.shift`, which
# plays the role of Stata's `L.` operator after `tsset`.
#
# Original code for this chapter:
# [`upfie/Python/18/`](original/upfie/Python/18/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
import wooldridge as woo

# %% [markdown]
# ## Example 18.1 — Housing investment and residential price inflation
#
# Geometric (GDL) and rational (RDL) distributed lag models of the linearly
# detrended log of real per capita housing investment on house price
# inflation (Table 18.1).
#
# Stata:
# ```stata
# tsset year
# regress linvpc t
# predict linvpc_dt, residuals
# regress linvpc_dt gprice L.linvpc_dt              // GDL
# regress linvpc_dt gprice L.linvpc_dt L.gprice     // RDL
# ```

# %%
hseinv = woo.data("hseinv").sort_values("year").reset_index(drop=True)
hseinv["linvpc_dt"] = sp.regress("linvpc ~ t", data=hseinv).residuals()
hseinv["linvpc_dt_1"] = hseinv["linvpc_dt"].shift(1)
hseinv["gprice_1"] = hseinv["gprice"].shift(1)

ex18_1_gdl = sp.regress("linvpc_dt ~ gprice + linvpc_dt_1", data=hseinv)
ex18_1_rdl = sp.regress("linvpc_dt ~ gprice + linvpc_dt_1 + gprice_1", data=hseinv)
print(sp.regtable(ex18_1_gdl, ex18_1_rdl, model_labels=["Geometric DL", "Rational DL"]))

# %% [markdown]
# The long-run propensity is $\gamma/(1-\rho)$ for the GDL and
# $(\gamma_0 + \gamma_1)/(1-\rho)$ for the RDL:

# %%
b = ex18_1_gdl.params
ex18_1_lrp_gdl = b["gprice"] / (1 - b["linvpc_dt_1"])
b = ex18_1_rdl.params
ex18_1_lrp_rdl = (b["gprice"] + b["gprice_1"]) / (1 - b["linvpc_dt_1"])
print(f"LRP, geometric DL: {ex18_1_lrp_gdl:.3f}")
print(f"LRP, rational DL : {ex18_1_lrp_rdl:.3f}")

# %% [markdown]
# The two models give very different long-run effects: the RDL, which fits
# better, implies that a permanent rise in price inflation has almost no
# long-run effect on housing investment.
#
# ## Example 18.2 — Unit root test for three-month T-bill rates
#
# The Dickey-Fuller regression is $\Delta r3_t = \alpha + \theta\, r3_{t-1} + e_t$;
# $H_0\!: \theta = 0$ (a unit root) is tested with the DF critical values,
# not the normal ones.
#
# Stata: `regress cr3 r3_1`, then `dfuller r3`

# %%
intqrt = woo.data("intqrt")
ex18_2 = sp.regress("cr3 ~ r3_1", data=intqrt)
print(ex18_2.summary())

# %%
df_r3 = sp.unitroot(intqrt, "r3", test="adf", trend="c", lags=0)
print(df_r3.summary())
ex18_2_t = df_r3.statistic

# %% [markdown]
# $t = -2.47$ is above the 10% critical value ($-2.58$): the unit root is not
# rejected at conventional levels.
#
# ## Example 18.3 — Unit root test for annual U.S. inflation
#
# Augmented Dickey-Fuller test with one lagged change, data through 1996.
# (The `wooldridge` package has the 7th-edition `phillips` file, 1948–2003;
# Stata's `bcuse phillips` still serves the older file that ends in 1996, so
# [`stata/ch18.do`](stata/ch18.do) appends the seven later years.)
#
# Stata: `dfuller inf if year <= 1996, lags(1)`

# %%
phillips = woo.data("phillips").sort_values("year").reset_index(drop=True)
adf_inf = sp.unitroot(phillips[phillips["year"] <= 1996], "inf", trend="c", lags=1)
print(adf_inf.summary())
ex18_3_t = adf_inf.statistic
ex18_3_rho = adf_inf.rho

# %% [markdown]
# $t = -3.02$ is below the 5% critical value (about $-2.9$): with one lag,
# there is fairly strong evidence against a unit root in inflation.
#
# ## Example 18.4 — Unit root in the log of U.S. real GDP
#
# With a linear trend under the alternative, and one lagged change.
#
# Stata: `gen lgdp = ln(gdp)`, then `dfuller lgdp, trend lags(1)`

# %%
inven = woo.data("inven").sort_values("year").reset_index(drop=True)
inven["lgdp"] = np.log(inven["gdp"])
adf_gdp = sp.unitroot(inven, "lgdp", trend="ct", lags=1)
print(adf_gdp.summary())
ex18_4_t = adf_gdp.statistic

# %% [markdown]
# $t = -2.42$ is well above the 10% critical value with a trend (about $-3.2$):
# no evidence against a unit root in log GDP.
#
# ## Example 18.5 — Cointegration between fertility and personal exemption
#
# Engle-Granger test: regress `gfr` on `pe` and a linear trend, then run the
# augmented DF regression (one lag, no deterministic terms) on the residuals.
#
# Stata (or the user-written `egranger gfr pe, trend lags(1)`):
# ```stata
# tsset year
# regress gfr pe t
# predict u, residuals
# regress D.u L.u LD.u, noconstant
# ```

# %%
fertil3 = woo.data("fertil3").sort_values("year").reset_index(drop=True)
eg = sp.engle_granger(fertil3, variables=["gfr", "pe"], lags=1, trend="ct")
print(eg.summary())
ex18_5_t = float(np.ravel(eg.test_stats)[0])

# %% [markdown]
# $t = -2.44$ is far above the 10% Engle-Granger critical value with a trend:
# `gfr` and `pe` do not appear to be cointegrated, so the levels regression
# may be spurious.
#
# ## Example 18.6 — Cointegrating parameter for interest rates
#
# OLS of the six-month rate on the three-month rate, and the leads-and-lags
# estimator, which adds $\Delta r3_t$, $\Delta r3_{t-1}$ and $\Delta r3_{t+1}$.
#
# Stata:
# ```stata
# gen t = _n
# tsset t
# regress r6 r3
# regress r6 r3 D.r3 LD.r3 FD.r3
# ```

# %%
intqrt["cr3_1"] = intqrt["cr3"].shift(1)
intqrt["cr3_f1"] = intqrt["cr3"].shift(-1)
ex18_6_ols = sp.regress("r6 ~ r3", data=intqrt)
ex18_6_dols = sp.regress("r6 ~ r3 + cr3 + cr3_1 + cr3_f1", data=intqrt)
print(sp.regtable(ex18_6_ols, ex18_6_dols, model_labels=["OLS", "Leads and lags"]))

# %% [markdown]
# Both estimates of the cointegrating parameter are close to one, as the
# expectations hypothesis predicts.
#
# ## Example 18.7 — Error correction model for holding yields
#
# $\Delta hy6_t = \alpha_0 + \gamma_0 \Delta hy3_{t-1} + \delta\,(hy6_{t-1} - hy3_{t-2}) + u_t$.
# The data's `hy6hy3_1` is $hy6_t - hy3_{t-1}$, so the error-correction term
# is its first lag.
#
# Stata: `regress chy6 chy3_1 L.hy6hy3_1` (after `tsset t`)

# %%
intqrt["ecm_1"] = intqrt["hy6hy3_1"].shift(1)
ex18_7 = sp.regress("chy6 ~ chy3_1 + ecm_1", data=intqrt)
print(ex18_7.summary())

# %% [markdown]
# $\hat\delta = -0.84$: when the six-month yield was above the lagged
# three-month yield last period, it falls back this period.
#
# ## Example 18.8 — Forecasting the U.S. unemployment rate
#
# Two forecasting equations estimated on 1948–1996: an AR(1), and the AR(1)
# plus lagged inflation. Then the 1997 forecast with its 95% forecast interval.
#
# Stata:
# ```stata
# regress unem unem_1 if year <= 1996
# predict f1, xb
# predict sef1, stdf
# regress unem unem_1 inf_1 if year <= 1996
# ```

# %%
est = phillips[phillips["year"] <= 1996]
ex18_8_ar1 = sp.regress("unem ~ unem_1", data=est)
ex18_8_adl = sp.regress("unem ~ unem_1 + inf_1", data=est)
print(sp.regtable(ex18_8_ar1, ex18_8_adl, model_labels=["AR(1)", "AR(1) + inf_1"]))

# %%
y1997 = phillips[phillips["year"] == 1997]
fc1 = ex18_8_ar1.predict(y1997, what="prediction")
fc2 = ex18_8_adl.predict(y1997, what="prediction")
print(pd.concat([fc1, fc2], keys=["AR(1)", "AR(1) + inf_1"]))
ex18_8_f_ar1 = fc1["yhat"].iloc[0]
ex18_8_sef_ar1 = fc1["se"].iloc[0]
ex18_8_f_adl = fc2["yhat"].iloc[0]
ex18_8_sef_adl = fc2["se"].iloc[0]

# %% [markdown]
# The actual 1997 rate was 4.9. Lagged inflation is significant in the second
# equation: inflation Granger-causes unemployment.
#
# ## Example 18.9 — Out-of-sample comparisons of unemployment forecasts
#
# Use the 1948–1996 estimates to forecast 1997–2003 one year ahead and
# compare root mean squared errors (RMSE) and mean absolute errors (MAE).
#
# Stata: `predict f, xb`, then `gen e = unem - f if year > 1996` and summarize.

# %%
oos = phillips[phillips["year"] > 1996]
err_ar1 = oos["unem"].to_numpy() - ex18_8_ar1.predict(oos)
err_adl = oos["unem"].to_numpy() - ex18_8_adl.predict(oos)
ex18_9_rmse_ar1 = np.sqrt(np.mean(err_ar1**2))
ex18_9_rmse_adl = np.sqrt(np.mean(err_adl**2))
ex18_9_mae_ar1 = np.mean(np.abs(err_ar1))
ex18_9_mae_adl = np.mean(np.abs(err_adl))
print(pd.DataFrame({"RMSE": [ex18_9_rmse_ar1, ex18_9_rmse_adl],
                    "MAE": [ex18_9_mae_ar1, ex18_9_mae_adl]},
                   index=["AR(1)", "AR(1) + inf_1"]).round(3))

# %% [markdown]
# Adding lagged inflation lowers both the RMSE and the MAE out of sample.
#
# ## Example 18.10 — Two-year-ahead forecast for the unemployment rate
#
# Forecasting 1998 from 1996 with the AR(1) + lagged inflation model needs
# forecasts of both 1997 unemployment and 1997 inflation. Inflation comes from
# its own AR(1), estimated on the same years.
#
# Stata:
# ```stata
# regress inf inf_1 if year <= 1996
# scalar inf97 = _b[_cons] + _b[inf_1]*inf[1996]
# * then, with the AR(1) + inf_1 model of Example 18.8:
# scalar unem98 = _b[_cons] + _b[unem_1]*unem97hat + _b[inf_1]*inf97
# ```

# %%
ex18_10_inf_ar1 = sp.regress("inf ~ inf_1", data=est)
y1996 = phillips[phillips["year"] == 1996].iloc[0]
ex18_10_inf1997 = (ex18_10_inf_ar1.params["Intercept"]
                   + ex18_10_inf_ar1.params["inf_1"] * y1996["inf"])
b = ex18_8_adl.params
ex18_10_unem1998 = (b["Intercept"] + b["unem_1"] * ex18_8_f_adl
                    + b["inf_1"] * ex18_10_inf1997)
print(f"inflation forecast for 1997:            {ex18_10_inf1997:.2f}")
print(f"unemployment forecast for 1997 (18.8):  {ex18_8_f_adl:.2f}")
print(f"two-year-ahead forecast for 1998:       {ex18_10_unem1998:.2f}")
print(f"actual 1998 unemployment:               "
      f"{phillips.loc[phillips['year'] == 1998, 'unem'].iloc[0]:.1f}")

# %% [markdown]
# The two-year-ahead forecast is about 5.37; unemployment actually fell to 4.5
# in 1998. Forecast errors compound as the horizon grows.
#
# ## Section 18.5 — A vector autoregression
#
# The two forecasting equations of a VAR(1) in `unem` and `inf`; its
# `unem` equation is the second model of Example 18.8.
#
# Stata: `var unem inf if year <= 1996, lags(1)`, then `vargranger`

# %%
var1 = sp.var(est[["unem", "inf"]].reset_index(drop=True), variables=["unem", "inf"], lags=1)
print(var1.summary())
sec18_5_var_unem_inf1 = var1.params["unem:L1.inf"]
sec18_5_var_unem_inf1_se = var1.std_errors["unem:L1.inf"]
sec18_5_var_inf_unem1 = var1.params["inf:L1.unem"]
sec18_5_var_inf_unem1_se = var1.std_errors["inf:L1.unem"]
granger = var1.granger_table if not callable(var1.granger_table) else var1.granger_table()
print(granger)
sec18_5_granger_inf = granger.query("equation == 'unem' and excluded == 'inf'")["chi2"].iloc[0]
