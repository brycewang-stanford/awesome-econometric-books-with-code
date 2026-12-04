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
# # Chapter 27 — Additional Topics in Time Series Regression
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*, Chapter 27
# (Stock and Watson, Chapter 17): a VAR for GDP growth and the term spread,
# cointegration between short and long interest rates, and GARCH volatility
# of stock returns, re-done with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch27.do`](stata/ch27.do).
#
# | Book (statsmodels, arch) | StatsPAI | Stata |
# |---|---|---|
# | `VAR(...).select_order(4)` | `sp.varsoc` | `varsoc` |
# | `VAR(...).fit(2)` | `sp.var(..., se_df="r")` | `var, lags(1/2) dfk small` |
# | `acorr_ljungbox` | `sp.ljungbox` | `wntestq` |
# | `test_causality(kind='f')` | `sp.granger_causality` | `vargranger` |
# | `forecast`, `irf` | `.forecast`, `sp.irf` | `fcast compute`, `irf create` |
# | `adfuller(autolag='AIC')` | `sp.unitroot(lags="aic")` | `dfuller` |
# | `VECM(deterministic='ci')`, `coint_johansen` | `sp.vec(trend="rc")`, `sp.johansen` | `vec, trend(rconstant)`, `vecrank` |
# | `arch_model(...)` | `sp.garch(vce="robust")` | `arch, arch(1) garch(1) vce(robust)` |
#
# Original code for this chapter:
# [`Chapter17-AdditionalTopicsTimeSeries.qmd`](original/Chapter17-AdditionalTopicsTimeSeries.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from dg_data import read
from dgfit import Fit, scalars, summ

# %% [markdown]
# ## Vector autoregressions: GDP growth and the term spread
#
# Quarterly data from 1960:Q1: the annualized growth rate of U.S. real GDP
# (`YGROWTH`) and the term spread (`RSPREAD`, 10-year minus 3-month
# Treasury rates). The VAR uses 1981:Q1–2017:Q3.

# %%
g = read("GrowthRate.xlsx", header=0)
ts = read("TermSpread.csv", header=0)
mydata = pd.DataFrame({"YGROWTH": g["YGROWTH"], "RSPREAD": ts["RSPREAD"],
                       "RECESSION": g["RECESSION"]})
mydata.index = pd.date_range(start="1960-01-01", periods=len(mydata), freq="QS")

fig, axes = plt.subplots(2, 1, figsize=(6, 6))
for a, col, title in [(axes[0], "YGROWTH", "The GDP growth rate"), (axes[1], "RSPREAD", "Term spread")]:
    a.plot(mydata.index, mydata[col], color="steelblue")
    a.fill_between(mydata.index, mydata[col].min(), mydata[col].max(),
                   where=mydata["RECESSION"] == 1, color="steelblue", alpha=0.3)
    a.set_title(title, fontsize=12)
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Lag length
#
# The information criteria of VAR(0) to VAR(4), all on the same 143
# quarters. StatsPAI reports them as Stata does, `(-2 LL + 2 m) / T`; the
# book's `statsmodels` table drops the constant of the log likelihood, so
# its numbers are shifted, but every criterion picks the same order.

# %%
varData = mydata.loc["1981-01-01":"2017-07-01", ["YGROWTH", "RSPREAD"]]
# Stata: varsoc YGROWTH RSPREAD, maxlag(4)
soc = sp.varsoc(varData, maxlag=4)
print(soc)
print("selected:", soc.attrs["selected"])
sec27_1_varsoc = scalars(**{f"{c.lower()}{k}": soc.loc[k, c]
                            for k in soc.index for c in ["LL", "FPE", "AIC", "HQIC", "SBIC"]})

# %% [markdown]
# ### VAR(2)
#
# `statsmodels` estimates the residual covariance with the degrees-of-freedom
# correction `T - 5`: `se_df="r"` in StatsPAI, `dfk` in Stata.

# %%
# Stata: var YGROWTH RSPREAD, lags(1/2) dfk small
var_model = sp.var(varData, lags=2, se_df="r")
print(var_model.summary())


def var_eq(res, eq):
    """One equation, terms in Stata's order (own lags, other lags, constant)."""
    names = [f"L1.YGROWTH", "L2.YGROWTH", "L1.RSPREAD", "L2.RSPREAD", "_cons"]
    idx = [f"{eq}:{n}" for n in names]
    return Fit(pd.Series(res.params[idx].to_numpy(), index=names),
               pd.Series(res.std_errors[idx].to_numpy(), index=names), nobs=int(res.n_obs))


sec27_2_var_ygrowth = var_eq(var_model, "YGROWTH")
sec27_2_var_rspread = var_eq(var_model, "RSPREAD")

# %% [markdown]
# ### Residual autocorrelation
#
# Ljung-Box tests with four lags, equation by equation, and the
# multivariate portmanteau test of the book (`test_whiteness`,
# `Q = T sum_{h=1}^{4} tr(C_h' C_0^{-1} C_h C_0^{-1})`, chi-squared with
# `K^2 (h - p) = 8` degrees of freedom). StatsPAI has no multivariate
# portmanteau test, so it is computed here from the residuals; StatsPAI's
# `lm_test` gives the Lagrange-multiplier alternative (Stata `varlmar`).

# %%
resid = var_model.residuals
# Stata: predict e1, resid equation(YGROWTH)  /  wntestq e1, lags(4)
lb_y = sp.ljungbox(resid["YGROWTH"].to_numpy(), lags=4)
lb_r = sp.ljungbox(resid["RSPREAD"].to_numpy(), lags=4)
sec27_3_lb_ygrowth = scalars(Q=lb_y.loc[4, "statistic"], p=lb_y.loc[4, "p_value"])
sec27_3_lb_rspread = scalars(Q=lb_r.loc[4, "statistic"], p=lb_r.loc[4, "p_value"])
print(lb_y, lb_r, sep="\n")

u = resid.to_numpy()
T, K = u.shape
C = lambda h: u[h:].T @ u[: T - h] / T
C0i = np.linalg.inv(C(0))
Q = T * sum(np.trace(C(h).T @ C0i @ C(h) @ C0i) for h in range(1, 5))
from scipy.stats import chi2

sec27_3_portmanteau = scalars(Q=Q, p=chi2.sf(Q, K * K * (4 - 2)))
print(f"portmanteau Q(4) = {Q:.4f}, p = {chi2.sf(Q, 8):.4f}")

# Stata: varlmar, mlag(4)
lm = var_model.lm_test(4)
sec27_3_varlmar = scalars(**{f"chi2_{int(r.lag)}": r.chi2 for r in lm.itertuples()})
print(lm)

# %% [markdown]
# ### Granger causality
#
# Does the term spread Granger-cause GDP growth? `F = W / 2`. The book's
# `statsmodels` refers it to F(2, 280) (it counts the residual degrees of
# freedom of both equations); StatsPAI and Stata `vargranger` to F(2, 140).

# %%
# Stata: vargranger
gc = sp.granger_causality(var_model, caused="YGROWTH", causing="RSPREAD")
sec27_4_granger = scalars(F=gc["F_stat"], p=gc["p_value"])
print(gc)

# %% [markdown]
# ### Forecasts and impulse responses

# %%
# Stata: fcast compute f_, step(10)
# Stata's standard errors include the uncertainty of the estimated
# coefficients; the book's (statsmodels) do not: param_uncertainty=False
# gives those.
fc = var_model.forecast(10, param_uncertainty=True)
fc.index = pd.date_range(start="2017-10-01", periods=10, freq="QS")
print(fc[["YGROWTH", "RSPREAD"]])
sec27_5_fcast_ygrowth = Fit(pd.Series(fc["YGROWTH"].to_numpy(), index=[f"h{h}" for h in range(1, 11)]),
                            pd.Series(fc["YGROWTH_se"].to_numpy(), index=[f"h{h}" for h in range(1, 11)]))
sec27_5_fcast_rspread = Fit(pd.Series(fc["RSPREAD"].to_numpy(), index=[f"h{h}" for h in range(1, 11)]),
                            pd.Series(fc["RSPREAD_se"].to_numpy(), index=[f"h{h}" for h in range(1, 11)]))

# %%
# Stata: irf create, step(10)  /  irf table oirf, impulse(RSPREAD)
irf = sp.irf(var_model, periods=10, impulse="RSPREAD", orthogonal=True)["irf"]
sec27_6_oirf_ygrowth = scalars(**{f"s{s}": v for s, v in enumerate(irf["RSPREAD -> YGROWTH"])})
sec27_6_oirf_rspread = scalars(**{f"s{s}": v for s, v in enumerate(irf["RSPREAD -> RSPREAD"])})
fig, axes = plt.subplots(2, 1, figsize=(5, 5), sharex=True)
for a, key in zip(axes, ["RSPREAD -> YGROWTH", "RSPREAD -> RSPREAD"]):
    a.plot(range(11), irf[key], color="steelblue")
    a.axhline(0, color="gray", linestyle="--")
    a.set_title(key, fontsize=10)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Cointegration: 3-month and 10-year Treasury rates
#
# FRED-QD, 1959:Q1–2017:Q4. Step 1 of Engle-Granger estimates the
# cointegrating parameter by OLS; an ADF test (lags chosen by AIC, as
# `adfuller(autolag='AIC')`) is then applied to its residuals.

# %%
df = read("FRED-QD.dta")
df.index = pd.date_range(start="1959-01-01", periods=len(df), freq="QS")

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(df.index, df["tb3ms"], label="3-month Treasury bills")
ax.plot(df.index, df["gs10"], label="10-year Treasury bonds")
ax.plot(df.index, df["gs10"] - df["tb3ms"], label="Term spread")
ax.legend()
plt.show()

# Stata: regress tb3ms gs10
sec27_7_coint = sp.regress("tb3ms ~ gs10", data=df)
print(sec27_7_coint.summary())

# Stata: dfuller e, lags(9)   (9 chosen by AIC, as statsmodels does)
adf = sp.unitroot(pd.Series(np.asarray(sec27_7_coint.residuals())), test="adf", trend="c", lags="aic")
print(adf.summary())
sec27_7_adf = scalars(stat=adf.statistic, lags=adf.lags)

# %% [markdown]
# ### Vector error correction model
#
# Three lagged differences, one cointegrating relation with the constant
# inside it (`deterministic='ci'`; Stata `trend(rconstant)`).

# %%
# Stata: vec tb3ms gs10, lags(4) rank(1) trend(rconstant)
vecm = sp.vec(df[["tb3ms", "gs10"]], lags=3, rank=1, trend="rc")
print(vecm.summary())


def vec_eq(res, eq):
    """Short-run equation, terms in Stata's order."""
    names = ["L._ce1", "LD.tb3ms", "L2D.tb3ms", "L3D.tb3ms", "LD.gs10", "L2D.gs10", "L3D.gs10"]
    t = res.coefs[eq].loc[names]
    return Fit(t["coef"], t["se"], nobs=int(res.n_obs))


sec27_8_vec_dtb3ms = vec_eq(vecm, "D_tb3ms")
sec27_8_vec_dgs10 = vec_eq(vecm, "D_gs10")
sec27_8_vec_beta = Fit(vecm.beta.loc[["gs10", "_cons"], "_ce1"], vecm.beta_se.loc[["gs10", "_cons"], "_ce1"])

# %%
# Stata: vecrank tb3ms gs10, lags(4) trend(constant) max
jo_trace = sp.johansen(df[["tb3ms", "gs10"]], lags=3, trend="c", test="trace")
jo_max = sp.johansen(df[["tb3ms", "gs10"]], lags=3, trend="c", test="maxeig")
sec27_9_johansen = scalars(trace0=jo_trace.test_stats[0], trace1=jo_trace.test_stats[1],
                           max0=jo_max.test_stats[0], max1=jo_max.test_stats[1],
                           lambda1=jo_trace.eigenvalues[0], lambda2=jo_trace.eigenvalues[1])
print(jo_trace.summary())
print(jo_max.summary())

# %% [markdown]
# ## Volatility clustering: the Wilshire 5000
#
# Daily index values, 1990–2017, and percentage returns.

# %%
w = read("WILL500IND.csv")
w["date"] = pd.to_datetime(w["date"])
w = w.set_index("date")
w["return"] = 100 * (w["value"] - w["value"].shift(1)) / w["value"].shift(1)
w["squared_return"] = w["return"] ** 2
w["abs_return"] = w["return"].abs()

fig, axes = plt.subplots(4, 1, figsize=(6, 10))
for a, col in zip(axes, ["value", "return", "squared_return", "abs_return"]):
    a.plot(w.index, w[col], color="steelblue", linewidth=0.6)
    a.set_title(col, fontsize=10)
plt.tight_layout()
plt.show()

# %% [markdown]
# Correlograms of returns and squared returns (40 lags).

# %%
# Stata: corrgram return, lags(40)
ac_r = sp.corrgram(w["return"].dropna().to_numpy(), lags=40)
ac_r2 = sp.corrgram(w["squared_return"].dropna().to_numpy(), lags=40)
sec27_10_acf_return = scalars(**{f"ac{k}": v for k, v in ac_r["AC"].items()})
sec27_10_acf_squared = scalars(**{f"ac{k}": v for k, v in ac_r2["AC"].items()})
fig, axes = plt.subplots(1, 2, figsize=(8, 3))
for a, ac, title in [(axes[0], ac_r, "Correlogram of returns"), (axes[1], ac_r2, "Correlogram of squared returns")]:
    a.bar(ac.index, ac["AC"], width=0.4, color="steelblue")
    a.axhline(0, color="black", linewidth=0.8)
    a.set_title(title)
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Realized volatility
#
# The book's loop averages `return[t-h+1:t]`, which in Python slicing is the
# 19 returns **before** day `t` (day `t` itself is excluded), and sets the
# first 20 days to zero. The same here.

# %%
T, h = len(w), 20
r2 = w["return"].to_numpy() ** 2
rv = np.zeros(T)
for t in range(h, T):
    rv[t] = np.sqrt(np.nanmean(r2[t - h + 1: t]))
w["RV"] = rv
sec27_11_rv = summ(w, ["RV"])

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(w.index, w["return"], color="steelblue", linewidth=0.6, label="Return")
ax.plot(w.index, w["RV"], color="black", linewidth=1, label="Realized volatility")
ax.plot(w.index, -w["RV"], color="black", linewidth=1)
ax.legend()
plt.show()

# %% [markdown]
# ### GARCH(1,1)
#
# The `arch` package reports robust (Bollerslev-Wooldridge) standard errors
# by default: `vce="robust"`. It starts the variance recursion with an
# exponentially weighted backcast; StatsPAI and Stata start it at the mean
# of the squared residuals, so the estimates differ from the book's in the
# third or fourth digit.

# %%
ret = w["return"].dropna()


def garch_fit(res):
    names = ["mu", "alpha1", "beta1", "omega"] + (["nu"] if "nu" in res.params.index else [])
    src = ["mu", "alpha[1]", "beta[1]", "omega"] + (["nu"] if "nu" in res.params.index else [])
    return Fit(pd.Series(res.params[src].to_numpy(), index=names),
               pd.Series(res.std_errors[src].to_numpy(), index=names), nobs=int(res.n))


# Stata: arch return, arch(1) garch(1) vce(robust)
garch = sp.garch(ret.to_numpy(), p=1, q=1, vce="robust")
print(garch.summary())
sec27_12_garch = garch_fit(garch)

vol = np.sqrt(np.asarray(garch.sigma2))
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(ret.index, ret, color="steelblue", linewidth=0.6, label="Return")
ax.plot(ret.index, vol, color="black", linewidth=1, label="GARCH volatility")
ax.plot(ret.index, -vol, color="black", linewidth=1)
ax.legend()
plt.show()

# %%
# Stata: tsappend, add(5)  /  predict v, variance dynamic(.)
var_fc = garch.forecast(5)
sec27_13_forecast = scalars(**{f"h{k}": v for k, v in enumerate(var_fc, start=1)})
print("mean forecast:", garch.params["mu"], " variance forecasts:", np.round(var_fc, 4))

# %% [markdown]
# Jarque-Bera test of the standardized residuals. StatsPAI has `sp.sktest`
# (D'Agostino), not the Jarque-Bera statistic of the book, so it is computed
# from the sample skewness and kurtosis.

# %%
z = np.asarray(garch.std_residuals)
zc = z - z.mean()
skew = np.mean(zc ** 3) / np.mean(zc ** 2) ** 1.5
kurt = np.mean(zc ** 4) / np.mean(zc ** 2) ** 2
jb = len(z) / 6 * (skew ** 2 + (kurt - 3) ** 2 / 4)
sec27_13_jb = scalars(JB=jb, skewness=skew, kurtosis=kurt)
print(f"JB = {jb:.2f}, p = {chi2.sf(jb, 2):.3g}")

# %%
# Stata: arch return, arch(1) garch(1) distribution(t) vce(robust)
garch_t = sp.garch(ret.to_numpy(), p=1, q=1, vce="robust", dist="t")
print(garch_t.summary())
sec27_14_garch_t = garch_fit(garch_t)

# %%
PARITY_NOTES = {
    "sec27_14_garch_t": "sp.garch(dist='t') stops at a gradient norm of 2e-4 (1.6e-11 with normal errors): "
                        "estimates differ from Stata's (tight tolerances) by up to 3e-5, robust SEs by up to 1.3e-4; "
                        "the two log likelihoods agree to 1e-8",
}
