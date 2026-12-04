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
# # Chapter 16 — Additional Topics in Time Series Regression
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/16-atitsr.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch16.do`](stata/ch16.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `vars::VAR(y, p = 2)`, `predict()` | `sp.var(df, lags=2)`, `.forecast(10)` | `var y1 y2, lags(1/2)`, `fcast compute` |
# | `urca::ur.ers(x, model = "trend", lag.max = k)` | `sp.unitroot(x, test="dfgls", trend="ct", lags=k)` | `dfgls x, maxlag(k) trend` (row $k$) |
# | `urca::ur.df(x, lags = 6, selectlags = "AIC")` | the regressions on the common sample, `sp.regress` | the same, `regress` |
# | `fGarch::garchFit(data = x)` | `sp.garch(x)` | `arch x, arch(1) garch(1) vce(oim)` |
#
# `ur.df(..., selectlags = "AIC")` compares 1 to 6 lagged differences on
# the sample the largest model leaves and keeps that sample for the chosen
# model; Stata's `dfuller` (and `sp.unitroot`) would re-estimate the chosen
# order on every observation it allows, so these tests are run as explicit
# regressions. `sandwich()` is HC0 (`robust="hc0"`), as in Chapter 14.
#
# Original code for this chapter: [`16-ch16.Rmd`](original/16-ch16.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hk_data import book
from hkfit import scalars

mq = book("us_macro_quarterly.xlsx")
mq.columns = ["Date", "GDPC96", "JAPAN_IP", "PCECTPI", "GS10", "GS1", "TB3MS", "UNRATE", "EXUSUK", "CPIAUCSL"]
mq.index = pd.PeriodIndex.from_fields(year=mq.Date.str[:4].astype(int), quarter=mq.Date.str[-1].astype(int),
                                      freq="Q")
q = pd.DataFrame({"g": 400 * np.log(mq.GDPC96 / mq.GDPC96.shift(1)), "ts": mq.GS10 - mq.TB3MS}, index=mq.index)
for k in range(1, 4):
    q[f"g{k}"], q[f"ts{k}"] = q.g.shift(k), q.ts.shift(k)

# %% [markdown]
# ## 16.1 Vector autoregressions
#
# R: the two equations of a VAR(2) in GDP growth and the term spread,
# 1981:Q1–2012:Q4, by OLS with HC0 standard errors; then `VAR()`; the
# adjusted $R^2$ of each equation; and Granger-causality tests (robust
# $F$-tests that the other variable's lags are zero).

# %%
Q = q["1981Q1":"2012Q4"]
sec16_1_eq1 = sp.regress("g ~ g1 + g2 + ts1 + ts2", data=Q, robust="hc0")
sec16_1_eq2 = sp.regress("ts ~ g1 + g2 + ts1 + ts2", data=Q, robust="hc0")
print(sp.regtable(sec16_1_eq1, sec16_1_eq2, model_names=["GDP growth", "Term spread"]))

VAR_est = sp.var(q.loc["1980Q3":"2012Q4", ["g", "ts"]], lags=2)
print(VAR_est.summary())
b = VAR_est.params
sec16_1_var = scalars(**{k.replace(":", "_").replace(".", "_"): v for k, v in b.items()})
tab = VAR_est.equation_table()
n_eq, k_eq = len(Q), 5
sec16_1_adjr2 = scalars(**{f"adjr2_{e}": 1 - (1 - tab.loc[e, "r2"]) * (n_eq - 1) / (n_eq - k_eq) for e in ("g", "ts")})
print(sec16_1_adjr2.params)

sec16_1_granger_ts = sp.test(sec16_1_eq1, "ts1 = 0, ts2 = 0")
sec16_1_granger_g = sp.test(sec16_1_eq2, "g1 = 0, g2 = 0")
print(f"spread -> growth: F = {sec16_1_granger_ts['statistic']:.4f}; "
      f"growth -> spread: F = {sec16_1_granger_g['statistic']:.4f}")

# %% [markdown]
# ### Iterated and direct multiperiod forecasts
#
# R: `predict(VAR_est)`, the iterated forecasts for the next ten quarters
# (the two-quarter-ahead forecasts for 2013:Q2 are 1.69 and 1.88).

# %%
fc = VAR_est.forecast(10)
print(fc[["g", "ts"]].round(4))
sec16_1_iterated = scalars(**{f"{v}_h{h}": fc.loc[h, v] for v in ("g", "ts") for h in range(1, 11)})

fig, axs = plt.subplots(2, 1, figsize=(8, 6))
for ax, v in zip(axs, ("g", "ts")):
    hist = q[v]["2005Q1":"2012Q4"]
    ax.plot(hist.index.to_timestamp(), hist, color="black")
    idx = pd.period_range("2013Q1", periods=10, freq="Q").to_timestamp()
    ax.plot(idx, fc[v], color="blue", ls="--")
    ax.fill_between(idx, fc[f"{v}_lower"], fc[f"{v}_upper"], color="red", alpha=0.15)
    ax.set_title(f"Forecast of {'GDP growth' if v == 'g' else 'the term spread'}")
plt.tight_layout()
plt.show()

# %% [markdown]
# R: direct two-quarter-ahead forecasts for 2013:Q2 from regressions on
# the second and third lags (1981:Q1–2012:Q4). The book's code multiplies
# the coefficients of $(1, Y_{t-2}, Y_{t-3}, X_{t-2}, X_{t-3})$ by the
# values of 2012:Q3 and 2012:Q4 *in that order*, so the second lag gets the
# older value; that reproduces the book's 2.44 and 1.67. With the most
# recent value (2012:Q4) on the second lag the forecasts follow.

# %%
d1 = sp.regress("g ~ g2 + g3 + ts2 + ts3", data=Q)
d2 = sp.regress("ts ~ g2 + g3 + ts2 + ts3", data=Q)
sec16_1_direct_eq1, sec16_1_direct_eq2 = d1, d2
v3, v4 = q.loc["2012Q3"], q.loc["2012Q4"]
direct = {}
for name, m in (("g", d1), ("ts", d2)):
    c = m.params
    direct[f"{name}_book"] = c["Intercept"] + c["g2"] * v3.g + c["g3"] * v4.g + c["ts2"] * v3.ts + c["ts3"] * v4.ts
    direct[f"{name}"] = c["Intercept"] + c["g2"] * v4.g + c["g3"] * v3.g + c["ts2"] * v4.ts + c["ts3"] * v3.ts
sec16_1_direct = scalars(**direct)
print(sec16_1_direct.params)

# %% [markdown]
# ## 16.2 Orders of integration and the DF-GLS unit root test
#
# R: the log PCE price index and the inflation rate (plots), and the
# DF-GLS test (Elliott, Rothenberg and Stock) for a unit root in log GDP
# 1962–2012 with a trend and two lagged differences: $-1.20$, against a 10%
# critical value of $-2.57$.

# %%
pce = np.log(mq.PCECTPI["1957Q1":"2012Q4"])
fig, axs = plt.subplots(1, 2, figsize=(10, 3.5))
axs[0].plot(pce.index.to_timestamp(), pce, color="steelblue")
axs[0].set_title("Log of the U.S. PCE Price Index")
axs[1].plot(pce.index.to_timestamp()[1:], 400 * pce.diff().iloc[1:], color="steelblue")
axs[1].axhline(0, ls="--")
axs[1].set_title("U.S. Inflation Rate")
plt.tight_layout()
plt.show()

lgdp = np.log(mq.GDPC96["1962Q1":"2012Q4"]).reset_index(drop=True)
gls = sp.unitroot(lgdp, test="dfgls", trend="ct", lags=2)
print(gls.summary())
sec16_2_dfgls = float(gls.statistic)

# %% [markdown]
# ## 16.3 Cointegration
#
# R: the 3-month and 10-year rates and the term spread, 1962–2012: ADF
# tests with an intercept and 1–6 lagged differences chosen by AIC
# ($\tau_2$ and $\phi_1$), and DF-GLS tests with an intercept and six
# lagged differences. The rates look like unit-root processes, their
# difference does not.

# %%
W = mq["1962Q1":"2012Q4"]
rates = pd.DataFrame({"TB3MS": W.TB3MS, "TB10YS": W.GS10, "TSpread": W.GS10 - W.TB3MS}).reset_index(drop=True)


def ur_df_aic(z, const=True, maxlag=6):
    """urca::ur.df(z, lags = maxlag, selectlags = "AIC"): the AIC over 1..maxlag
    lagged differences on the common sample, and that model's regression."""
    d = pd.DataFrame({"dz": z.diff(), "zlag": z.shift(1)})
    for k in range(1, maxlag + 1):
        d[f"dzlag{k}"] = d.dz.shift(k)
    d = d.dropna()
    lhs = "dz ~ zlag" + ("" if const else " - 1")
    fits = {p: sp.regress(lhs + " + " + " + ".join(f"dzlag{k}" for k in range(1, p + 1)), data=d)
            for p in range(1, maxlag + 1)}
    p = min(fits, key=lambda k: fits[k].diagnostics["AIC"])
    return p, fits[p]


ur = {}
for v in rates:
    p, m = ur_df_aic(rates[v])
    phi1 = sp.test(m, "Intercept = 0, zlag = 0")["statistic"]
    gls = sp.unitroot(rates[v], test="dfgls", trend="c", lags=6)
    ur[v] = {"lags": p, "tau2": m.tvalues["zlag"], "phi1": phi1, "dfgls": gls.statistic}
    globals()[f"sec16_3_adf_{v}"] = m
    globals()[f"sec16_3_tests_{v}"] = scalars(lags=p, tau2=m.tvalues["zlag"], phi1=phi1, dfgls=gls.statistic)
print(pd.DataFrame(ur).round(4))

fig, ax = plt.subplots()
t = W.index.to_timestamp()
ax.plot(t, rates.TB3MS, color="darkred", label="TB3MS")
ax.plot(t, rates.TB10YS, color="steelblue", label="TB10YS")
ax.plot(t, rates.TSpread, color="darkgreen", label="Term Spread")
ax.axhline(0, color="black")
ax.legend()
plt.show()

# %% [markdown]
# R: the Engle–Granger ADF test: regress the 10-year on the 3-month rate,
# then an ADF test without deterministic terms (1–6 lags by AIC) on the
# residuals; $-3.19$ is below the 10% critical value of $-3.12$.

# %%
sec16_3_eg_first = sp.regress("TB10YS ~ TB3MS", data=rates)
z_hat = pd.Series(sec16_3_eg_first.residuals())
p, sec16_3_eg_adf = ur_df_aic(z_hat, const=False)
sec16_3_eg_tau = scalars(lags=p, tau=sec16_3_eg_adf.tvalues["zlag"])
print(sec16_3_eg_tau.params)

# %% [markdown]
# R: the vector error correction model: each rate's change on two lags of
# both changes and the lagged term spread (the error-correction term), on
# the 1962–2012 series, with Newey–West standard errors and the
# automatically chosen lag (`NeweyWest(m, prewhite = F, adjust = T)`, as in
# Chapter 15).

# %%
V = rates.assign(dTB3=rates.TB3MS.diff(), dTB10=rates.TB10YS.diff())
for k in (1, 2):
    V[f"dTB3_{k}"], V[f"dTB10_{k}"] = V.dTB3.shift(k), V.dTB10.shift(k)
V["ect1"] = rates.TSpread.shift(1)
xs = ["dTB3_1", "dTB3_2", "dTB10_1", "dTB10_2", "ect1"]
V = V.dropna(subset=xs + ["dTB3"])


def nw_auto(y):
    m0 = sp.regress(f"{y} ~ " + " + ".join(xs), data=V)
    X = V[xs].to_numpy()
    hw = pd.Series((X * m0.residuals()[:, None]).sum(axis=1))
    bw = sp.lrvar(hw, kernel="bartlett", bandwidth="newey-west", integer_lag=True, demean=False).bandwidth
    lag = int(round(bw)) - 1
    return lag, sp.regress(f"{y} ~ " + " + ".join(xs), data=V, robust="hac", hac_lags=lag, hac_small=True)


lag1, sec16_3_vecm1 = nw_auto("dTB10")
lag2, sec16_3_vecm2 = nw_auto("dTB3")
print("Newey-West lags:", lag1, lag2)
print(sp.regtable(sec16_3_vecm1, sec16_3_vecm2, model_names=["d(TB10YS)", "d(TB3MS)"]))

# %% [markdown]
# ## 16.4 Volatility clustering and autoregressive conditional heteroskedasticity
#
# R: daily percentage changes of the Wilshire 5000 index, 1990–2013 (days
# without a quote dropped first); their autocorrelations; and a
# GARCH(1,1) model with a constant mean, `garchFit()`. The estimates
# agree with the book's ($\mu = 0.0683$, $\omega = 0.0113$, $\alpha_1 =
# 0.0812$, $\beta_1 = 0.9095$) to about five digits; the standard errors
# here are from the observed information matrix (Stata `vce(oim)`; Stata's
# default for `arch` is OPG), and `fGarch`'s numerical Hessian gives
# slightly different ones (0.00197 against 0.00202 for $\omega$).

# %%
w5 = book("Wilshire5000.csv", na_values=".")
w5 = w5.dropna().reset_index(drop=True)
w5["Value"] = 100 * (w5.WILL5000INDFC / w5.WILL5000INDFC.shift(1) - 1)
W5000_PC = w5.dropna(subset=["Value"]).reset_index(drop=True)
print(len(W5000_PC))
cg = sp.corrgram(W5000_PC.Value, lags=10)
print(cg["AC"].round(4))

garch = sp.garch(W5000_PC.Value, p=1, q=1)
print(garch.summary())
gp, gs = garch.params, garch.std_errors
sec16_4_garch = scalars(mu=gp["mu"], omega=gp["omega"], alpha1=gp["alpha[1]"], beta1=gp["beta[1]"])
sec16_4_garch_se = scalars(mu=gs["mu"], omega=gs["omega"], alpha1=gs["alpha[1]"], beta1=gs["beta[1]"])

dates = pd.to_datetime(W5000_PC.DATE)
sig = np.sqrt(garch.sigma2)
plt.plot(dates, W5000_PC.Value - gp["mu"], color="steelblue", lw=0.4)
plt.plot(dates, gp["mu"] + sig, color="darkred", lw=0.5)
plt.plot(dates, gp["mu"] - sig, color="darkred", lw=0.5)
plt.title("Deviations of Wilshire 5000 percentage changes from their mean, with GARCH(1,1) bands")
plt.show()
