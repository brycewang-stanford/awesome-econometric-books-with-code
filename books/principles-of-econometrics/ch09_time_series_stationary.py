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
# # Chapter 9 — Regression with Time-Series Data: Stationary Variables
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 9,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch09.do`](stata/ch09.do) runs Adkins and Hill's
# `chap09.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# The data are quarterly with consecutive rows. Lags and differences are
# built with `sp.lag`, StatsPAI's counterpart of Stata's `L.` operator, on a
# running quarter index `t`.
#
# Original code for this chapter: [`chap09.do`](original/chap09.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import read_data
from poefit import Fit


def tsdata(name: str, lags: dict) -> pd.DataFrame:
    """Load a quarterly dataset and add lags: {"u": 8} adds u_1 ... u_8."""
    d = read_data(name)
    d["t"] = np.arange(len(d), dtype=float)
    for v, k in lags.items():
        for j in range(1, k + 1):
            d[f"{v}_{j}"] = sp.lag(d, v, j, time="t")
    return d


def criteria(m) -> tuple:
    """AIC and SC of the authors' modelselect program."""
    n, k = m.nobs, len(m.params)
    sse = float((np.asarray(m.residuals()) ** 2).sum())
    return np.log(sse / n) + 2 * k / n, np.log(sse / n) + k * np.log(n) / n


macro = tsdata("usmacro", {"u": 8, "g": 8})

# %% [markdown]
# ## Examples 9.2–9.3 — Sample autocorrelations
#
# ```stata
# corrgram u, lags(24)
# corrgram g, lags(5)
# ```

# %%
cu = sp.corrgram(macro, "u", lags=24)
for k in range(1, 25):
    globals()[f"ex9_2_ac{k}"] = float(cu["AC"].iloc[k - 1])
ex9_2_q24 = float(cu["Q"].iloc[23])
cg = sp.corrgram(macro, "g", lags=5)
for k in range(1, 6):
    globals()[f"ex9_3_ac{k}"] = float(cg["AC"].iloc[k - 1])
print(cu.head(8).round(4))

fig, ax = plt.subplots(figsize=(7, 3.5))
ax.bar(range(1, 25), cu["AC"], width=0.4)
ax.axhline(2 / np.sqrt(len(macro)), ls="--", color="gray")
ax.axhline(-2 / np.sqrt(len(macro)), ls="--", color="gray")
ax.set(xlabel="lag", title="Figure 9.6: correlogram of unemployment")
plt.show()

# %% [markdown]
# ## Examples 9.5–9.6 — An AR(2) model and its forecasts
#
# ```stata
# reg u L.u L2.u
# arima u in 3/273, ar(1/2)
# ```

# %%
ex9_5 = sp.regress("u ~ u_1 + u_2", data=macro)
b = ex9_5.params
u = macro.u.to_numpy()
f1 = b["Intercept"] + b["u_1"] * u[-1] + b["u_2"] * u[-2]
f2 = b["Intercept"] + b["u_1"] * f1 + b["u_2"] * u[-1]
f3 = b["Intercept"] + b["u_1"] * f2 + b["u_2"] * f1
ex9_6_f1, ex9_6_f2, ex9_6_f3 = f1, f2, f3
s2 = float((np.asarray(ex9_5.residuals()) ** 2).sum() / (ex9_5.nobs - 3))
ex9_6_se1 = np.sqrt(s2)
ex9_6_se2 = np.sqrt(s2 * (1 + b["u_1"] ** 2))
ex9_6_se3 = np.sqrt(s2 * ((b["u_1"] ** 2 + b["u_2"]) ** 2 + 1 + b["u_1"] ** 2))
print(f"forecasts for 2016Q2-Q4: {f1:.4f}, {f2:.4f}, {f3:.4f}")
ar2 = sp.arima(macro.u.iloc[2:273].reset_index(drop=True), order=(2, 0, 0), trend="c")
n_ar2 = 271
ex9_6_arima_mean = Fit(ar2.params[["const"]], ar2.std_errors[["const"]], nobs=n_ar2)
ex9_6_arima_ar = Fit(ar2.params[["ar.L1", "ar.L2"]], ar2.std_errors[["ar.L1", "ar.L2"]], nobs=n_ar2)
print(ar2.summary())

# %% [markdown]
# ## Example 9.7 — Forecasting with an ARDL(2,1)
#
# The growth rates for 2016Q2 and Q3 are set at 0.869 and 1.069.

# %%
ex9_7 = sp.regress("u ~ u_1 + u_2 + g_1", data=macro)
b = ex9_7.params
g = macro.g.to_numpy()
ex9_7_f1 = b["Intercept"] + b["u_1"] * u[-1] + b["u_2"] * u[-2] + b["g_1"] * g[-1]
ex9_7_f2 = b["Intercept"] + b["u_1"] * ex9_7_f1 + b["u_2"] * u[-1] + b["g_1"] * 0.869
ex9_7_f3 = b["Intercept"] + b["u_1"] * ex9_7_f2 + b["u_2"] * ex9_7_f1 + b["g_1"] * 1.069

# %% [markdown]
# ## Example 9.8 — Choosing the lag lengths: AIC and SC
#
# AR(p) for p = 1, …, 8 and ARDL(p, q) for p, q = 1, …, 8. The authors'
# `modelselect` program ignores its `if` condition, so each model is fitted
# to all the observations its lags allow (and the criteria compare
# different samples); this replicates that.

# %%
ar_rows, ardl_rows = [], []
for p in range(1, 9):
    us = " + ".join(f"u_{j}" for j in range(1, p + 1))
    aic, sc = criteria(sp.regress(f"u ~ {us}", data=macro))
    globals()[f"ex9_8_ar{p}_aic"], globals()[f"ex9_8_ar{p}_sc"] = aic, sc
    ar_rows.append({"p": p, "AIC": aic, "SC": sc})
    for q in range(1, 9):
        gs = " + ".join(f"g_{j}" for j in range(1, q + 1))
        aic, sc = criteria(sp.regress(f"u ~ {us} + {gs}", data=macro))
        globals()[f"ex9_8_ardl{p}{q}_aic"], globals()[f"ex9_8_ardl{p}{q}_sc"] = aic, sc
        ardl_rows.append({"p": p, "q": q, "AIC": aic, "SC": sc})
ardl = pd.DataFrame(ardl_rows)
print(pd.DataFrame(ar_rows).round(4).to_string(index=False))
print("lowest SC:", ardl.nsmallest(3, "SC").round(4).to_string(index=False))

# %% [markdown]
# ## Example 9.9 — Does growth Granger-cause unemployment?

# %%
ex9_9_f1 = sp.test(sp.regress("u ~ u_1 + u_2 + g_1", data=macro), "g_1")["statistic"]
ex9_9 = sp.regress("u ~ u_1 + u_2 + g_1 + g_2 + g_3 + g_4", data=macro)
ex9_9_f4 = sp.test(ex9_9, "g_1 g_2 g_3 g_4")["statistic"]
print(f"F (one lag of g) = {ex9_9_f1:.3f}, F (four lags) = {ex9_9_f4:.3f}")

# %% [markdown]
# ## Example 9.12 — Breusch–Godfrey tests for serially correlated errors
#
# ```stata
# reg L(0/1).u L.g
# estat bgodfrey, lags(1 2 3 4)
# ```

# %%
for m in (1, 2):
    us = " + ".join(f"u_{j}" for j in range(1, m + 1))
    fit = sp.regress(f"u ~ {us} + g_1", data=macro)
    for k in range(1, 5):
        globals()[f"ex9_12_ardl{m}1_bg{k}"] = sp.estat(fit, "bgodfrey", lags=k, print_results=False)["statistic"]
    print(f"ARDL({m},1): BG(1..4) =", [round(globals()[f"ex9_12_ardl{m}1_bg{k}"], 3) for k in range(1, 5)])

# %% [markdown]
# ## Example 9.13 — Okun's law with a finite distributed lag (Australia)
#
# ```stata
# reg D.u L(0/4).g
# ```

# %%
okun = tsdata("okun5_aus", {"g": 5, "u": 3})
okun["du"] = okun.u - okun.u_1
okun["du_1"], okun["du_2"] = sp.lag(okun, "du", 1, time="t"), sp.lag(okun, "du", 2, time="t")
ex9_13_lag5 = sp.regress("du ~ g + g_1 + g_2 + g_3 + g_4 + g_5", data=okun)
ex9_13 = sp.regress("du ~ g + g_1 + g_2 + g_3 + g_4", data=okun)
ex9_13_total = sum(ex9_13.params[k] for k in ("g", "g_1", "g_2", "g_3", "g_4"))
ex9_13_growth = ex9_13.params["Intercept"] / ex9_13_total
print(f"total multiplier {ex9_13_total:.4f}; growth needed to keep unemployment constant {ex9_13_growth:.4f}%")

# %% [markdown]
# ## Examples 9.14–9.15 — The Phillips curve with serially correlated errors
#
# ```stata
# regress inf du
# newey inf du, lag(4)
# nl (inf = {b1}*(1-{rho}) + {b2}*du + {rho}*L.inf - {rho}*{b2}*(L.du))
# prais inf du, corc twostep
# arima inf du, ar(1)
# ```
# `newey` scales the HAC covariance by n/(n−k): `hac_small=True`.

# %%
ph = tsdata("phillips5_aus", {"inf": 1, "du": 1})
ex9_14 = sp.regress("inf ~ du", data=ph)
ex9_14_dw = sp.estat(ex9_14, "dwatson", print_results=False)["statistic"]
ex9_14_robust = sp.regress("inf ~ du", data=ph, robust="hc1")
ex9_14_newey = sp.regress("inf ~ du", data=ph, robust="hac", hac_lags=4, hac_small=True)
phillips_nls = sp.nls("inf ~ {b1}*(1-{rho}) + {b2}*du + {rho}*inf_1 - {rho}*{b2}*du_1",
                    data=ph.dropna(subset=["inf_1", "du_1"]), start={"b1": 0.5, "rho": 0.5, "b2": -0.5})
ex9_15_fgls = sp.prais("inf ~ du", data=ph, time="t", method="corc", twostep=True)
ex9_15_fgls_rho = ex9_15_fgls.model_info.get("rho")
ml = sp.arima(ph.inf, order=(1, 0, 0), exog=ph[["du"]], trend="c")
ex9_15_ml_mean = Fit(ml.params[["du", "const"]], ml.std_errors[["du", "const"]], nobs=len(ph))
ex9_15_ml_ar = Fit(ml.params[["ar.L1"]], ml.std_errors[["ar.L1"]], nobs=len(ph))
print(sp.regtable(ex9_14, ex9_14_newey, ex9_15_fgls, model_labels=["OLS", "HAC(4)", "Cochrane-Orcutt"]))
print(phillips_nls.summary())
# (compare.py sets aside a parameter called "rho" as an auxiliary one, so the
# parameters are compared under other names)
ex9_15_nls = Fit(phillips_nls.params.rename(lambda k: f"{k}_"),
                 phillips_nls.std_errors.rename(lambda k: f"{k}_"), nobs=int(phillips_nls.nobs))

# %% [markdown]
# ## Example 9.16 — A consumption function and its multipliers
#
# ```stata
# reg D.cons L.D.cons D.y
# estat bgodfrey, lags(1/4)
# ```

# %%
ci = tsdata("cons_inc", {"cons": 1, "y": 1})
ci["dcons"], ci["dy"] = ci.cons - ci.cons_1, ci.y - ci.y_1
ci["dcons_1"] = sp.lag(ci, "dcons", 1, time="t")
ex9_16 = sp.regress("dcons ~ dcons_1 + dy", data=ci)
for k in range(1, 5):
    globals()[f"ex9_16_bg{k}"] = sp.estat(ex9_16, "bgodfrey", lags=k, print_results=False)["statistic"]
ex9_16_total = ex9_16.params["dy"] / (1 - ex9_16.params["dcons_1"])
print(f"impact multiplier {ex9_16.params['dy']:.4f}, total multiplier {ex9_16_total:.4f}")

# %% [markdown]
# ## Example 9.17 — Multipliers of an ARDL(2,1) for Okun's law

# %%
ex9_17 = sp.regress("du ~ du_1 + du_2 + g + g_1", data=okun)
b = ex9_17.params
mult = [b["g"], b["g"] * b["du_1"] + b["g_1"]]
for k in range(2, 12):
    mult.append(mult[-1] * b["du_1"] + mult[-2] * b["du_2"])
for k, m in enumerate(mult, start=1):
    globals()[f"ex9_17_mult{k}"] = m
fig, ax = plt.subplots(figsize=(7, 3.5))
ax.plot(range(12), mult, marker="o")
ax.set(xlabel="lag", ylabel="multiplier", title="Figure 9.10: delay multipliers of g on du")
plt.show()

_ml = ("ML: StatsPAI's maximum is slightly higher than Stata's (log likelihood -89.10748040 "
       "against -89.10748114, both evaluated with the exact AR(1) likelihood): Stata's arima "
       "stops a little short of the maximum")
PARITY_NOTES = {"ex9_15_ml_mean": _ml, "ex9_15_ml_ar": _ml}
