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
# # Chapter 15 — Introduction to Time Series Regression and Forecasting
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.): forecasting US
# GDP growth with autoregressions and the term spread, lag selection, breaks,
# and the box "Can You Beat the Market?", with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The authors'
# programs are in RATS; [`stata/ch15.do`](stata/ch15.do) translates them for
# the Stata reference run. RATS's robust standard errors have no N/(N−K)
# correction (`robust="hc0"`), which gives the numbers printed in the book.
#
# Original code for this chapter:
# [`Beat_Market.rpf`](original/ch15/Beat_Market.rpf) and
# [`ch15_replication_files.rpf`](original/ch15/ch15_replication_files.rpf)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sw_data import read_xlsx, stock_returns
from swfit import Fit, scalars

# %% [markdown]
# ## Box: Can You Beat the Market? Monthly excess returns, 1960–2002

# %%
s = stock_returns()
for j in range(1, 5):
    s[f"L{j}"] = s.exreturn.shift(j)
s = s[(s.year >= 1960) & (s.year <= 2002)]
for p in (1, 2, 4):
    lags = [f"L{j}" for j in range(1, p + 1)]
    r = sp.regress("exreturn ~ " + " + ".join(lags), data=s, robust="hc0")
    globals()[f"sec15_1_ar{p}"] = r
    globals()[f"sec15_1_ar{p}_fit"] = scalars(r2a=r.r2_adj)
    t = sp.test(r, " ".join(lags))
    globals()[f"sec15_1_ar{p}_F"] = scalars(F=t["statistic"], p=t["pvalue"])
    print(f"AR({p}): F test that past returns do not matter {t['statistic']:.3f} (p = {t['pvalue']:.3f})")

# %% [markdown]
# ## Data: quarterly GDP growth and the term spread
#
# Monthly interest rates and the unemployment rate are averaged within the
# quarter.

# %%
q = read_xlsx("us_macro_quarterly.xlsx")
m = read_xlsx("us_macro_monthly.xlsx")
mq = m.groupby(m.date.dt.to_period("Q"))[["GS10", "TB3MS", "UNRATE", "EXUSUK"]].mean()
q.index = q.date.dt.to_period("Q")
d = q.join(mq)
d["y"] = np.log(d.GDPC1)
d["ygrowth"] = 400 * d.y.diff()
d["rspread"] = d.GS10 - d.TB3MS
d["ln_jap_ip"] = np.log(d.JAPAN_IP)
d["trend"] = np.arange(len(d)) - (len(d.loc[:"1956Q4"]) - 1)
for j in range(1, 7):
    d[f"ygrowth_l{j}"] = d.ygrowth.shift(j)
    d[f"rspread_l{j}"] = d.rspread.shift(j)
d["dy"] = d.y.diff()
d["y_l1"] = d.y.shift()
d["dy_l1"], d["dy_l2"] = d.dy.shift(1), d.dy.shift(2)
est = d.loc["1962Q1":"2017Q3"]

fig, ax = plt.subplots(figsize=(8, 3.5))
ax.plot(d.loc["1960Q1":].index.to_timestamp(), d.loc["1960Q1":].ygrowth)
ax.set(title="Figure 15.1b: US real GDP growth", ylabel="percent, annual rate")
plt.show()

window = d.loc["1960Q1":"2017Q4", "ygrowth"]
sec15_2_stats = scalars(mean=window.mean(), var=window.var(ddof=1), N=len(window))
cg = sp.corrgram(pd.DataFrame({"g": window.to_numpy()}), "g", lags=4)
print(cg)
ac = cg["AC"].to_numpy()
sec15_2_acf = scalars(r1=ac[0], r2=ac[1], r3=ac[2], r4=ac[3])

# %% [markdown]
# ## AR(1), AR(2) and the ADL models

# %%
def fit(rhs, data=est, robust="hc0"):
    return sp.regress("ygrowth ~ " + (" + ".join(rhs) if rhs else "1"), data=data, robust=robust)


def ser(r):
    e = r.residuals()
    return float(((e ** 2).sum() / (r.nobs - len(r.params))) ** 0.5)


def named(r):
    """Stata's lag names (L.ygrowth, L2.ygrowth, ...)."""
    ren = {f"ygrowth_l{j}": ("L.ygrowth" if j == 1 else f"L{j}.ygrowth") for j in range(1, 7)}
    ren.update({f"rspread_l{j}": ("L.rspread" if j == 1 else f"L{j}.rspread") for j in range(1, 7)})
    return Fit(r.params.rename(ren), r.std_errors.rename(ren), nobs=int(r.nobs))


g17q3, g17q2 = d.loc["2017Q3", "ygrowth"], d.loc["2017Q2", "ygrowth"]
for p in (1, 2):
    r = fit([f"ygrowth_l{j}" for j in range(1, p + 1)])
    globals()[f"sec15_3_ar{p}"] = named(r)
    globals()[f"sec15_3_ar{p}_fit"] = scalars(r2a=r.r2_adj, ser=ser(r))
    fc = r.params["Intercept"] + r.params["ygrowth_l1"] * g17q3 + (r.params["ygrowth_l2"] * g17q2 if p == 2 else 0)
    globals()[f"sec15_3_ar{p}_forecast"] = scalars(f=fc)
    print(f"AR({p}) forecast of 2017:Q4 GDP growth: {fc:.3f}; actual {d.loc['2017Q4', 'ygrowth']:.3f}")
r21 = fit(["ygrowth_l1", "ygrowth_l2", "rspread_l1"])
sec15_4_adl21 = named(r21)
sec15_4_adl21_fit = scalars(r2a=r21.r2_adj, ser=ser(r21))
r22 = fit(["ygrowth_l1", "ygrowth_l2", "rspread_l1", "rspread_l2"])
sec15_4_adl22 = named(r22)
sec15_4_adl22_fit = scalars(r2a=r22.r2_adj, ser=ser(r22))
t = sp.test(r22, "rspread_l1 rspread_l2")
sec15_4_adl22_granger = scalars(F=t["statistic"], p=t["pvalue"])
print(r22.summary())

# %% [markdown]
# ## Pseudo out-of-sample forecasts from 2007:Q1

# %%
quarters = d.index


def poos(rhs, first, origin, last="2017Q3"):
    errs = {}
    for t0 in pd.period_range(origin, last, freq="Q"):
        r = sp.regress("ygrowth ~ " + " + ".join(rhs), data=d.loc[first:t0])
        nxt = d.loc[t0 + 1]
        errs[t0 + 1] = nxt.ygrowth - (r.params["Intercept"] + sum(r.params[v] * nxt[v] for v in rhs))
    return pd.Series(errs)


for p in (1, 2):
    e = poos([f"ygrowth_l{j}" for j in range(1, p + 1)], "1962Q1", "2006Q4")
    globals()[f"sec15_5_poos_ar{p}"] = scalars(mean=e.mean(), var=e.var(ddof=1))
    globals()[f"sec15_5_msfe_ar{p}"] = scalars(mean=(e ** 2).mean(), var=(e ** 2).var(ddof=1))
    print(f"AR({p}): mean forecast error {e.mean():.3f}, root MSFE {np.sqrt((e ** 2).mean()):.3f}")

# %% [markdown]
# ## Lag length selection by BIC and AIC

# %%
rows = []
for k in (1, 2):
    for p in range(7):
        rhs = [f"ygrowth_l{j}" for j in range(1, p + 1)] + ([f"rspread_l{j}" for j in range(1, p + 1)]
                                                           if k == 2 else [])
        r = fit(rhs, robust="nonrobust")
        n, nreg = int(r.nobs), len(r.params)
        ssr = float((r.residuals() ** 2).sum())
        bic, aic = np.log(ssr / n) + nreg * np.log(n) / n, np.log(ssr / n) + nreg * 2 / n
        r2 = 1 - ssr / float(((est.ygrowth - est.ygrowth.mean()) ** 2).sum())
        globals()[f"sec15_6_k{k}_p{p}"] = scalars(ssrT=ssr / n, bic=bic, aic=aic, r2=r2)
        rows.append({"model": "AR" if k == 1 else "ADL", "p": p, "BIC": bic, "AIC": aic, "R2": r2})
# without lags the R2 is zero by construction
PARITY_ZERO = {"sec15_6_k1_p0": {"r2": 1.0}, "sec15_6_k2_p0": {"r2": 1.0}}
tab = pd.DataFrame(rows)
print(tab.pivot(index="p", columns="model", values=["BIC", "AIC"]).round(3))

# %% [markdown]
# ## Unemployment and Japanese industrial production; Dickey–Fuller

# %%
sec15_7_first = sp.regress("UNRATE ~ ln_jap_ip", data=d.loc["1962Q1":"1985Q4"])
sec15_7_second = sp.regress("UNRATE ~ ln_jap_ip", data=d.loc["1986Q1":"2017Q4"])
dfr = sp.regress("dy ~ trend + y_l1 + dy_l1 + dy_l2", data=est)
ren = {"y_l1": "L.y", "dy_l1": "L.D.y", "dy_l2": "L2.D.y"}
sec15_8_df = Fit(dfr.params.rename(ren), dfr.std_errors.rename(ren), nobs=int(dfr.nobs))
print(dfr.summary())

# %% [markdown]
# ## The QLR test for a break in the forecasting relationship
#
# The intercept and the two lags of the term spread may break; the lags of
# GDP growth stay fixed. `sp.structural_break(method="sup-f", break_vars=...,
# vce="hc1")` computes exactly the book's statistic (HC1 Wald F over the
# central 70% of the sample).

# %%
cols = ["ygrowth_l1", "ygrowth_l2", "rspread_l1", "rspread_l2"]
sb = sp.structural_break(est.reset_index(drop=True), y="ygrowth", x=cols, method="sup-f", min_segment=0.15,
                         break_vars=["const", "rspread_l1", "rspread_l2"], vce="hc1")
print(sb.summary())
brk = int(np.ravel(sb.break_dates)[0])
sec15_9_qlr = scalars(qlr=float(np.ravel(sb.f_stats)[0]), break_date=(est.index[brk] - pd.Period("1960Q1", "Q")).n)

# %% [markdown]
# ## Figure 15.6 — Pseudo out-of-sample ADL(2,2) forecasts

# %%
e = poos(cols, "1981Q1", "2002Q4")
for k, (a, b) in enumerate([("2003Q1", "2017Q4"), ("2003Q1", "2007Q4"), ("2008Q1", "2017Q4"),
                            ("2008Q1", "2008Q4")], start=1):
    w = e.loc[a:b]
    globals()[f"sec15_10_err{k}"] = scalars(mean=w.mean(), sd=w.std(ddof=1))
    globals()[f"sec15_10_msfe{k}"] = scalars(mean=(w ** 2).mean())
    print(f"{a}-{b}: mean error {w.mean():.3f}, root MSFE {np.sqrt((w ** 2).mean()):.3f}")
fig, ax = plt.subplots(figsize=(8, 3.5))
actual = d.loc["2003Q1":"2017Q4", "ygrowth"]
ax.plot(actual.index.to_timestamp(), actual, label="actual")
ax.plot(actual.index.to_timestamp(), actual - e, label="forecast")
ax.legend()
ax.set_title("Figure 15.6: GDP growth and pseudo out-of-sample forecasts")
plt.show()
sec15_10_adl = named(sp.regress("ygrowth ~ " + " + ".join(cols), data=d.loc["1981Q1":"2002Q4"], robust="hc0"))
