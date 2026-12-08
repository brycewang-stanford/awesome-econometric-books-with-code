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
# # Chapter 4 — Models with trend
#
# Enders, *Applied Econometric Time Series* (4th ed., 2015), Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do). Example ids carry the page
# of the author's RATS program (`sec4_210_...` follows
# `AETS4p210(AllExamplesWithRGDP).RPF`).
#
# | RATS | StatsPAI | Stata |
# |---|---|---|
# | `linreg` (Dickey–Fuller regressions) | `sp.regress` | `regress` |
# | `exclude` (the φ statistics) | `sp.test` | `test` |
# | `@uradf(det=trend)` | `sp.unitroot(test="adf", trend="ct", lags=)` | `dfuller, trend lags()` |
# | `@erstest(det=trend)` | `sp.unitroot(test="dfgls", trend="ct", lags=)` | `dfgls, trend maxlag()` |
# | `@hpfilter` | `sp.tsfilter(method="hp", smooth=1600)` | `tsfilter hp` |
# | `corr(partials=)` | `sp.corrgram` | `corrgram` |
#
# **How these numbers compare with the book's.** The regressions are
# ordinary least squares on both sides and need no comment. RATS's
# `@hegyqnew` and `@perron` procedures are not used; the HEGY and Perron
# regressions the programs also write out by hand are.
#
# **Not covered.** The simulated trends of Figure 4.2 (plots); Perron's and
# Zivot–Andrews's tests with an unknown break (`@perronbreaks`; the
# known-break Perron regression is covered); the automatic lag searches of
# `@urauto` (the regressions at the lags it picks are covered); the
# IPS panel test itself (the book averages the eight country t statistics,
# reproduced here; Stata's `xtunitroot ips` with a lag length per country is
# not the same statistic); the 24-step forecast of the cubic trend (a
# deterministic extrapolation).
#
# Original code for this chapter:
# [`AETS4p210(AllExamplesWithRGDP).RPF`](original/TextExamples/AETS4p210(AllExamplesWithRGDP).RPF),
# [`AETS4p219.RPF`](original/TextExamples/AETS4p219.RPF),
# [`AETS4p226.RPF`](original/TextExamples/AETS4p226.RPF),
# [`AETS4p234.RPF`](original/TextExamples/AETS4p234.RPF),
# [`AETS4p245.RPF`](original/TextExamples/AETS4p245.RPF),
# [`AETS4p254.RPF`](original/TextExamples/AETS4p254.RPF)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aets_data import frame
from aetsfit import corrgram_fit, lagged, lb, scalars, test_fit

PARITY_NOTES = {}


def ols(y, X, data):
    return sp.regress(f"{y} ~ " + " + ".join(X), data=data)


def ftest(r, terms):
    return test_fit(sp.test(r, [f"{t}=0" for t in terms]))


# %% [markdown]
# ## Pages 210–216 — Real GDP (`rgdp`)
#
# ```
# set trend = t ; set t2 = t^2 ; set t3 = t^3
# lin(define=cubic) rgdp / resids ; # constant trend t2 t3
# cor(number=24,partial=partial,qstats,span=4) resids
# log rgdp / ly ; dif ly / dly ; lin dly / resids ; # constant dly{1}
# lin dly ; # constant trend ly{1} dly{1} ; exc ; # ly{1} trend ; exc ; # ly{1} trend constant
# ```
#
# The cubic trend, the autocorrelations of its residuals and of the growth
# rate, the AR(1) of growth, and the Dickey–Fuller regression with its
# φ₃ (trend and lagged level zero) and φ₂ (constant too) statistics.

# %%
g = frame("rgdp")
g["trend"] = np.arange(1, len(g) + 1, dtype=float)
g["t2"] = g.trend ** 2
g["t3"] = g.trend ** 3
sec4_210_cubic = ols("rgdp", ["trend", "t2", "t3"], g)
b = sec4_210_cubic.params
e = g.rgdp - (b["Intercept"] + b["trend"] * g.trend + b["t2"] * g.t2 + b["t3"] * g.t3)
sec4_210_acf_detrended = corrgram_fit(e, 24)
g["ly"] = np.log(g.rgdp)
g["dly"] = g.ly.diff()
g = pd.concat([g, lagged(g.ly, [1]), lagged(g.dly, range(1, 5))], axis=1)
sec4_210_acf_dly = corrgram_fit(g.dly, 24)
sec4_210_ar1 = ols("dly", ["dly_l1"], g)
b = sec4_210_ar1.params
sec4_210_ar1_q = lb((g.dly - b["Intercept"] - b["dly_l1"] * g.dly_l1).dropna(), [4, 8, 12], model_df=1)
sec4_210_df = ols("dly", ["trend", "ly_l1", "dly_l1"], g)
sec4_210_phi3 = ftest(sec4_210_df, ["ly_l1", "trend"])
sec4_210_phi2 = ftest(sec4_210_df, ["ly_l1", "trend", "Intercept"])
print(sec4_210_cubic.summary(), sec4_210_df.summary(), sec4_210_phi3, sec4_210_phi2, sep="\n\n")

# %% [markdown]
# The general-to-specific lag search: start with four lagged differences,
# drop the last while it is not significant at 5%:
#
# ```
# com lags = 5, signif = 0.10
# while signif > 0.05 { com lags = lags - 1 ; lin dly ; # constant trend ly{1} dly{1 to lags}
#    exclude ; # dly{lags} ; com signif = %signif ; if lags==1 ; com signif = 0.01 }
# ```

# %%
lags = 5
signif = 0.10
while signif > 0.05:
    lags -= 1
    X = ["trend", "ly_l1"] + [f"dly_l{k}" for k in range(1, lags + 1)]
    r = ols("dly", X, g)
    signif = sp.test(r, [f"dly_l{lags}=0"])["pvalue"]
    if lags == 1:
        signif = 0.01
sec4_210_gts = r
sec4_210_gts_lags = float(lags)
print(f"lags chosen: {lags}")
print(r.summary())

# %% [markdown]
# The ADF and DF-GLS (Elliott–Rothenberg–Stock) tests of the log of real
# GDP with a trend and one lagged difference (`@uradf`, `@erstest(lags=1)`;
# Stata `dfuller ly, trend lags(1)` and `dfgls ly, trend maxlag(1)`).

# %%
ly = g.ly.to_numpy()
sec4_210_adf = sp.unitroot(ly, test="adf", trend="ct", lags=1).statistic
sec4_210_dfgls = sp.unitroot(ly, test="dfgls", trend="ct", lags=1).statistic
print(sec4_210_adf, sec4_210_dfgls)

# %% [markdown]
# ## Page 219 — Choosing the lag length (`laglength`)
#
# ```
# do lags = 1,4
#   lin(noprint) dy 6 * ; # constant time y{1} dy{1 to lags}
#   exc ; # constant time y{1} ; exc ; # time y{1}
# end do lags
# ```
#
# The Dickey–Fuller regression with 1 to 4 lagged differences on a common
# sample (observation 6 on), with the φ₂ and φ₃ statistics.

# %%
ll = frame("laglength")
ll["dy"] = ll.y.diff()
ll = pd.concat([ll, lagged(ll.y, [1]), lagged(ll.dy, range(1, 5))], axis=1)
sub = ll.iloc[5:]
for k in range(1, 5):
    r = ols("dy", ["time", "y_l1"] + [f"dy_l{j}" for j in range(1, k + 1)], sub)
    globals()[f"sec4_219_lags{k}"] = r
    globals()[f"sec4_219_lags{k}_phi2"] = ftest(r, ["Intercept", "time", "y_l1"])
    globals()[f"sec4_219_lags{k}_phi3"] = ftest(r, ["time", "y_l1"])
print(sec4_219_lags4.summary())

# %% [markdown]
# ## Pages 226–228 — Seasonal unit roots in M1 (`quarterly`)
#
# The HEGY regression written out by hand:
#
# ```
# set y1 = lx + lx{1} + lx{2} + lx{3} ; set y2 = -(lx - lx{1} + lx{2} - lx{3})
# set y3 = -(lx - lx{2}) ; set y4 = lx - lx{4}
# lin y4 ; # constant time y1{1} y2{1} y3{1 2} y4{1 to 10} ; exc ; # y3{1 2}
# lin y4 ; # constant sea{0 to 2} time y1{1} y2{1} y3{1 2} y4{1 to 8}
# exc ; # y3{1 2} ; exc ; # sea{0 to 2}
# ```
#
# RATS's `seasonal` dummy is 1 in the fourth quarter; `sea{0 to 2}` are
# dummies for the fourth, first and second quarters.

# %%
q = frame("quarterly")
lx = np.log(q.m1nsa)
h = pd.DataFrame({"y1": lx + lx.shift(1) + lx.shift(2) + lx.shift(3),
                  "y2": -(lx - lx.shift(1) + lx.shift(2) - lx.shift(3)),
                  "y3": -(lx - lx.shift(2)), "y4": lx - lx.shift(4)})
qtr = np.arange(len(q)) % 4 + 1
h["time"] = np.arange(1, len(q) + 1, dtype=float)
h["s4"], h["s1"], h["s2"] = (qtr == 4) * 1.0, (qtr == 1) * 1.0, (qtr == 2) * 1.0
h = pd.concat([h, lagged(h.y1, [1]), lagged(h.y2, [1]), lagged(h.y3, [1, 2]), lagged(h.y4, range(1, 11))], axis=1)
X = ["time", "y1_l1", "y2_l1", "y3_l1", "y3_l2"] + [f"y4_l{k}" for k in range(1, 11)]
sec4_226_hegy = ols("y4", X, h)
sec4_226_hegy_f = ftest(sec4_226_hegy, ["y3_l1", "y3_l2"])
X = ["s4", "s1", "s2", "time", "y1_l1", "y2_l1", "y3_l1", "y3_l2"] + [f"y4_l{k}" for k in range(1, 9)]
sec4_226_hegy_sea = ols("y4", X, h)
sec4_226_hegy_sea_f = ftest(sec4_226_hegy_sea, ["y3_l1", "y3_l2"])
sec4_226_hegy_sea_fs = ftest(sec4_226_hegy_sea, ["s4", "s1", "s2"])
print(sec4_226_hegy_sea.summary())

# %% [markdown]
# ## Pages 234–236 — A unit root with a structural break (`break`)
#
# ```
# dif y / dy ; lin dy ; # constant y{1} ; lin dy ; # constant y{1} trend
# set dummy = %if(t.le.50,0,1) ; set pulse = %if(t==51,1,0)
# linreg y ; # constant dummy trend pulse y{1} ; test ; # 5 ; # 1
# ```
#
# Perron's regression with a level shift and a pulse at the known break
# (observation 51), and the t test that the coefficient of the lagged level
# is one.

# %%
br = frame("break")
br["y"] = br.y1
br["dy"] = br.y.diff()
br["y_l1"] = br.y.shift(1)
br["trend"] = np.arange(1, len(br) + 1, dtype=float)
br["dummy"] = (br.trend > 50) * 1.0
br["pulse"] = (br.trend == 51) * 1.0
sec4_234_acf_y = corrgram_fit(br.y, 6, pac=False)
sec4_234_acf_dy = corrgram_fit(br.dy, 6, pac=False)
sec4_234_df = ols("dy", ["y_l1"], br)
sec4_234_df_trend = ols("dy", ["y_l1", "trend"], br)
sec4_234_perron = ols("y", ["dummy", "trend", "pulse", "y_l1"], br)
sec4_234_perron_test = test_fit(sp.test(sec4_234_perron, ["y_l1=1"]))
print(sec4_234_perron.summary())

# %% [markdown]
# ## Pages 245–247 — Panel unit roots in real exchange rates (`panel`)
#
# ```
# com lags = ||5,6,3,1,3,1,1,3||
# dofor i = australia canada ... us
#   log [series]i / lx ; dif lx / dlx ; lin dlx ; # lx{1} dlx{1 to lags(1,i)} constant
# end dofor
# set aver = (log(australia)+...+log(US))/8 ; set lx = log([series]i) - aver ...
# ```
#
# The Dickey–Fuller regression of each country with the lag length the
# book chose, then the same after removing the cross-section mean of the
# logs (the common time effect); the IPS statistic averages the eight t
# statistics of the lagged level.

# %%
pn = frame("panel")
countries = ["australia", "canada", "france", "germany", "japan", "netherlands", "uk", "us"]
plags = dict(zip(countries, [5, 6, 3, 1, 3, 1, 1, 3]))
aver = np.log(pn[countries]).mean(axis=1)
tstats = {"raw": [], "demeaned": []}
for kind in ("raw", "demeaned"):
    for c in countries:
        x = np.log(pn[c]) - (aver if kind == "demeaned" else 0)
        d = pd.DataFrame({"dlx": x.diff()})
        d = pd.concat([d, lagged(x.rename("lx"), [1]), lagged(d.dlx, range(1, plags[c] + 1))], axis=1)
        r = ols("dlx", ["lx_l1"] + [f"dlx_l{k}" for k in range(1, plags[c] + 1)], d)
        globals()[f"sec4_245_{c}" + ("_dm" if kind == "demeaned" else "")] = r
        tstats[kind].append(r.params["lx_l1"] / r.std_errors["lx_l1"])
sec4_245_tbar = float(np.mean(tstats["raw"]))
sec4_245_tbar_dm = float(np.mean(tstats["demeaned"]))
print(pd.DataFrame(tstats, index=countries), sec4_245_tbar, sec4_245_tbar_dm)

# %% [markdown]
# ## Page 254 — The Hodrick–Prescott filter (`real`)
#
# ```
# set trgdp = rgdp/1000. ; @hpfilter trgdp / hp_rgdp   (also consumption and investment)
# ```
#
# Stata: `tsfilter hp c = trgdp, trend(hp) smooth(1600)`. Compared: the
# trend at the first, middle and last quarter and the sum of the squared
# cycle.

# %%
real = frame("real")
for name, col in {"rgdp": "rgdp", "rcons": "rcons", "rinv": "rinv"}.items():
    f = sp.tsfilter(real[col].to_numpy() / 1000.0, method="hp", smooth=1600)
    tr = np.asarray(f.trend, float)
    cy = np.asarray(f.cycle, float)
    globals()[f"sec4_254_hp_{name}"] = scalars(trend1=tr[0], trend132=tr[131], trend264=tr[-1],
                                               ssc=float(np.sum(cy ** 2)))
print(sec4_254_hp_rgdp)
