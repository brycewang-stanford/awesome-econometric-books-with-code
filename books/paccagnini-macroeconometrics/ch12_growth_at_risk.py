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
# # Chapter 12 — Quantile regression and growth-at-risk
#
# Paccagnini, *Macroeconometrics*, Chapter 12 (Section 12.7), the author's
# `empircal_example_gar_final_portable.py`: four-quarter-ahead GDP growth
# on current growth, inflation (both four-quarter log changes × 100) and
# the quarterly average of the Chicago Fed NFCI, 1971Q1–2024Q3 (215
# quarters), at seven quantiles and by OLS (eq. 12.9, Tables 12.3–12.4).
# Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# | Book (statsmodels) | StatsPAI | Stata |
# |---|---|---|
# | `smf.quantreg(...).fit(q)` | `sp.qreg(data, formula, quantile=q)` | `qreg ..., quantile(q)` |
# | `smf.ols` | `sp.regress` | `regress` |
#
# **Standard errors.** statsmodels' `QuantReg` reports kernel
# (Epanechnikov, Hall–Sheather bandwidth) sandwich standard errors, which
# neither StatsPAI nor Stata computes; `sp.qreg` and `qreg` report Stata's
# default iid standard errors, so the coefficients match the book and the
# standard errors do not.
#
# Original code for this chapter: [`Chapter_12/`](original/Chapter_12/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pa_data import fred3, nfci
from pafit import Fit, scalars, ols_fit

pd.set_option("display.width", 160)
f3 = fred3()
w = nfci()
w["q"] = [(d.year - 1960) * 4 + (d.month - 1) // 3 for d in pd.to_datetime(w.observation_date)]
nq = w.groupby("q").NFCI.mean().rename("nfci")
d = f3[["q", "GDPC1", "GDPDEF"]].merge(nq, left_on="q", right_index=True, how="left")
d["gdp_growth"] = 100 * np.log(d.GDPC1).diff(4)
d["inflation"] = 100 * np.log(d.GDPDEF).diff(4)
d["gdp_forward"] = d.gdp_growth.shift(-4)
d = d[(d.q >= 44) & (d.q <= 258)].dropna(subset=["gdp_growth", "inflation", "nfci", "gdp_forward"]).reset_index(drop=True)
print(len(d), "quarters")
print(d[["gdp_growth", "inflation", "nfci"]].describe().round(2))
ex12_1_summ = scalars(**{f"{x}_{s}": getattr(d[x], s)() for x in ("gdp_growth", "inflation", "nfci", "gdp_forward")
                         for s in ("mean", "std")})

FORMULA = "gdp_forward ~ gdp_growth + inflation + nfci"
X = ["gdp_growth", "inflation", "nfci"]
QS = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95]
fits = {}
for q in QS:
    r = sp.qreg(d, FORMULA, quantile=q)
    fits[q] = r
    p, s = r.params, r.std_errors
    globals()[f"ex12_2_q{int(q * 100):02d}"] = Fit(pd.Series(p[X + ["Intercept"]].to_numpy(), index=X + ["const"]),
                                                   pd.Series(s[X + ["Intercept"]].to_numpy(), index=X + ["const"]),
                                                   nobs=len(d))
ex12_2_ols = ols_fit(sp.regress(FORMULA, data=d), X)
print(pd.DataFrame({f"tau={q}": fits[q].params[["Intercept"] + X] for q in QS}).round(3))

# %% [markdown]
# Table 12.4: the share of quarters in which growth fell below the fitted
# quantile, and the growth-at-risk of the last quarter (2024Q3). A
# quantile regression interpolates $k = 4$ observations exactly; whether
# rounding puts them a hair above or below the fit decides the book's
# strict "<", so those points are counted as not below (a margin of
# $10^{-8}$) on both sides.

# %%
Xm = np.column_stack([np.ones(len(d)), d[X].to_numpy()])
cov, last = {}, {}
for q in QS:
    b = fits[q].params[["Intercept"] + X].to_numpy()
    fit = Xm @ b
    cov[f"below_{int(q * 100):02d}"] = np.mean(d.gdp_forward < fit - 1e-8)
    last[f"gar_{int(q * 100):02d}"] = fit[-1]
ex12_3_coverage = scalars(**cov)
ex12_3_last = scalars(**last)
print(pd.Series(cov).round(3).to_dict(), pd.Series(last).round(3).to_dict(), sep="\n")
