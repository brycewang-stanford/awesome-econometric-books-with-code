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
# # Chapter 7 — Single-equation methods
#
# Pfaff, *Analysis of Integrated and Cointegrated Time Series with R* (2nd
# ed., 2008), Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# the Engle–Granger two-step method for UK consumption, income and wealth
# (listings 7-1 and 7-2). Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(lc ~ li + lw)` | `sp.regress("lc ~ li + lw", data)` | `regress lc li lw` |
# | `ur.df(resid, lags=1, type="none")` | `sp.unitroot(e, test="adf", trend="n", lags=1)` | `dfuller e, noconstant lags(1)` |
# | (the same, one call) | `sp.engle_granger(data, ["lc","li","lw"], lags=1)` | — |
# | `tseries::jarque.bera.test(e)` | `scipy.stats.jarque_bera(e)` | from `summarize e, detail` |
# | `lm(lc.d ~ error.ecm1 + lc.d1 + li.d1 + lw.d1)` | `sp.regress(...)` | `regress D.lc L.e LD.lc LD.li LD.lw` |
#
# **The book's numbers.** Same data (urca's `Raotbl3`) and the same window,
# 1967 Q2 – 1991 Q2, so the statistics are the book's. The Dickey–Fuller
# critical values do not apply to residuals of an estimated cointegrating
# regression; the book compares the τ statistics with MacKinnon's
# Engle–Granger values.
#
# **Not covered.** The Phillips–Ouliaris Pu and Pz tests (`ca.po`, listing
# 7-3): StatsPAI has no Phillips–Ouliaris test and Stata no built-in
# command. The Jarque–Bera statistic is plain SciPy: StatsPAI has no
# single-series Jarque–Bera test.
#
# Original code for this chapter: [`Rcode-7-1.R`](original/inst/book-ex/Rcode-7-1.R),
# [`Rcode-7-2.R`](original/inst/book-ex/Rcode-7-2.R) and
# [`Rcode-7-3.R`](original/inst/book-ex/Rcode-7-3.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from urca_data import read
from pffit import reg, scalars

rao = read("Raotbl3")
uk = rao.loc["1967.2":, ["lc", "li", "lw"]].reset_index(drop=True)   # window(start=c(1967,2))
print(len(uk), "quarters")

# %% [markdown]
# ## 7.1 — Long-run relationships and the residual tests (listing 7-1)
#
# ```stata
# keep if obs >= 3                   // 1967q2 on
# regress lc li lw
# predict e_lc, residuals
# dfuller e_lc, noconstant lags(1)
# summarize e_lc, detail             // JB = N/6 (S^2 + (K-3)^2/4)
# ```

# %%
eqs = {"lc": ["li", "lw"], "li": ["lc", "lw"], "lw": ["li", "lc"]}
resid = {}
for y, xs in eqs.items():
    r = sp.regress(f"{y} ~ " + " + ".join(xs), data=uk)
    globals()[f"ex7_1_{y}"] = reg(r, xs)
    resid[y] = np.asarray(r.residuals(), float)
    adf = sp.unitroot(resid[y], test="adf", trend="n", lags=1)
    jb = stats.jarque_bera(resid[y])
    globals()[f"ex7_1_{y}_tests"] = scalars(tau=adf.statistic, jb=jb.statistic, N=adf.n_obs)
    print(r.summary() if y == "lc" else "", f"\n{y}: tau = {adf.statistic:.4f}, JB = {jb.statistic:.4f}")

eg = sp.engle_granger(uk, ["lc", "li", "lw"], lags=1)
ex7_1_eg = eg.test_stats[0] if np.ndim(eg.test_stats) else eg.test_stats
print(eg.summary())

# %% [markdown]
# ## 7.2 — Error-correction models (listing 7-2)
#
# The first differences regressed on the lagged residual of the long-run
# relationship and the lagged differences, 1967 Q4 – 1991 Q2.
#
# ```stata
# regress D.lc L.e_lc LD.lc LD.li LD.lw
# regress D.li L.e_li LD.lc LD.li LD.lw
# ```

# %%
d = uk.diff()
ecm = pd.DataFrame({"lc_d": d.lc, "li_d": d.li, "lw_d": d.lw,
                    "lc_d1": d.lc.shift(1), "li_d1": d.li.shift(1), "lw_d1": d.lw.shift(1),
                    "error_ecm1": pd.Series(resid["lc"]).shift(1),
                    "error_ecm2": pd.Series(resid["li"]).shift(1)}).dropna().reset_index(drop=True)
X = ["lc_d1", "li_d1", "lw_d1"]
r1 = sp.regress("lc_d ~ error_ecm1 + " + " + ".join(X), data=ecm)
r2 = sp.regress("li_d ~ error_ecm2 + " + " + ".join(X), data=ecm)
ex7_2_ecm1 = reg(r1, ["error_ecm1"] + X)
ex7_2_ecm2 = reg(r2, ["error_ecm2"] + X)
print(r1.summary())
