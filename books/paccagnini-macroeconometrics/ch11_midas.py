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
# # Chapter 11 — Mixed frequencies: unrestricted MIDAS
#
# Paccagnini, *Macroeconometrics*, Chapter 11, the author's
# `empirical_example_midas_final_portable.py`: quarterly GDP growth
# (annualised) on the twelve most recent monthly values of the Federal funds
# rate (the three months of the current quarter and of the three previous
# quarters, most recent first), 1955Q2–2025Q3. Stata reference:
# [`stata/ch11.do`](stata/ch11.do).
#
# | Book | StatsPAI | Stata |
# |---|---|---|
# | `UnrestrictedMIDAS` (OLS on the 12 monthly lags) | `sp.regress` | `regress` |
# | R², adjusted R², $T\ln(SSR/T) + 2(K+1)$, $T\ln(SSR/T) + (K+1)\ln T$ | from the fit | `e()` |
#
# **Not ported.** The MIDAS regressions with Beta and exponential-Almon
# weights are nonlinear least squares started from fixed values with
# `scipy.optimize.minimize`, and the book's results depend on that
# optimiser. StatsPAI 1.48.0 has `sp.midas` (R `midasr`'s normalised
# weights), but Stata 18 has no MIDAS command to check it against. The mixed-frequency VAR
# (`empirical_example_mfvar*.py`) is a Bayesian state-space sampler.
#
# Original code for this chapter: [`Chapter_11/`](original/Chapter_11/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pa_data import fred3, ff_monthly
from pafit import scalars, ols_fit

f3 = fred3()
f3["gdp_growth"] = 400 * np.log(f3.GDPC1).diff()
m = ff_monthly()
m["q"] = np.floor_divide(m.t, 3)
m["k"] = m.t - 3 * m.q                      # 0, 1, 2 = first, second, third month
w = m.pivot(index="q", columns="k", values="fedfunds").dropna()
w.columns = ["m1", "m2", "m3"]
d = f3[["q", "gdp_growth"]].merge(w, left_on="q", right_index=True, how="left")
names = []
for lag in range(4):
    for k in (3, 2, 1):
        d[f"x{lag}_{k}"] = d[f"m{k}"].shift(lag)
        names.append(f"x{lag}_{k}")
d = d.iloc[4:].dropna(subset=["gdp_growth"] + names).reset_index(drop=True)
print(len(d), "quarters, from", d.q.min(), "to", d.q.max())

r = sp.regress("gdp_growth ~ " + " + ".join(names), data=d)
ex11_1_umidas = ols_fit(r, names)
T, K = len(d), len(names)
ssr = r.data_info["rss"]
ex11_1_fit = scalars(r2=r.diagnostics["R-squared"], r2_a=r.diagnostics["Adj. R-squared"],
                     aic=T * np.log(ssr / T) + 2 * (K + 1), bic=T * np.log(ssr / T) + (K + 1) * np.log(T))
print(r.summary())
