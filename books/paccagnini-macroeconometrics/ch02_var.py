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
# # Chapter 2 — VAR models
#
# Paccagnini, *Macroeconometrics*, Chapter 2, the author's
# `all_examples_VAR.py`, with StatsPAI. The data are FRED-QD, vintage
# 2026-01, as published with the code: real GDP growth and CPI inflation
# (annualised log differences) and the Federal funds rate, 264 quarters;
# log real consumption and log real disposable income, 265 quarters. Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | Book (statsmodels) | StatsPAI | Stata |
# |---|---|---|
# | `VAR(data).select_order(12)` | `sp.varsoc(data, vars, maxlag=12)` | `varsoc ..., maxlag(12)` |
# | `VAR(data).fit(1)` | `sp.var(data, vars, lags=1)` | `var ..., lags(1)` |
# | `grangercausalitytests(data[[x, y]], 1)` | `sp.regress("x ~ L.x + L.y")`, $F = t^2$ | `regress x L.x L.y` + `test L.y` |
# | `coint_johansen(data, 1, 1)` | `sp.johansen(data, lags=1, trend=...)` (lagged differences) | `vecrank ..., lags(2) trend(...)` |
# | `var_result.irf(20).irfs` | `sp.irf(v, 20, orthogonal=False)` | `irf create` + `irf table irf` |
#
# **Where the numbers differ from the book's.**
#
# * The book's sample dates are shifted: it labels the first growth rate
#   1960Q2, but the spreadsheet rows it reads start in 1959Q3, so the VAR
#   sample is 1959Q4–2025Q3. The numbers are unaffected.
# * statsmodels' `select_order` uses $\ln|\hat\Sigma| + 2pK^2/T$ etc.;
#   `sp.varsoc`, like Stata's `varsoc`, reports Lütkepohl's
#   likelihood-based criteria. The levels differ, the ranking of lags is the
#   same up to near ties (the book itself notes that BIC(1) and BIC(2) are
#   within 0.0006 and fixes $p = 1$).
# * `coint_johansen(det_order=1)` detrends the data before the reduced-rank
#   regression, which is not one of Johansen's five cases, so its trace
#   statistics (24.97, 2.76) have no Stata counterpart. The book describes
#   the model it means as "linear trend in the data, constant in the
#   cointegrating relation", Stata's `trend(constant)`; the restricted-trend
#   case `trend(rtrend)` is reported as well.
#
# Original code for this chapter: [`Chapter2/`](original/Chapter2/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pa_data import qd
from pafit import Fit, scalars, ols_fit, eq_fit

pd.set_option("display.width", 160)
VARS = ["gdp_growth", "inflation", "fedfunds"]

s = qd()
s = s[s.row >= 5].reset_index(drop=True)  # the book's df.iloc[5:], 1959Q3 on
macro = pd.DataFrame({"q": s.q,
                      "gdp_growth": 400 * np.log(s.GDPC1).diff(),
                      "inflation": 400 * np.log(s.CPIAUCSL).diff(),
                      "fedfunds": s.FEDFUNDS}).dropna().reset_index(drop=True)
coint = pd.DataFrame({"q": s.q, "lc": np.log(s.PCECC96), "li": np.log(s.DPIC96)}).dropna().reset_index(drop=True)
print(len(macro), "VAR quarters;", len(coint), "cointegration quarters")

# %% [markdown]
# ## Example 1 — VAR(1): lag selection, estimates, Granger causality
#
# ```stata
# varsoc gdp_growth inflation fedfunds, maxlag(12)
# var gdp_growth inflation fedfunds, lags(1)
# ```

# %%
soc = sp.varsoc(macro, VARS, maxlag=12)
print(soc)
ex2_1_varsoc = scalars(**{f"{c}_{lag}": soc.loc[lag, c] for lag in soc.index
                          for c in ["LL", "LR", "FPE", "AIC", "HQIC", "SBIC"] if not (lag == 0 and c == "LR")})

v = sp.var(macro, VARS, lags=1)
for e in VARS:
    globals()[f"ex2_2_var_{e}"] = eq_fit(v, e)
ex2_2_stats = scalars(ll=v.log_likelihood, aic=v.aic, hqic=v.hqic, sbic=v.bic, detsig=v.det_sigma)
print(v.summary())

# %% [markdown]
# `grangercausalitytests(data[[x, y]], maxlag=1)` is the $F$ test of the
# lag of $y$ in a regression of $x$ on one lag of each, a bivariate test;
# with one restriction $F = t^2$.

# %%
lagged = macro.copy()
for x in VARS:
    lagged[f"l_{x}"] = lagged[x].shift(1)
lagged = lagged.dropna()
out = {}
for x in VARS:
    for y in VARS:
        if x == y:
            continue
        r = sp.regress(f"{x} ~ l_{x} + l_{y}", data=lagged)
        out[f"F_{y}_{x}"] = (r.params[f"l_{y}"] / r.std_errors[f"l_{y}"]) ** 2
        out[f"p_{y}_{x}"] = r.pvalues[f"l_{y}"]
ex2_3_granger = scalars(**out)
print(pd.Series(out).round(4))

# %% [markdown]
# ## Example 2 — Cointegration of consumption and income
#
# ```stata
# vecrank lc li, lags(2) trend(constant) max
# vecrank lc li, lags(2) trend(rtrend) max
# regress lc li
# ```

# %%
for tr in ("constant", "rtrend"):
    t = sp.johansen(coint, ["lc", "li"], lags=1, trend=tr, test="trace")
    m = sp.johansen(coint, ["lc", "li"], lags=1, trend=tr, test="maxeig")
    globals()[f"ex2_4_johansen_{tr}"] = scalars(
        trace0=t.test_stats[0], trace1=t.test_stats[1], max0=m.test_stats[0], max1=m.test_stats[1],
        eig1=t.eigenvalues[0], eig2=t.eigenvalues[1])
    print(tr, t.summary())
lr = sp.regress("lc ~ li", data=coint)
ex2_5_longrun = ols_fit(lr)
print(lr.params)

# %% [markdown]
# ## Example 3 — Reduced-form impulse responses and correlated innovations
#
# The responses to a one-unit reduced-form innovation (the MA
# coefficients $\Phi_h$), with asymptotic standard errors, and the
# correlation matrix of the residuals that makes them uninterpretable.
#
# ```stata
# irf create rf, set(ch02_irf) step(20)
# predict double e1, residuals equation(gdp_growth) ...
# correlate e1 e2 e3
# ```

# %%
r = sp.irf(v, 20, orthogonal=False, ci="asymptotic")
for k, path in r["irf"].items():
    imp, resp = [x.strip() for x in k.split("->")]
    idx = [f"s{h}" for h in range(1, 21)]
    globals()[f"ex2_6_irf_{imp}_{resp}"] = Fit(pd.Series(path[1:], index=idx),
                                               pd.Series(r["se"][k][1:], index=idx), nobs=int(v.n_obs))
res = pd.DataFrame(np.asarray(v.residuals() if callable(v.residuals) else v.residuals), columns=VARS)
cor = res.corr()
ex2_7_corr = scalars(**{f"{a}_{b}": cor.loc[a, b] for i, a in enumerate(VARS) for b in VARS[i + 1:]})
print(cor.round(3))
