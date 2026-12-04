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
# # Chapter 3 — Local projections versus VARs
#
# Paccagnini, *Macroeconometrics*, Chapter 3, the author's
# `jorda_lp_figure.py`: Jordà (2005) local projections against VAR(4) and
# VAR(1) impulse responses to the Federal funds rate, U.S. quarterly data
# 1960Q1–2007Q4. The data are the author's FRED files (`GDPC1.xlsx`,
# `GDPDEF.xlsx`, `FEDFUNDS.xlsx`). Stata reference:
# [`stata/ch03.do`](stata/ch03.do).
#
# | Book (statsmodels) | StatsPAI | Stata |
# |---|---|---|
# | `hpfilter(log_gdp, 1600)` | `sp.tsfilter(x, method="hp", smooth=1600)` | `tsfilter hp ..., smooth(1600)` |
# | `VAR(df).fit(4).irf(20)` | `sp.var(..., lags=4)`, `sp.irf(v, 20, orthogonal=False)` | `var`, `irf create`, `irf` |
# | `OLS(...).fit(cov_type='HAC', maxlags=L)` | `sp.regress(..., robust="hac", hac_lags=L, hac_small=False)` | `newey ..., lag(L)` × $\sqrt{(N-K)/N}$ |
#
# The book's figure labels the VAR responses "Cholesky", but the code plots
# `irf.irfs`, the responses to a one-unit *reduced-form* innovation in the
# funds rate; that is what is reproduced. statsmodels' HAC covariance has no
# small-sample factor, `sp.regress(..., robust="hac", hac_small=False)` neither (`robust="newey"` is Stata's `newey`, with it); Stata's
# `newey` multiplies by $N/(N-K)$, which the do-file undoes.
#
# Original code for this chapter: [`Chapter3/`](original/Chapter3/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pa_data import fred3
from pafit import Fit, scalars

pd.set_option("display.width", 160)
VARS = ["output_gap", "inflation", "fed_funds"]

d = fred3().dropna().reset_index(drop=True)  # the inner merge: 1954Q3 on
d["log_gdp"] = 100 * np.log(d.GDPC1)
d["output_gap"] = sp.tsfilter(d.log_gdp.to_numpy(), method="hp", smooth=1600).cycle
d["inflation"] = (100 * np.log(d.GDPDEF)).diff(4)
d["fed_funds"] = d.FEDFUNDS
s = d[(d.date >= "1960-01-01") & (d.date <= "2007-12-31")][["q"] + VARS].dropna().reset_index(drop=True)
print("T =", len(s))
ex3_1_summ = scalars(**{f"{x}_{st}": getattr(s[x], st)() for x in VARS for st in ("mean", "std", "min", "max")})
print(s[VARS].describe().round(2))

# %% [markdown]
# ## VAR(4) and VAR(1) responses to a funds-rate innovation
#
# ```stata
# var output_gap inflation fed_funds, lags(1/4)
# irf create var4, set(ch03_irf) step(20)
# ```

# %%
v4 = sp.var(s, VARS, lags=4)
v1 = sp.var(s, VARS, lags=1)
ex3_2_var4_ic = scalars(aic=v4.aic, sbic=v4.bic, ll=v4.log_likelihood)
ex3_2_var1_ic = scalars(aic=v1.aic, sbic=v1.bic, ll=v1.log_likelihood)
H = 20
for tag, v in (("var4", v4), ("var1", v1)):
    r = sp.irf(v, H, orthogonal=False, ci="asymptotic")
    for resp in VARS:
        k = f"fed_funds -> {resp}"
        idx = [f"h{h}" for h in range(1, H + 1)]
        globals()[f"ex3_3_{tag}_{resp}"] = Fit(pd.Series(r["irf"][k][1:], index=idx),
                                               pd.Series(r["se"][k][1:], index=idx), nobs=int(v.n_obs))

# %% [markdown]
# ## Local projections
#
# For each horizon $h = 0, \dots, 20$: $y_{t+h}$ on the funds rate at $t$,
# four lags of all three variables and a constant, with Newey–West
# standard errors with $\max(h+1, 4)$ lags. Leads and lags stay inside the
# 1960–2007 sample, as in the book.
#
# ```stata
# newey F`h'.y fed_funds L(1/4).(output_gap inflation fed_funds), lag(`L')
# ```

# %%
lagged = s.copy()
ctrl = []
for x in VARS:
    for l in range(1, 5):
        lagged[f"{x}_l{l}"] = s[x].shift(l)
        ctrl.append(f"{x}_l{l}")


def lp(resp):
    b, se = {}, {}
    for h in range(H + 1):
        dd = lagged.assign(lead=s[resp].shift(-h))
        r = sp.regress("lead ~ fed_funds + " + " + ".join(ctrl), data=dd,
                       robust="hac", hac_lags=max(h + 1, 4), hac_small=False)
        b[f"h{h}"], se[f"h{h}"] = r.params["fed_funds"], r.std_errors["fed_funds"]
    return Fit(pd.Series(b), pd.Series(se))


for resp in VARS:
    globals()[f"ex3_4_lp_{resp}"] = lp(resp)
# at h = 0 the own response of the funds rate is a regression of a variable on
# itself: coefficient 1, standard error 0 up to rounding; it is not compared
ff0 = ex3_4_lp_fed_funds
ex3_4_lp_fed_funds = Fit(ff0.params.drop("h0"), ff0.std_errors.drop("h0"))
print(pd.DataFrame({"LP output gap": ex3_4_lp_output_gap.params, "LP inflation": ex3_4_lp_inflation.params, "LP funds rate": ff0.params,
                    "VAR(4) output gap": np.r_[np.nan, ex3_3_var4_output_gap.params]}).iloc[[0, 4, 8, 12, 16, 20]].round(4))
