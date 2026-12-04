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
# # Chapter 13 — VEC and VAR Models
#
# Colonescu, *Principles of Econometrics with R*, Chapter 13, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# `tseries::adf.test(x)` uses `trunc((n - 1)^(1/3))` lags with a constant
# and a trend: `sp.unitroot(x, test="adf", trend="ct", lags=k)` (Stata
# `dfuller x, trend lags(k)`). `vars::VAR(cbind(Dc, Dy))` (one lag, a
# constant) is `sp.var(data, ["Dc", "Dy"], lags=1, se_df="r")`: R's
# `lm()` standard errors divide by `T - k`, as Stata's `var, dfk`. Its
# orthogonalized impulse responses `irf(varfit)` (10 steps) are `sp.irf`
# and `fevd(varfit)` is `VARResult.fevd`; both use the same
# degrees-of-freedom-corrected residual covariance (Stata's `irf create`
# after `var, dfk`). The bootstrap bands of `vars::irf` are random and are
# not compared.
#
# Original code for this chapter:
# [`ch13_vec-and-var-models.R`](original/ch13_vec-and-var-models.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from rp_data import read_data
from rpfit import Fit, scalars


def adf(x):
    x = pd.Series(x).dropna()
    return sp.unitroot(x, test="adf", trend="ct", lags=int((len(x) - 1) ** (1 / 3))).statistic


# %% [markdown]
# ## 13.2 Estimating a VEC model
#
# Real GDP of the USA and Australia: ADF tests of the levels and the
# differences, the cointegrating regression `aus ~ usa - 1`, the
# Dickey–Fuller regression of its residuals, and the two error-correction
# equations `d(aus) ~ L(ehat)` and `d(usa) ~ L(ehat)`.

# %%
gdp = read_data("gdp")
sec13_2_adf = scalars(usa=adf(gdp.usa), aus=adf(gdp.aus), dusa=adf(gdp.usa.diff()), daus=adf(gdp.aus.diff()))
sec13_2_cint1 = sp.regress("aus ~ usa - 1", data=gdp)
g = gdp.assign(ehat=np.asarray(sec13_2_cint1.residuals()))
g["Lehat"] = g.ehat.shift(1)
g["Dehat"] = g.ehat.diff()
g["Daus"], g["Dusa"] = g.aus.diff(), g.usa.diff()
sec13_2_cint2 = sp.regress("Dehat ~ Lehat - 1", data=g)
sec13_2_vecaus = sp.regress("Daus ~ Lehat", data=g)
sec13_2_vecusa = sp.regress("Dusa ~ Lehat", data=g)
print(sec13_2_adf.params, sec13_2_cint1.params, sec13_2_vecaus.params, sec13_2_vecusa.params)

# %% [markdown]
# ## 13.3 Estimating a VAR model
#
# Consumption and income (`fred`): ADF tests of the levels and the
# differences, the cointegration check `adf.test` on the residuals of
# `c ~ y`, and the VAR(1) of the differences.

# %%
fred = read_data("fred")
coint = sp.regress("c ~ y", data=fred)
sec13_3_adf = scalars(c=adf(fred.c), y=adf(fred.y), dc=adf(fred.c.diff()), dy=adf(fred.y.diff()),
                      ehat=adf(np.asarray(coint.residuals())))
sec13_3_coint = coint
d = pd.DataFrame({"Dc": fred.c.diff(), "Dy": fred.y.diff()}).dropna().reset_index(drop=True)
varfit = sp.var(d, ["Dc", "Dy"], lags=1, se_df="r")
p, s = varfit.params, varfit.std_errors
for eq in ("Dc", "Dy"):
    rows = [f"{eq}:L1.Dc", f"{eq}:L1.Dy", f"{eq}:_cons"]
    idx = [r.split(":")[1] for r in rows]
    globals()[f"sec13_3_var_{eq}"] = Fit(pd.Series(p[rows].to_numpy(), index=idx), pd.Series(s[rows].to_numpy(), index=idx))
print(varfit.summary())

# %% [markdown]
# ## 13.4 Impulse responses and variance decompositions
#
# Orthogonalized impulse responses (`Dc` ordered first) for steps 0–10,
# and the forecast-error variance decompositions for horizons 1–10.

# %%
ir = sp.irf(varfit, periods=10)["irf"]
sec13_4_irf = scalars(**{f"{k.replace(' -> ', '_')}_{h}": v for k in ("Dc -> Dc", "Dc -> Dy", "Dy -> Dc", "Dy -> Dy")
                         for h, v in enumerate(np.asarray(ir[k]))})
fe = varfit.fevd(10)
fe = fe[fe.period >= 1].sort_values(["shock", "response", "period"])
sec13_4_fevd = scalars(**{f"{r.shock}_{r.response}_{r.period}": r.fevd for r in fe.itertuples()})
print(pd.Series(sec13_4_irf.params).values.reshape(4, 11).round(5))
