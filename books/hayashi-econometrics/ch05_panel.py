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
# # Chapter 5 — Panel data: international differences in growth rates
#
# Hayashi, *Econometrics* (2000), Chapter 5, on the Summers–Heston (Penn
# World Table Mark 5) data of the chapter's empirical exercise: real GDP
# per capita of 125 countries, 1960–1985. With
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress y x` (pooled) | `sp.panel(df, "y ~ x", entity=, time=, method="pooled")` |
# | `xtreg y x, fe` | `sp.panel(..., method="fe")` |
# | `xtreg y x, fe vce(cluster id)` | `sp.panel(..., method="fe", cluster="id")` |
# | `xtreg y x, re` | `sp.panel(..., method="re")` |
# | `regress D.y D.x, noconstant` | `sp.panel(..., method="fd")` |
# | `hausman fe re` | `sp.hausman(fe, re)` |
#
# **What is computed.** hayashir has no code for this chapter (its page
# says, wrongly, that the chapter has no empirical section). Hayashi's
# `FIXED.ASC` arranges the data for fixed-effects estimation as rows of
# country, year $t$ (1961–1985), $y_t$ and $y_{t-1}$. The examples below
# estimate the corresponding dynamic equation
# $\log y_{it} = \alpha_i + \rho \log y_{i,t-1} + \varepsilon_{it}$
# by the estimators of the chapter (pooled OLS, fixed effects with and
# without year effects, random effects, first differences) and compare
# fixed and random effects by Hausman's test. The specification (logs, all
# 125 countries) is ours, not the book's; the book's own table is not
# reproduced. With a lagged dependent variable the within estimator is
# biased for fixed $T$ (Nickell); $T = 25$ here.
#
# Original data: `SUM_HES.ASC` in Hayashi's zip, as reshaped by hayashir
# ([`data-raw/pwt.R`](original/data-raw/pwt.R);
# [sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from hy_data import read
from hyfit import summ

p = read("pwt").sort_values(["country_id", "year"]).reset_index(drop=True)
p["lny"] = np.log(p["real_gdp_capita"])
p["lny_lag"] = p.groupby("country_id")["lny"].shift(1)
p["growth"] = 100 * (p["lny"] - p["lny_lag"])
q = p.dropna(subset=["lny_lag"]).reset_index(drop=True)
YEARS = list(range(1962, 1986))
for y in YEARS:
    q[f"y{y}"] = (q["year"] == y).astype(float)
q.shape

# %% [markdown]
# ## The data
# Stata: `summarize lny growth if year > 1960`

# %%
sec5_3_summ = summ(q, ["lny", "growth"])
sec5_3_summ

# %% [markdown]
# ## Pooled OLS, fixed effects, random effects, first differences
# Stata: `regress lny lny_lag`; `xtreg lny lny_lag, fe`;
# `xtreg lny lny_lag, fe vce(cluster country_id)`; `xtreg lny lny_lag, re`;
# `regress D.lny D.lny_lag, noconstant`

# %%
kw = dict(entity="country_id", time="year")
sec5_3_pooled = sp.panel(q, "lny ~ lny_lag", method="pooled", **kw)
sec5_3_fe = sp.panel(q, "lny ~ lny_lag", method="fe", **kw)
sec5_3_fe_cl = sp.panel(q, "lny ~ lny_lag", method="fe", cluster="country_id", **kw)
sec5_3_re = sp.panel(q, "lny ~ lny_lag", method="re", **kw)
sec5_3_fd = sp.panel(q, "lny ~ lny_lag", method="fd", **kw)
print(sec5_3_fe.summary())

# %% [markdown]
# ## Fixed effects with year effects
# Year dummies 1962–1985 (1961 the base) take out the world business cycle.
# Stata: `xtreg lny lny_lag y1962-y1985, fe`

# %%
sec5_3_fe_year = sp.panel(q, "lny ~ lny_lag + " + " + ".join(f"y{y}" for y in YEARS),
                          method="fe", **kw)
sec5_3_fe_year.params["lny_lag"]

# %% [markdown]
# ## Without the oil producers and the communist countries
# Growth regressions usually leave out oil producers and planned economies.
# `SUM_HES.ASC` flags four OPEC members (Indonesia, Iran, Iraq, Saudi
# Arabia; not Algeria, Venezuela and others) and five communist countries;
# 116 countries remain.
# Stata: `xtreg lny lny_lag y1962-y1985 if !opec_member & !communist, fe`

# %%
sub = q[~q["opec_member"].astype(bool) & ~q["communist"].astype(bool)].reset_index(drop=True)
sec5_3_fe_sub = sp.panel(sub, "lny ~ lny_lag + " + " + ".join(f"y{y}" for y in YEARS),
                         method="fe", **kw)
sub["country_id"].nunique(), sec5_3_fe_sub.params["lny_lag"]

# %% [markdown]
# ## Hausman test, fixed against random effects
# Stata: `hausman fe re`

# %%
sec5_3_hausman = sp.hausman(sec5_3_fe, sec5_3_re)
sec5_3_hausman
