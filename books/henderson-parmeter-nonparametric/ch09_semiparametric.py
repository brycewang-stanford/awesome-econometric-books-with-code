# %% [markdown]
# # Chapter 9 — Semiparametric Regression
#
# Henderson and Parmeter, *Applied Nonparametric Econometrics* (Cambridge,
# 2015), Chapter 9, re-run with StatsPAI. Stata reference:
# [`stata/ch09.do`](stata/ch09.do).
#
# Data: `hp.data`, complete cases; y, k and h divided by their means; a time
# trend year − 1949.
#
# | Book (R, authors' code) | StatsPAI | Stata |
# |---|---|---|
# | `lm(y ~ x + time.trend)`, `lm(y ~ x)` (the parametric null models of the specification tests) | `sp.regress` | `regress` |
# | `plm()` (the authors' Robinson partially linear model) | no StatsPAI function (`sp.dml` is a different estimator) | none built in |
# | single-index model, kernel additive model | no StatsPAI function (`sp.gam` fits penalised splines, not kernel backfitting) | none |
# | Ullah and Horowitz–Härdle specification tests (bootstrap) | no StatsPAI function | none |
#
# **Not covered:** the partially linear, single-index and additive models
# of Tables 9.1–9.2, the smooth-coefficient model and the specification
# tests: StatsPAI has none of these kernel semiparametric estimators.
#
# Original code for this chapter: [`chapter9.replicate.R#L205-L221`](original/chapter9.replicate.R#L205-L221)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp

from anp_data import read

hp = read("hp.data").dropna()
d = pd.DataFrame({c: hp[c].to_numpy(float) / hp[c].mean() for c in "ykh"})
d["trend"] = (hp["year"] - 1949).to_numpy(float)

# %% [markdown]
# ## 9.x — Parametric null models of the specification tests
#
# Stata: `regress y k h trend` and `regress y k h`.

# %%
ex9_2_lin_trend = sp.regress("y ~ k + h + trend", data=d)
ex9_2_lin = sp.regress("y ~ k + h", data=d)
print(ex9_2_lin_trend.summary())
print(ex9_2_lin.summary())
