# %% [markdown]
# # Chapter 10 — Instrumental Variables
#
# Henderson and Parmeter, *Applied Nonparametric Econometrics* (Cambridge,
# 2015), Chapter 10, re-run with StatsPAI. Stata reference:
# [`stata/ch10.do`](stata/ch10.do).
#
# Data: `hp.data.chapter10` (1,127 country-years); k1 is lagged capital.
#
# | Book (R, authors' code) | StatsPAI | Stata |
# |---|---|---|
# | `ivreg(y ~ k + h | h + k1)` (AER) | `sp.ivreg("y ~ h + (k ~ k1)")` | `ivregress 2sls y h (k = k1), small` |
# | nonparametric control-function IV (local-polynomial first stage, second stage on (k, h, V̂), bootstrap) | no StatsPAI function | none built in |
#
# `AER::ivreg` and `sp.ivreg` divide the residual variance by n − K, which
# is Stata's `small` option.
#
# **Not covered:** the nonparametric IV of Table 10.3 and its trimmed
# version: `sp.kernel_iv` takes one treatment and one instrument without
# further regressors, and StatsPAI has no local-polynomial control-function
# estimator in several variables.
#
# Original code for this chapter: [`chapter10.replicate.R#L148-L152`](original/chapter10.replicate.R#L148-L152)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from anp_data import read

d = read("hp.data.chapter10")

# %% [markdown]
# ## Table 10.3 — Parametric IV, capital instrumented by its lag

# %%
ex10_3_iv = sp.ivreg("y ~ h + (k ~ k1)", data=d)
print(ex10_3_iv.summary())
