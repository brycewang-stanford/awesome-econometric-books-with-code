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
# # Chapter 6 — GMM and Systems Estimation: nonlinear 2SLS
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 6.5.4 and Table 6.4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The authors'
# programs are `mma06p1nl2sls.lim` (LIMDEP, which generated the data) and
# `mma06p2twostage.do`; the Stata reference run is
# [`stata/ch06.do`](stata/ch06.do).
#
# The model is $y = \beta x^2 + u$ with $x = z + v$ and $u$, $v$ correlated;
# here the instrument $z$ is the constant 1. Replacing $x$ by its first-stage
# fit and squaring it ("wrong" 2SLS) is inconsistent; NL2SLS instruments
# $x^2$ itself.
#
# Original code for this chapter:
# [`mma06p1nl2sls.lim`](original/mma06p1nl2sls.lim) and
# [`mma06p2twostage.do`](original/mma06p2twostage.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from mma_data import read

d = read("mma06p1nl2sls.asc", names=["y", "x", "xsq", "z", "zsq", "u", "v"])
print(d.describe().T)

# %%
# Stata: regress y xsq, noconstant (and robust)
ex6_4_ols = sp.regress("y ~ xsq - 1", data=d)
ex6_4_ols_robust = sp.regress("y ~ xsq - 1", data=d, robust="hc1")

# Inconsistent two-stage: xhat from x on z, then y on xhat^2
d["xhat"] = sp.regress("x ~ z - 1", data=d).fitted_values()
d["xhatsq"] = d.xhat ** 2
ex6_4_twostage_wrong = sp.regress("y ~ xhatsq - 1", data=d)

# NL2SLS by hand: xsq on z, then y on the fitted xsq (second-stage SEs are wrong)
d["xsqhat"] = sp.regress("xsq ~ z - 1", data=d).fitted_values()
ex6_4_nl2sls_byhand = sp.regress("y ~ xsqhat - 1", data=d)

# NL2SLS as IV. Stata: ivregress 2sls y (xsq = z), noconstant small
ex6_4_nl2sls = sp.ivreg("y ~ (xsq ~ z) - 1", data=d)
for name, m in [("OLS", ex6_4_ols), ("wrong 2SLS", ex6_4_twostage_wrong), ("NL2SLS", ex6_4_nl2sls)]:
    print(f"{name:12s} b = {m.params.iloc[0]:.3f}  se = {m.std_errors.iloc[0]:.3f}")
