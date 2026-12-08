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
# # Chapter 14 — Maximum likelihood estimation
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 14, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch14.do`](stata/ch14.do).
#
# Greene publishes no code for this chapter. The examples use Spector and
# Mazzeo's program effectiveness data (Table F14.1), the Spanish dairy
# farms (F14.2; the inputs X1–X4 are logs measured from their means) and
# the German health care data (F7.1); the ids number the examples of this
# port, not Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `probit y x`, `logit y x` | `sp.probit("y ~ x", data=df)`, `sp.logit(...)` |
# | `margins, dydx(*)` | `sp.margins(r)` (average marginal effects) |
# | `lrtest` | 2 (log L₁ − log L₀) from the two fits |
# | `frontier y x` | `sp.frontier(df, "y", [x...])` (half-normal) |
# | `poisson y x, vce(cluster id)` | `sp.poisson("y ~ x", data=df, cluster="id")` |
#
# **Parameterisation.** `sp.frontier` reports ln σ_u and ln σ_v; Stata's
# `frontier` reports ln σ²_v and ln σ²_u. They are compared as 2 ln σ.
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read
from grfit import frontier_fit, margins_fit, scalars

# %% [markdown]
# ## 14.1 — Does a teaching method raise grades? Probit and logit (Table F14.1)
#
# Spector and Mazzeo's 32 students: the grade improved (GRADE) on GPA, the
# TUCE score and PSI (taught by the new method). Probit and logit, the
# average marginal effects of the probit, and the likelihood ratio test of
# PSI. Stata: `probit GRADE GPA TUCE PSI`, `margins, dydx(*)`, `logit`,
# `lrtest`.

# %%
psi = read("F14.1")
sec14_1_probit = sp.probit("GRADE ~ GPA + TUCE + PSI", data=psi)
sec14_1_logit = sp.logit("GRADE ~ GPA + TUCE + PSI", data=psi)
sec14_1_ame = margins_fit(sp.margins(sec14_1_probit))
r0 = sp.probit("GRADE ~ GPA + TUCE", data=psi)
ll1 = sec14_1_probit.diagnostics["Log-Likelihood"]
ll0 = r0.diagnostics["Log-Likelihood"]
sec14_1_lr = scalars(ll=ll1, lr=2 * (ll1 - ll0))
print(sec14_1_probit.summary(), sec14_1_ame, sec14_1_lr, sep="\n\n")

# %% [markdown]
# ## 14.2 — Spanish dairy farms: Cobb–Douglas and translog production (Table F14.2)
#
# ln milk on the logs of cows, land, labour and feed (X1–X4), pooled over
# the 247 farms × 6 years; then the translog with the squares and cross
# products (X11–X34), and the F test of the Cobb–Douglas restrictions.
# Stata: `regress YIT X1-X4`, `regress YIT X1-X4 X11 X22 X33 X44 X12 ...`, `test`.

# %%
dairy = read("F14.2")
cd = ["X1", "X2", "X3", "X4"]
second = ["X11", "X22", "X33", "X44", "X12", "X13", "X14", "X23", "X24", "X34"]
sec14_2_cd = sp.regress("YIT ~ " + " + ".join(cd), data=dairy)
sec14_2_tl = sp.regress("YIT ~ " + " + ".join(cd + second), data=dairy)
sec14_2_test = sp.test(sec14_2_tl, [f"{v} = 0" for v in second])
print(sec14_2_cd.params, sec14_2_test["statistic"])

# %% [markdown]
# ## 14.3 — A stochastic production frontier for the dairy farms
#
# The Cobb–Douglas frontier with a normal–half-normal composed error, by
# maximum likelihood. Stata: `frontier YIT X1 X2 X3 X4`.

# %%
fr = sp.frontier(dairy, "YIT", cd)
sec14_3 = frontier_fit(fr, "YIT")
print(sec14_3)

# %% [markdown]
# ## 14.4 — Poisson regression for doctor visits (Table F7.1)
#
# The number of doctor visits on age, education, income, children in the
# household and female, all 27,326 person-years, with standard errors
# clustered on the person. Stata: `poisson DOCVIS AGE EDUC HHNINC HHKIDS FEMALE, vce(cluster ID)`.

# %%
gh = read("F7.1")
sec14_4 = sp.poisson("DOCVIS ~ AGE + EDUC + HHNINC + HHKIDS + FEMALE", data=gh)
sec14_4_cluster = sp.poisson("DOCVIS ~ AGE + EDUC + HHNINC + HHKIDS + FEMALE", data=gh, cluster="ID")
print(sec14_4_cluster.summary())
