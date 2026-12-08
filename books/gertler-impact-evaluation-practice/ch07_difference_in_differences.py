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
# # Chapter 7 — Difference-in-differences
#
# Gertler et al., *Impact Evaluation in Practice* (2nd ed., 2016), Chapter 7
# (tables 7.1–7.3; Examples 8–11 of the technical companion), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# In the treatment villages, the change in health expenditures of the
# enrolled households is compared with the change of the non-enrolled ones
# between baseline and follow-up. In these villages `enrolled` equals
# `eligible`, so the do-file's `eligible*round` and the R code's
# `round:enrolled` are the same regressor.
#
# | Book's code | StatsPAI | Stata |
# |---|---|---|
# | `reg y eligible_round round eligible, cl(locality_identifier)` | `sp.regress(..., cluster="locality_identifier")` | same |
# | `xtreg y xtenrolled round, fe vce(cluster locality_identifier)` | `sp.panel(d, ..., entity="household_identifier", time=..., method="fe", cluster="locality_identifier")` | same |
# | `reshape wide` + `reg dy dp, cl()` | pandas `pivot` + `sp.regress` | same |
# | `lm_robust(y ~ round * enrolled, clusters=)` (R) | `sp.regress(..., cluster=..., vce="cr2")` | `regress ..., vce(hc2 clustvar)` |
#
# **A workaround.** `sp.panel(..., time="round")` fails ("The column label
# 'round' is not unique") when the time variable is also a regressor, as
# in the do-file's `xtreg health_expenditures xtenrolled round, fe`. A copy
# of `round` named `period` is passed as the time index instead (see the
# problem report).
#
# Original code for this chapter:
# [`3. IEP Technical Companion Do File.do`, lines 88–119](original/stata/3.%20IEP%20Technical%20Companion%20Do%20File.do#L88-L119),
# [`06_difference-in-differences.R`](original/r/06_difference-in-differences.R)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from iepfit import RHS, hisp

d = hisp()
t = d[d.treatment_locality == 1].copy()
t["eligible_round"] = t.eligible * t["round"]
t["round_x_enrolled"] = t["round"] * t.enrolled

# %% [markdown]
# ## Example 8 — Table 7.3: DiD in a regression framework
#
# ```stata
# gen eligible_round=eligible*round
# reg health_expenditures eligible_round round eligible, cl(locality_identifier)
# ```

# %%
ex7_1 = sp.regress("health_expenditures ~ eligible_round + round + eligible", t, cluster="locality_identifier")
print(ex7_1.summary())

# %% [markdown]
# ## Example 9 — DiD with the 11 controls

# %%
ex7_2 = sp.regress(f"health_expenditures ~ eligible_round + round + eligible + {RHS}", t,
                   cluster="locality_identifier")
print(ex7_2.params["eligible_round"], ex7_2.std_errors["eligible_round"])

# %% [markdown]
# ## Example 10 — Household fixed effects
#
# ```stata
# xtset household_identifier round
# gen xtenrolled=0
# replace xtenrolled=1 if enrolled==1 & round==1
# xtreg health_expenditures xtenrolled round, fe vce(cluster locality_identifier)
# ```

# %%
t["xtenrolled"] = ((t.enrolled == 1) & (t["round"] == 1)).astype(float)
t["period"] = t["round"]
ex7_3_fe = sp.panel(t, "health_expenditures ~ xtenrolled + round", entity="household_identifier",
                    time="period", method="fe", cluster="locality_identifier")
print(ex7_3_fe.params.to_dict(), ex7_3_fe.std_errors.to_dict(), ex7_3_fe.nobs)

# %% [markdown]
# ## Example 11 — DiD as the difference of before–after differences
#
# ```stata
# keep health_expenditures treatment_locality locality_identifier enrolled household_identifier round
# reshape wide health_expenditures enrolled, i(household_identifier) j(round)
# gen dy = health_expenditures1 - health_expenditures0
# replace enrolled0=0
# gen dp = enrolled1-enrolled0
# reg dy dp if treatment_locality==1, cl(locality_identifier)
# ```

# %%
w = t.pivot(index="household_identifier", columns="round", values=["health_expenditures", "enrolled"])
w.columns = [f"{a}{int(b)}" for a, b in w.columns]
w = w.join(t.groupby("household_identifier")[["locality_identifier"]].first())
w["dy"] = w.health_expenditures1 - w.health_expenditures0
w["dp"] = w.enrolled1 - 0.0          # enrolled0 is set to 0
ex7_4_fd = sp.regress("dy ~ dp", w.reset_index(), cluster="locality_identifier")
print(ex7_4_fd.summary())

# %% [markdown]
# The four versions agree: enrolling lowers health expenditures by 8.16
# dollars (also with the controls). The fixed-effects and the
# first-difference estimates are the same number, −8.1633; the DiD
# regression gives −8.1629 because it also uses the one household that has
# no baseline row, which drops out of the other two (it is among the
# 9,919 rows of the fixed-effects fit, alone in its panel).
#
# ## Table 7.3 in the R walk-through — `round * enrolled`, CR2 standard errors

# %%
ex7_5_r = sp.regress("health_expenditures ~ round + enrolled + round_x_enrolled", t,
                     cluster="locality_identifier", vce="cr2")
ex7_5_r_cov = sp.regress(f"health_expenditures ~ round + enrolled + {RHS} + round_x_enrolled", t,
                         cluster="locality_identifier", vce="cr2")
print(ex7_5_r.params["round_x_enrolled"], ex7_5_r.std_errors["round_x_enrolled"])
