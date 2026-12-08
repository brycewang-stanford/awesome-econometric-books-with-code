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
# # Chapter 3 — Causal inference and counterfactuals: two counterfeit estimates
#
# Gertler, Martinez, Premand, Rawlings and Vermeersch, *Impact Evaluation in
# Practice* (2nd ed., 2016), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# The Health Insurance Subsidy Program (HISP) case: the book first shows two
# "counterfeit counterfactuals", a before–after comparison of enrolled
# households and a comparison of enrolled with non-enrolled households at
# follow-up (book tables 3.1 and 3.2). The World Bank's do-file starts with
# Chapter 4; these two tables are in Beiser-McGrath's R walk-through only.
#
# | R (estimatr) | StatsPAI | Stata |
# |---|---|---|
# | `lm_robust(y ~ x, clusters = locality_identifier)` | `sp.regress("y ~ x", d, cluster="locality_identifier", vce="cr2")` | `regress y x, vce(hc2 locality_identifier)` |
#
# **Standard errors.** `lm_robust` with `clusters=` uses the CR2
# (Bell–McCaffrey) cluster-robust variance. StatsPAI's `vce="cr2"` and Stata
# 18's `vce(hc2 clustvar)` compute the same estimator, so the numbers below
# are the R walk-through's numbers. (Its *p*-values use the
# Bell–McCaffrey degrees of freedom; Stata's need the `dfadjust` option.)
# The book itself prints conventional cluster-robust (CR1) standard
# errors from the World Bank's runs; the coefficients are the same.
#
# Original code for this chapter:
# [`02_causal-inference-and-counterfactuals.R`](original/r/02_causal-inference-and-counterfactuals.R)
# ([sources and licence](original/README.md)). Beiser-McGrath numbers his
# files one below the book's chapters.

# %%
import statspai as sp
from iepfit import RHS, hisp

d = hisp()
enrolled_t = d[(d.treatment_locality == 1) & (d.enrolled == 1)]
follow_t = d[(d.treatment_locality == 1) & (d["round"] == 1)]

# %% [markdown]
# ## Table 3.1 — Before–after: enrolled households in treatment villages
#
# ```r
# lm_robust(health_expenditures ~ round, clusters = locality_identifier,
#           data = df %>% filter(treatment_locality==1 & enrolled ==1))
# ```
#
# Stata: `regress health_expenditures round if treatment_locality==1 &
# enrolled==1, vce(hc2 locality_identifier)`, then the same with the 11
# controls.

# %%
ex3_1_a = sp.regress("health_expenditures ~ round", enrolled_t,
                     cluster="locality_identifier", vce="cr2")
ex3_1_b = sp.regress(f"health_expenditures ~ round + {RHS}", enrolled_t,
                     cluster="locality_identifier", vce="cr2")
print(ex3_1_a.summary())
print(ex3_1_b.params["round"], ex3_1_b.std_errors["round"])

# %% [markdown]
# Expenditures fall by 6.65 dollars after enrollment. The comparison
# attributes to the program everything else that changed between the two
# rounds.
#
# ## Table 3.2 — Enrolled vs. non-enrolled at follow-up (treatment villages)
#
# ```r
# lm_robust(health_expenditures ~ enrolled, clusters = locality_identifier,
#           data = df %>% filter(treatment_locality==1 & round ==1))
# ```

# %%
ex3_2_a = sp.regress("health_expenditures ~ enrolled", follow_t,
                     cluster="locality_identifier", vce="cr2")
ex3_2_b = sp.regress(f"health_expenditures ~ enrolled + {RHS}", follow_t,
                     cluster="locality_identifier", vce="cr2")
print(ex3_2_a.summary())
print(ex3_2_b.params["enrolled"], ex3_2_b.std_errors["enrolled"])

# %% [markdown]
# Enrolled households spend 14.5 dollars less than non-enrolled ones, but in
# the treatment villages only the poorer households (poverty index at most
# 58) could enroll, so the two groups differ before the program as well.
