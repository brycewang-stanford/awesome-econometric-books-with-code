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
# # Chapter 4 — Randomized assignment
#
# Gertler et al., *Impact Evaluation in Practice* (2nd ed., 2016), Chapter 4
# (tables 4.1–4.3; Examples 1–4 of the technical companion), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# HISP was assigned at random across 200 villages: 100 treatment and 100
# comparison villages. The analysis keeps the eligible (poor) households.
#
# | Book's code | StatsPAI | Stata |
# |---|---|---|
# | `reg y treatment_locality, cl(locality_identifier)` (do-file) | `sp.regress("y ~ treatment_locality", d, cluster="locality_identifier")` | same |
# | `lm_robust(value ~ treatment_locality)` (R balance table) | `sp.regress(..., robust="hc2")` | `regress ..., vce(hc2)` |
#
# **Standard errors.** The do-file's `cl()` is the conventional
# cluster-robust variance (CR1); the book's tables print these. The R
# walk-through's balance table uses `lm_robust` without clusters, whose
# default is HC2. Its regressions with `clusters=` give CR2 standard
# errors (0.399 for Example 1 instead of the CR1 0.396); the coefficients
# are the same as here.
#
# **Not covered.** Randomization inference is not in the book or its code.
#
# Original code for this chapter:
# [`3. IEP Technical Companion Do File.do`, lines 30–47](original/stata/3.%20IEP%20Technical%20Companion%20Do%20File.do#L30-L47),
# [`03_randomised-assignment.R`](original/r/03_randomised-assignment.R)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from iepfit import CONTROLS, RHS, hisp

d = hisp()
el = d[d.eligible == 1]
base, follow = el[el["round"] == 0], el[el["round"] == 1]

# %% [markdown]
# ## Table 4.1 — Baseline balance of the household characteristics
#
# ```r
# df_elig %>% filter(round == 0) %>% ... %>%
#   do(tidy(lm_robust(value ~ treatment_locality, data = .)))
# ```
#
# Stata: `regress v treatment_locality if round==0, vce(hc2)` for each of
# the 11 characteristics.

# %%
for v in CONTROLS:
    globals()[f"ex4_1_bal_{v}"] = sp.regress(f"{v} ~ treatment_locality", base, robust="hc2")
balance = {v: (globals()[f"ex4_1_bal_{v}"].params["treatment_locality"],
               globals()[f"ex4_1_bal_{v}"].std_errors["treatment_locality"]) for v in CONTROLS}
for v, (b, se) in balance.items():
    print(f"{v:18s} {b:9.4f} ({se:.4f})")

# %% [markdown]
# Only the education of the household head and the distance to the
# hospital differ at the 5% level (t = 2.3 and 2.6); a few such differences
# are expected by chance among 11 tests.
#
# ## Examples 1–2 — Health expenditures by treatment village, baseline and follow-up
#
# ```stata
# reg health_expenditures treatment_locality if round ==1, cl(locality_identifier)   // Example 1
# reg health_expenditures treatment_locality if round ==0, cl(locality_identifier)   // Example 2
# ```

# %%
ex4_2_follow = sp.regress("health_expenditures ~ treatment_locality", follow, cluster="locality_identifier")
ex4_2_base = sp.regress("health_expenditures ~ treatment_locality", base, cluster="locality_identifier")
print(ex4_2_base.summary())
print(ex4_2_follow.summary())

# %% [markdown]
# At baseline the two groups spend the same (14.57 vs 14.49 dollars); at
# follow-up the treatment villages spend 10.14 dollars less.
#
# ## Example 3 — Balance of a baseline covariate, clustered
#
# ```stata
# reg age_hh treatment_locality if round ==0, cl(locality_identifier)
# ```

# %%
ex4_3_age = sp.regress("age_hh ~ treatment_locality", base, cluster="locality_identifier")
print(ex4_3_age.summary())

# %% [markdown]
# ## Example 4 — Table 4.3: impact with and without controls
#
# ```stata
# reg health_expenditures treatment_locality age_hh ... hospital_distance if round ==1, cl(locality_identifier)
# ```

# %%
ex4_4_nocov = sp.regress("health_expenditures ~ treatment_locality", follow, cluster="locality_identifier")
ex4_4_cov = sp.regress(f"health_expenditures ~ treatment_locality + {RHS}", follow,
                       cluster="locality_identifier")
print(ex4_4_cov.summary())

# %% [markdown]
# The impact estimate is −10.14 without controls and −10.01 with them: with
# random assignment the controls barely move the estimate and shrink its
# standard error a little.
