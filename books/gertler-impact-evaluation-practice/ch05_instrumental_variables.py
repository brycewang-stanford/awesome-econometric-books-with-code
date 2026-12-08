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
# # Chapter 5 — Instrumental variables: ITT, LATE and randomized promotion
#
# Gertler et al., *Impact Evaluation in Practice* (2nd ed., 2016), Chapter 5
# (tables 5.1–5.3; Examples 5–7 of the technical companion), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# Two uses of an instrument. First, imperfect compliance with the random
# assignment of villages: the treatment village is an instrument for
# enrollment, the intention-to-treat (ITT) effect is the reduced form and
# the local average treatment effect (LATE) is the 2SLS estimate. Second,
# randomized promotion: HISP is open to everybody, and a random half of
# the villages get an information campaign, which is the instrument for
# enrollment (`enrolled_rp`).
#
# | Book's code | StatsPAI | Stata |
# |---|---|---|
# | `ivreg y (d = z), first` (do-file) | `sp.ivreg("y ~ (d ~ z)", d)` | `ivregress 2sls y (d = z)` |
# | `reg y z, cl(locality_identifier)` | `sp.regress("y ~ z", d, cluster="locality_identifier")` | same |
# | `lm_robust(..., clusters=)` (R) | `sp.regress(..., cluster=..., vce="cr2")` | `regress ..., vce(hc2 clustvar)` |
# | `iv_robust(..., clusters=)` (R) | `sp.ivreg(..., cluster=..., vce="cr2")` | — (Stata has no CR2 for IV) |
#
# **Standard errors of the 2SLS fits.** The do-file runs both the old
# `ivreg` and `ivregress 2sls`. They give the same coefficients; `ivreg`
# divides the residual variance by N − K, `ivregress 2sls` by N (its
# standard errors are smaller by the factor √((N − K)/N), 1e-4 here).
# `sp.ivreg` divides by N − K, so the reference is `ivregress 2sls, small`,
# which is the old `ivreg`'s calculation. The R
# walk-through's `iv_robust` with `clusters=` uses CR2 standard errors,
# which Stata does not compute for IV; they are shown at the end and
# checked against R (estimatr 1.0) instead.
#
# Original code for this chapter:
# [`3. IEP Technical Companion Do File.do`, lines 49–86](original/stata/3.%20IEP%20Technical%20Companion%20Do%20File.do#L49-L86),
# [`04_instrumental-variables.R`](original/r/04_instrumental-variables.R)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from iepfit import RHS, Fit, hisp

d = hisp()
base, follow = d[d["round"] == 0], d[d["round"] == 1]

# %% [markdown]
# ## Example 5 — Intention-to-treat estimate
#
# All households (eligible or not) in treatment and comparison villages at
# follow-up.
#
# ```stata
# reg health_expenditures treatment_locality if round ==1, cl(locality_identifier)
# ```

# %%
ex5_1_itt = sp.regress("health_expenditures ~ treatment_locality", follow, cluster="locality_identifier")
print(ex5_1_itt.summary())

# %% [markdown]
# ## Example 6 — Local average treatment effect (2SLS)
#
# ```stata
# ivregress 2sls health_expenditures (enrolled = treatment_locality) if round ==1, first
# ```

# %%
ex5_2_late = sp.ivreg("health_expenditures ~ (enrolled ~ treatment_locality)", follow)
first = sp.regress("enrolled ~ treatment_locality", follow)
# the constant is 0 (nobody enrolls in comparison villages; 1e-15 after rounding),
# so only the take-up difference is compared
ex5_2_first = Fit(first.params[["treatment_locality"]], first.std_errors[["treatment_locality"]], first.nobs)
print(ex5_2_late.summary())
print("first stage:", first.params.round(6).to_dict())

# %% [markdown]
# The first stage is the take-up difference: 0.598 of the households in
# treatment villages enrolled (the eligible ones) and none elsewhere. The
# ITT (−6.41) divided by it gives the LATE, −10.72, the effect on the
# households that enroll when offered.
#
# ## Table 5.1 — Randomized promotion: enrollment rate
#
# ```r
# lm_robust(enrolled_rp ~ promotion_locality, clusters = locality_identifier,
#           data = df %>% filter(round == 1))
# ```

# %%
ex5_3_enroll = sp.regress("enrolled_rp ~ promotion_locality", follow,
                          cluster="locality_identifier", vce="cr2")
print(ex5_3_enroll.summary())

# %% [markdown]
# ## Table 5.2 — Expenditures in promoted and non-promoted villages, baseline and follow-up

# %%
ex5_3_base = sp.regress("health_expenditures ~ promotion_locality", base,
                        cluster="locality_identifier", vce="cr2")
ex5_3_follow = sp.regress("health_expenditures ~ promotion_locality", follow,
                          cluster="locality_identifier", vce="cr2")
print(ex5_3_base.params.to_dict(), ex5_3_follow.params.to_dict())

# %% [markdown]
# Promotion raises enrollment by 0.41; expenditures are the same at
# baseline (−0.05) and 3.87 dollars lower in promoted villages at follow-up.
# The Wald ratio −3.87 / 0.41 is the 2SLS estimate below.

# %% [markdown]
# ## Example 7 — Table 5.3: 2SLS with randomized promotion
#
# ```stata
# ivreg health_expenditures (enrolled_rp = promotion_locality) if round ==1, first
# ivreg health_expenditures (enrolled_rp = promotion_locality) age_hh ... hospital_distance if round ==1, first
# ```

# %%
ex5_4_iv = sp.ivreg("health_expenditures ~ (enrolled_rp ~ promotion_locality)", follow)
ex5_4_iv_cov = sp.ivreg(f"health_expenditures ~ (enrolled_rp ~ promotion_locality) + {RHS}", follow)
ex5_4_first = sp.regress("enrolled_rp ~ promotion_locality", follow)
print(ex5_4_iv.summary())
print(ex5_4_iv_cov.params["enrolled_rp"], ex5_4_iv_cov.std_errors["enrolled_rp"])

# %% [markdown]
# ## R's `iv_robust` with CR2 standard errors (no Stata counterpart)
#
# ```r
# iv_robust(health_expenditures ~ enrolled_rp | promotion_locality,
#           clusters = locality_identifier, data = df %>% filter(round == 1))
# ```
#
# Stata's `ivregress` has no CR2 variance, so these two fits are not in the
# parity report. estimatr 1.0 gives −9.49977 (1.142234) without and
# −9.74090 (0.951038) with the controls; StatsPAI reproduces both to all
# printed digits.

# %%
iv_cr2 = sp.ivreg("health_expenditures ~ (enrolled_rp ~ promotion_locality)", follow,
                  cluster="locality_identifier", vce="cr2")
iv_cov_cr2 = sp.ivreg(f"health_expenditures ~ (enrolled_rp ~ promotion_locality) + {RHS}", follow,
                      cluster="locality_identifier", vce="cr2")
print(iv_cr2.params["enrolled_rp"], iv_cr2.std_errors["enrolled_rp"])
print(iv_cov_cr2.params["enrolled_rp"], iv_cov_cr2.std_errors["enrolled_rp"])
