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
# # Chapter 5 — One-sided noncompliance
#
# Gerber and Green, *Field Experiments* (2012), Chapter 5: the New Haven
# canvassing experiment of Gerber and Green (2005), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(v98 ~ persngrp)` | `sp.regress("v98 ~ persngrp", d)` | `regress v98 persngrp` |
# | `coeftest(fit, vcovHC(fit))` (sandwich's default HC3) | `sp.regress(..., robust="hc3")` | `regress ..., vce(hc3)` |
# | `ivreg(v98 ~ cntany, ~persngrp)` | `sp.ivreg("v98 ~ (cntany ~ persngrp)", d)` (N − K, as R) | `ivregress 2sls v98 (cntany = persngrp), small` |
# | `coeftest(cace_fit, vcovHC(cace_fit))` | `sp.ivreg(..., robust="hc3")` | none: `ivregress` has no HC3 |
#
# **Standard errors of the CACE.** sandwich's HC3 for an `ivreg` fit has no
# Stata counterpart, so it is printed but not compared; the robust standard
# error of `ivregress, vce(robust) small` (`sp.ivreg(..., robust="hc1")`) is
# compared instead.
#
# The R code reads the CSV behind the handle `70rxwqn`; the module reads the
# authors' `.dta` of the same 31,098 rows.
#
# Original code for this chapter:
# [`Gerber_Green_APSRsubset_2005_CodeforCh5.R`](original/Gerber_Green_APSRsubset_2005_CodeforCh5.R)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from ffe_data import read

PARITY_NOTES = {"ex5_2_itt_d": "the slope and every standard error match; the constant is 0 by construction "
                               "(no control was contacted) and comes out as -8e-15 on both sides, so its "
                               "relative difference is rounding noise"}

# %% [markdown]
# ## The sample: one-person households assigned to canvassing or control
#
# ```r
# sel <- data1$onetreat==1 & data1$mailings==0 & data1$phongotv==0 & data1$persons==1
# ```

# %%
nh = read("Gerber_Green_APSRsubset_2005")
sel = (nh.onetreat == 1) & (nh.mailings == 0) & (nh.phongotv == 0) & (nh.persons == 1)
d = nh[sel].copy()
print(sel.value_counts())

# %% [markdown]
# ## The intent-to-treat effect (ITT)

# %%
ex5_1_itt = sp.regress("v98 ~ persngrp", d)
ex5_1_itt_hc3 = sp.regress("v98 ~ persngrp", d, robust="hc3")
print(ex5_1_itt.summary())
print(ex5_1_itt_hc3.summary())

# %% [markdown]
# ## The effect of assignment on contact (ITT_D)

# %%
ex5_2_itt_d = sp.regress("cntany ~ persngrp", d)
ex5_2_itt_d_hc3 = sp.regress("cntany ~ persngrp", d, robust="hc3")
print(ex5_2_itt_d.summary())
print(ex5_2_itt_d_hc3.summary())

# %% [markdown]
# Canvassers could not reach anyone in the control group, so `cntany` is 0
# for every control and the constant fits them exactly: its HC3 standard
# error is 0 (Stata prints a missing value, from a variance of −0). Only
# the slope of this fit is compared.

# %% [markdown]
# ## The complier average causal effect (CACE)
#
# With one-sided noncompliance the CACE is ITT / ITT_D, the instrumental
# variables estimate with assignment as the instrument for contact.

# %%
ex5_3_cace = sp.ivreg("v98 ~ (cntany ~ persngrp)", d)
ex5_3_cace_robust = sp.ivreg("v98 ~ (cntany ~ persngrp)", d, robust="hc1")
cace_hc3 = sp.ivreg("v98 ~ (cntany ~ persngrp)", d, robust="hc3")
print(ex5_3_cace.summary())
print("ITT / ITT_D =", ex5_1_itt.params["persngrp"] / ex5_2_itt_d.params["persngrp"])
print("HC3 standard error (R's vcovHC, not compared):", cace_hc3.std_errors["cntany"])
