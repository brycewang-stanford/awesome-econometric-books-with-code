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
# # Chapter 6 — Regression discontinuity design
#
# Gertler et al., *Impact Evaluation in Practice* (2nd ed., 2016), Chapter 6
# (table 6.1; Example 12 of the technical companion), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# In the treatment villages, a household is eligible for HISP when its
# poverty index is at most 58. Households just below and just above the
# cut-off are compared at follow-up. In these villages every eligible
# household enrolled, so `enrolled` and `eligible` are the same variable
# and the design is sharp.
#
# | Book's code | StatsPAI | Stata |
# |---|---|---|
# | `reg y poverty_index_left poverty_index_right eligible` (do-file) | `sp.regress(...)` | same |
# | `lm_robust(y ~ poverty_index_c0 * enrolled + ...)` (R, HC2) | `sp.regress(..., robust="hc2")` with the interaction as a column | `regress ..., vce(hc2)` |
# | `rddensity(poverty_index, c = 58)` (R) | `sp.rddensity(d, "poverty_index", c=58)` | `rddensity poverty_index, c(58)` |
# | — (a modern local-linear estimate, not in the book) | `sp.rdrobust(d, y, x, c=58, fuzzy="enrolled")` | `rdrobust y x, c(58) fuzzy(enrolled)` |
#
# **Differences from the book's code.** The do-file stores the centred
# poverty index as `float`, which rounds some values in the seventh digit;
# here (and in the Stata reference) it is a `double`. The interactions of
# the R formulas are written out as columns (`pc_x_enrolled`, ...) so that
# Python and Stata list the same terms in the same order.
#
# **Not covered.** The density plot, the scatter plots and the do-file's
# `graph7` of the fitted values (figures only); the binomial tests that
# `rddensity` prints beside the density test (StatsPAI picks other windows
# by default, see the problem report).
#
# Original code for this chapter:
# [`3. IEP Technical Companion Do File.do`, lines 121–142](original/stata/3.%20IEP%20Technical%20Companion%20Do%20File.do#L121-L142),
# [`05_regression-discontinuity-designs.R`](original/r/05_regression-discontinuity-designs.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from iepfit import RHS, Fit, hisp, scalars

d = hisp()
t = d[d.treatment_locality == 1].copy()
print("enrolled == eligible in treatment villages:", bool((t.enrolled == t.eligible).all()))
t["poverty_index_left"] = np.where(t.poverty_index <= 58, t.poverty_index - 58, 0.0)
t["poverty_index_right"] = np.where(t.poverty_index > 58, t.poverty_index - 58, 0.0)
t["pc"] = t.poverty_index - 58
t["pc2"], t["pc3"] = t.pc ** 2, t.pc ** 3
t["pc_x_enrolled"] = t.pc * t.enrolled
t["pc2_x_enrolled"] = t.pc2 * t.enrolled
t["pc3_x_enrolled"] = t.pc3 * t.enrolled
t1 = t[t["round"] == 1]

# %% [markdown]
# ## Example 12 — Linear RDD with separate slopes on each side
#
# ```stata
# gen poverty_index_left=poverty_index-58 if poverty_index<=58
# replace poverty_index_left=0 if poverty_index>58
# gen poverty_index_right=poverty_index-58 if poverty_index>58
# replace poverty_index_right=0 if poverty_index<=58
# reg health_expenditures poverty_index_left poverty_index_right eligible if round ==1
# ```

# %%
ex6_1 = sp.regress("health_expenditures ~ poverty_index_left + poverty_index_right + eligible", t1)
print(ex6_1.summary())

# %% [markdown]
# ## Table 6.1 — RDD with controls (R walk-through): linear, cubic, ±5 window
#
# ```r
# lm_robust(health_expenditures ~ poverty_index_c0 * enrolled + age_hh + ... + hospital_distance,
#           data = df_treat %>% filter(round == 1))
# ```
#
# Stata: `regress health_expenditures pc enrolled $X pc_x_enrolled if round==1, vce(hc2)`.

# %%
ex6_2_lin = sp.regress(f"health_expenditures ~ pc + enrolled + {RHS} + pc_x_enrolled", t1, robust="hc2")
ex6_2_cubic = sp.regress(
    f"health_expenditures ~ enrolled + pc + pc2 + pc3 + {RHS} + pc_x_enrolled + pc2_x_enrolled + pc3_x_enrolled",
    t1, robust="hc2")
ex6_2_window = sp.regress(f"health_expenditures ~ enrolled + pc + {RHS} + pc_x_enrolled",
                          t1[t1.pc.abs() <= 5], robust="hc2")
for name, r in [("linear", ex6_2_lin), ("cubic", ex6_2_cubic), ("window", ex6_2_window)]:
    print(f"{name:7s} enrolled {r.params['enrolled']:8.4f} ({r.std_errors['enrolled']:.4f})  N = {r.nobs}")

# %% [markdown]
# With the 11 controls the jump at the cut-off is −9.03 (linear), −8.94
# (cubic) and −8.54 (linear, within five points of the cut-off, 1,879
# households), against −11.19 in the do-file's regression without
# controls.
#
# ## Manipulation test of the running variable
#
# ```r
# rddensity(df_treat$poverty_index, c = 58)
# ```

# %%
dens = sp.rddensity(t, "poverty_index", c=58)
mi = dens.model_info
ex6_3_density = scalars(T=dens.estimate, p=dens.pvalue, h_l=mi["bandwidth_left"], h_r=mi["bandwidth_right"],
                        f_l=mi["density_left"], f_r=mi["density_right"], se=mi["density_diff_se"],
                        n_h_l=mi["n_eff_left"], n_h_r=mi["n_eff_right"])
print(ex6_3_density)

# %% [markdown]
# The density of the poverty index does not jump at 58 (T = −0.68, p =
# 0.50): no sign that households were able to sort themselves below the
# cut-off.
#
# ## A local-linear estimate (rdrobust, not in the book)
#
# Stata: `rdrobust health_expenditures poverty_index if round==1, c(58) fuzzy(enrolled)`.
# Take-up is perfect on both sides, so `rdrobust` computes the bandwidths
# of the sharp design.

# %%
rd = sp.rdrobust(t1, "health_expenditures", "poverty_index", c=58, fuzzy="enrolled")
conv, rob = rd.model_info["conventional"], rd.model_info["robust"]
ex6_4_rdrobust = scalars(tau_cl=conv["estimate"], se_cl=conv["se"], tau_bc=rob["estimate"],
                         se_rb=rob["se"], h=rd.model_info["bandwidth_h"], b=rd.model_info["bandwidth_b"],
                         n_h_l=rd.model_info["n_effective_left"], n_h_r=rd.model_info["n_effective_right"])
print(ex6_4_rdrobust)
