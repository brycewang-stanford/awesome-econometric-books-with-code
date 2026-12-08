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
# # Chapter 12 — Transformations and regression
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 12,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch12.do`](stata/ch12.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | centred and standardised predictors (`c_mom_iq`, `z_mom_iq = (x - mean)/(2 sd)`) | pandas, then `sp.regress` | `summarize`, `generate`, `regress` |
# | `stan_glm(log(earn) ~ height + male, subset earn > 0)` | `np.log`, then `sp.regress("log_earn ~ ...")` | `generate log_earn = ln(earn)`, `regress` |
# | `stan_glm(log(weight) ~ log(canopy_volume) + ... + group)` | `sp.regress` | `regress` with `i.group` |
#
# **How the book's numbers compare.** Least-squares versions of the book's
# `stan_glm` fits (see Chapter 6). The standardisation divides by two
# standard deviations (n − 1 divisor), as the book does. The factor `group`
# (ALS, MCD) has ALS as its base in R, StatsPAI and Stata; StatsPAI lists the
# categorical term first, so the do-file does too.
#
# **Not covered:** LOO comparisons of the mesquite models (`loo`,
# `loo_compare`: no counterpart), the Jacobian-corrected LOO of the log
# models, the student-grades regressions with all 30 predictors
# (`G3mat ~ .`: regularised horseshoe priors), and the pollution exercise
# (no code).
#
# Original code for this chapter:
# [`kidiq.Rmd`](original/KidIQ/kidiq.Rmd),
# [`earnings_regression.Rmd`](original/Earnings/earnings_regression.Rmd),
# [`mesquite.Rmd`](original/Mesquite/mesquite.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

from ros_data import read

kidiq = read("kidiq")
for v in ("mom_hs", "mom_iq"):
    kidiq[f"c_{v}"] = kidiq[v] - kidiq[v].mean()
    kidiq[f"z_{v}"] = (kidiq[v] - kidiq[v].mean()) / (2 * kidiq[v].std())
kidiq["c2_mom_hs"] = kidiq["mom_hs"] - 0.5
kidiq["c2_mom_iq"] = kidiq["mom_iq"] - 100

earn = read("earnings")
earn = earn[earn["earn"] > 0].copy()
earn["log_earn"] = np.log(earn["earn"])
earn["log_height"] = np.log(earn["height"])

mesquite = read("mesquite")
mesquite["canopy_volume"] = mesquite["diam1"] * mesquite["diam2"] * mesquite["canopy_height"]
mesquite["canopy_area"] = mesquite["diam1"] * mesquite["diam2"]
mesquite["canopy_shape"] = mesquite["diam1"] / mesquite["diam2"]
for v in ("weight", "diam1", "diam2", "canopy_height", "total_height", "density",
          "canopy_volume", "canopy_area", "canopy_shape"):
    mesquite[f"log_{v}"] = np.log(mesquite[v])

# %% [markdown]
# The interaction model with centred, recentred and standardised inputs
# (fit_4c, fit_4c2, fit_4z).

# %%
sec12_1_kid_centred = sp.regress("kid_score ~ c_mom_hs + c_mom_iq + c_mom_hs:c_mom_iq", data=kidiq)
sec12_2_kid_recentred = sp.regress("kid_score ~ c2_mom_hs + c2_mom_iq + c2_mom_hs:c2_mom_iq", data=kidiq)
sec12_3_kid_z = sp.regress("kid_score ~ z_mom_hs + z_mom_iq + z_mom_hs:z_mom_iq", data=kidiq)
sec12_3_kid_z.summary()

# %% [markdown]
# Log earnings (positive earnings only): logmodel_1, logmodel_2, loglogmodel_2, logmodel_3.

# %%
sec12_4_logearn_height = sp.regress("log_earn ~ height", data=earn)
sec12_5_logearn_male = sp.regress("log_earn ~ height + male", data=earn)
sec12_6_loglog = sp.regress("log_earn ~ log_height + male", data=earn)
sec12_7_logearn_inter = sp.regress("log_earn ~ height + male + height:male", data=earn)
sec12_7_logearn_inter.summary()

# %% [markdown]
# Mesquite bushes: weight on the raw measurements, on their logs, and on
# derived canopy measures (fit_1 to fit_4).

# %%
sec12_8_mesquite_raw = sp.regress("weight ~ C(group) + diam1 + diam2 + canopy_height + total_height + density",
                                  data=mesquite)
sec12_9_mesquite_log = sp.regress("log_weight ~ C(group) + log_diam1 + log_diam2 + log_canopy_height"
                                  " + log_total_height + log_density", data=mesquite)
sec12_10_mesquite_volume = sp.regress("log_weight ~ log_canopy_volume", data=mesquite)
sec12_11_mesquite_shape = sp.regress("log_weight ~ C(group) + log_canopy_volume + log_canopy_area"
                                     " + log_canopy_shape + log_total_height + log_density", data=mesquite)
sec12_9_mesquite_log.summary()
