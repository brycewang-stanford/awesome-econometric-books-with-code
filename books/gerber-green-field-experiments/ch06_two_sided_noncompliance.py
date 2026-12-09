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
# # Chapter 6 — Two-sided noncompliance
#
# Gerber and Green, *Field Experiments* (2012), Chapter 6: the
# Mullainathan et al. television experiment (Boxes 6.3–6.5), the simulated
# downstream data of Table 6.5 and Box 6.6, and the sensitivity test for the
# exclusion restriction of footnote 19, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do), which contains the authors'
# own do-file for Table 6.5.
#
# | R / Stata | StatsPAI | Stata |
# |---|---|---|
# | `lm(D ~ Z)`, `lm(Y ~ Z)` | `sp.regress` | `regress` |
# | `ivreg(Y ~ D \| Z)` | `sp.ivreg("Y ~ (D ~ Z)", d)` | `ivregress 2sls Y (D = Z)` |
# | `reg d z [fw=wt]`, `ivregress 2sls y (d = z) [fweight = wt]` | `sp.regress` / `sp.ivreg` with `weights="wt", weights_as="frequency"` | the authors' do-file |
# | `rep(simdata$z, simdata$wt)`, `lm(Y ~ D + Z)` | idem | `regress y d z [fw=wt]` |
# | `ersim(g0, y, x, z)`: 2SLS of `y − γ0 z` on `x` | `sp.ivreg` in a loop over γ0 | `forvalues` loop of `ivregress 2sls` |
#
# **Frequency weights.** `weights_as="frequency"` is Stata's `[fw=wt]`: N
# is the sum of the weights and the degrees of freedom and standard errors
# are those of the rows repeated `wt` times. The shares and means of the
# subject types are computed on the repeated rows.
#
# **Standard errors of 2SLS.** R's `ivreg` and `sp.ivreg` divide the
# residual variance by N − K, as Stata's `ivregress ..., small`; the
# reference run uses `small`.
#
# **Not covered.** The simulated data of footnote 19 are drawn with R's
# `rnorm` without a seed; here they are drawn once with NumPy and shared with
# Stata.
#
# Original code for this chapter:
# [`Mullainathan_et_al_BookChapterSubset_2010_RCode_Boxes_6_3_6_4_6_5.R`](original/Mullainathan_et_al_BookChapterSubset_2010_RCode_Boxes_6_3_6_4_6_5.R),
# [`GerberGreenBook_Chapter6_Simulated_Downstream_Data_Code_Table_6_5.do`](original/GerberGreenBook_Chapter6_Simulated_Downstream_Data_Code_Table_6_5.do),
# [`GerberGreenBook_Chapter6_Simulated_Downstream_Data_Code_Box_6_6.R`](original/GerberGreenBook_Chapter6_Simulated_Downstream_Data_Code_Box_6_6.R),
# [`GerberGreenBook_Chapter6_ft19_SensitivityTestForExclusionRestriction.r`](original/GerberGreenBook_Chapter6_ft19_SensitivityTestForExclusionRestriction.r)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from ffe_data import read
from ggfit import bse, scalars, sim_path

# %% [markdown]
# ## Boxes 6.3–6.5 — Mullainathan et al.: watching a television debate
#
# Z = encouraged to watch (`watch`), D = watched (`watchdps`), Y = change in
# opinion (`ochange`).

# %%
tv = read("Mullainathan_et_al_BookChapterSubset_2010.csv")
ex6_3_itt_d = sp.regress("watchdps ~ watch", tv)
ex6_4_itt = sp.regress("ochange ~ watch", tv)
ex6_5_cace = sp.ivreg("ochange ~ (watchdps ~ watch)", tv)
print(ex6_3_itt_d.summary(), ex6_4_itt.summary(), ex6_5_cace.summary(), sep="\n")
print("ITT / ITT_D =", ex6_4_itt.params["watch"] / ex6_3_itt_d.params["watch"])

# %% [markdown]
# ## Table 6.5 — simulated data with two-sided noncompliance
#
# ```stata
# use "GerberGreenBook_Chapter6_Simulated_Downstream_Data.dta", clear
# tab subject_type [fw=wt]; bys subject_type: summ t [fw=wt]
# reg d z [fw=wt]; reg y z [fw=wt]; ivregress 2sls y (d = z) [fweight = wt]
# ```
#
# Simulation 1 is the data as stored; simulation 2 doubles the weight of
# always- and never-takers; simulation 3 reloads the data and gives defiers a
# weight of 25; simulation 4 reloads it and lets assignment affect the
# outcome directly (`y = y_0(1 − d) + y_1 d + 0.02 z`).

# %%
down = read("GerberGreenBook_Chapter6_Simulated_Downstream_Data")


def expand(df):
    return df.loc[df.index.repeat(df.wt.astype(int))].reset_index(drop=True)


def types(df):
    e = expand(df)
    share = e.subject_type.value_counts(normalize=True)
    ate = e.groupby("subject_type").t.mean()
    return share, ate


share, ate_type = types(down)
print(pd.DataFrame({"share": share, "ATE": ate_type}))
ex6_5_types = scalars(n=down.wt.sum(), at=share["always-takers"], c=share["compliers"],
                      nt=share["never-takers"], ate_at=ate_type["always-takers"],
                      ate_c=ate_type["compliers"], ate_nt=ate_type["never-takers"])

sims = {"sim1": down.copy()}
s2 = down.copy()
s2.loc[s2.subject_type.isin(["always-takers", "never-takers"]), "wt"] *= 2
sims["sim2"] = s2
s3 = down.copy()
s3.loc[s3.subject_type == "defiers", "wt"] = 25
sims["sim3"] = s3
s4 = down.copy()
s4["y"] = s4.y_0 * (1 - s4.d) + s4.y_1 * s4.d + 0.02 * s4.z
sims["sim4"] = s4

fw = dict(weights="wt", weights_as="frequency")
for k, df in sims.items():
    globals()[f"ex6_5_{k}_itt_d"] = sp.regress("d ~ z", df, **fw)
    globals()[f"ex6_5_{k}_itt"] = sp.regress("y ~ z", df, **fw)
    globals()[f"ex6_5_{k}_cace"] = sp.ivreg("y ~ (d ~ z)", df, **fw)
    print(k, "N =", int(df.wt.sum()), " ITT_D", globals()[f"ex6_5_{k}_itt_d"].params["z"],
          " ITT", globals()[f"ex6_5_{k}_itt"].params["z"],
          " CACE", globals()[f"ex6_5_{k}_cace"].params["d"])

# %% [markdown]
# Defiers (simulation 3) bias the IV estimate away from the compliers' ATE;
# so does a direct effect of assignment (simulation 4).
#
# ## Box 6.6 — regressing the outcome on treatment and assignment

# %%
ex6_6_ols = sp.regress("y ~ d + z", down, **fw)
print(ex6_6_ols.summary())

# %% [markdown]
# ## Footnote 19 — a sensitivity test for the exclusion restriction
#
# ```r
# ersim <- function(g0,y,x,z) { ... ystar <- Y-(gamma0[i] * Z); fit <- ivreg(ystar ~ X | Z) ... }
# ```
#
# For each assumed direct effect γ0 of the instrument, the 2SLS estimate of
# `y − γ0 z` on `x`. First on data simulated as in the R code (drawn once
# with NumPy, N = 500), then on Miguel, Satyanath and Sergenti's
# (2004) data with the authors' choice of roles: conflict onset
# `any_prio_off` as y, rainfall growth `GPCP_g` as the endogenous x and GDP
# growth `gdp_g` as the instrument.

# %%
rng = np.random.default_rng(19)
N = 500
e1 = rng.normal(0, 1, N)
e2 = rng.normal(0, e1.std(ddof=1) / 3, N)
g = rng.normal(5, 500, N)
beta = rng.normal(3, 3, N)
pi_ = rng.normal(10, 5, N)
z = rng.normal(0, 1, N)
x = 0.7 + z * pi_ + e1
y = 0.5 + x * beta + z * g + e2
simiv = pd.DataFrame({"y": y, "x": x, "z": z})
simiv.to_csv(sim_path("ch06_ft19_sim.csv"), index=False, float_format="%.17g")


def ersim(gammas, df, y, x, z):
    b, se = [], []
    for g0 in gammas:
        with warnings.catch_warnings():       # the MSS first stage is weak (F = 2.8): said once below
            warnings.simplefilter("ignore")
            fit = sp.ivreg(f"ystar ~ ({x} ~ {z})", df.assign(ystar=df[y] - g0 * df[z]))
        b.append(fit.params[x])
        se.append(fit.std_errors[x])
    return bse([f"k{i + 1}" for i in range(len(gammas))], b, se)


ex6_19_sim = ersim(np.arange(1, 21), simiv, "y", "x", "z")
print(ex6_19_sim)

# %%
mss = read("GerberGreenBook_Chapter6_ft19_mss_repdata")[["any_prio_off", "GPCP_g", "gdp_g"]].dropna()
grid = np.r_[np.arange(-200, 0) / 100, np.arange(1, 201) / 100]     # -2..-0.01, 0.01..2
ex6_19_mss = ersim(grid, mss.astype(float), "any_prio_off", "GPCP_g", "gdp_g")
print("N =", len(mss), " first-stage F of gdp_g:",
      sp.regress("GPCP_g ~ gdp_g", mss).diagnostics["F-statistic"])
print(pd.DataFrame({"gamma0": grid, "b": ex6_19_mss.params.values,
                    "se": ex6_19_mss.std_errors.values}).iloc[[0, 99, 199, 200, 300, 399]])
