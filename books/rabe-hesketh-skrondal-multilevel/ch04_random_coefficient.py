# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 4 — Random-coefficient models
#
# Rabe-Hesketh & Skrondal (2022), Chapter 4, with StatsPAI: GCSE scores and
# the London Reading Test for 4,059 pupils in 65 inner-London schools
# (`gcse.dta`). Per-school OLS regressions, then random-intercept and
# random-coefficient models by ML and REML, the likelihood-ratio test of
# the random slope, and the cross-level interaction with school gender.
# Stata reference run: [`stata/ch04.do`](stata/ch04.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `statsby ...: regress gcse lrt` | `groupby("school")` + `sp.regress` |
# | `mixed gcse lrt \|\| school:, mle` | `sp.mixed(df, "gcse", ["lrt"], "school", method="ml")` |
# | `mixed ... \|\| school: lrt, cov(un) mle` | `sp.mixed(..., x_random=["lrt"], method="ml")` |
# | `lrtest ri rc` | `sp.lrtest(ri, rc)` |
#
# | `mixed ..., mle vce(robust)` | `sp.mixed(..., method="ml", vce="robust")` |
#
# The book uses `vce(robust)`; the fits are compared both with model-based
# and with robust standard errors.
#
# Original code for this chapter: [`ch4.do`](original/ch4.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

import rh_data
from rhfit import f32, fx, scalars, vc

df = rh_data.load("gcse").astype(float)

# %% [markdown]
# ## 4.4 One regression per school

# %%
sec4_4_school1 = fx(sp.regress("gcse ~ lrt", data=df[df["school"] == 1]), ["lrt"])
num = df.groupby("school")["gcse"].transform("count")
coef = []
for s, g in df[num > 4].groupby("school"):
    b = np.polyfit(g["lrt"], g["gcse"], 1)
    coef.append((b[1], b[0]))
coef = np.array(coef)
inter, slope = f32(coef[:, 0]), f32(coef[:, 1])
c = np.cov(inter, slope)
sec4_4_ols_cov = scalars(var_inter=c[0, 0], var_slope=c[1, 1], cov=c[0, 1])
sec4_4_ols_mean = scalars(inter=inter.mean(), slope_n=len(inter))

# %% [markdown]
# ## 4.5 Random intercept and random coefficient (ML)

# %%
ri = sp.mixed(df, "gcse", ["lrt"], "school", method="ml")
sec4_5_ri = fx(ri, ["lrt"])
sec4_5_ri_vc = vc(ri)
rc = sp.mixed(df, "gcse", ["lrt"], "school", x_random=["lrt"], method="ml")
print(rc.summary())
sec4_5_rc = fx(rc, ["lrt"])
sec4_5_rc_vc = vc(rc)
sec4_5_rc_ll = scalars(ll=rc.log_likelihood)
lr = sp.lrtest(ri, rc)
print(lr)
sec4_5_lrtest = scalars(chi2=lr.chi2, df=lr.df)
# the book's vce(robust)
fit = sp.mixed(df, "gcse", ["lrt"], "school", method="ml", vce="robust")
sec4_5_ri_robust = fx(fit, ["lrt"])
fit = sp.mixed(df, "gcse", ["lrt"], "school", x_random=["lrt"], method="ml", vce="robust")
sec4_5_rc_robust = fx(fit, ["lrt"])

# %% [markdown]
# ## 4.8 REML estimates of the random-coefficient model

# %%
fit = sp.mixed(df, "gcse", ["lrt"], "school", x_random=["lrt"], method="reml")
sec4_8_rc_reml = fx(fit, ["lrt"])
sec4_8_rc_reml_vc = vc(fit)

# %% [markdown]
# ## 4.9 A cross-level interaction: school gender by LRT

# %%
df["boys"] = (df["schgend"] == 2).astype(float)
df["girls"] = (df["schgend"] == 3).astype(float)
df["boys_lrt"] = f32(df["boys"] * df["lrt"])
df["girls_lrt"] = f32(df["girls"] * df["lrt"])
T = ["boys", "girls", "lrt", "boys_lrt", "girls_lrt"]
fit = sp.mixed(df, "gcse", T, "school", x_random=["lrt"], method="ml")
print(fit.summary())
sec4_9_schgend = fx(fit, T)
sec4_9_schgend_vc = vc(fit)
fit = sp.mixed(df, "gcse", T, "school", x_random=["lrt"], method="ml", vce="robust")
sec4_9_schgend_robust = fx(fit, T)
