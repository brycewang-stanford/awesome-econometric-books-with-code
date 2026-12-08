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
# # Chapter 7 — A cluster-randomized experiment: Success for All
#
# Murnane and Willett, *Methods Matter* (2011), Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Success for
# All reading program was assigned to whole schools: 41 schools, 2,334
# first-graders. Because pupils of one school share a school effect, the
# chapter fits random-intercept (multilevel) models of the word-attack score
# `wattack`, adding the treatment `sfa` and measures of the pupils' and the
# schools' vocabulary (`ppvt`), raw and centred. The Stata reference run is
# [`stata/ch07.do`](stata/ch07.do).
#
# | Stata (UCLA page) | StatsPAI |
# |---|---|
# | `summarize wattack, detail` | `sp.sumstats(..., percentile_method="stata")` (`mwfit.detail`) |
# | `table schid, contents(mean wattack sd wattack ...)` | pandas `groupby` |
# | `xtreg wattack sfa, i(schid)` (random effects, GLS) | `sp.panel(d, "wattack ~ sfa", entity="schid", time="row", method="re")` |
# | `display e(sigma_u)^2` | `result.model_info["sigma_u"] ** 2` |
#
# `xtreg ..., i(schid)` is the Stata 10 spelling of `xtset schid` followed
# by `xtreg ..., re`: Swamy–Arora GLS, which `sp.panel(method="re")` also
# fits. `sp.panel` needs a time index even for pupils within schools that
# have no time order; the scripts number the pupils within each school
# (`row`), which leaves the random-effects estimator unchanged. The book's
# centring constant 90.4006 is the printed mean of `ppvt` (90.40059983);
# both sides subtract the printed constant, as the page does, and store the
# `generate`d variables as Stata's `float`. Every number agrees with the page.
#
# **Not covered.** The box plots.
#
# Original code for this chapter: [`ch07.txt`](original/stata/ch07.txt)
# ([SAS version](original/sas/ch07.txt); [sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mwfit import detail, f32, scalars
from mwm_data import read

d = read("ch7_sfa")
d["row"] = d.groupby("schid").cumcount()  # pupil number within school: sp.panel needs a time index

PARITY_NOTES = {
    "ex7_2": "StatsPAI problem: sp.panel(method='re') fails on an intercept-only formula ('wattack ~ 1') "
             "with 'ValueError: No objects to concatenate' in panel_ssc_inference; fixed on StatsPAI main "
             "(which gives _cons 477.5356, s.e. 1.447118, sigma_u 8.870527 as Stata)",
    "ex7_2_var": "see ex7_2",
}


def re_fit(formula):
    """xtreg ..., re: the fit and its variance components (sigma_u, sigma_e, rho)."""
    m = sp.panel(d, formula, entity="schid", time="row", method="re")
    mi = m.model_info
    return m, scalars(sigma_u=mi["sigma_u"], sigma_e=mi["sigma_e"], rho_u=mi["rho"])


# %% [markdown]
# ## Example 7.1 — The outcome, overall, by treatment and by school
# Stata: `summarize wattack, detail`; `bysort sfa: summarize wattack, detail`;
# `table schid, contents(mean wattack sd wattack min wattack max wattack freq)`

# %%
ex7_1_sum = scalars(**detail(d, "wattack"))
ex7_1_sum0 = scalars(**detail(d[d.sfa == 0], "wattack"))
ex7_1_sum1 = scalars(**detail(d[d.sfa == 1], "wattack"))
sch = d.groupby("schid")["wattack"].agg(m="mean", sd="std", min="min", max="max", n="size")
print(sch.head(10))
ex7_1_schools = scalars(**{f"{c}{s}": sch.loc[s, c] for s in sch.index for c in sch.columns})

# %% [markdown]
# ## Example 7.2 — The unconditional random-intercept model
# Stata: `xtreg wattack, i(schid)`; `display e(sigma_u)^2`; `display e(sigma_e)^2`
#
# Of the variance of word-attack scores, 20% lies between schools
# (ρ = 0.200): σ²_u = 78.69, σ²_e = 314.20 on the page.

# %%
try:
    ex7_2, ex7_2_var = re_fit("wattack ~ 1")
    print(ex7_2.summary())
except ValueError as err:  # StatsPAI 1.47.0: intercept-only random effects fails
    print("sp.panel failed:", err)
    ex7_2 = ex7_2_var = float("nan")

# %% [markdown]
# ## Example 7.3 — Adding the treatment
# Stata: `xtreg wattack sfa, i(schid)`

# %%
ex7_3, ex7_3_var = re_fit("wattack ~ sfa")
print(ex7_3.summary())
print("sigma_u^2 =", ex7_3.model_info["sigma_u"] ** 2, " sigma_e^2 =", ex7_3.model_info["sigma_e"] ** 2)

# %% [markdown]
# ## Example 7.4 — Adding the school's mean vocabulary score from the data file
# Stata: `xtreg wattack sfa sch_ppvt, i(schid)`

# %%
ex7_4, ex7_4_var = re_fit("wattack ~ sfa + sch_ppvt")
print(ex7_4.summary())

# %% [markdown]
# ## Example 7.5 — The school mean of the pupils' vocabulary scores
# Stata: `bysort schid: egen schavgppvt = mean(ppvt)`; `xtreg wattack sfa schavgppvt, i(schid)`

# %%
d["schavgppvt"] = f32(d.groupby("schid")["ppvt"].transform("mean"))
ex7_5, ex7_5_var = re_fit("wattack ~ sfa + schavgppvt")
print(ex7_5.summary())

# %% [markdown]
# ## Example 7.6 — The pupil's vocabulary score, grand-mean centred
# Stata: `summarize ppvt`; `gen ppvt_devgm = ppvt-90.4006`; `xtreg wattack sfa ppvt_devgm, i(schid)`

# %%
ex7_6_mean = d["ppvt"].mean()
d["ppvt_devgm"] = f32(d["ppvt"] - 90.4006)
ex7_6, ex7_6_var = re_fit("wattack ~ sfa + ppvt_devgm")
print(ex7_6.summary())

# %% [markdown]
# ## Example 7.7 — Within-school and between-school vocabulary effects
# Stata: `gen ppvt_devsm = ppvt-schavgppvt`; `gen schavgppvt_devgm = schavgppvt-90.4006`;
# `xtreg wattack sfa ppvt_devsm schavgppvt_devgm, i(schid)`

# %%
d["ppvt_devsm"] = f32(d["ppvt"] - d["schavgppvt"])
d["schavgppvt_devgm"] = f32(d["schavgppvt"] - 90.4006)
ex7_7, ex7_7_var = re_fit("wattack ~ sfa + ppvt_devsm + schavgppvt_devgm")
print(ex7_7.summary())

# %% [markdown]
# ## Example 7.8 — Treatment and the centred school mean only
# Stata: `xtreg wattack sfa schavgppvt_devgm, i(schid)`

# %%
ex7_8, ex7_8_var = re_fit("wattack ~ sfa + schavgppvt_devgm")
print(ex7_8.summary())
