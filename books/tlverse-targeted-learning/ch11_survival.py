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
# # Chapter 11 — Survival (tmle3 draft chapter)
#
# van der Laan et al., *Targeted Learning in R* (tlverse handbook),
# `11-tmle3survival.Rmd`, a draft that the online book leaves out, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `tmle_survival(treatment_level = 1, control_level = 0, target_times = 1:10)` | none | none |
# | (context) Kaplan–Meier by arm | `sp.kaplan_meier(v, "time", "status", group="trt")` | `sts list, by(trt) at(1/10)` |
#
# The draft rescales `time` to `ceiling(time / 20)` and recodes `trt` to
# 0/1. Its estimand is the treatment-specific survival curve adjusted for
# `celltype karno diagtime age prior` by TMLE on discrete-time hazards;
# StatsPAI's `sp.ltmle_survival` targets longitudinal data (time-varying
# treatment and censoring nodes) and is not set up for this one-time-point
# design, so the TMLE is not reproduced. The unadjusted Kaplan–Meier curves
# of the two arms at the draft's target times 1–10 are compared instead
# (in a randomised trial they estimate the same curves).
#
# **Not covered.** The survival TMLE (`tmle_survival`, `tmle3_Update_survival`).
#
# Original code for this chapter:
# [`11-tmle3survival.R`](original/R_code/11-tmle3survival.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from tlfit import Fit, veteran

v = veteran()

# %% [markdown]
# ## Example 11.1 — Kaplan–Meier survival of each arm at t = 1, …, 10
# Survivor function and Greenwood standard error. Stata: `sts list, by(trt) at(1/10)`.

# %%
km = sp.kaplan_meier(v, "time", "status", group="trt")
tab = km.survival_table
tab = tab() if callable(tab) else tab
b, s = {}, {}
for arm in (0, 1):
    t_arm = tab[tab["group"].astype(str) == str(arm)].sort_values("time")
    for t in range(1, 11):
        row = t_arm[t_arm["time"] <= t].iloc[-1]
        b[f"S{arm}_{t}"], s[f"S{arm}_{t}"] = row["survival"], row["std_err"]
ex11_1 = Fit(pd.Series(b), pd.Series(s))
pd.DataFrame({"S": b, "se": s})
