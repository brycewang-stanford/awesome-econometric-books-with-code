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
# # Chapter 11 — Treatment Effects under Interference
#
# Martin Huber, *Causal Analysis* (MIT Press, 2023), Chapter 11, R example
# 52, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `estimates_hierarchical(dat)` (interference) | `sp.two_stage_interference(...)` | — |
#
# **Not compared with Stata.** The author has no Stata code for this
# example and Stata has no command for two-stage (saturation) designs. The
# results are StatsPAI's.
#
# Original code for this chapter: R
# [`causal_analysis_R_examples.R`](original/causal_analysis_R_examples.R#L514-L526)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from hca_data import read

# %% [markdown]
# ## Example 52 — Direct and spillover effects of health insurance
#
# An experiment in Indian villages (`india` in `causalweight`): villages
# were randomized to a low or a high share of households offered health
# insurance (`mech` = 1 for the high share), then households within each
# village were randomized to the offer (`treat`). The outcome is hospital
# expenditure (`EXPhosp_1`). Direct effects compare offered and not offered
# households within a saturation; indirect (spillover) effects compare the
# households not offered across saturations (Hudgens and Halloran 2008).
#
# `sp.two_stage_interference` takes each village's saturation, the share
# to be treated: 40% and 80% in this design (the realized shares are 0.40
# and 0.80). Like the book, households with a missing value are dropped
# (`na.omit`); four villages are then left with offered or with not offered
# households only, which a within-village comparison cannot use, so they
# are dropped as well.

# %%
india = read("india").dropna().reset_index(drop=True)
print(india.groupby("mech")["treat"].mean().round(3))
india["saturation"] = india["mech"].map({0: 0.4, 1: 0.8})
both_arms = india.groupby("village_id")["treat"].transform("nunique") == 2
print(f"{india.loc[~both_arms, 'village_id'].nunique()} villages with one arm only")
inter = sp.two_stage_interference(india[both_arms], y="EXPhosp_1", treat="treat",
                                  group="village_id", saturation="saturation")
pd.set_option("display.width", 120)
print(inter.detail.round(3).to_string(index=False))
