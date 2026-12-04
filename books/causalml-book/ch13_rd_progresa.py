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
# # Module T — Regression discontinuity: Progresa
#
# Chernozhukov et al., *Applied Causal Inference Powered by ML and AI*,
# notebook `T_4_Regression_Discontinuity_on_Progresa_Data.ipynb` (book
# Chapter 17) with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Households below a poverty-index cutoff received Progresa transfers; the
# outcomes are food and non-food consumption one and two years later.
#
# Stata reference: [`stata/ch13.do`](stata/ch13.do) (`rdrobust`).
#
# The notebook's first estimate is a local linear fit with the
# Imbens–Kalyanaraman bandwidth of the `rdd` package, and its last section
# adjusts with random forests, boosting and a cross-validated lasso; those
# are not ported (no StatsPAI/Stata counterpart for the `rdd` bandwidth;
# the ML adjustments are tuned by randomisation and CV).
#
# Original code for this chapter:
# [`T/T_4_Regression_Discontinuity_on_Progresa_Data.ipynb`](original/T/T_4_Regression_Discontinuity_on_Progresa_Data.ipynb)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from cml_data import read
from cmfit import est

df = read("progresa.csv").dropna()
df = df.drop(columns=[c for c in df.columns if c.startswith("Unnamed")])
df = df.rename(columns={"index": "pov_index"})
print(df.shape)

# %% [markdown]
# `rdrobust` with ρ = 1 (pilot bandwidth b = h), no mass-point adjustment:
# the conventional local linear estimate and the robust bias-corrected
# standard error, as the notebook tabulates.

# %%
outcomes = {"food_t1": "conspcfood_t1", "nonfood_t1": "conspcnonfood_t1",
            "food_t2": "conspcfood_t2", "nonfood_t2": "conspcnonfood_t2"}
covs = ["hhpiso", "hhrooms", "hhwater", "hhwaterin", "hhbano", "hhownhouse", "hhsize", "hhelect", "headage",
        "heademp", "wifeage", "wifeeduc", "headeduc", "child_0to5", "boy_0to5", "conspcfood_t0",
        "conspcnonfood_t0"]


def rd(outcome, covariates=None):
    r = sp.rdrobust(df, y=outcome, x="pov_index", c=0, rho=1, masspoints="off", covs=covariates)
    mi = r.model_info
    return est(mi["conventional"]["estimate"], mi["robust"]["se"], h=mi["bandwidth_h"])


rows = {}
for key, col in outcomes.items():
    globals()[f"sec13_1_{key}"] = rows[key] = rd(col)
    globals()[f"sec13_2_{key}_covs"] = rows[key + " (covs)"] = rd(col, covs)
pd.DataFrame({k: [v.params["b"], v.std_errors["b"], v.params["h"]] for k, v in rows.items()},
             index=["LATE", "robust s.e.", "h"]).T.round(3)

# %%
PARITY_NOTES = {k: "StatsPAI problem: sp.rdrobust's MSE-optimal bandwidth differs from Stata's rdrobust "
                   "11.1.1 by 0.01-0.2% (food, t1: h 0.3716484 against 0.3714384), which moves the "
                   "estimate and the robust standard error by up to 0.4%."
                for k in ["sec13_1_food_t1", "sec13_2_food_t1_covs", "sec13_1_nonfood_t1",
                          "sec13_2_nonfood_t1_covs", "sec13_1_food_t2", "sec13_2_food_t2_covs",
                          "sec13_1_nonfood_t2", "sec13_2_nonfood_t2_covs"]}
