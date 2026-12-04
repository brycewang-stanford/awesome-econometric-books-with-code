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
# # Chapter 5 — Causal inference is not (just) a statistical problem
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 5,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# The Datasaurus dozen (same correlation, different pictures) and the causal
# quartet (same statistics, different causal structures: collider,
# confounder, mediator, M-bias), from the datasauRus and quartets packages.
#
# Original code for this chapter:
# [`05-not-just-a-stats-problem.qmd`](original/chapters/05-not-just-a-stats-problem.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cir_data import load
from cirfit import scalars

warnings.filterwarnings("ignore")
PARITY_NOTES = {}

# %% [markdown]
# ## The Datasaurus dozen: one correlation, thirteen pictures
#
# ```stata
# bysort dataset: correlate x y
# ```

# %%
dz = load("datasaurus_dozen")
cors = dz.groupby("dataset").apply(lambda g: g["x"].corr(g["y"]))
print(cors.round(2))
ex5_1 = scalars(**{k: v for k, v in cors.items()})

# %% [markdown]
# ## The causal quartet
#
# For each data set: the coefficient of `exposure` without and with
# `covariate`, and the correlation of `exposure` and `covariate`.
#
# ```stata
# regress outcome exposure if dataset == `d'
# regress outcome exposure covariate if dataset == `d'
# correlate exposure covariate if dataset == `d'
# ```

# %%
cq = load("causal_quartet")
names = sorted(cq["dataset"].unique())
for j, name in enumerate(names, start=1):
    g = cq[cq["dataset"] == name]
    globals()[f"ex5_2_d{j}_x"] = sp.regress("outcome ~ exposure", data=g)
    globals()[f"ex5_2_d{j}_xz"] = sp.regress("outcome ~ exposure + covariate", data=g)
    globals()[f"ex5_2_d{j}_cor"] = float(g["exposure"].corr(g["covariate"]))
    print(name, globals()[f"ex5_2_d{j}_x"].params["exposure"], globals()[f"ex5_2_d{j}_xz"].params["exposure"],
          globals()[f"ex5_2_d{j}_cor"])

# %% [markdown]
# ## Fit statistics do not pick the right model
#
# The change in RMSE and in R² when `covariate` is added.

# %%
rows = {}
for j, name in enumerate(names, start=1):
    g = cq[cq["dataset"] == name]
    m1, m2 = globals()[f"ex5_2_d{j}_x"], globals()[f"ex5_2_d{j}_xz"]
    rmse1 = np.sqrt(np.mean((g["outcome"] - m1.predict(g)) ** 2))
    rmse2 = np.sqrt(np.mean((g["outcome"] - m2.predict(g)) ** 2))
    rows[f"rmse{j}"] = rmse2 - rmse1
    rows[f"r2_{j}"] = m2.r2 - m1.r2
ex5_3 = scalars(**rows)
print(ex5_3.params)

# %% [markdown]
# ## Time ordering identifies the right adjustment
#
# `lm(outcome_followup ~ exposure_baseline + covariate_baseline)` in each data
# set of `causal_quartet_time`; the truths are 1, 0.5, 1, 1.
#
# ```stata
# regress outcome_followup exposure_baseline covariate_baseline if dataset == `d'
# ```

# %%
ct = load("causal_quartet_time")
for j, name in enumerate(sorted(ct["dataset"].unique()), start=1):
    g = ct[ct["dataset"] == name]
    globals()[f"ex5_4_d{j}"] = sp.regress("outcome_followup ~ exposure_baseline + covariate_baseline", data=g)
    print(name, globals()[f"ex5_4_d{j}"].params["exposure_baseline"])
