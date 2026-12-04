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
# # Module CM2 — Collider bias ("Hollywood")
#
# Chernozhukov et al., *Applied Causal Inference Powered by ML and AI*,
# notebook `python-colliderbias-hollywood.ipynb` of module CM2 (book
# Chapter 7) with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Talent and beauty are independent; congeniality (success) depends on both.
# Conditioning on the collider — as a regressor or by selecting the
# successful — creates a negative association between talent and beauty.
# (The notebook's back-door sets of the DAG are not an estimate.)
#
# Stata reference: [`stata/ch07.do`](stata/ch07.do); run this script first,
# it writes the 1,000,000 draws (seed 123) to the data cache.
#
# Original code for this chapter:
# [`python-colliderbias-hollywood.ipynb`](original/CM2/python-colliderbias-hollywood.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cml_data import save

np.random.seed(123)
num_samples = 1_000_000
talent = np.random.normal(size=num_samples)
beauty = np.random.normal(size=num_samples)
congeniality = talent + beauty + np.random.normal(size=num_samples)
df = pd.DataFrame({"talent": talent, "beauty": beauty, "congeniality": congeniality})
save(df, "ch07_hollywood")

# %%
sec7_1_ols = sp.regress("talent ~ beauty", data=df)
sec7_1_ols_collider = sp.regress("talent ~ beauty + congeniality", data=df)
sec7_1_ols_selected = sp.regress("talent ~ beauty", data=df[df.congeniality > 0])
pd.DataFrame({"no collider": sec7_1_ols.params, "collider as control": sec7_1_ols_collider.params,
              "selected on collider > 0": sec7_1_ols_selected.params})
