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
# # Chapter 5 — Chains, forks and colliders
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 5,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Book (Python) | StatsPAI | Stata |
# |---|---|---|
# | `sm.OLS(c, sm.add_constant(X)).fit()` | `sp.regress("c ~ a + b", data=df)` | `regress c a b` |
#
# Each of the three graphs (chain A → B → C, fork A ← B → C, collider
# A → B ← C) is simulated with 1,000 draws, noise level 0.2, and C is
# regressed on A and B. Conditioning on B blocks the path in the chain and the
# fork (the coefficient on A is near zero) but opens it in the collider (A
# gets a coefficient near −1).
#
# **Seed.** The notebook sets no seed, so the book's draws cannot be
# reproduced. This port sets `np.random.seed(45)` once, before the chain;
# the coefficients are therefore close to, but not equal to, the book's
# (book chain: R² 0.965; fork: R² 0.962).
#
# **Not covered.** The graphs (graphviz) and the scatterplots.
#
# Original code for this chapter:
# [`Chapter_05.ipynb`](original/Chapter_05.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cdfit import write_sim

NOISE_LEVEL = .2
N_SAMPLES = 1000
np.random.seed(45)

# %% [markdown]
# ## Example 5.1 — chain A → B → C (c7, c9)
#
# Stata: `regress c a b`.

# %%
a = np.random.randn(N_SAMPLES)
b = a + NOISE_LEVEL * np.random.randn(N_SAMPLES)
c = b + NOISE_LEVEL * np.random.randn(N_SAMPLES)
chain = write_sim("ch05_chain", pd.DataFrame({"a": a, "b": b, "c": c}))
ex5_1 = sp.regress("c ~ a + b", data=chain)
print(ex5_1.summary())

# %% [markdown]
# ## Example 5.2 — fork A ← B → C (c11, c13)
#
# Stata: `regress c a b`.

# %%
b = np.random.randn(N_SAMPLES)
a = b + NOISE_LEVEL * np.random.randn(N_SAMPLES)
c = b + NOISE_LEVEL * np.random.randn(N_SAMPLES)
fork = write_sim("ch05_fork", pd.DataFrame({"a": a, "b": b, "c": c}))
ex5_2 = sp.regress("c ~ a + b", data=fork)
print(ex5_2.summary())

# %% [markdown]
# ## Example 5.3 — collider A → B ← C (c15, c17)
#
# Stata: `regress c a b`. A and C are independent, but once B is in the
# regression A predicts C: c = b − a − 0.2u, so the coefficients approach
# −1 and +1. (The book prints R² = 1.000 for this cell, which its code
# cannot produce with noise 0.2; that output is dated a day before the
# other cells, so it probably comes from an earlier version of the cell.)

# %%
a = np.random.randn(N_SAMPLES)
c = np.random.randn(N_SAMPLES)
b = a + c + NOISE_LEVEL * np.random.randn(N_SAMPLES)
coll = write_sim("ch05_collider", pd.DataFrame({"a": a, "b": b, "c": c}))
ex5_3 = sp.regress("c ~ a + b", data=coll)
print(ex5_3.summary())
