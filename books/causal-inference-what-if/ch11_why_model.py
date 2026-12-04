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
# # Chapter 11 — Why Model?
#
# Hernán and Robins, *Causal Inference: What If*, Programs 11.1–11.3, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch11.do`](stata/ch11.do) runs Eleanor Murray's
# `chapter11.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter:
# [`chapter11.ipynb`](original/python/chapter11.ipynb),
# [`chapter11.R`](original/r/chapter11.R),
# [`chapter11.sas`](original/sas/chapter11.sas) and
# [`chapter11.do`](original/stata/chapter11.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from whatiffit import lc

# Figure 11.1: a dichotomous treatment; Figure 11.2: four levels;
# Figure 11.3: a continuous treatment
fig1 = pd.DataFrame({"A": [1] * 8 + [0] * 8,
                     "Y": [200, 150, 220, 110, 50, 180, 90, 170, 170, 30, 70, 110, 80, 50, 10, 20]})
fig2 = pd.DataFrame({"A": [1] * 4 + [2] * 4 + [3] * 4 + [4] * 4,
                     "Y": [110, 80, 50, 40, 170, 30, 70, 50, 110, 50, 180, 130, 200, 150, 220, 210]})
fig3 = pd.DataFrame({"A": [3, 11, 17, 23, 29, 37, 41, 53, 67, 79, 83, 97, 60, 71, 15, 45],
                     "Y": [21, 54, 33, 101, 85, 65, 157, 120, 111, 200, 140, 220, 230, 217, 11, 190]})

# %% [markdown]
# ## Program 11.1 — Sample means by treatment level
#
# ```stata
# bysort A: sum Y
# ```

# %%
ex11_1_a0, ex11_1_a1 = (float(fig1.Y[fig1.A == a].mean()) for a in (0, 1))
for a in (1, 2, 3, 4):
    globals()[f"ex11_1_fig2_a{a}"] = float(fig2.Y[fig2.A == a].mean())
print(sp.sumstats(fig2, vars=["Y"], by="A", output="dataframe"))

# %% [markdown]
# ## Program 11.2 — A two-parameter linear model
#
# ```stata
# regress Y A
# lincom _b[_cons] + 90*_b[A]
# ```

# %%
ex11_2_fig3 = sp.regress("Y ~ A", data=fig3)
print(ex11_2_fig3.summary())
ex11_2_at90 = lc(sp.lincom(ex11_2_fig3, "_cons + 90*A"))
ex11_2_fig1 = sp.regress("Y ~ A", data=fig1)   # nonparametric: two means

# %% [markdown]
# ## Program 11.3 — Adding a quadratic term

# %%
fig3["Asq"] = fig3.A ** 2
ex11_3 = sp.regress("Y ~ A + Asq", data=fig3)
print(ex11_3.summary())
ex11_3_at90 = lc(sp.lincom(ex11_3, "_cons + 90*A + 8100*Asq"))
