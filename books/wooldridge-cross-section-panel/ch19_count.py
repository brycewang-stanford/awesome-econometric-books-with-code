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
# # Chapter 19 — Count Data and Related Models
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch19.do`](stata/ch19.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch19.txt`](original/ch19.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


fe = read_data("fertil2")
x = ["educ", "age", "agesq", "evermarr", "urban", "electric", "tv"]
F = "children ~ " + " + ".join(x)

# %% [markdown]
# ## Example 19.1 — Children ever born: linear and Poisson regression
#
# ```stata
# glm children $x, family(poisson) link(log) robust
# ```

# %%
ex19_1_ols = sp.regress(F, data=fe)
ex19_1_poisson = sp.glm(F, data=fe, family="poisson", robust="robust")
print(ex19_1_poisson.summary())
d = fe.dropna(subset=["children"] + x)
ex19_1_ll = sp.poisson(F, data=fe).model_info["ll"]
mu = np.asarray(ex19_1_poisson.predict(d))
res = d.children.to_numpy() - mu
ex19_1_sigma = float(np.sqrt(np.mean(res ** 2 / mu) * len(d) / (len(d) - 7)))
print(f"sigma (Pearson) = {ex19_1_sigma:.4f}")

# %% [markdown]
# ## Example 19.2 — Endogenous education: a control function

# %%
ex19_2_first = sp.regress("educ ~ frsthalf + age + agesq + evermarr + urban + electric + tv", data=fe)
s = fe.dropna(subset=["educ", "frsthalf", "age", "agesq", "evermarr", "urban", "electric", "tv"]).copy()
s["r"] = np.asarray(ex19_2_first.residuals())
ex19_2_cf = sp.glm(F + " + r", data=s, family="poisson", robust="robust")
print(ex19_2_cf.summary())
