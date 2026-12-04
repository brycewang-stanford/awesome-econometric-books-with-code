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
# # Chapter 4 — Describing Relationships
#
# Nick Huntington-Klein, *The Effect* (2nd ed.), Chapter 4, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata code
# is the chapter's; the do-file [`stata/ch04.do`](stata/ch04.do) runs it and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Working women in
# the Mroz data.
#
# Original code for this chapter:
# [`DescribingRelationships.do`](original/DescribingRelationships.do),
# [`DescribingRelationships.py`](original/DescribingRelationships.py) and
# [`DescribingRelationships.R`](original/DescribingRelationships.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from effect_data import read_data
from fxfit import summ

d = read_data("Mroz")
d = d[d.lfp == 1].copy()
d["earn"] = np.exp(d.lwg).astype("float32").astype(float)   # Stata's generate stores floats
d = d[~(d.inc < 0)].copy()
ex4_1_summ = summ(d, ["inc", "lwg", "earn"])

# %% [markdown]
# ## Conditional means: by college attendance and by income bins
#
# ```stata
# table wc, stat(mean earn)
# egen inc_cut = cut(inc), group(10) label
# table inc_cut, stat(mean earn)
# ```
# `egen, cut() group(10)` cuts at the deciles of `inc` with Stata's
# percentile definition.

# %%
by_wc = sp.collapse(d, {"earn": "mean"}, by="wc")
print(by_wc)
for w, v in zip(by_wc.wc, by_wc.earn):
    globals()[f"ex4_2_wc{int(w)}"] = float(v)

cuts = np.percentile(d.inc, np.arange(10, 100, 10), method="averaged_inverted_cdf")
d["inc_cut"] = np.searchsorted(cuts, d.inc, side="right")
by_bin = sp.collapse(d, {"earn": "mean"}, by="inc_cut")
print(by_bin)
for g, v in zip(by_bin.inc_cut, by_bin.earn):
    globals()[f"ex4_3_bin{int(g)}"] = float(v)

# %% [markdown]
# ## A fitted line
#
# ```stata
# generate loginc = log(inc)
# twoway scatter loginc lwg || lfit loginc lwg
# reg lwg loginc
# reg lwg loginc wc k5
# ```

# %%
d["loginc"] = np.log(d.inc).astype("float32").astype(float)
ex4_4_reg = sp.regress("lwg ~ loginc", data=d)
ex4_5_reg_controls = sp.regress("lwg ~ loginc + wc + k5", data=d)
print(ex4_4_reg.summary())
print(ex4_5_reg_controls.summary())

fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(d.lwg, d.loginc, s=10)
fit = sp.regress("loginc ~ lwg", data=d)
grid = np.linspace(d.lwg.min(), d.lwg.max(), 50)
ax.plot(grid, fit.params["Intercept"] + fit.params["lwg"] * grid, color="firebrick")
ax.set(xlabel="log wage", ylabel="log other income")
plt.show()
