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
# # Chapter 3 — The Algebra of Least Squares
#
# Bruce E. Hansen, *Econometrics* (2022), Chapter 3, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch03.do`](stata/ch03.do) runs the author's `chapter3.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. The data are the
# March 2009 Current Population Survey.
#
# Original code for this chapter: [`chapter3.do`](original/chapter3.do),
# [`chapter3.m`](original/chapter3.m), [`chapter3.R`](original/chapter3.R),
# [`leverage.R`](original/leverage.R) and the figure programs
# [`figure3_*.R`](original/) ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from hansen_data import read_data, f32
from hfit import summ

cps = read_data("cps09mar")
cps["wage"] = f32(np.log(cps.earnings / (cps.hours * cps.week)))
cps["experience"] = cps.age - cps.education - 6
cps["exp2"] = f32(cps.experience ** 2 / 100)
cps["mbf"] = ((cps.race == 2) & (cps.marital <= 2) & (cps.female == 1)).astype(float)
cps["mbf12"] = ((cps.mbf == 1) & (cps.experience == 12)).astype(float)
cps["sam"] = ((cps.race == 4) & (cps.marital == 7) & (cps.female == 0)).astype(float)

# %% [markdown]
# ## Section 3.7 — Two small subsamples
#
# ```stata
# reg wage education if mbf12 == 1
# reg wage education experience exp2 if sam == 1
# ```

# %%
sec3_7_mbf12 = sp.regress("wage ~ education", data=cps[cps.mbf12 == 1])
sam = cps[cps.sam == 1]
sec3_7_sam = sp.regress("wage ~ education + experience + exp2", data=sam)
print(sec3_7_sam.summary())

# %% [markdown]
# ## Section 3.21 — Leverage and influential observations
#
# `predict ..., hat` and the leave-one-out change in the prediction
# d = e·h/(1 − h).
# ```stata
# predict leverage, hat
# predict e, residual
# gen d = e*leverage/(1-leverage)
# summarize d if sam == 1
# ```

# %%
inf = sp.influence_measures(sec3_7_sam)
h = inf["leverage"].to_numpy()
d = np.asarray(sec3_7_sam.residuals()) * h / (1 - h)
sam = sam.assign(d=d)
sec3_21_influence = summ(sam, ["d"])
sec3_21_maxlev = float(h.max())
print(f"largest leverage {sec3_21_maxlev:.4f}, largest |d| {np.abs(d).max():.4f}")

# %% [markdown]
# ## Section 3.22 — Without the observation with 51 years of experience

# %%
r = sam[sam.experience < 51]
sec3_22_restricted = sp.regress("wage ~ education + experience + exp2", data=r)
h1 = sp.influence_measures(sec3_22_restricted)["leverage"].to_numpy()
r = r.assign(d1=np.asarray(sec3_22_restricted.residuals()) * h1 / (1 - h1))
sec3_22_influence = summ(r, ["d1"])
print(sec3_22_restricted.summary())
