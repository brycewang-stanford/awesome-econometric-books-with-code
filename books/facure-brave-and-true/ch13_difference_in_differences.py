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
# # Chapter 13 — Difference-in-Differences
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 13](https://matheusfacure.github.io/python-causality-handbook/13-Difference-in-Differences.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# Billboards in Porto Alegre (POA) in July; Florianópolis is the control
# city. Deposits are compared before (May) and after (July).
#
# Original code for this chapter:
# [`13-Difference-in-Differences.ipynb`](original/causal-inference-for-the-brave-and-true/13-Difference-in-Differences.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import statspai as sp
from fb_data import read
from fbfit import effect, scalars

# %%
data = read("billboard_impact.csv")
print(data.head())

# %% [markdown]
# ## The four means
#
# ```stata
# mean deposits, over(poa jul)
# ```

# %%
poa_before = data.query("poa==1 & jul==0")["deposits"].mean()
poa_after = data.query("poa==1 & jul==1")["deposits"].mean()
fl_before = data.query("poa==0 & jul==0")["deposits"].mean()
fl_after = data.query("poa==0 & jul==1")["deposits"].mean()
diff_in_diff = (poa_after - poa_before) - (fl_after - fl_before)
print("before/after in POA:", poa_after - poa_before)
print("POA vs Florianópolis after:", poa_after - fl_after)
print("diff-in-diff:", diff_in_diff)
ex13_1 = scalars(poa_before=poa_before, poa_after=poa_after, fl_before=fl_before, fl_after=fl_after,
                 diff_in_diff=diff_in_diff)

# %%
plt.figure(figsize=(10, 5))
plt.plot(["May", "Jul"], [fl_before, fl_after], label="FL", lw=2)
plt.plot(["May", "Jul"], [poa_before, poa_after], label="POA", lw=2)
plt.plot(["May", "Jul"], [poa_before, poa_before + (fl_after - fl_before)],
         label="Counterfactual", lw=2, color="C2", ls="-.")
plt.legend()
plt.show()

# %% [markdown]
# ## The regression
#
# ```stata
# regress deposits c.poa##c.jul
# ```

# %%
ex13_2 = sp.regress("deposits ~ poa * jul", data=data)
print(ex13_2.summary())

# %% [markdown]
# `sp.did_2x2` gives the interaction directly, with heteroskedasticity-robust
# standard errors by default (Stata `regress ..., vce(robust)`).

# %%
did = sp.did_2x2(data, y="deposits", treat="poa", time="jul")
print(did.summary())
ex13_3 = effect(did, "ATT")
