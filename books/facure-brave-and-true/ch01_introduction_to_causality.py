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
# # Chapter 1 — Introduction to Causality
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 1](https://matheusfacure.github.io/python-causality-handbook/01-Introduction-To-Causality.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# The chapter simulates tablets in schools (`np.random.seed(123)`) and works
# through a table of potential outcomes. The simulated data are written to
# the data cache so that the do-file uses the same draws.
#
# Original code for this chapter:
# [`01-Introduction-To-Causality.ipynb`](original/causal-inference-for-the-brave-and-true/01-Introduction-To-Causality.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.special import expit
from fb_data import save_sim
from fbfit import scalars

# %%
np.random.seed(123)
n = 100
tuition = np.random.normal(1000, 300, n).round()
tablet = np.random.binomial(1, expit((tuition - tuition.mean()) / tuition.std())).astype(bool)
enem_score = np.random.normal(200 - 50 * tablet + 0.7 * tuition, 200)
enem_score = (enem_score - enem_score.min()) / enem_score.max()
enem_score *= 1000

data = pd.DataFrame(dict(enem_score=enem_score, Tuition=tuition, Tablet=tablet.astype(int)))
save_sim(data, "ch01_tablets.csv")

data.boxplot(column="enem_score", by="Tablet", figsize=(5, 6))
plt.title("ENEM score by Tablet in Class")
plt.suptitle("")
plt.show()

# %% [markdown]
# ## Association: the difference in means
#
# The box plot compares the average ENEM score of schools with and without
# tablets. That difference is the slope of a regression on the dummy.
#
# ```stata
# regress enem_score Tablet
# ```

# %%
ex1_1 = sp.regress("enem_score ~ Tablet", data=data)
print(ex1_1.summary())

plt.figure(figsize=(8, 5))
for t, c in ((0, "C0"), (1, "C1")):
    sub = data[data["Tablet"] == t]
    plt.scatter(sub["Tuition"], sub["enem_score"], c=c, label=f"Tablet={bool(t)}")
plt.title("ENEM score by Tuition Cost")
plt.legend()
plt.show()

# %% [markdown]
# ## Potential outcomes
#
# With both potential outcomes known, the ATE is the mean of the individual
# effects and the ATT their mean over the treated. In practice only one
# outcome per unit is seen, so the individual effects are missing.

# %%
po = pd.DataFrame(dict(
    i=[1, 2, 3, 4],
    Y0=[500, 600, 800, 700],
    Y1=[450, 600, 600, 750],
    T=[0, 0, 1, 1],
    Y=[500, 600, 600, 750],
    TE=[-50, 0, -200, 50],
))
print(po)
# Stata: summarize TE; summarize TE if T == 1; regress Y T
naive = sp.regress("Y ~ T", data=po)
ex1_2 = scalars(ate=po["TE"].mean(), att=po.query("T==1")["TE"].mean(),
                naive_difference=naive.params["T"])
print(ex1_2.params)

po_observed = po.assign(Y0=np.where(po["T"] == 0, po["Y0"], np.nan),
                        Y1=np.where(po["T"] == 1, po["Y1"], np.nan), TE=np.nan)
print(po_observed)
