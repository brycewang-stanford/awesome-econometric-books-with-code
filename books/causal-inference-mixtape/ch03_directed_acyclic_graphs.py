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
# # Chapter 3 — Directed Acyclic Graphs
#
# Scott Cunningham, *Causal Inference: The Mixtape* (2021), Chapter 3, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
#
# Both examples are simulations. Stata's and NumPy's random number generators
# differ, so the draws (and the digits) differ from the book's; what they
# illustrate does not. There is no parity check for this chapter; the book's
# code is in [`stata/ch03.do`](stata/ch03.do).
#
# Original code for this chapter:
# [`collider_discrimination.do`](original/Do/collider_discrimination.do) and
# [`moviestar.do`](original/Do/moviestar.do)
# ([sources and licence](original/README.md)). The R and Python versions have
# the same names in [`R/`](original/R/) and [`python/`](original/python/).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

rng = np.random.default_rng(3444)

# %% [markdown]
# ## 3.1 — Gender discrimination and the collider occupation
#
# Stata (`collider_discrimination.do`): women are paid less directly
# (discrimination) and are steered into worse occupations. Controlling for
# occupation, a collider of discrimination and ability, makes the direct
# effect look smaller than it is.

# %%
n = 10_000
sim = pd.DataFrame({"female": (rng.uniform(size=n) >= 0.5).astype(int), "ability": rng.normal(size=n)})
sim["discrimination"] = sim["female"]
sim["occupation"] = 1 + 2 * sim.ability - 2 * sim.discrimination + rng.normal(size=n)
sim["wage"] = 1 - sim.discrimination + sim.occupation + 2 * sim.ability + rng.normal(size=n)

models = [sp.regress(f, data=sim) for f in ["wage ~ discrimination",
                                           "wage ~ discrimination + occupation",
                                           "wage ~ discrimination + occupation + ability"]]
print(sp.regtable(*models, model_labels=["Biased (total)", "Collider", "Unbiased (direct)"]))

# %% [markdown]
# The true direct effect is −1 and the total effect −3. Adding occupation alone
# opens the path discrimination → occupation ← ability → wage and biases the
# estimate; adding ability as well closes it again.
#
# ## 3.2 — Movie stars: beauty and talent
#
# Stata (`moviestar.do`): beauty and talent are independent, but among the
# 15 percent who become stars (score above the 85th percentile) they are
# negatively correlated.

# %%
stars = pd.DataFrame({"beauty": rng.normal(size=2500), "talent": rng.normal(size=2500)})
stars["score"] = stars.beauty + stars.talent
stars["star"] = (stars.score >= stars.score.quantile(0.85)).astype(int)

for label, group in [("everyone", stars), ("stars", stars[stars.star == 1]),
                     ("non-stars", stars[stars.star == 0])]:
    slope = sp.regress("beauty ~ talent", data=group).params["talent"]
    print(f"{label:10s} slope of beauty on talent: {slope:+.3f}")

fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharex=True, sharey=True)
for ax, (label, group) in zip(axes, [("Everyone", stars), ("Stars", stars[stars.star == 1]),
                                     ("Non-stars", stars[stars.star == 0])]):
    ax.scatter(group.talent, group.beauty, s=3, color="black")
    ax.set_title(label)
    ax.set_xlabel("Talent")
axes[0].set_ylabel("Beauty")
plt.show()
