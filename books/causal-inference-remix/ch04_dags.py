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
# # Chapter 4 — Directed Acyclic Graphs
#
# Scott Cunningham, *Causal Inference: The Remix* (2026;
# [online](https://mixtape.scunning.com/04-Directed_Acyclical_Graphs.html)),
# Chapter 4, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch04.do`](stata/ch04.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (Stata) | StatsPAI | Stata reference |
# |---|---|---|
# | `reg y x, robust` | `sp.regress("y ~ x", robust="hc1")` | same |
# | `regress y x` | `sp.regress("y ~ x")` | same |
# | `egen c85 = pctile(score), p(85)` | `np.percentile(..., method="averaged_inverted_cdf")` | same |
#
# **How the numbers compare with the book's.** All three examples are
# simulations. Stata's random numbers cannot be reproduced in NumPy, so each
# process is drawn once with NumPy ([`rmx_data.py`](rmx_data.py)); the
# do-file reads the same draws. The estimates are therefore identical between
# the two programs and close to, not equal to, the values in the book's
# comments (2.76 and 1.995 for the college example). The discrimination
# example sets no seed in the book; a fixed seed is used here.
#
# Original code for this chapter:
# [`04-Directed_Acyclical_Graphs.do`](original/04-Directed_Acyclical_Graphs.do)
# and [`.R`](original/04-Directed_Acyclical_Graphs.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import statspai as sp
from rmx_data import draws_dag_college, draws_discrimination, draws_movie_stars

# %% [markdown]
# ## 4.2 — The backdoor criterion: college and earnings
#
# Background → parental education → family income → college → earnings,
# with backdoor paths from college to earnings through income. The effect of
# college is 2. Without controls the estimate is biased; controlling for
# family income, a noncollider on every backdoor path, closes them all.

# %%
dag = draws_dag_college()
sec4_2_naive = sp.regress("earnings ~ college", data=dag, robust="hc1")
sec4_2_backdoor = sp.regress("earnings ~ college + income", data=dag, robust="hc1")
print(f"naive {sec4_2_naive.params['college']:.3f}; controlling for income "
      f"{sec4_2_backdoor.params['college']:.3f} (truth 2)")

# %% [markdown]
# ## 4.3 — Collider bias: movie stars
#
# Beauty and talent are independent. Only the top 15% of the sum
# beauty + talent become stars. Conditioning on stardom, a collider, makes
# beauty and talent negatively correlated.
#
# Stata's `egen pctile()` takes the 85th percentile of 2,500 values as the
# average of the 2,125th and 2,126th order statistics:
# `method="averaged_inverted_cdf"` in NumPy.

# %%
stars = draws_movie_stars()
stars["score"] = stars["beauty"] + stars["talent"]
c85 = np.percentile(stars["score"], 85, method="averaged_inverted_cdf")
stars["star"] = (stars["score"] >= c85).astype(float)
sec4_3_stars_all = sp.regress("beauty ~ talent", data=stars)
sec4_3_stars_star = sp.regress("beauty ~ talent + star", data=stars)
print(f"85th percentile of the score: {c85:.4f}; {int(stars['star'].sum())} stars")
print(f"beauty on talent: {sec4_3_stars_all.params['talent']:.4f}; "
      f"adding the star dummy: {sec4_3_stars_star.params['talent']:.4f}")

fig, axes = plt.subplots(1, 3, figsize=(10, 3.2), sharex=True, sharey=True)
for ax, (title, rows) in zip(axes, [("Not stars", stars["star"] == 0),
                                    ("Stars", stars["star"] == 1),
                                    ("Total", stars["star"] >= 0)]):
    ax.scatter(stars.loc[rows, "talent"], stars.loc[rows, "beauty"], s=2, color="black")
    ax.set_title(title)
    ax.set_xlabel("Talent")
axes[0].set_ylabel("Beauty")
plt.show()

# %% [markdown]
# ## 4.3 — Discrimination and collider bias
#
# Every woman faces discrimination, which lowers her occupation and her wage.
# Occupation is a collider between discrimination and ability. Controlling
# for occupation alone opens the path through ability and even flips the sign
# of the discrimination effect; controlling for ability as well recovers the
# direct effect of −1.

# %%
disc = draws_discrimination()
sec4_3_disc_1 = sp.regress("wage ~ discrimination", data=disc)
sec4_3_disc_2 = sp.regress("wage ~ discrimination + occupation", data=disc)
sec4_3_disc_3 = sp.regress("wage ~ discrimination + occupation + ability", data=disc)
print(sp.esttab(sec4_3_disc_1, sec4_3_disc_2, sec4_3_disc_3, se=True))
