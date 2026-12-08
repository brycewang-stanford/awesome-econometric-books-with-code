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
# # Chapter 8 — Synthetic Controls
#
# Martin Huber, *Causal Analysis* (MIT Press, 2023), Chapter 8, R examples
# 42–43, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch08.do`](stata/ch08.do) is the author's Stata version
# of the examples; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `synthdid_estimate(Y, N0, T0)` (synthdid) | `sp.sdid(..., method="sdid")` | `sdid ..., vce(placebo)` |
# | `synthdid_estimate(..., omega.intercept = FALSE, weights = list(lambda = 0))` | `sp.sdid(..., method="sc")` | `sdid ..., method(sc)` |
# | `vcov(out, method = "placebo")` | `se_method="placebo"` | `vce(placebo)` |
#
# **How the numbers compare with the book's.** The point estimates are
# compared. The placebo standard errors re-estimate on randomly chosen
# placebo units, which R, Stata and NumPy draw differently, so they are
# shown, not compared.
#
# Original code for this chapter: R
# [`causal_analysis_R_examples.R`](original/causal_analysis_R_examples.R#L415-L435),
# Stata [`causal_analysis_stata_code.do`](original/causal_analysis_stata_code.do#L446-L458)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import statspai as sp
from hca_data import read

# %% [markdown]
# ## Example 42 — Synthetic difference-in-differences
#
# California's tobacco control programme (Proposition 99, 1989) and
# cigarette sales per capita (`california_prop99`, 39 states, 1970–2000):
# unit weights that match the pre-treatment trends of the control states to
# California's, time weights that match the post-treatment level of the
# control states to their pre-treatment periods, and a weighted DiD.

# %%
prop99 = read("california_prop99")
sdid = sp.sdid(prop99, outcome="PacksPerCapita", unit="State", time="Year",
               treated_unit="California", treatment_time=1989, method="sdid",
               se_method="placebo", n_reps=200, seed=1)
ex8_42 = float(sdid.estimate)
print(f"SDID {sdid.estimate:.3f} (placebo SE {sdid.se:.3f})")

# %% [markdown]
# ## Example 43 — The synthetic control method
#
# The same with no time weights and no unit intercept: Abadie, Diamond and
# Hainmueller's synthetic control.

# %%
sc = sp.sdid(prop99, outcome="PacksPerCapita", unit="State", time="Year",
             treated_unit="California", treatment_time=1989, method="sc",
             se_method="placebo", n_reps=200, seed=1)
ex8_43 = float(sc.estimate)
print(f"SC {sc.estimate:.3f} (placebo SE {sc.se:.3f})")
w = sc.model_info["unit_weights"].set_index("unit")["weight"]
print(w[w > 0.001].sort_values(ascending=False).round(3))

# %% [markdown]
# California and its synthetic control: the control states' sales averaged
# with the unit weights (`plot(out)` in the book).

# %%
wide = prop99.pivot(index="Year", columns="State", values="PacksPerCapita")
synthetic = wide[w.index] @ w.to_numpy()
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(wide.index, wide["California"], color="black", label="California")
ax.plot(wide.index, synthetic, "--", color="black", label="synthetic control")
ax.axvline(1988.5, color="grey", lw=0.8)
ax.set_xlabel("year")
ax.set_ylabel("packs per capita")
ax.legend()
plt.show()
