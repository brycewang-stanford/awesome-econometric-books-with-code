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
# # Chapter 10 — Synthetic Control
#
# Scott Cunningham, *Causal Inference: The Mixtape* (2021), Chapter 10, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch10.do`](stata/ch10.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# ## 10.1 — Texas prison expansion and black male incarceration
#
# In 1993 Texas began a large expansion of its prison capacity. A weighted
# average of other states, chosen to match Texas before 1993, stands in for
# what Texas would have looked like without it.
#
# Stata (`synth_1.do`):
# ```stata
# synth bmprison bmprison(1990) bmprison(1992) bmprison(1991) bmprison(1988)
#       alcohol(1990) aidscapita(1990) aidscapita(1991)
#       income ur poverty black(1990) black(1991) black(1992) perc1519(1990),
#       trunit(48) trperiod(1993) unitnames(state)
#       mspeperiod(1985(1)1993) resultsperiod(1985(1)2000)
# ```
#
# Original code for this chapter: [`synth_1.do`](original/Do/synth_1.do),
# [`synth_3.do`](original/Do/synth_3.do),
# [`synth_6.do`](original/Do/synth_6.do),
# [`synth_7.do`](original/Do/synth_7.do) and
# [`texas_synth.do`](original/Do/texas_synth.do)
# ([sources and licence](original/README.md)). The R and Python versions have
# the same names in [`R/`](original/R/) and [`python/`](original/python/).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from mixtape_data import read_data

texas = read_data("texas.dta")

# A predictor without a year (income, ur, poverty) is its 1985-1992 average,
# the years before trperiod(1993).
pre = slice(1985, 1992)
predictors = [("bmprison", 1990, "mean"), ("bmprison", 1992, "mean"), ("bmprison", 1991, "mean"),
              ("bmprison", 1988, "mean"), ("alcohol", 1990, "mean"), ("aidscapita", 1990, "mean"),
              ("aidscapita", 1991, "mean"), ("income", pre, "mean"), ("ur", pre, "mean"),
              ("poverty", pre, "mean"), ("black", 1990, "mean"), ("black", 1991, "mean"),
              ("black", 1992, "mean"), ("perc1519", 1990, "mean")]

# %% [markdown]
# Two details of the Stata run need care.
#
# 1. Without `nested`, `synth` takes V, the weight of each predictor, from a
#    regression of the outcome over `mspeperiod()` on the predictors:
#    `v_method="regression"`. The book's `mspeperiod(1985(1)1993)` includes
#    1993, and `sp.synth` uses the years before `treatment_time`, so
#    `treatment_time=1994` gives it the same outcome window. That is also the
#    split the book uses for its pre/post comparison (1993 counts as "pre").
# 2. Stata's `synth` rounds the donor weights to three decimals and builds the
#    synthetic Texas from the rounded weights. The parity values below do the
#    same; the unrounded weights are printed beside them.

# %%
fit = sp.synth(texas, outcome="bmprison", unit="statefip", time="year", treated_unit=48,
               treatment_time=1994, special_predictors=predictors, v_method="regression",
               placebo=False)
print(fit.summary())

weights = fit.model_info["weights"].set_index("unit")["weight"]
stata_weights = weights.round(3)
print(pd.DataFrame({"weight": weights, "as Stata reports it": stata_weights})[weights > 1e-4])

wide = texas.pivot(index="year", columns="statefip", values="bmprison")


def synthetic(unit_weights):
    return wide[unit_weights.index].mul(unit_weights, axis=1).sum(axis=1)


gap = wide[48] - synthetic(stata_weights[stata_weights > 0])
# Stata's e(RMSPE) is computed from the unrounded weights
gap_unrounded = wide[48] - synthetic(weights[weights > 0])
ex10_1_rmspe = float(np.sqrt((gap_unrounded.loc[1985:1993] ** 2).mean()))
# one variable per donor weight and per year of the gap, for the parity check
for unit, w in stata_weights[stata_weights > 0].items():
    globals()[f"ex10_1_w_{int(unit)}"] = w
for year, g in gap.items():
    globals()[f"ex10_1_gap_{int(year)}"] = g
print(f"pre-period RMSPE (1985-1993): {ex10_1_rmspe:.2f}")

# %%
plt.plot(wide.index, wide[48], label="Texas")
plt.plot(wide.index, wide[48] - gap, "--", label="Synthetic Texas")
plt.axvline(1993, ls=":", color="gray")
plt.ylabel("Black male prisoners")
plt.legend()
plt.show()

# %% [markdown]
# ## 10.2 — Placebo inference (`synth_3.do`–`synth_7.do`)
#
# Re-assign the "treatment" to each state in turn, fit its synthetic control,
# and compare the ratio of post- to pre-period RMSPE. Texas's ratio is the
# second largest of the 46 states the book uses, so $p = 2/46 \approx 0.043$.
#
# The book's loop treats each state in turn and keeps every other state,
# Texas included, in its donor pool; `sp.synth(..., placebo=True)` does the
# same. Each state is fitted directly here so that the ratios use the book's
# list of states and weights rounded to three decimals, the way Stata builds
# the synthetic series.

# %%
statelist = [1, 2, 4, 5, 6, 8, 9, 10, 11, 12, 13, 15, 16, 17, 18, 20, 21, 22, 23, 24, 25, 26,
             27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 45, 46, 47, 48,
             49, 51, 53, 55]


def placebo_gap(unit):
    placebo = sp.synth(texas, outcome="bmprison", unit="statefip", time="year", treated_unit=unit,
                       treatment_time=1994, special_predictors=predictors,
                       v_method="regression", placebo=False)
    w = placebo.model_info["weights"].set_index("unit")["weight"].round(3)
    return wide[unit] - synthetic(w[w > 0])


def rmspe_ratio(g):
    return np.sqrt((g.loc[1994:] ** 2).mean()) / np.sqrt((g.loc[:1993] ** 2).mean())


gaps = pd.DataFrame({s: placebo_gap(s) for s in statelist})
ratios = gaps.apply(rmspe_ratio).sort_values(ascending=False)
for state, ratio in ratios.items():
    globals()[f"ex10_2_ratio_{state}"] = ratio
ex10_2_ratio_tx = ratios[48]
ex10_2_rmspe_tx = float(np.sqrt((gap.loc[:1993] ** 2).mean()))
ex10_2_p = (list(ratios.index).index(48) + 1) / len(ratios)
print(ratios.head())
print(f"Texas: ratio {ex10_2_ratio_tx:.2f}, rank {list(ratios.index).index(48) + 1} of "
      f"{len(ratios)}, p = {ex10_2_p:.3f}")

# %%
plt.hist(ratios, bins=20, color="lightgray", edgecolor="black")
plt.axvline(ex10_2_ratio_tx, color="red")
plt.xlabel("Post/pre RMSPE ratio")
plt.show()

# %% [markdown]
# All the placebo gaps on one picture (`synth_7.do`), Texas in black.

# %%
for state in statelist:
    if state != 48:
        plt.plot(gaps.index, gaps[state], color="gray", lw=0.5)
plt.plot(gaps.index, gaps[48], color="black", lw=2, label="Texas")
plt.axhline(0, ls="--", color="black", lw=0.8)
plt.axvline(1993, ls="--", color="black", lw=0.8)
plt.ylabel("Gap in black male prisoner prediction error")
plt.legend()
plt.show()
