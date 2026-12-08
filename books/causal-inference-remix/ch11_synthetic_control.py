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
# # Chapter 11 — Synthetic Control
#
# Scott Cunningham, *Causal Inference: The Remix* (2026;
# [online](https://mixtape.scunning.com/11-Synthetic_Control.html)),
# Chapter 11, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch11.do`](stata/ch11.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (Stata) | StatsPAI | Stata reference |
# |---|---|---|
# | `synth y x(1990) ..., trunit(48) trperiod(1993) mspeperiod(...)` | `sp.synth(..., special_predictors=..., v_method="regression")` | `synth` |
# | placebo loop over 46 states, post/pre RMSPE ratio | `sp.synth` for each state | the book's loop |
# | `allsynth ..., bcorrect(merge ridge)` (classic fit) | `sp.synth(...)` | `allsynth` |
#
# The Texas code of section 11.1 is the same as in the 1st edition
# ([`causal-inference-mixtape`](../causal-inference-mixtape/ch10_synthetic_control.py)).
#
# **Not covered.** The ridge bias correction of `allsynth` (Abadie and L'Hour
# 2021; section 11.3): StatsPAI has no bias-corrected synthetic control. The
# classic fit `allsynth` reports beside it (weights and gaps) is compared.
# The R version of the book's code uses `augsynth` (ridge-augmented SCM,
# Ben-Michael, Feller and Rothstein 2021), a different correction;
# `sp.augsynth` implements it, but the book's Stata code has no counterpart,
# so it is shown at the end without a parity check.
#
# Original code for this chapter:
# [`11-Synthetic_Control.do`](original/11-Synthetic_Control.do)
# and [`.R`](original/11-Synthetic_Control.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from rmx_data import read

# %% [markdown]
# ## 11.1 — Texas prison construction and black male incarceration
#
# In 1993 Texas began a large expansion of its prison capacity. A weighted
# average of other states, chosen to match Texas before 1993, stands in for
# what Texas would have looked like without it.
#
# Two details of the Stata run need care.
#
# 1. Without `nested`, `synth` takes V, the weight of each predictor, from a
#    regression of the outcome over `mspeperiod()` on the predictors:
#    `v_method="regression"`. The book's `mspeperiod(1985(1)1993)` includes
#    the treatment year 1993; `mspe_period=` takes the same list of years
#    (by default `sp.synth` uses the years before `treatment_time`). The
#    book's pre/post comparison also counts 1993 as "pre".
# 2. Stata's `synth` rounds the donor weights to three decimals and builds the
#    synthetic Texas from the rounded weights. The parity values below do the
#    same; the unrounded weights are printed beside them.

# %%
texas = read("texas.dta")

# A predictor without a year (income, ur, poverty) is its 1985-1992 average,
# the years before trperiod(1993).
pre = slice(1985, 1992)
predictors = [("bmprison", 1990, "mean"), ("bmprison", 1992, "mean"), ("bmprison", 1991, "mean"),
              ("bmprison", 1988, "mean"), ("alcohol", 1990, "mean"), ("aidscapita", 1990, "mean"),
              ("aidscapita", 1991, "mean"), ("income", pre, "mean"), ("ur", pre, "mean"),
              ("poverty", pre, "mean"), ("black", 1990, "mean"), ("black", 1991, "mean"),
              ("black", 1992, "mean"), ("perc1519", 1990, "mean")]

MSPE_YEARS = list(range(1985, 1994))  # mspeperiod(1985(1)1993)
fit = sp.synth(texas, outcome="bmprison", unit="statefip", time="year", treated_unit=48,
               treatment_time=1993, mspe_period=MSPE_YEARS, special_predictors=predictors,
               v_method="regression", placebo=False)
print(fit.summary())

weights = fit.model_info["weights"].set_index("unit")["weight"]
stata_weights = weights.round(3)
print(pd.DataFrame({"weight": weights, "as Stata reports it": stata_weights})[weights > 1e-4])

wide = texas.pivot(index="year", columns="statefip", values="bmprison")


def synthetic(panel, unit_weights):
    return panel[unit_weights.index].mul(unit_weights, axis=1).sum(axis=1)


gap = wide[48] - synthetic(wide, stata_weights[stata_weights > 0])
# Stata's e(RMSPE) is computed from the unrounded weights
gap_unrounded = wide[48] - synthetic(wide, weights[weights > 0])
sec11_1_rmspe = float(np.sqrt((gap_unrounded.loc[1985:1993] ** 2).mean()))
# one variable per donor weight and per year of the gap, for the parity check
for unit, w in stata_weights[stata_weights > 0].items():
    globals()[f"sec11_1_w_{int(unit)}"] = w
for year, g in gap.items():
    globals()[f"sec11_1_gap_{int(year)}"] = g
print(f"pre-period RMSPE (1985-1993): {sec11_1_rmspe:.2f}")

# %%
plt.plot(wide.index, wide[48], label="Texas")
plt.plot(wide.index, wide[48] - gap, "--", label="Synthetic Texas")
plt.axvline(1993, ls=":", color="gray")
plt.ylabel("Black male prisoners")
plt.legend()
plt.show()

# %% [markdown]
# ### Placebo inference (inference 1–3)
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
                       treatment_time=1993, mspe_period=MSPE_YEARS,
                       special_predictors=predictors, v_method="regression", placebo=False)
    w = placebo.model_info["weights"].set_index("unit")["weight"].round(3)
    return wide[unit] - synthetic(wide, w[w > 0])


def rmspe_ratio(g):
    return np.sqrt((g.loc[1994:] ** 2).mean()) / np.sqrt((g.loc[:1993] ** 2).mean())


gaps = pd.DataFrame({s: placebo_gap(s) for s in statelist})
ratios = gaps.apply(rmspe_ratio).sort_values(ascending=False)
for state, ratio in ratios.items():
    globals()[f"sec11_1_ratio_{state}"] = ratio
sec11_1_ratio_tx = ratios[48]
sec11_1_rmspe_tx = float(np.sqrt((gap.loc[:1993] ** 2).mean()))
sec11_1_p = (list(ratios.index).index(48) + 1) / len(ratios)
print(ratios.head())
print(f"Texas: ratio {sec11_1_ratio_tx:.2f}, rank {list(ratios.index).index(48) + 1} of "
      f"{len(ratios)}, p = {sec11_1_p:.3f}")

# %%
plt.hist(ratios, bins=20, color="lightgray", edgecolor="black")
plt.axvline(sec11_1_ratio_tx, color="red")
plt.xlabel("Post/pre RMSPE ratio")
plt.show()

for state in statelist:
    if state != 48:
        plt.plot(gaps.index, gaps[state], color="gray", lw=0.5)
plt.plot(gaps.index, gaps[48], color="black", lw=2, label="Texas")
plt.axhline(0, ls="--", color="black", lw=0.8)
plt.axvline(1993, ls="--", color="black", lw=0.8)
plt.ylabel("Gap in black male prisoner prediction error")
plt.legend()
plt.show()

# %% [markdown]
# ## 11.3 — Smoking and prisons: a bad fit and a perfect fit (`texas_allsynth.do`)
#
# `allsynth` fits a classic synthetic control on lagged outcomes and then
# corrects its bias with a ridge regression of the outcome on the predictors
# among the donors. California's cigarette sales (Proposition 99, 1988) are
# fitted badly before treatment; Texas's prison population, with only lagged
# outcomes as predictors, almost perfectly.
#
# The classic fit is the one `synth` computes with these predictors and the
# regression-based V. `allsynth` rounds the weights to three decimals and,
# when they no longer add up to one, divides them by their sum (California:
# 0.999). Its `keep()` file, which the book's figures use, builds the
# synthetic series from the weights divided by their sum, and so does the
# script; `e(Y_synthetic)` uses the rounded weights before the division
# (gaps about 0.12 packs larger), a small inconsistency inside `allsynth`.
# The book's California predictors include `cigsale` of 1988–1992,
# years after the treatment date; `sp.synth` accepts them like Stata.

# %%
def classic(df, outcome, unit, treated, start, lags):
    f = sp.synth(df, outcome=outcome, unit=unit, time="year", treated_unit=treated,
                 treatment_time=start, special_predictors=[(outcome, y, "mean") for y in lags],
                 v_method="regression", placebo=False)
    w = f.model_info["weights"].set_index("unit")["weight"].round(3)
    w = w[w > 0] / w[w > 0].sum()
    panel = df.pivot(index="year", columns=unit, values=outcome)
    return f, w, panel[treated] - synthetic(panel, w)


smoking = read("synth_smoking.dta")
for tag, (df, outcome, unit, treated, start, lags) in {
    "smoking": (smoking, "cigsale", "state", 3, 1988, range(1992, 1969, -1)),
    "texas": (texas, "bmprison", "statefip", 48, 1993, range(1992, 1984, -1)),
}.items():
    f, w, g = classic(df, outcome, unit, treated, start, lags)
    for u, x in w.items():
        globals()[f"sec11_3_{tag}_w_{int(u)}"] = x
    for year, x in g.items():
        globals()[f"sec11_3_{tag}_gap_{int(year)}"] = x
    pre_rmspe = np.sqrt((g.loc[:start - 1] ** 2).mean())
    print(f"{tag}: weights {w.round(3).to_dict()}; pre-treatment RMSPE {pre_rmspe:.3f}")
    plt.plot(g.index, g, label=tag)
plt.axhline(0, color="k", lw=0.8)
plt.ylabel("gap, classic synthetic control")
plt.legend()
plt.show()

# %% [markdown]
# ### The R version: ridge-augmented synthetic control
#
# The book's R code corrects the bias with `augsynth(progfunc = "ridge")`
# instead. `sp.augsynth` implements the same estimator; there is no Stata
# reference for it, so the numbers are not part of the parity check.

# %%
asc = sp.augsynth(smoking, outcome="cigsale", unit="state", time="year", treated_unit=3,
                  treatment_time=1988)
print(asc.summary())
