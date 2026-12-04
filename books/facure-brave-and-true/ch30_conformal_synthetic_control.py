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
# # Appendix 5 (chapter 30 here) — Conformal Inference for Synthetic Control
#
# Facure, *Causal Inference for the Brave and True*,
# [Conformal Inference for Synthetic Control](https://matheusfacure.github.io/python-causality-handbook/Conformal-Inference-for-Synthetic-Control.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch30.do`](stata/ch30.do).
#
# Chernozhukov, Wüthrich and Zhu's conformal inference: under a null
# hypothesis about the effects, subtract them from the treated unit's
# post-treatment outcomes, fit the synthetic control on *all* periods, and
# compare the post-treatment residuals with the residuals of every other
# block of periods (moving-block permutations). Inverting the test over a
# grid of nulls gives confidence intervals. The book codes the synthetic
# control (simplex-constrained least squares, `cvxpy`), the block
# permutations and the grid by hand; `sp.conformal_synth` is the whole
# procedure (the method of the authors' R package `scinference`, with
# `q = 1`). The book's treatment year here is 1988 and its grid for the
# yearly intervals is 100 points from −60 to 20 at 90%.
#
# **What is compared with Stata.** Stata has no conformal inference for
# synthetic control, so the p-values and intervals are not compared. The
# synthetic control fitted on the pre-1988 years and its yearly effects are
# compared with Stata's `synth` (with `customV()` set to the variances of
# the predictors, which makes `synth` minimise plain least squares, as in
# Chapter 15). `synth` rounds the donor weights to three decimals and
# builds its synthetic series from the rounded weights, so the compared
# effects use the rounded weights in both programs; the effects
# `sp.conformal_synth` reports use the exact ones (the average post-1988
# gap is −18.43 against −18.30 with rounded weights).
#
# Original code for this chapter:
# [`Conformal-Inference-for-Synthetic-Control.ipynb`](original/causal-inference-for-the-brave-and-true/Conformal-Inference-for-Synthetic-Control.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read
from fbfit import scalars

# %%
long = read("smoking.csv")[["state", "year", "cigsale"]].astype({"state": int, "year": int})
data = long.pivot(index="year", columns="state", values="cigsale")
print(data.shape)

# %% [markdown]
# ## The synthetic control and placebo effects
#
# Each state's synthetic control fitted on 1970–1987 (the treated state
# against all others), as in the book's placebo plot.

# %%
pre = [("cigsale", yr, "mean") for yr in range(1970, 1988)]


def fit_sc(state):
    return sp.synth(long, outcome="cigsale", unit="state", time="year", treated_unit=state,
                    treatment_time=1988, special_predictors=pre, v_method="equal",
                    standardize_predictors=False, placebo=False)


plt.figure(figsize=(10, 5))
for state in data.columns:
    w = fit_sc(state).model_info["weights"].set_index("unit")["weight"]
    w.index = w.index.astype(int)
    effect = data[state] - data[w.index].mul(w, axis=1).sum(axis=1)
    is_calif = state == 3
    plt.plot(effect, color="C0" if is_calif else "C1", alpha=1 if is_calif else 0.5,
             label="California" if is_calif else None)
plt.hlines(0, 1970, 2000, color="black", ls="dotted")
plt.vlines(1988, -60, 60, color="black", ls="dashed", label="Intervention")
plt.legend()
plt.show()

# %% [markdown]
# ## Conformal inference
#
# ```stata
# * the synthetic control part only:
# synth cigsale cigsale(1970) ... cigsale(1987), trunit(3) trperiod(1988) customV(...)
# ```

# %%
res = sp.conformal_synth(long, outcome="cigsale", unit="state", time="year", treated_unit=3,
                         treatment_time=1988, grid_size=100, grid_range=(-60, 20), alpha=0.1)
print(res.summary())
periods = res.model_info["period_results"].set_index("time")
periods.index = periods.index.astype(int)
calif = fit_sc(3).model_info["weights"].set_index("unit")["weight"].round(3)
calif.index = calif.index.astype(int)
calif = calif[calif > 0]
print(calif)
gap_rounded = (data[3] - data[calif.index].mul(calif, axis=1).sum(axis=1)).loc[1988:]
ex30_1 = scalars(att=gap_rounded.mean(), **{f"y{y}": e for y, e in gap_rounded.items()})
print(pd.DataFrame({"exact weights": periods["effect"], "rounded weights": gap_rounded}))

# %% [markdown]
# The joint test of no effect in 1988–2000 (the book's `p_value` of the
# residuals under H0: 0) and the joint 90% interval for a constant effect;
# then the yearly p-values and 90% intervals (the book's
# `confidence_interval`). Not compared.

# %%
print("p-value of H0: no effect in any year:", res.pvalue)
print("90% interval for a constant effect:", res.ci)
print(periods)

plt.figure(figsize=(10, 5))
plt.fill_between(periods.index, periods["ci_lower"], periods["ci_upper"], alpha=0.2, label="90% CI")
plt.plot(periods.index, periods["effect"], label="Effect")
plt.hlines(0, periods.index.min(), periods.index.max(), color="black", ls="dotted")
plt.title("Conformal 90% intervals by year")
plt.legend()
plt.show()
