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
# # Chapter 15 — Synthetic Control
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 15](https://matheusfacure.github.io/python-causality-handbook/15-Synthetic-Control.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch15.do`](stata/ch15.do).
#
# California's Proposition 99 (1988). The book's synthetic control is a
# least-squares fit of California's pre-1989 cigarette sales and retail
# prices (19 years of each, stacked) on the other 38 states', with weights
# that are non-negative and sum to one, found with `fmin_slsqp`. In
# `sp.synth` that is the classic estimator with those 38 numbers as special
# predictors, equal predictor weights (`v_method="equal"`) and no rescaling
# of the predictors.
#
# Stata's `synth` divides every predictor by its standard deviation across
# the states before it applies the predictor weights V; passing
# `customV()` equal to those variances undoes it, so `synth` solves the same
# problem. `synth` reports the donor weights rounded to three decimals
# (`e(W_weights)`), so, as in the Mixtape chapter of this repository, the
# synthetic series compared below are built from the rounded weights; the
# unrounded ones are printed beside them.
#
# Original code for this chapter:
# [`15-Synthetic-Control.ipynb`](original/causal-inference-for-the-brave-and-true/15-Synthetic-Control.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read
from fbfit import scalars

# %%
cigar = read("smoking.csv").drop(columns=["lnincome", "beer", "age15to24"])
cigar["state"] = cigar["state"].astype(int)
cigar["year"] = cigar["year"].astype(int)
print(cigar.query("california").head())

ax = plt.subplot(1, 1, 1)
(cigar.assign(california=np.where(cigar["california"], "California", "Other States"))
 .groupby(["year", "california"])["cigsale"].mean().reset_index()
 .pivot(index="year", columns="california", values="cigsale")
 .plot(ax=ax, figsize=(10, 5)))
plt.vlines(x=1988, ymin=40, ymax=140, linestyle=":", lw=2, label="Proposition 99")
plt.ylabel("Cigarette Sales Trend")
plt.title("Gap in per-capita cigarette sales (in packs)")
plt.legend()
plt.show()

# %% [markdown]
# ## Regression weights
#
# The book first regresses California's 38 pre-treatment numbers on the
# other states' without an intercept: 38 equations, 38 unknowns, a perfect
# fit with weights of any sign. This exactly determined system is not
# compared with Stata (its solution is numerically fragile); it shows why
# the weights need constraints.

# %%
features = ["cigsale", "retprice"]
inverted = (cigar.query("~after_treatment").pivot(index="state", columns="year")[features].T)
y = inverted[3].values
X = inverted.drop(columns=3).values
weights_lr = np.linalg.lstsq(X, y, rcond=None)[0]
print(weights_lr.round(3))
calif_synth_lr = cigar.query("~california").pivot(index="year", columns="state")["cigsale"].values.dot(weights_lr)
wide = cigar.pivot(index="year", columns="state", values="cigsale")
plt.figure(figsize=(10, 6))
plt.plot(wide.index, wide[3], label="California")
plt.plot(wide.index, calif_synth_lr, label="Synthetic Control")
plt.vlines(x=1988, ymin=40, ymax=140, linestyle=":", lw=2, label="Proposition 99")
plt.ylabel("Per-capita cigarette sales (in packs)")
plt.legend()
plt.show()

# %% [markdown]
# ## Synthetic control
#
# ```stata
# * customV(): the variance of each predictor across the 39 states
# synth cigsale cigsale(1970) ... cigsale(1988) retprice(1970) ... retprice(1988), ///
#     trunit(3) trperiod(1989) customV(...)
# ```

# %%
pre_years = range(1970, 1989)
predictors = ([("cigsale", yr, "mean") for yr in pre_years]
              + [("retprice", yr, "mean") for yr in pre_years])


def fit_synth(state):
    return sp.synth(cigar, outcome="cigsale", unit="state", time="year", treated_unit=state,
                    treatment_time=1989, special_predictors=predictors, v_method="equal",
                    standardize_predictors=False, placebo=False)


calif = fit_synth(3)
calif_weights = calif.model_info["weights"].set_index("unit")["weight"].sort_index()
print("Sum:", calif_weights.sum())
stata_weights = calif_weights.round(3)
print(pd.DataFrame({"weight": calif_weights, "as Stata reports it": stata_weights})[calif_weights > 1e-4])


def synthetic(unit_weights):
    unit_weights = unit_weights[unit_weights > 0]
    return wide[unit_weights.index].mul(unit_weights, axis=1).sum(axis=1)


calif_synth = synthetic(stata_weights)
ex15_1 = scalars(**{f"w{int(u)}": w for u, w in stata_weights[stata_weights > 0].items()})
gap_unrounded = wide[3] - synthetic(calif_weights)
ex15_1_rmspe = float(np.sqrt((gap_unrounded.loc[:1988] ** 2).mean()))
ex15_2 = scalars(**{f"gap{yr}": g for yr, g in (wide[3] - calif_synth).items()})
print(f"pre-1989 RMSPE of cigarette sales: {ex15_1_rmspe:.4f}")

# %%
plt.figure(figsize=(10, 6))
plt.plot(wide.index, wide[3] - calif_synth, label="California Effect")
plt.vlines(x=1988, ymin=-30, ymax=7, linestyle=":", lw=2, label="Proposition 99")
plt.hlines(y=0, xmin=1970, xmax=2000, lw=2)
plt.title("State - Synthetic Across Time")
plt.ylabel("Gap in per-capita cigarette sales (in packs)")
plt.legend()
plt.show()

# %% [markdown]
# ## Making inference: placebo tests
#
# Each of the 39 states in turn is treated as if it had passed the law,
# with every other state (California included) as a donor. States whose
# synthetic control fits badly before 1989 (mean squared error above 80)
# are left out, and the p-value is the share of placebo effects in 2000
# below California's.
#
# ```stata
# forvalues s = 1/39 {
#     synth cigsale cigsale(1970) ... retprice(1988), trunit(`s') trperiod(1989) customV(...)
# }
# ```

# %%
placebo = {}
for state in sorted(cigar["state"].unique()):
    w = fit_synth(state).model_info["weights"].set_index("unit")["weight"]
    placebo[state] = wide[state] - synthetic(w.round(3))
gaps = pd.DataFrame(placebo)
pre_mse = (gaps.loc[:1988] ** 2).mean()

plt.figure(figsize=(12, 7))
for state in gaps:
    if pre_mse[state] < 80:
        plt.plot(gaps.index, gaps[state], color="gray", alpha=0.1)
plt.plot(gaps.index, gaps[3], color="black", label="California")
plt.vlines(x=1988, ymin=-50, ymax=120, linestyle=":", lw=2, label="Proposition 99")
plt.hlines(y=0, xmin=1970, xmax=2000, lw=3)
plt.ylabel("Gap in per-capita cigarette sales (in packs)")
plt.title("Distribution of Effects")
plt.legend()
plt.show()

# %%
calif_effect = gaps.loc[2000, 3]
effects = gaps.loc[2000, pre_mse < 80]
print("California Treatment Effect for the Year 2000:", calif_effect)
print(np.array(effects))
p_value = np.mean(np.array(effects) < calif_effect)
print("p-value:", p_value)
ex15_3 = scalars(calif_effect_2000=calif_effect, n_kept=len(effects), p_value=p_value)
ex15_3_effects = scalars(**{f"s{int(s)}": e for s, e in effects.items()})

plt.hist(effects, bins=20, alpha=0.5)
plt.vlines(calif_effect, ymin=0, ymax=2, color="C1", label="California")
plt.xlabel("Effects")
plt.title("Placebo Effects in 2000")
plt.legend()
plt.show()
