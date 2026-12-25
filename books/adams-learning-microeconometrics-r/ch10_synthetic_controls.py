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
# # Chapter 10 — Synthetic Controls
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(Ys[1:30, 1] ~ Ys[1:30, 2:5])` (OLS weights) | `sp.regress` | `regress` |
# | `optim(..., fn = f_sc)` (weights on the simplex) | `sp.synth(..., method="classic")` | `synth y y(1) ... y(30), customV(1 ... 1)` |
#
# The book's `f_sc` minimises the mean squared pre-period gap over weights
# on the simplex — Abadie's estimator with every pre-period outcome as a
# predictor and equal predictor weights. Stata's `synth` gets the same
# objective with `customV` set to ones.
#
# **Not reproduced.** The book's LASSO (`f_lasso`, Nelder–Mead on an
# absolute-value penalty, tuned over three or ten penalties) and its convex
# factor model (`f_cmf`, a likelihood simulated with ten uniform draws and
# maximised by Nelder–Mead from random starts) are the author's own
# estimators with no StatsPAI or Stata counterpart; their answers depend on
# where Nelder–Mead stops. The NLSY97 applications (10.6) run the same
# random-start optimisers on 5 treated people and are not reproduced either.
#
# Original code for this chapter:
# [`LMMwR.R`, lines 2225–2502](original/LMMwR.R#L2225-L2502)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from adm_data import sim
from admfit import scalars

rng = np.random.default_rng(101010)

# %% [markdown]
# ## 10.2 Synthetic synthetic-control data
#
# R: 200 units, 35 periods, three factors `F = 3*U` with loadings
# `exp(N(0,1))` normalised to sum to one, and noise with standard deviation
# 0.1. Unit 1 is "treated" after period 30 (there is no effect).

# %%
N, T, K = 200, 35, 3
F = 3 * rng.uniform(size=(T, K))
Lam = np.exp(rng.normal(size=(K, N)))
Lam = Lam / Lam.sum(0)
E = rng.normal(0, 0.1, size=(T, N))
Ys = F @ Lam + E
sim("ch10_ys", pd.DataFrame(Ys, columns=[f"y{i}" for i in range(1, N + 1)]))

# %% [markdown]
# ### OLS weights
#
# R: the treated unit's first 30 periods on units 2–5, and the prediction
# for periods 31–35.

# %%
d = pd.DataFrame(Ys[:30], columns=[f"y{i}" for i in range(1, N + 1)])
lm1 = sp.regress("y1 ~ y2 + y3 + y4 + y5", data=d)
sec10_2_ols = lm1
pred = np.column_stack([np.ones(5), Ys[30:, 1:5]]) @ lm1.params.to_numpy()
sec10_2_ols_pred = scalars(**{f"t{31 + k}": v for k, v in enumerate(pred)})
print(sec10_2_ols_pred.params)

# %% [markdown]
# ### A "wide" data problem
#
# R: the out-of-sample RMSE in periods 31–35 as the number of control units
# grows from 1 to 28 (with 30 pre-periods, 28 controls and an intercept
# nearly exhaust the data).

# %%
rmse = {}
for i in range(2, 30):
    fit = sp.regress("y1 ~ " + " + ".join(f"y{j}" for j in range(2, i + 1)), data=d)
    res = Ys[30:, 0] - np.column_stack([np.ones(5), Ys[30:, 1:i]]) @ fit.params.to_numpy()
    rmse[f"i{i}"] = np.sqrt((res ** 2).mean())
sec10_2_wide = scalars(**rmse)
plt.plot(range(2, 30), list(rmse.values()), lw=3)
plt.xlabel("number of units")
plt.ylabel("RMSE")
plt.show()

# %% [markdown]
# ## 10.3 Abadie's estimator
#
# R: weights on the 199 other units, positive and summing to one, chosen to
# fit unit 1's first 30 periods; the prediction for periods 31–35.

# %%
long = pd.DataFrame({"unit": np.repeat(np.arange(1, N + 1), T), "time": np.tile(np.arange(1, T + 1), N),
                     "y": Ys.T.ravel()})
sc = sp.synth(long, outcome="y", unit="unit", time="time", treated_unit=1, treatment_time=31,
              method="classic", placebo=False)
mi = sc.model_info
print(mi["v_method"], mi["weights"].head())


def predictions(y_synth):
    return scalars(pre_rmse=np.sqrt(np.mean((Ys[:30, 0] - y_synth[:30]) ** 2)),
                   **{f"t{31 + k}": v for k, v in enumerate(y_synth[30:])})


sec10_3_sc_exact = predictions(np.asarray(mi["Y_synth"]))
print(sec10_3_sc_exact.params)

# %% [markdown]
# Stata's `synth` rounds the weights to three decimals before it forms the
# synthetic outcomes, which moves a prediction by up to 2e-4. `sec10_3_sc`
# compares the command as shipped, so the weights are rounded here too;
# `sec10_3_sc_exact` compares the predictions with the weights unrounded in
# both programs.

# %%
w3 = mi["weights"].set_index("unit")["weight"].round(3)
sec10_3_sc = predictions(Ys[:, w3.index.to_numpy() - 1] @ w3.to_numpy())
print(sec10_3_sc.params)

plt.plot(range(1, T + 1), Ys[:, 0], lw=3, label="unit 1")
plt.plot(range(1, T + 1), mi["Y_synth"], lw=2, ls="--", label="synthetic control")
plt.axvline(30.5, color="grey")
plt.legend()
plt.show()

PARITY_NOTES = {
    "sec10_3_sc": "synth as shipped rounds the donor weights to three decimals; sp.synth's weights are rounded the "
                  "same way for this row (unrounded, the predictions differ by up to 3e-4)",
    "sec10_3_sc_exact": "added row: synth without its rounding of the weights (stata/synth_exact.do), sp.synth's own "
                        "predictions; the command as shipped gives the values of sec10_3_sc",
}
