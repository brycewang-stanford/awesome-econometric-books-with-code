# %% [markdown]
# # Chapter 8 — Model-based inference for completely randomized experiments
#
# Imbens and Rubin (2015), chapter 8: impute the missing potential outcomes
# of the NSW experiment from a model, and read the average effect off the
# completed data. Stata reference run: [`stata/ch08.do`](stata/ch08.do).
#
# The book's analyses are Bayesian (posterior distributions of the
# finite-sample effect `tau_fs`); Kentaro Matsuura reproduced them with
# four Stan models, kept in [`original/`](original/). Matsuura's posterior
# summaries, `mean (sd)` of `tau_fs` in thousands of dollars:
#
# | Model | Matsuura (Stan, seed 123) |
# |---|---|
# | 1: normal outcomes, no covariates, correlation of potential outcomes 1 | 1.79 (0.63) |
# | 2: the same with correlation 0 | (printed in `run-model2.R`) |
# | 3: separate normal regressions on the covariates in each arm | 1.57 (0.50) |
# | 4: two-part model (zero earnings, then log earnings) | (printed in `run-model4.R`) |
#
# **Not covered.** StatsPAI has no model-based (Bayesian) imputation of
# missing potential outcomes, so the four posteriors are not computed (⛔;
# filed as a gap). What is checked here are the deterministic building
# blocks of model 3: the two arm-specific least-squares regressions, and
# the imputation estimate they give — the mean over all 445 men of the
# imputed `Y(1) − Y(0)`, observed outcomes kept as observed. Under the
# nearly flat priors of model 3 (normal with s.d. 100) the posterior mean of
# `tau_fs` is close to this number.
#
# Original code for this chapter:
# [`chap08/`](original/Imbens_and_Rubin_2015/chap08/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp

from irfit import nsw_experiment, scalars

warnings.filterwarnings("ignore")

nsw = nsw_experiment()
nsw["re74pos"] = 1 - nsw["u74"]
nsw["re75pos"] = 1 - nsw["u75"]
X = ["age", "education", "married", "nodegree", "black", "re74", "re74pos", "re75", "re75pos"]
f = "re78 ~ " + " + ".join(X)

# %% [markdown]
# ## Model 3, the regression in each arm
#
# Matsuura's covariates: age, education, married, no degree, black,
# earnings in 1974 and 1975 (thousands) and indicators of positive
# earnings. Stata: `regress re78 <covariates> if treat == 1` (and `== 0`).

# %%
ex8_1_ols_treated = sp.regress(f, nsw[nsw["treat"] == 1])
ex8_2_ols_control = sp.regress(f, nsw[nsw["treat"] == 0])
print(ex8_1_ols_treated.summary())
print(ex8_2_ols_control.summary())

# %% [markdown]
# ## Model 3, the imputation estimate
#
# Each man's missing potential outcome is replaced by its prediction from
# the other arm's regression.

# %%
y1 = np.where(nsw["treat"] == 1, nsw["re78"], ex8_1_ols_treated.predict(nsw))
y0 = np.where(nsw["treat"] == 0, nsw["re78"], ex8_2_ols_control.predict(nsw))
ex8_3_impute = scalars(tau_fs=np.mean(y1 - y0),
                       tau_t=np.mean((y1 - y0)[nsw["treat"] == 1]),
                       tau_c=np.mean((y1 - y0)[nsw["treat"] == 0]))
print(ex8_3_impute)
