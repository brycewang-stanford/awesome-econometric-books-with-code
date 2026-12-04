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
# # Chapter 12 — Doubly Robust Estimation
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 12](https://matheusfacure.github.io/python-causality-handbook/12-Doubly-Robust-Estimation.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# The book's `doubly_robust` function — a logit propensity score, one OLS
# outcome model per treatment arm, and the augmented IPW formula — is
# `sp.aipw(..., cross_fit=False, trim=0)`, and Stata's
# `teffects aipw (y x) (t x, logit)`. `sp.aipw` also reports the
# influence-function standard error, which the book replaces by a bootstrap.
#
# Original code for this chapter:
# [`12-Doubly-Robust-Estimation.ipynb`](original/causal-inference-for-the-brave-and-true/12-Doubly-Robust-Estimation.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read, save_sim
from fbfit import effect, scalars

PARITY_NOTES = {
    "ex12_1": "same estimate; the standard error differs by 2e-4 (relative): sp.aipw uses the "
              "influence function with the nuisance models taken as known, teffects aipw the "
              "M-estimation (GMM) variance that accounts for fitting them",
}

# %%
data = read("learning_mindset.csv")
print(data.sample(5, random_state=5))
print(data.groupby("success_expect")["intervention"].mean())

categ = ["ethnicity", "gender", "school_urbanicity"]
dummies = pd.get_dummies(data[categ].astype(int), columns=categ, drop_first=True).astype(float)
data_with_categ = pd.concat([data.drop(columns=categ), dummies], axis=1)
print(data_with_categ.shape)

T = "intervention"
Y = "achievement_score"
X = [c for c in data_with_categ.columns if c not in ("schoolid", T, Y)]

# %% [markdown]
# ## Doubly robust estimation
#
# ```stata
# teffects aipw (achievement_score success_expect ... i.school_urbanicity) ///
#               (intervention success_expect ... i.school_urbanicity, logit), ate
# ```

# %%
dr = sp.aipw(data_with_categ, Y, T, X, cross_fit=False, trim=0)
print(dr.summary())
ex12_1 = effect(dr)

# %% [markdown]
# The book bootstraps the estimate 1,000 times for a 95% interval. The
# bootstrap draws of Stata and NumPy differ, so here the influence-function
# interval of `sp.aipw` (Stata's `teffects aipw` standard error) is the one
# compared.

# %%
print("ATE 95% CI (influence function):", dr.ci)

# %% [markdown]
# ## Keeping the doubly robust estimator honest
#
# A wrong propensity score: uniform draws between 0.1 and 0.9
# (`np.random.seed(654)`). The outcome models are still right, so the
# estimate stays close. `sp.aipw(propensity=...)` takes the score as a
# column. The draws are written to the cache for the do-file, which
# computes the same formula.

# %%
np.random.seed(654)
ps_wrong = np.random.uniform(0.1, 0.9, data_with_categ.shape[0])
data_with_categ["ps_wrong"] = ps_wrong
wrong_ps = sp.aipw(data_with_categ, Y, T, X, cross_fit=False, trim=0, propensity="ps_wrong")
print("Wrong PS ATE:", wrong_ps.estimate)

# %% [markdown]
# Wrong outcome models: $\hat\mu_0$ and $\hat\mu_1$ replaced by N(0, 1)
# noise, with the right (logit) propensity score. No StatsPAI function takes
# given outcome predictions, so the formula is written out, with the
# propensity score from `sp.logit`.

# %%
np.random.seed(654)
ps_model = sp.logit(f"{T} ~ " + " + ".join(X), data=data_with_categ)
ps = np.asarray(ps_model.predict(data_with_categ))
mu0 = np.random.normal(0, 1, data_with_categ.shape[0])
mu1 = np.random.normal(0, 1, data_with_categ.shape[0])
t, y = data_with_categ[T].to_numpy(), data_with_categ[Y].to_numpy()
wrong_mu = np.mean(t * (y - mu1) / ps + mu1) - np.mean((1 - t) * (y - mu0) / (1 - ps) + mu0)
print("Wrong Mu ATE:", wrong_mu)

save_sim(pd.DataFrame({"ps_wrong": ps_wrong, "mu0": mu0, "mu1": mu1}), "ch12_wrong_models.csv")
ex12_2 = scalars(ate_wrong_ps=wrong_ps.estimate, ate_wrong_mu=wrong_mu)
