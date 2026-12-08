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
# # Chapter 7 — Proportional odds logistic regression for ordered category outcomes
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# Data: `soccer` (2,291 players' discipline in a match: None < Yellow <
# Red). `position`, `country`, `result` and `level` are factors with R's
# first level as the base.
#
# | Book's code (R) | StatsPAI | Stata |
# |---|---|---|
# | `MASS::polr(discipline ~ n_yellow_25 + n_red_25 + position + country + level + result)` | `sp.ologit(...)` | `ologit discipline i.position i.country i.level i.result n_yellow_25 n_red_25` |
# | `summary(model)$zeta` | the `/cut1`, `/cut2` terms | `/cut1`, `/cut2` |
# | `DescTools::PseudoR2(model, c("McFadden", "CoxSnell", "Nagelkerke", "AIC"))` | `mpfit.pseudo_r2` from `.diagnostics` | `e(r2_p)`, `e(ll)`, `e(ll_0)`, `estat ic` |
# | two binomial `glm`s (yellow or worse; red) | `sp.logit` ×2 | `logit` ×2 |
#
# `polr` writes the model as logit P(Y ≤ j) = ζ_j − xβ, as Stata and
# StatsPAI do, so the cut points and the coefficients have the same signs.
#
# | `brant::brant(model)` | `.brant_test` | `brant, detail` (spost13) |
#
# **Not covered.** The Lipsitz and Pulkstenis–Robinson goodness-of-fit
# tests (`generalhoslem`) have no StatsPAI or built-in Stata counterpart.
#
# Original code for this chapter:
# [`ordinal_regression.qmd`, lines 104–445](original/ordinal_regression.qmd#L104-L445)
# ([sources and licence](original/README.md)).

# %%
PARITY_NOTES = {"ex7_5": "StatsPAI 1.47.0's brant_test is not Brant's test (fixed on main, unreleased)"}

# %%
import numpy as np
import pandas as pd

import statspai as sp
from hrpa_data import read
from mpfit import Fit, pseudo_r2, scalars

soccer = read("soccer")
soccer["discipline"] = soccer.discipline.map({"None": 0, "Yellow": 1, "Red": 2})
print(soccer.discipline.value_counts().sort_index())


def split(res):
    """Coefficients and cut points of an `sp.ologit` result as two examples."""
    cut = res.params.index.str.startswith("/")
    n = res.diagnostics["n_obs"]
    return (Fit(res.params[~cut], res.std_errors[~cut], n),
            Fit(res.params[cut].rename(lambda t: t[1:]), res.std_errors[cut].rename(lambda t: t[1:]), n))


# %% [markdown]
# ## The full proportional odds model
#
# ```r
# model <- polr(formula = discipline ~ n_yellow_25 + n_red_25 + position + country + level + result,
#               data = soccer)
# odds_ratio <- exp(coefficients[ , "Value"])
# ```

# %%
model = sp.ologit("discipline ~ n_yellow_25 + n_red_25 + C(position) + C(country) + C(level) + C(result)",
                  data=soccer)
print(model.summary())
ex7_1, ex7_1_cut = split(model)
print(np.exp(ex7_1.params))

# %% [markdown]
# ## The simple model on the two discipline histories
#
# ```r
# simpmodel <- polr(formula = discipline ~ n_yellow_25 + n_red_25, data = soccer)
# ```

# %%
ex7_2, ex7_2_cut = split(sp.ologit("discipline ~ n_yellow_25 + n_red_25", data=soccer))
ex7_2

# %% [markdown]
# ## Pseudo-R² and AIC of the full model

# %%
g = model.diagnostics
ex7_3 = scalars(**pseudo_r2(g["Log-Likelihood"], g["Log-Likelihood_0"], g["n_obs"]), aic=g["AIC"])
ex7_3

# %% [markdown]
# ## Stratified binomial models: yellow or worse, and red
#
# ```r
# soccer$yellow_plus <- ifelse(soccer$discipline == "None", 0, 1)
# soccer$red <- ifelse(soccer$discipline == "Red", 1, 0)
# yellowplus_model <- glm(yellow_plus ~ n_yellow_25 + n_red_25 + position + result + country + level,
#                         data = soccer, family = "binomial")
# red_model <- glm(red ~ ..., family = "binomial")
# ```
#
# Similar slopes in the two models support proportional odds.

# %%
soccer["yellow_plus"] = (soccer.discipline >= 1).astype(int)
soccer["red"] = (soccer.discipline == 2).astype(int)
rhs = "n_yellow_25 + n_red_25 + C(position) + C(result) + C(country) + C(level)"
ex7_4_yellowplus = sp.logit("yellow_plus ~ " + rhs, data=soccer)
ex7_4_red = sp.logit("red ~ " + rhs, data=soccer)
print(pd.DataFrame({"yellowplus": ex7_4_yellowplus.params, "red": ex7_4_red.params,
                    "diff": ex7_4_red.params - ex7_4_yellowplus.params}))

# %% [markdown]
# ## The Brant–Wald test of proportional odds
#
# ```r
# brant::brant(model)
# ```
#
# **❌ in StatsPAI 1.47.0.** Its `brant_test` gives an omnibus χ² of
# 5.30 where Stata's `brant` (and R's `brant`, the same Wald test on the
# stacked binary logits) give 14.16. The StatsPAI changelog
# (`[Unreleased]`) records the fix: the test is now computed as spost13's
# `brant` does. The terms are compared in order (t1–t8, then the
# omnibus test).

# %%
bt = model.brant_test
print(pd.DataFrame(bt).T)
terms = [k for k in bt if k != "_omnibus"]
ex7_5 = scalars(**{f"t{i + 1}": bt[k]["chi2"] for i, k in enumerate(terms)}, all=bt["_omnibus"]["chi2"])
ex7_5
