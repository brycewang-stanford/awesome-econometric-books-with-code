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
# # Chapter 6 — Multinomial logistic regression for nominal category outcomes
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 6, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# Data: `health_insurance` (1,453 employees' choice of product A, B or C).
# `gender` is a factor with base `Female` (R's first level).
#
# | Book's code (R) | StatsPAI | Stata |
# |---|---|---|
# | `glm(product_A ~ age + gender + household + position_level + absent, binomial)` | `sp.logit(...)` | `logit product_A i.gender age household position_level absent` |
# | `nnet::multinom(product ~ ...)` with reference A | `sp.mlogit(..., base=0)` | `mlogit product i.gender ..., baseoutcome(1)` |
# | C against B by subtraction | `sp.mlogit(..., base=1)` | `mlogit ..., baseoutcome(2)` |
# | `DescTools::PseudoR2(simpler_multi_model, ...)` | `mpfit.pseudo_r2` from `.diagnostics` | `e(r2_p)`, `e(ll)`, `e(ll_0)` |
#
# `multinom` fits by BFGS in a neural network and stops at a relative
# tolerance of 1e-8, so its printed coefficients can differ from the
# exact maximum-likelihood ones in the fifth digit. StatsPAI and Stata
# both converge to the maximum.
#
# The book's Python section (`statsmodels` `MNLogit`) fits the same
# model; it is not ported separately.
#
# Original code for this chapter:
# [`multinomial_regression.qmd`, lines 60–410](original/multinomial_regression.qmd#L60-L410)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd

import statspai as sp
from hrpa_data import read
from mpfit import Fit, pseudo_r2, scalars

d = read("health_insurance")
d["product_A"] = (d["product"] == "A").astype(int)
print(d["product"].value_counts().sort_index(), d.gender.value_counts(), sep="\n")


def equation(res, eq):
    """One outcome equation of an `sp.mlogit` result, with the bracketed prefix removed."""
    pre = f"[{eq}]"
    keep = [t for t in res.params.index if t.startswith(pre)]
    rename = {t: t[len(pre):].replace("_cons", "Intercept") for t in keep}
    return Fit(res.params[keep].rename(rename), res.std_errors[keep].rename(rename), res.diagnostics["n_obs"])


# %% [markdown]
# ## Binomial model for product A against the rest
#
# ```r
# A_model <- glm(formula = product_A ~ age + gender + household + position_level + absent,
#                data = health_insurance, family = "binomial")
# ```

# %%
ex6_1 = sp.logit("product_A ~ age + C(gender) + household + position_level + absent", data=d)
print(ex6_1.summary())

# %% [markdown]
# ## The simpler product A model, as odds ratios
#
# ```r
# A_simple <- glm(formula = product_A ~ age + household + gender + position_level, ...)
# exp(A_simple$coefficients)
# ```

# %%
ex6_2 = sp.logit("product_A ~ age + household + C(gender) + position_level", data=d)
print(np.exp(ex6_2.params))

# %% [markdown]
# ## Multinomial model with reference product A
#
# ```r
# health_insurance$product <- relevel(health_insurance$product, ref = "A")
# multi_model <- multinom(formula = product ~ age + gender + household + position_level + absent,
#                         data = health_insurance)
# z_stats <- summary(multi_model)$coefficients / summary(multi_model)$standard.errors
# exp(summary(multi_model)$coefficients)
# ```
#
# `base` is the position of the reference outcome among the sorted
# outcomes (A = 0). Each equation is one example.

# %%
multi_model = sp.mlogit("product ~ age + C(gender) + household + position_level + absent", data=d, base=0)
print(multi_model.summary())
ex6_3_B = equation(multi_model, "B")
ex6_3_C = equation(multi_model, "C")
print(pd.DataFrame({"B": np.exp(ex6_3_B.params), "C": np.exp(ex6_3_C.params)}))

# %% [markdown]
# ## Product C against product B
#
# ```r
# coefs_c_to_b <- summary(multi_model)$coefficients[2, ] - summary(multi_model)$coefficients[1, ]
# ```
#
# The difference of the two equations gives the coefficients; refitting
# with B as the reference gives the same coefficients and their standard
# errors (the book notes that the subtraction cannot give these).

# %%
print(ex6_3_C.params - ex6_3_B.params)
ex6_4 = equation(sp.mlogit("product ~ age + C(gender) + household + position_level + absent",
                           data=d, base=1), "C")
ex6_4

# %% [markdown]
# ## The simpler multinomial model without `absent`; AIC and pseudo-R²
#
# ```r
# simpler_multi_model <- multinom(formula = product ~ age + gender + household + position_level, ...)
# AIC(multi_model); AIC(simpler_multi_model)
# DescTools::PseudoR2(simpler_multi_model, which = c("McFadden", "CoxSnell", "Nagelkerke"))
# ```

# %%
simpler = sp.mlogit("product ~ age + C(gender) + household + position_level", data=d, base=0)
ex6_5_B = equation(simpler, "B")
ex6_5_C = equation(simpler, "C")
g = simpler.diagnostics
ex6_5_fit = scalars(aic_full=multi_model.diagnostics["AIC"], aic_simple=g["AIC"],
                    **pseudo_r2(g["Log-Likelihood"], g["Log-Likelihood_0"], g["n_obs"]))
ex6_5_fit
