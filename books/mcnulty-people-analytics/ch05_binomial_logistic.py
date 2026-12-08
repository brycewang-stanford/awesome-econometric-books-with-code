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
# # Chapter 5 — Binomial logistic regression for binary outcomes
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 5, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# Data: `salespeople`, complete cases (350 rows), as the book uses them.
#
# | Book's code (R) | StatsPAI | Stata |
# |---|---|---|
# | `glm(promoted ~ sales, family = "binomial")` | `sp.logit("promoted ~ sales", d)` | `logit promoted sales` |
# | `glm("promoted ~ .", data = makedummies(salespeople))` | `sp.logit("promoted ~ sales + customer_rate + C(performance)", d)` | `logit promoted i.performance sales customer_rate` |
# | `DescTools::PseudoR2(..., c("McFadden", "CoxSnell", "Nagelkerke", "Tjur"))` | `mpfit.pseudo_r2` from `.diagnostics` (StatsPAI reports McFadden only) | `e(r2_p)`, `e(ll)`, `e(ll_0)` |
# | `generalhoslem::logitgof(y, fitted(m))` | `sp.logit_gof(m, groups=10)` | `estat gof, group(10)` |
# | `AIC(m)` | `.diagnostics["AIC"]` | `estat ic` |
# | `predict(m, new_data, type = "response")` | `.predict(new_data)` | `predict, pr` |
#
# **Confidence intervals.** The book's `exp(confint(full_model))` gives
# *profile-likelihood* intervals (MASS). StatsPAI and Stata give Wald
# intervals b ± 1.96 se; the coefficients and standard errors match, the
# book's interval endpoints do not (e.g. for `customer_rate` the profile
# interval of the odds ratio is about 0.11–0.78, the Wald one 0.13–0.85).
#
# Original code for this chapter:
# [`binomial_logistic_regression.qmd`, lines 190–700](original/binomial_logistic_regression.qmd#L190-L700)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd

import statspai as sp
from mpfit import pseudo_r2, salespeople, scalars

d = salespeople()
print(len(d))

# %% [markdown]
# ## Promotion on sales
#
# ```r
# sales_model <- glm(formula = promoted ~ sales, data = salespeople, family = "binomial")
# exp(sales_model$coefficients)
# ```

# %%
ex5_1 = sp.logit("promoted ~ sales", data=d)
print(ex5_1.summary())
print(np.exp(ex5_1.params))

# %% [markdown]
# ## All inputs, with `performance` as dummies (base: performance 1)
#
# ```r
# salespeople_dummies <- makedummies::makedummies(salespeople)
# full_model <- glm(formula = "promoted ~ .", family = "binomial", data = salespeople_dummies)
# ```
#
# StatsPAI puts the factor terms before the numeric ones; the do-file
# lists `i.performance` first so that the terms pair in the same order.

# %%
ex5_2 = sp.logit("promoted ~ sales + customer_rate + C(performance)", data=d)
print(ex5_2.summary())
print(pd.DataFrame({"odds_ratio": np.exp(ex5_2.params),
                    "wald_lo": np.exp(ex5_2.conf_int_lower), "wald_hi": np.exp(ex5_2.conf_int_upper)}))

# %% [markdown]
# ## The simpler model `promoted ~ sales + customer_rate`

# %%
ex5_3 = sp.logit("promoted ~ sales + customer_rate", data=d)
print(ex5_3.summary())

# %% [markdown]
# ## Pseudo-R² of the simpler model
#
# ```r
# DescTools::PseudoR2(simpler_model, which = c("McFadden", "CoxSnell", "Nagelkerke", "Tjur"))
# ```
#
# StatsPAI reports McFadden's pseudo-R² and both log likelihoods; the
# other three are computed from them (and, for Tjur's, from the fitted
# probabilities).

# %%
dg = ex5_3.diagnostics
ex5_4 = scalars(**pseudo_r2(dg["Log-Likelihood"], dg["Log-Lik. (null)"], len(d),
                            y=d.promoted, p=ex5_3.fitted_values()))
print(dg["Pseudo R-squared"])
ex5_4

# %% [markdown]
# ## Hosmer–Lemeshow test with ten groups
#
# ```r
# generalhoslem::logitgof(salespeople$promoted, fitted(simpler_model))
# ```

# %%
hl = sp.logit_gof(ex5_3, groups=10)
print(hl["table"])
ex5_5 = scalars(chi2=hl["statistic"], df=hl["df"], p=hl["pvalue"])
ex5_5

# %% [markdown]
# ## AIC of the three models
#
# ```r
# AIC(sales_model); AIC(simpler_model); AIC(full_model)
# ```

# %%
ex5_6 = scalars(sales_model=ex5_1.diagnostics["AIC"], simpler_model=ex5_3.diagnostics["AIC"],
                full_model=ex5_2.diagnostics["AIC"])
ex5_6

# %% [markdown]
# ## Predicted probabilities of promotion for three new salespeople
#
# ```r
# new_data <- data.frame(sales = c(420, 510, 710), customer_rate = c(3.4, 2.3, 4.2))
# predict(simpler_model, new_data, type = "response")
# ```

# %%
new_data = pd.DataFrame({"sales": [420, 510, 710], "customer_rate": [3.4, 2.3, 4.2]})
p = ex5_3.predict(new_data)
ex5_7 = scalars(p1=p[0], p2=p[1], p3=p[2])
ex5_7
