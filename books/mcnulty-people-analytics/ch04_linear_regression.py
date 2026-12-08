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
# # Chapter 4 — Linear regression for continuous outcomes
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 4, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# Data: `ugtests` (975 students' scores in years 1–3 and in the final
# examination) and Galton's heights.
#
# | Book's code (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm(Final ~ Yr3 + Yr2 + Yr1, data = ugtests)` | `sp.regress("Final ~ Yr3 + Yr2 + Yr1", ug)` | `regress Final Yr3 Yr2 Yr1` |
# | `summary(model)$r.squared`, `adj.r.squared`, F | `.diagnostics` | `e(r2)`, `e(r2_a)`, `e(F)` |
# | `predict(newmodel, new_students, interval = "confidence" / "prediction")` | `.predict(new, what="confidence" / "prediction")` | `predict, xb / stdp / stdf` |
# | `mctest::imcdiag(newmodel, method = "VIF")` | `sp.vif(ug, ["Yr3", "Yr2"])` | `estat vif` |
# | `lm(Final ~ Yr2 + Yr3 + Yr2*Yr3)` | `sp.regress("Final ~ Yr2 * Yr3", ug)` | `regress Final c.Yr2##c.Yr3` |
# | `lm(Final ~ Yr3 + Yr2 + Yr1 + I(Yr1^2))` | `sp.regress("Final ~ Yr3 + Yr2 + Yr1 + I(Yr1**2)", ug)` | `regress Final Yr3 Yr2 Yr1 c.Yr1#c.Yr1` |
#
# Standard errors are the classical OLS ones in all three; `confint`
# gives b ± t(0.975, n−k) se, so matching b and se matches the intervals.
#
# **Not covered.** `mctest::omcdiag` (the overall multicollinearity
# diagnostics: Farrar–Glauber, Theil, red indicator) has no StatsPAI or
# Stata counterpart; residual plots, the Q–Q plot and the 3-D plots are
# not reproduced.
#
# Original code for this chapter:
# [`linear_regression.qmd`, lines 20–791](original/linear_regression.qmd#L20-L791)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd

import statspai as sp
from hrpa_data import read
from mpfit import scalars

ug = read("ugtests")
galton = read("Galton")
galton["midHeight"] = (galton.Father + galton.Mother) / 2

# %% [markdown]
# ## Galton's regression of child height on mid-parent height
#
# The opening figure draws `geom_smooth(method = "lm")` of `Height` on
# `midHeight`; the line is this regression. Stata: `regress Height midHeight`.

# %%
ex4_1 = sp.regress("Height ~ midHeight", galton)
print(ex4_1.summary())

# %% [markdown]
# ## A simple regression on the first ten students
#
# ```r
# d <- head(ugtests[, c("Yr3", "Final")], 10)
# model <- lm(formula = Final ~ Yr3, data = d)
# ```
#
# Stata: `regress Final Yr3 in 1/10`.

# %%
ex4_2 = sp.regress("Final ~ Yr3", ug.head(10))
print(ex4_2.params)

# %% [markdown]
# ## Multiple regression on all three years
#
# ```r
# model <- lm(data = ugtests, formula = Final ~ Yr3 + Yr2 + Yr1)
# summary(model)$coefficients; confint(model)
# ```

# %%
ex4_3 = sp.regress("Final ~ Yr3 + Yr2 + Yr1", ug)
print(ex4_3.summary())
ex4_3_fit = scalars(r2=ex4_3.diagnostics["R-squared"], r2_adj=ex4_3.diagnostics["Adj. R-squared"],
                    F=ex4_3.diagnostics["F-statistic"])

# %% [markdown]
# ## The reduced model without `Yr1`
#
# ```r
# newmodel <- lm(data = ugtests, formula = Final ~ Yr3 + Yr2)
# newmodel_summary$r.squared     # 0.5296
# ```

# %%
ex4_4 = sp.regress("Final ~ Yr3 + Yr2", ug)
ex4_4_fit = scalars(r2=ex4_4.diagnostics["R-squared"], r2_adj=ex4_4.diagnostics["Adj. R-squared"],
                    F=ex4_4.diagnostics["F-statistic"])
print(ex4_4.summary())

# %% [markdown]
# ## Predictions for three new students, with confidence and prediction intervals
#
# ```r
# new_students <- data.frame(Yr2 = c(67, 23, 88), Yr3 = c(144, 100, 166))
# predict(newmodel, new_students, interval = "confidence")
# predict(newmodel, new_students, interval = "prediction")
# ```
#
# Stata: append the three students, then `predict xb`, `predict stdp, stdp`,
# `predict stdf, stdf` and the intervals xb ± t(0.975, 972) × se.

# %%
new_students = pd.DataFrame({"Yr2": [67, 23, 88], "Yr3": [144, 100, 166]})
conf = ex4_4.predict(new_students, what="confidence")
pred = ex4_4.predict(new_students, what="prediction")
print(conf, pred, sep="\n")
ex4_5 = scalars(**{f"{k}{i + 1}": v for i in range(3) for k, v in
                   [("fit", conf.yhat[i]), ("clo", conf.lower[i]), ("chi", conf.upper[i]),
                    ("plo", pred.lower[i]), ("phi", pred.upper[i])]})

# %% [markdown]
# ## Variance inflation factors of the reduced model
#
# ```r
# mctest::imcdiag(newmodel, method = "VIF")
# ```
#
# Stata: `estat vif` after `regress Final Yr3 Yr2`.

# %%
v = sp.vif(ug, ["Yr3", "Yr2"])
print(v)
ex4_6 = scalars(**dict(zip("vif_" + v.variable, v.VIF)))

# %% [markdown]
# ## Interaction of `Yr2` and `Yr3`, and predictions at two students
#
# ```r
# interaction_model <- lm(data = ugtests, formula = Final ~ Yr2 + Yr3 + Yr2*Yr3)
# obs <- data.frame(Yr2 = c(150, 75), Yr3 = c(75, 150)); predict(interaction_model, obs)
# ```
#
# Stata: `regress Final c.Yr2##c.Yr3`.

# %%
ex4_7 = sp.regress("Final ~ Yr2 + Yr3 + Yr2:Yr3", ug)
print(ex4_7.summary())
obs = pd.DataFrame({"Yr2": [150, 75], "Yr3": [75, 150]})
p = ex4_7.predict(obs)
ex4_7_pred = scalars(fit1=p[0], fit2=p[1])
ex4_7_pred

# %% [markdown]
# ## A quadratic term in `Yr1`
#
# ```r
# quadratic_yr1_model <- lm(data = ugtests, formula = Final ~ Yr3 + Yr2 + Yr1 + I(Yr1^2))
# summary(quadratic_yr1_model)$r.squared
# ```
#
# Stata: `regress Final Yr3 Yr2 Yr1 c.Yr1#c.Yr1`.

# %%
ex4_8 = sp.regress("Final ~ Yr3 + Yr2 + Yr1 + I(Yr1**2)", ug)
ex4_8_r2 = ex4_8.diagnostics["R-squared"]
print(ex4_8.params, ex4_8_r2)
