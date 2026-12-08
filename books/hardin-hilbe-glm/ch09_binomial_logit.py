# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 9 — The binomial–logit family
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Sections 9.4–9.7, with StatsPAI. Stata reference run:
# [`stata/ch09.do`](stata/ch09.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm death anterior ... age2-age4, family(binomial)` | `sp.glm("death ~ anterior + ... + age4", data=d, family="binomial")` |
# | `glm ..., eform irls` | `sp.glm(..., information="expected")` (odds ratios are `exp` of the coefficients) |
# | `logistic death ...` | `sp.logit("death ~ ...", data=d)` |
# | `estat classification` | `sp.estat(fit, "classification")` |
# | `lroc` | `fit.diagnostics["AUC (ROC)"]` |
# | `estat gof, group(10)` | `sp.logit_gof(fit, groups=10)` |
# | `glm menarche age, family(binomial total)` | `sp.glm("cbind(menarche, notmen) ~ age", family="binomial")` |
#
# For grouped binomial data StatsPAI's log likelihood leaves out the
# binomial coefficients (it is the likelihood of the ungrouped 0/1 data), so
# those fits are compared without it.
#
# **Not covered:** the plots of observed and fitted proportions.
#
# Original code for this chapter: [`logit.do`](original/logit.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

PARITY_NOTES = {
    "ex9_6_linear": "coefficients, SEs, deviance match; StatsPAI's Gaussian log likelihood uses the dispersion deviance/(N-k), Stata the ML variance deviance/N (see Chapter 5)",
}

from glm4_data import read
from hhfit import gfit, scalars

heart = read("heart01")
f = "death ~ anterior + hcabg + kk2 + kk3 + kk4 + age2 + age3 + age4"

# %% [markdown]
# ## 9.4.1 Model producing logistic coefficients: the heart data
#
# Death within 48 hours of a heart attack, on anterior infarct, previous
# bypass surgery, Killip class and age group.

# %%
fit = sp.glm(f, data=heart, family="binomial")
ex9_4_1 = gfit(fit)
fit.summary()

# %% [markdown]
# ## 9.4.2 Model producing logistic odds ratios
#
# The same model by IRLS, then by `logistic`, with its classification
# table and the area under the ROC curve.

# %%
irls = sp.glm(f, data=heart, family="binomial", information="expected")
ex9_4_2 = gfit(irls, ll=False)
np.exp(irls.params)

# %%
logit = sp.logit(f, data=heart)
ex9_4_2_logistic = logit
cls = sp.estat(logit, "classification", print_results=False)
ex9_4_2_class = scalars(sensitivity=100 * cls["sensitivity"], specificity=100 * cls["specificity"],
                        correct=100 * cls["correctly_classified"])
ex9_4_2_roc = logit.diagnostics["AUC (ROC)"]
cls["table"]

# %% [markdown]
# ## 9.5 GOF statistics
#
# The Hosmer–Lemeshow statistic with 10 groups.

# %%
hl = sp.logit_gof(logit, groups=10)
ex9_5_hl = scalars(chi2=hl["statistic"], df=hl["df"])
hl["table"]

# %% [markdown]
# ## 9.7 Interpretation of parameter estimates
#
# The odds ratio of `anterior` from the predicted probabilities with
# `anterior` raised by one (its mean over the sample is exp(β)), and
# Atkinson's R statistic for `anterior`,
# √((z − 2) / (2 |ll₀|)) with z the Wald statistic and ll₀ the log
# likelihood of the constant-only model.

# %%
p = irls.predict(data=heart)
p1 = irls.predict(data=heart.assign(anterior=heart["anterior"] + 1))
ex9_7_or = float(np.nanmean((p1 / (1 - p1)) / (p / (1 - p))))
z = logit.params["anterior"] / logit.std_errors["anterior"]
ex9_7_atkinson = float(np.sqrt((z - 2) / (2 * abs(logit.diagnostics["Log-Lik. (null)"]))))
ex9_7_or, ex9_7_atkinson

# %% [markdown]
# ## 9.6 Grouped data
#
# Warsaw girls reaching menarche, by age: a linear model of the proportion,
# then the grouped logistic model.

# %%
warsaw = read("warsaw")
warsaw["proportion"] = warsaw["menarche"] / warsaw["total"]
warsaw["notmen"] = warsaw["total"] - warsaw["menarche"]
ex9_6_linear = gfit(sp.glm("proportion ~ age", data=warsaw))
fit = sp.glm("cbind(menarche, notmen) ~ age", data=warsaw, family="binomial")
ex9_6_grouped = gfit(fit, ll=False)
fit.summary()

# %% [markdown]
# The EEC survey of union membership (Hardin and Hilbe's grouped table):
# main effects, then with the interaction of being a nonconservative and
# working class. Stata's `consnot#classwork` beside the main effect
# `classwork` is parameterized as the term `0b.consnot#1.classwork`, the
# working-class effect among conservatives on top of `classwork`, the
# effect among nonconservatives; the same term is built here by hand
# (`(1 − consnot) × classwork`), which gives the book's coefficients.

# %%
eec = read("eec")
f = "cbind(yes, no) ~ consnot + schoolmin + unionnone + classwork"
ex9_6_eec = gfit(sp.glm(f, data=eec, family="binomial"), ll=False)
eec["cons_class"] = (1 - eec["consnot"]) * eec["classwork"]
fit = sp.glm(f + " + cons_class", data=eec, family="binomial")
ex9_6_eec_int = gfit(fit, ll=False)
fit.summary()
