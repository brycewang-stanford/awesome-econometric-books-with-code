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
# # Chapter 5 — The Gaussian family
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Sections 5.8–5.9, with StatsPAI. Stata reference run:
# [`stata/ch05.do`](stata/ch05.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress bwt lwt ...` | `sp.regress("bwt ~ lwt + ...", data=d)` |
# | `glm bwt lwt ...` (Newton–Raphson, observed information) | `sp.glm("bwt ~ lwt + ...", data=d)` |
# | `glm ..., irls` (expected information) | `sp.glm(..., information="expected")` |
# | `glm ..., link(log)` | `sp.glm(..., link="log")` |
#
# Each GLM is compared on its coefficients, standard errors, N, deviance,
# Pearson chi2 and log likelihood. StatsPAI's Gaussian log likelihood is
# evaluated at the dispersion deviance/(N − k), Stata's at the maximum-
# likelihood variance deviance/N: they differ by about 4e-5 (relative).
#
# Stata's `import delimited` reads `beta.txt` in single precision unless
# told otherwise; the reference run uses `asdouble`, as pandas does, so the
# printed coefficients can differ from the book's in the last digits.
#
# **Not covered:** the histograms and scatter plots of Pearson residuals.
#
# Original code for this chapter: [`gauss.do`](original/gauss.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

PARITY_NOTES = {
    "ex5_9_lognormal": "coefficients, SEs, deviance match; StatsPAI's Gaussian log likelihood uses the dispersion deviance/(N-k), Stata (and R's logLik) the ML variance deviance/N: -321.467 vs -321.385 (the same 4e-5 relative gap is under the tolerance in the other Gaussian fits)",
}

from glm4_data import read
from hhfit import gfit, order

# %% [markdown]
# ## 5.8 Example: relation to OLS
#
# Birthweight on mother's weight, race, smoking, hypertension and uterine
# irritability: OLS, the Gaussian GLM by maximum likelihood, and by IRLS.

# %%
lbw = read("lbw")
f = "bwt ~ lwt + race2 + race3 + smoke + ht + ui"
ex5_8_ols = sp.regress(f, data=lbw)
ex5_8 = gfit(sp.glm(f, data=lbw))
fit = sp.glm(f, data=lbw, information="expected")
ex5_8_irls = gfit(fit, ll=False)
fit.summary()

# %% [markdown]
# ## 5.9 Example: beta-carotene
#
# Plasma beta-carotene on age, sex, vitamin use, diet and dietary
# beta-carotene; then with a log link after dropping the observation with
# more than 4,000 calories a day; then the lognormal model, a Gaussian GLM
# of `log(betap)` (one observation has `betap` = 0 and drops out).

# %%
beta = read("beta")
beta["female"] = (beta["sex"] == 2).astype(int)
beta["pills"] = beta["vitamin"].isin([1, 2]).astype(int)
f = "betap ~ age + female + pills + kcal + fat + fiber + alcohol + chol + betad"
ex5_9 = gfit(sp.glm(f, data=beta))
beta = beta[beta["kcal"] <= 4000].copy()
fit = sp.glm(f, data=beta, link="log")
ex5_9_log = gfit(fit)
# log(0) is missing in Stata: one woman with betap = 0 drops out
beta["logbetap"] = np.log(beta["betap"].where(beta["betap"] > 0))
ex5_9_lognormal = gfit(sp.glm(f.replace("betap ~", "logbetap ~"), data=beta))
fit.summary()
