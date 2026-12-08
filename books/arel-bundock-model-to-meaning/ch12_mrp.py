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
# # Chapter 12 — Multilevel regression with poststratification
#
# Vincent Arel-Bundock, *Model to Meaning* (CRC Press, 2026;
# [online](https://marginaleffects.com/chapters/mrp.html)), Chapter 12,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch12.do`](stata/ch12.do) fits the same model with Stata
# 18's `melogit`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `glmmTMB(defund ~ age + education + military + gender + (1 + gender \| state), family = binomial)` | `sp.melogit(data, y="defund", x_fixed=[...], group="state", x_random=["woman"])` | `melogit defund i.age i.education military woman \|\| state: woman, covariance(unstructured) intmethod(laplace)` |
# | `predictions(mod, newdata = datagrid(state = c("CA", "AL"), ...))` | `result.predict(grid)` (state effects included; no standard errors) | `predict, mu conditional(ebmodes)` |
#
# **How the numbers compare with the book's.** The book's survey data
# (3,000 respondents of the 2020 Cooperative Election Study). `glmmTMB`, the
# Laplace approximation of `sp.melogit` and Stata's `intmethod(laplace)` fit
# the same model; the factors are entered as indicator columns (`sp.melogit`
# takes numeric columns), with the book's reference levels (`18-29`, `No HS`,
# `Man`). The correlation of the two state effects is close to 1 (the book
# reports 1.00): the likelihood is flat in that direction, so the variance
# components are not compared. On this flat likelihood `sp.melogit` with its
# default controls stops 0.0003 below the maximum (log likelihood
# -1895.32746), with fixed effects up to 0.0016 away from the book's; with
# `tol=1e-12, maxiter=5000` it reaches the maximum (-1895.32720) and the
# book's `glmmTMB` estimates and standard errors to the digits printed. The
# script uses those controls. Stata's `melogit` needs starting values to
# get there and cannot declare convergence (see the do-file); its standard
# errors come from a singular Hessian. The book's text gives 35.3% for
# California and 37.2% for Alabama; StatsPAI and Stata both give 37.2% for
# California and 35.3% for Alabama (the book does not print the output, so
# the text probably swaps the two states).
#
# **Not covered.**
#
# - `avg_comparisons(mod, variables = "age")`: the marginaleffects functions
#   of StatsPAI do not handle `sp.melogit` results correctly. They return
#   numbers on the logit (link) scale as if they were probabilities and
#   leave out the state effects (see `sec12_2_pred_fixed`), and `sp.melogit`
#   takes indicator columns, so the contrast of the factor `age` cannot be
#   formed.
# - Section 12.3, the Bayesian model (`brms::brm` with prior predictive
#   checks, `get_draws`) and Section 12.4, poststratification of its
#   posterior draws with `wts = "percent"`: StatsPAI has no Bayesian mixed
#   logit with random slopes whose draws feed `sp.avg_predictions`.
#
# Original code for this chapter: [`mrp.R`](original/r/mrp.R) (the online
# edition prints no Python for this chapter)
# ([sources and licence](original/README.md)).

# %%
import re

import numpy as np
import pandas as pd
import statspai as sp
from m2m_data import read
from m2mfit import nums, tab

# %% [markdown]
# ## 12.2 — Frequentist multilevel model
#
# Support for defunding the police on age, education, military household
# and gender, with an intercept and a gender effect for each state.

# %%
survey = read("ces_survey")
print(survey.head())


def design(d: pd.DataFrame) -> pd.DataFrame:
    """Indicator columns for age and education (reference 18-29, No HS) and woman."""
    age = pd.Categorical(d["age"], categories=sorted(survey["age"].unique()))
    edu = pd.Categorical(d["education"], categories=survey["education"].cat.categories)
    x = pd.get_dummies(pd.DataFrame({"age": age, "education": edu}), drop_first=True, dtype=float)
    x.columns = [re.sub(r"[^A-Za-z0-9]", "", c) for c in x.columns]
    x["military"] = d["military"].to_numpy(dtype=float)
    x["woman"] = (d["gender"] == "Woman").to_numpy(dtype=float)
    x.index = d.index
    return pd.concat([d[["state"]], x], axis=1)


X = design(survey)
X["defund"] = survey["defund"]
x_fixed = [c for c in X.columns if c not in ("state", "defund")]
print(x_fixed)
# tight controls: the default stops short of the maximum on this flat likelihood
mod = sp.melogit(X, y="defund", x_fixed=x_fixed, group="state", x_random=["woman"],
                 tol=1e-12, maxiter=5000)
print("log likelihood", mod.log_likelihood)
sec12_2_melogit = mod
print(mod.summary())

# %% [markdown]
# Predicted probability for a man aged 50-59 with a four-year degree and no
# military household, in California and in Alabama (state effects
# included).

# %%
grid = pd.DataFrame({"state": ["CA", "AL"], "gender": ["Man"] * 2, "military": [0] * 2,
                     "education": ["4 year"] * 2, "age": ["50-59"] * 2})
G = design(grid)
pr = mod.predict(G, include_random=True)
sec12_2_pred = nums(CA=pr.iloc[0], AL=pr.iloc[1])
print(pr)

# %% [markdown]
# `sp.predictions` accepts the `sp.melogit` result, but what it returns is
# the linear predictor of the fixed part (here about -0.60 for both states),
# labelled as a probability; the probability without the state effects is
# about 0.35. Compared with Stata's `margins, predict(mu fixedonly)` below
# (❌, see the note).

# %%
p = sp.predictions(mod, newdata=G)
sec12_2_pred_fixed = tab(p)
print(p[["state", "estimate", "std_error"]])
print(mod.predict(G, include_random=False))

# %%
PARITY_NOTES = {
    "sec12_2_melogit": (
        "Not a StatsPAI problem. Fixed effects only (the variance components sit at the "
        "boundary, correlation ~1). sp.melogit (tol=1e-12) reaches ll -1895.32720 and the "
        "book's glmmTMB estimates and SEs (e.g. woman 0.168063 (0.081465); book 0.1680639 "
        "(0.0814649)). Stata does not reach the maximum from its own starting values "
        "(r(430) at ll -1908.58; from neutral starts it stops at -1895.4284); started at the "
        "logit coefficients and the glmmTMB variance components it stays at ll -1895.3272 "
        "without declaring convergence (iterate(20)). Its coefficients agree to 3e-4 "
        "relative (military, a coefficient of 0.0003, to 6e-6), but its SEs come from a Hessian that is singular in the variance "
        "direction and are up to 1.3% smaller (woman 0.0804)."),
    "sec12_2_pred": (
        "State effects at their posterior modes; the variance components on the flat "
        "likelihood differ slightly between the two programs, so the modes differ in the "
        "fourth decimal (CA 0.37201 v 0.37227, AL 0.35325 v 0.35324)."),
    "sec12_2_pred_fixed": (
        "StatsPAI problem: sp.predictions(melogit_result, newdata=...) returns the linear "
        "predictor of the fixed part (-0.6036 for both rows) with type='response' (the "
        "default), without a warning; the probability is invlogit(-0.6036) = 0.3535 (Stata "
        "margins, predict(mu fixedonly): 0.3535, SE 0.0300). sp.avg_comparisons after sp.melogit is on "
        "the same link scale: the 'effect' of woman is the coefficient 0.168."),
}
