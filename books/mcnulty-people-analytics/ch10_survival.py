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
# # Chapter 10 — Survival analysis for modeling singular events over time
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 10, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# Data: `job_retention` (3,770 employees followed monthly for a year;
# `left` = 1 if they left, `month` = the month they left or were last
# seen).
#
# | Book's code (R) | StatsPAI | Stata |
# |---|---|---|
# | `survfit(Surv(event = left, time = month) ~ gender)` | `sp.kaplan_meier(d, "month", "left", group="gender", conf_type="log")` | `stset month, failure(left)`; `sts generate ..., by(gender)` |
# | `cox.zph(cox_model)` | `.ph_test()`; `.ph_test(transform="km", method="approx")` | `estat phtest, km detail` |
# | `coxph(Surv(...) ~ gender + field + level + sentiment)` | `sp.cox("month + left ~ C(gender) + C(field) + C(level) + sentiment", d)` | `stcox i.gender i.field i.level sentiment, efron` |
#
# Each Kaplan–Meier example holds S(t) at months 1–12 for each group,
# with the Greenwood standard error. `survfit` builds its confidence
# intervals on the log scale (`conf.type = "log"`), Stata's `sts` on the
# log–log scale; `conf_type="log"` gives R's intervals in StatsPAI.
# `coxph` and `sp.cox` handle tied times by Efron's method; Stata's
# `stcox` needs the `efron` option (its default is Breslow).
#
# **Not covered.** The shared-frailty and stratified models fitted with
# `frailtypack::frailtyPenal` use a penalised-spline baseline hazard that
# neither StatsPAI nor Stata offers. The `lifelines` Python aside repeats
# the same Kaplan–Meier and Cox fits.
#
# Original code for this chapter:
# [`survival_analysis.qmd`, lines 85–240](original/survival_analysis.qmd#L85-L240)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd

import statspai as sp
from hrpa_data import read
from mpfit import scalars, table

job_retention = read("job_retention")
job_retention["sentiment_category"] = np.where(job_retention.sentiment >= 7, "High", "Not High")


def km_table(km):
    """S(t) and its Greenwood standard error at months 1-12, by group, as one example."""
    t = km.survival_table
    t = t[t.time > 0]
    names = [f"{g}_{int(m)}".replace(" ", "") for g, m in zip(t.group, t.time)]
    return table(dict(zip(names, t.survival)), dict(zip(names, t.std_err)))


# %% [markdown]
# ## Kaplan–Meier survival by gender
#
# ```r
# kmestimate_gender <- survival::survfit(formula = Surv(event = left, time = month) ~ gender,
#                                        data = job_retention)
# summary(kmestimate_gender)
# ```

# %%
km_gender = sp.kaplan_meier(job_retention, "month", "left", group="gender", conf_type="log")
print(km_gender.survival_table.to_string())
ex10_1 = km_table(km_gender)

# %% [markdown]
# ## Kaplan–Meier survival by sentiment category
#
# ```r
# job_retention$sentiment_category <- ifelse(job_retention$sentiment >= 7, "High", "Not High")
# kmestimate_sentimentcat <- survival::survfit(Surv(event = left, time = month) ~ sentiment_category, ...)
# ```

# %%
km_sent = sp.kaplan_meier(job_retention, "month", "left", group="sentiment_category", conf_type="log")
print(km_sent.survival_table.to_string())
ex10_2 = km_table(km_sent)

# %% [markdown]
# ## Cox proportional hazards model
#
# ```r
# cox_model <- survival::coxph(formula = Surv(event = left, time = month) ~ gender + field + level + sentiment,
#                              data = job_retention)
# summary(cox_model)
# ```
#
# The bases are R's first levels: gender F, field "Education and
# Training", level High.

# %%
ex10_3 = sp.cox("month + left ~ C(gender) + C(field) + C(level) + sentiment", data=job_retention)
print(ex10_3.summary())
print(np.exp(ex10_3.params))

# %% [markdown]
# ## Testing proportional hazards
#
# ```r
# (ph_check <- survival::cox.zph(cox_model))
# ```
#
# `cox.zph` (survival 3.0 and later) is a score test with g(t) = one minus
# the Kaplan–Meier estimate; `.ph_test()` reproduces it. Stata's
# `estat phtest` is the older Grambsch–Therneau approximation, which
# `.ph_test(method="approx")` also computes, so that is the version
# compared with Stata (one row per dummy, then the global test). R groups
# the dummies of a factor into one term, so its per-term rows differ.

# %%
print(ex10_3.ph_test())
ph = ex10_3.ph_test(transform="km", method="approx")
print(ph)
ex10_4 = scalars(**{f"t{i + 1}": c for i, c in enumerate(ph.chi2.iloc[:-1])}, all=ph.chi2.iloc[-1])
ex10_4
