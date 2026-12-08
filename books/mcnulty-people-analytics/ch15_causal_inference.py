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
# # Chapter 15 — Causal inference
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 15, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch15.do`](stata/ch15.do).
#
# Data: `selection` (70 graduate candidates: `GPA`, `Test`, `Pres`
# (presentation), `Int` (interview) and `Hire`). The question is the
# causal effect of the test score on being hired.
#
# | Book's code (R) | StatsPAI | Stata |
# |---|---|---|
# | `dagitty("dag { ... }")`, `paths(dag)`, `adjustmentSets(dag)`, `impliedConditionalIndependencies(dag)` | `sp.dag("GPA -> Test; ...")`, `.all_paths("Test", "Hire")`, `.adjustment_sets("Test", "Hire")`, `.implied_independencies()` | — |
# | `brm(Hire ~ Test, family = bernoulli())` | `sp.bayes_regress("Hire ~ Test", d, model="logit")` | `bayes: logit Hire Test` |
# | `brm(Hire ~ GPA + Int + Pres + Test, ...)`, `brm(Hire ~ Test + GPA, ...)` | same | same |
# | `mean(posterior_samples$b_Test > 0)` | `.tidy()["prob_positive"]` | `bayestest interval {Hire:Test}, lower(0)` |
#
# **Priors.** `brms`'s flat priors on the coefficients become N(0,
# 10,000) in both runs (see Chapter 14). The posterior means are compared
# within Monte Carlo error (🎲); the maximum-likelihood logits (✅) are
# added as anchors and are not in the book.
#
# **Not covered.** The DAG drawings (`ggdag`). The DAG queries have no
# Stata counterpart, so they are printed but not compared.
#
# Original code for this chapter:
# [`causal_inference.qmd`, lines 448–880](original/causal_inference.qmd#L448-L880)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from hrpa_data import read
from mpfit import scalars

PARITY_MCMC = {"ex15_2": True, "ex15_3": True, "ex15_4": True}
selection = read("selection")
flat = dict(model="logit", prior_mean=0.0, prior_var=1e4, seed=123)
print(selection.describe().round(2))


def show(res):
    print(res.tidy()[["term", "estimate", "std_error", "mcse", "lower", "upper", "prob_positive"]]
          .round(4).to_string())
    return res


# %% [markdown]
# ## The causal model as a DAG; adjustment sets and testable implications
#
# ```r
# selection_dag <- dagify(Hire ~ Pres + Int + Test, Int ~ Pres + GPA, Pres ~ GPA, Test ~ GPA,
#                         exposure = "Test", outcome = "Hire")
# dagitty::paths(selection_dag)
# dagitty::adjustmentSets(selection_dag)
# dagitty::impliedConditionalIndependencies(selection_dag)
# ```
#
# GPA opens back-door paths from `Test` to `Hire` through `Pres` and
# `Int`. They are closed by {GPA} or by {Int, Pres}.

# %%
dag = sp.dag("GPA -> Test; GPA -> Pres; GPA -> Int; Pres -> Int; Pres -> Hire; Int -> Hire; Test -> Hire")
for path in dag.all_paths("Test", "Hire"):
    print(" - ".join(path))
dag_sets = dag.adjustment_sets("Test", "Hire")
print(dag_sets)
print(dag.implied_independencies())

# %% [markdown]
# ## The naive model `Hire ~ Test`
#
# ```r
# naive_model <- brm(formula = Hire ~ Test, data = selection, family = bernoulli())
# mean(posterior_samples_naive$b_Test > 0)
# ```

# %%
ex15_1_mle = sp.logit("Hire ~ Test", data=selection)
ex15_2 = show(sp.bayes_regress("Hire ~ Test", data=selection, **flat))

# %% [markdown]
# ## Controlling for everything: `Hire ~ GPA + Int + Pres + Test`
#
# ```r
# model_ci <- brm(formula = Hire ~ GPA + Int + Pres + Test, data = selection, family = bernoulli())
# ```

# %%
ex15_1_all_mle = sp.logit("Hire ~ GPA + Int + Pres + Test", data=selection)
ex15_3 = show(sp.bayes_regress("Hire ~ GPA + Int + Pres + Test", data=selection, **flat))

# %% [markdown]
# ## The DAG-based model `Hire ~ Test + GPA`
#
# ```r
# model_causal <- brm(formula = Hire ~ Test + GPA, data = selection, family = bernoulli())
# mean(posterior_samples_causal$b_Test > 0)
# ```

# %%
ex15_1_dag_mle = sp.logit("Hire ~ Test + GPA", data=selection)
ex15_4 = show(sp.bayes_regress("Hire ~ Test + GPA", data=selection, **flat))
