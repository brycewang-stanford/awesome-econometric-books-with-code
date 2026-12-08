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
# # Chapter 20 — Observational studies with all confounders assumed to be measured
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 20,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch20.do`](stata/ch20.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(supp ~ pre_test, family=binomial, subset=grade==k & !is.na(supp))` | `sp.logit` | `logit supp pre_test if grade == k` |
# | `stan_glm(post_test ~ supp + pre_test, subset=...)` | `sp.regress` | `regress post_test supp pre_test if grade == k` |
#
# **How the book's numbers compare.** Maximum likelihood and least-squares
# versions of the book's `stan_glm` fits. In the treated classes of the
# Electric Company experiment the teachers chose whether the programme
# supplemented or replaced the regular reading lesson (`supp`): an
# observational comparison within the experiment.
#
# **Not covered:** the child-care (IHDP) propensity-score analyses, which
# rest on `arm::matching` (nearest-neighbour matching on the
# propensity-score logit with the package's own tie and replacement rules,
# with no StatsPAI or Stata equivalent that reproduces its matched set) and
# the balance plots.
#
# Original code for this chapter:
# [`electric.Rmd`](original/ElectricCompany/electric.Rmd)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from ros_data import read

electric = read("electric")
treated = electric[electric["supp"].notna()]

# %% [markdown]
# For each grade, the choice of supplement over replacement on the pre-test,
# and the post-test on that choice and the pre-test.

# %%
for k in range(1, 5):
    g = treated[treated["grade"] == k]
    globals()[f"sec20_{k}_grade{k}_choice"] = sp.logit("supp ~ pre_test", data=g)
    globals()[f"sec20_{k}_grade{k}_supp"] = sp.regress("post_test ~ supp + pre_test", data=g)
sec20_4_grade4_supp.summary()
