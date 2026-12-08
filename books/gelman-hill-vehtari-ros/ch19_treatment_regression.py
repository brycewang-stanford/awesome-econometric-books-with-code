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
# # Chapter 19 — Causal inference using regression on the treatment variable
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 19,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch19.do`](stata/ch19.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(post_test ~ treatment, subset=(grade==k))` | `sp.regress` on the grade's rows | `regress post_test treatment if grade == k` |
# | `stan_glm(post_test ~ treatment + pre_test, subset=(grade==k))` | `sp.regress` | `regress ... if grade == k` |
# | `stan_glm(post_test ~ treatment + pre_test + treatment:pre_test, subset=(grade==4))` | `sp.regress` | `c.treatment#c.pre_test` |
#
# **How the book's numbers compare.** Least-squares versions of the book's
# `stan_glm` fits (Chapter 6). The Electric Company experiment: 192
# classes in 96 pairs, grades 1–4, one class of each pair given the
# television programme.
#
# **Not covered:** the incentives meta-analysis exercise and the cows
# example (no code in the repository), and the plots of the
# treatment-by-pre-test interaction.
#
# Original code for this chapter:
# [`electric.Rmd`](original/ElectricCompany/electric.Rmd)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from ros_data import read

electric = read("electric")

# %% [markdown]
# Within each grade: the treatment effect without and with the pre-test.

# %%
for k in range(1, 5):
    g = electric[electric["grade"] == k]
    globals()[f"sec19_{k}_grade{k}_simple"] = sp.regress("post_test ~ treatment", data=g)
    globals()[f"sec19_{k}_grade{k}_pretest"] = sp.regress("post_test ~ treatment + pre_test", data=g)
sec19_4_grade4_pretest.summary()

# %% [markdown]
# Grade 4 with the treatment-by-pre-test interaction (fit_3).

# %%
sec19_5_grade4_inter = sp.regress("post_test ~ treatment + pre_test + treatment:pre_test",
                                  data=electric[electric["grade"] == 4])
sec19_5_grade4_inter.summary()
