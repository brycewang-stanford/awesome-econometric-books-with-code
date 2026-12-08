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
# # Chapter 6 — Background on regression modeling
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 6,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch06.do`](stata/ch06.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(earn ~ height)` (default priors) | `sp.regress("earn ~ height")` (least squares) | `regress earn height` |
# | `stan_glm(earnk ~ height + male)` | `sp.regress("earnk ~ height + male")` | `regress earnk height male` |
# | `stan_glm(daughter_height ~ mother_height)` | `sp.regress(...)` | `regress daughter_height mother_height` |
#
# **How the book's numbers compare.** The book fits every model with
# rstanarm's `stan_glm`, whose default priors are weakly informative and
# scaled to the data; it prints posterior medians and MAD SDs. With these
# sample sizes the posterior medians agree with the least-squares estimates
# to the printed digits, so the comparison here is the least-squares fit,
# which both programs compute exactly. Bayesian fits are compared in
# Chapters 7, 9, 10, 13 and 15, under priors set explicitly on both sides.
#
# Result ids are `sec<chapter>_<k>_<name>`, with `k` the order of the
# example in the chapter (not the book's section number).
#
# **Not covered:** the fake-data simulations of Sections 6.2 and 6.5 (R's
# random numbers), and plots.
#
# Original code for this chapter:
# [`earnings_regression.Rmd`](original/Earnings/earnings_regression.Rmd),
# [`PearsonLee_heights.Rmd`](original/PearsonLee/)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from ros_data import read

earnings = read("earnings")
heights = read("heights")

# %% [markdown]
# Earnings on height (in dollars), all 1,816 respondents (zero earnings included).

# %%
sec6_1_earn_height = sp.regress("earn ~ height", data=earnings)
sec6_1_earn_height.summary()

# %% [markdown]
# Earnings in thousands of dollars on height and sex: the coefficient of
# `male` compares men and women of the same height.

# %%
sec6_2_earnk_height_male = sp.regress("earnk ~ height + male", data=earnings)
sec6_2_earnk_height_male.summary()

# %% [markdown]
# Regression to the mean: Pearson and Lee's mothers' and daughters' heights.

# %%
sec6_3_pearson_lee = sp.regress("daughter_height ~ mother_height", data=heights)
sec6_3_pearson_lee.summary()
