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
# # Chapter 22 — Advanced regression and multilevel models
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 22,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch22.do`](stata/ch22.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(cbind(y, n-y) ~ x, family=binomial(link="logit"))` (golf putts) | `sp.logit` on the putts expanded to one row each | `logit` on the same expanded data |
# | the same on the 19 grouped rows | `sp.glm("share ~ x", family="binomial", weights="n", weights_as="frequency")` | `glm y x, family(binomial n)` |
#
# **How the book's numbers compare.** The grouped binomial likelihood
# equals the likelihood of the putts one by one, so the maximum likelihood
# logit on the 2,929 expanded putts is the book's model; the book's
# `stan_glm` medians agree with it to the printed digits.
#
# **Not covered:** the geometry-based golf model (`golf_trig.stan`: a
# custom Stan likelihood; no StatsPAI or Stata command), the
# same-sex-marriage splines and GAMs (`stan_gamm4`), and the scalability
# demonstration (timing of `stan_glm` algorithms).
#
# Original code for this chapter:
# [`golf.Rmd`](original/Golf/golf.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from ros_data import read

golf = read("golf")
putts = pd.DataFrame({
    "x": np.repeat(golf["x"].to_numpy(), golf["n"].to_numpy()),
    "made": np.concatenate([np.r_[np.ones(s), np.zeros(n - s)] for n, s in zip(golf["n"], golf["y"])]),
})

# %%
sec22_1_golf_logit = sp.logit("made ~ x", data=putts)
sec22_1_golf_logit.summary()

# %% [markdown]
# The same model on the 19 grouped rows: the share of putts made, with the
# number of tries as frequency weights (R's `cbind(y, n - y)`).

# %%
golf["share"] = golf["y"] / golf["n"]
sec22_2_golf_grouped = sp.glm("share ~ x", data=golf, family="binomial", weights="n",
                              weights_as="frequency")
sec22_2_golf_grouped.summary()
