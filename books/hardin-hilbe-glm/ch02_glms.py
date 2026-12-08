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
# # Chapter 2 — GLMs: using an offset
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Section 2.4, with StatsPAI. Stata reference run:
# [`stata/ch02.do`](stata/ch02.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm los hmo white type2 type3, family(poisson) link(log)` | `sp.glm("los ~ hmo + white + type2 + type3", data=d, family="poisson")` |
# | `test white=-.20` | `sp.test(fit, "white = -0.20")` |
# | `glm ..., offset(offvar)` | `sp.glm(..., offset="offvar")` |
# | `lrtest Unconstrained` | `sp.lrtest(restricted, full)` |
#
# Each GLM is compared on its coefficients, standard errors, N, deviance,
# Pearson chi2 and log likelihood.
#
# Original code for this chapter: [`glm.do`](original/glm.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from glm4_data import read
from hhfit import gfit

medpar = read("medpar")

# %% [markdown]
# ## 2.4 Example: using an offset in a GLM
#
# The Poisson model of length of stay, then the Wald test that the
# coefficient of `white` is −0.20.

# %%
full = sp.glm("los ~ hmo + white + type2 + type3", data=medpar, family="poisson")
ex2_4 = gfit(full)
ex2_4_test = sp.test(full, "white = -0.20")
full.summary()

# %% [markdown]
# The same constraint imposed through an offset, `offvar = -0.20 * white`,
# and the likelihood-ratio test of the constrained model against the full
# one.

# %%
medpar["offvar"] = -0.20 * medpar["white"]
restricted = sp.glm("los ~ hmo + type2 + type3", data=medpar, family="poisson", offset="offvar")
ex2_4_offset = gfit(restricted)
lr = sp.lrtest(restricted, full)
ex2_4_lr = lr.chi2
lr
