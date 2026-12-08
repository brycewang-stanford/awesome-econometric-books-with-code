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
# # Chapter 22 — Data synthesis
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Chapter 22, with StatsPAI. Stata reference run:
# [`stata/ch22.do`](stata/ch22.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm yp x1 x2` | `sp.glm("yp ~ x1 + x2", data=d)` |
# | `glm yp x1, family(binomial) link(probit)` | `sp.glm(..., family="binomial", link="probit")` |
# | `glm y x1 x2, family(gaussian) link(log)` | `sp.glm(..., family="gaussian", link="log")` |
#
# The chapter is about drawing data from a GLM with known coefficients.
# The draws are made in Python ([`hhsim.py`](hhsim.py)), with the book's
# designs and coefficients, and the Stata run reads the same numbers from
# CSV; the fits are compared. The Gaussian log likelihood is not compared
# (StatsPAI's uses the dispersion deviance/(N − k), Stata's deviance/N;
# see Chapter 5).
#
# **Not covered:** the "exact" binary data sets built by sorting (`ys` of
# the logit and complementary log-log examples, which depend on Stata's
# sort order of ties); `xtgee` on the correlated data (the correlated
# draws use Stata's `drawnorm` on a 40-by-40 matrix and a user-written
# program); the Monte Carlo comparisons of AIC (`simulate`, 100
# replications); the generalized Poisson draws and `gpoisson` fit (no
# StatsPAI command); the tables and plots.
#
# Original code for this chapter: [`syn.do`](original/syn.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from hhfit import gfit
from hhsim import data

# %% [markdown]
# ## 22.2 Generating data from a GLM
#
# Gaussian outcomes with η = 1 + x1 + x2 (`ys` standardized in each cell so
# that its means and standard deviations are exactly the model's), then
# binary outcomes with logit, probit and complementary log-log links, and
# a Gaussian outcome with log link next to the linear model of its log.

# %%
gs = data("syn_gauss")
ex22_2_gauss_yp = gfit(sp.glm("yp ~ x1 + x2", data=gs), ll=False)
ex22_2_gauss_ys = gfit(sp.glm("ys ~ x1 + x2", data=gs), ll=False)
ex22_2_logit = gfit(sp.glm("yp ~ x1", data=data("syn_logit"), family="binomial"))
ex22_2_probit = gfit(sp.glm("yp ~ x1", data=data("syn_probit"), family="binomial", link="probit"))
ex22_2_cloglog = gfit(sp.glm("yp ~ x1", data=data("syn_cloglog"), family="binomial", link="cloglog"))
ll = data("syn_loglink")
ex22_2_loglink = gfit(sp.glm("y ~ x1 + x2", data=ll, family="gaussian", link="log"), ll=False)
ex22_2_lognormal = gfit(sp.glm("ly ~ x1 + x2", data=ll.dropna()), ll=False)
ex22_2_probit.params
