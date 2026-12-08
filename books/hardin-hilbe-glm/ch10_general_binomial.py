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
# # Chapter 10 — The general binomial family
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Sections 10.3–10.7, with StatsPAI. Stata reference run:
# [`stata/ch10.do`](stata/ch10.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `glm ..., family(binomial) link(probit)` | `sp.glm(..., family="binomial", link="probit")` |
# | `glm ..., family(binomial) link(cloglog)` | `sp.glm(..., family="binomial", link="cloglog")` |
# | `glm ..., family(binomial) link(loglog)` | no log-log link in `sp.glm`: the clog-log model of 1 − y, with the signs of the coefficients reversed |
# | `glm damage ..., family(binomial examine)` | `sp.glm("cbind(damage, undamaged) ~ ...", family="binomial")` |
#
# The log-log model, Pr(y = 1) = exp(−exp(−η)), is the complementary
# log-log model of the other outcome: Pr(y = 0) = 1 − exp(−exp(−η)). Fitting
# `sp.glm(..., link="cloglog")` to 1 − y gives −β with the same standard
# errors, deviance and likelihood.
#
# **Not covered:** the plots of the link functions; generalized binomial
# regression (`ml model d0 gbinreg_ll`, Famoye's model, and the
# user-written `gbin`), beta-binomial regression (`betabin`) and the
# zero-inflated beta-binomial (`zibbin`): StatsPAI has none of these
# models, and the user-written commands are not on SSC.
#
# Original code for this chapter: [`nonlogit.do`](original/nonlogit.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from glm4_data import read
from hhfit import gfit
from hhsim import data

heart = read("heart01")
x = "anterior + hcabg + kk2 + kk3 + kk4 + age2 + age3 + age4"
warsaw = read("warsaw")
warsaw["notmen"] = warsaw["total"] - warsaw["menarche"]

# %% [markdown]
# ## 10.3 The probit model

# %%
fit = sp.glm("death ~ " + x, data=heart, family="binomial", link="probit")
ex10_3_heart = gfit(fit)
ex10_3_warsaw = gfit(sp.glm("cbind(menarche, notmen) ~ age", data=warsaw, family="binomial", link="probit"), ll=False)
fit.summary()

# %% [markdown]
# ## 10.4 The clog-log and log-log models
#
# The log-log model of the heart data (as the clog-log model of survival),
# then the Warsaw data under four links.

# %%
heart["alive"] = 1 - heart["death"]
fit = sp.glm("alive ~ " + x, data=heart, family="binomial", link="cloglog")
ex10_4_loglog = gfit(fit, negate=True)
w = "cbind(menarche, notmen) ~ age"
ex10_4_warsaw_logit = gfit(sp.glm(w, data=warsaw, family="binomial"), ll=False)
ex10_4_warsaw_probit = gfit(sp.glm(w, data=warsaw, family="binomial", link="probit"), ll=False)
ex10_4_warsaw_loglog = gfit(sp.glm("cbind(notmen, menarche) ~ age", data=warsaw, family="binomial",
                                   link="cloglog"), ll=False, negate=True)
ex10_4_warsaw_cloglog = gfit(sp.glm(w, data=warsaw, family="binomial", link="cloglog"), ll=False)
fit.summary()

# %% [markdown]
# ## 10.7 Generalized binomial regression
#
# Famoye's paper damage data: the clog-log binomial GLM that serves as the
# starting point of the generalized binomial model (the data are typed in
# the do-file; [`hhsim.py`](hhsim.py) holds them).

# %%
paper = data("paper")
paper["undamaged"] = paper["examine"] - paper["damage"]
fit = sp.glm("cbind(damage, undamaged) ~ R2 + R3 + T1 + T2 + T3 + T4 + T5 + T6 + T7 + T8 + T9 + T10",
             data=paper, family="binomial", link="cloglog")
ex10_7_cloglog = gfit(fit, ll=False)
fit.summary()
