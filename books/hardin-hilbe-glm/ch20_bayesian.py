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
# # Chapter 20 — Bayesian GLMs
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Chapter 20, with StatsPAI. Stata reference run:
# [`stata/ch20.do`](stata/ch20.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `bayesmh y x, likelihood(logit) prior({y:}, normal(0,10000))` | `sp.bayes_regress("y ~ x", data=d, model="logit", prior_mean=0, prior_var=10000)` |
# | `bayesmh y x, likelihood(probit) ...` | `sp.bayes_regress(..., model="probit", ...)` |
# | `bayesmh y x, likelihood(binlogit(cases)) ...` | `sp.bayes_regress(..., model="logit", trials="cases")` |
# | `glm ..., family(binomial) link(logit)` | `sp.glm(..., family="binomial")` |
#
# The two samplers draw different random numbers, so the posterior means
# are compared within three Monte Carlo standard errors of their
# difference (🎲), never as identical. Stata's default chain (10,000 draws
# after 2,500 burn-in) and StatsPAI's are used as they are.
#
# The book gives the probit and grouped-logit fits flat priors; StatsPAI
# takes normal priors, so both runs use N(0, 10,000), the book's prior for
# the first logit fit (with these data the posterior is the same to
# Monte Carlo accuracy).
#
# **Not covered:** the Cauchy priors written as `logdensity()` (StatsPAI
# has normal priors only); the user-written likelihood evaluators
# (`llevaluator()`: `blogitll`, `bprobitll`, `bclogll`; the Bayesian
# complementary log-log model has no StatsPAI option); `bayesstats ic`
# (DIC and marginal likelihood); `bayesgraph` diagnostics; thinning of the
# grouped-logit chain; the Bayesian Poisson, NB, and other models of the
# chapter fitted with user-written evaluators.
#
# Original code for this chapter: [`bayes.do`](original/bayes.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from glm4_data import read
from hhfit import gfit

PARITY_MCMC = {"ex20_2_logit": True, "ex20_3_probit": True, "ex20_4_binlogit": True}

# %% [markdown]
# ## 20.2 Bayesian logistic regression
#
# Out of work in the German health data on sex, children and centred
# doctor visits and age; the maximum likelihood fit and the posterior.

# %%
rwm = read("rwm1984")
rwm["cdoc"] = rwm["docvis"] - rwm["docvis"].mean()
rwm["cage"] = rwm["age"] - rwm["age"].mean()
f = "outwork ~ female + kids + cdoc + cage"
ex20_2_glm = gfit(sp.glm(f, data=rwm, family="binomial"))
ex20_2_logit = sp.bayes_regress(f, data=rwm, model="logit", prior_mean=0.0, prior_var=10000.0, seed=2017)
print(sp.mcmc_summary(ex20_2_logit).round(4))

# %% [markdown]
# ## 20.3 Bayesian probit regression

# %%
ex20_3_probit = sp.bayes_regress(f, data=rwm, model="probit", prior_mean=0.0, prior_var=10000.0, seed=23840)
ex20_3_glm = gfit(sp.glm(f, data=rwm, family="binomial", link="probit"))
print(sp.mcmc_summary(ex20_3_probit).round(4))

# %% [markdown]
# ## 20.4 Grouped logistic regression
#
# Survivors of the Titanic out of `cases` passengers in each group of age,
# sex and class.

# %%
tg = read("titanicgrp")
g = "survive ~ C(age) + C(sex) + C(class)"
ex20_4_binlogit = sp.bayes_regress(g, data=tg, model="logit", trials="cases", prior_mean=0.0,
                                   prior_var=10000.0, seed=39422)
tg["died"] = tg["cases"] - tg["survive"]
ex20_4_glm = gfit(sp.glm("cbind(survive, died) ~ C(age) + C(sex) + C(class)", data=tg, family="binomial"), ll=False)
print(sp.mcmc_summary(ex20_4_binlogit).round(4))
