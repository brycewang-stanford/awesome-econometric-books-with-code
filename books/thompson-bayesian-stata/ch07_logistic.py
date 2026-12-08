# %% [markdown]
# # Chapter 7 — Logistic regression and a random-effects model
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 7 ("Writing Mata code"). Stata reference:
# [`stata/ch07.do`](stata/ch07.do).
#
# | Book (the author's samplers) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | logistic regression, priors N(0, sd 4) (Section 7.2) | `sp.bayes_regress(..., model="logit")` | `bayes: logit` |
# | broomrape germination: binomial logit with a plate random effect (Section 7.4) | `sp.bayes_mixed(..., family="logit")` | `bayes: melogit` |
# | — (the maximum of the likelihood) | `sp.logit`, `sp.multilevel.melogit` | `logit`, `melogit` |
#
# **Data.** Section 7.2 simulates 50 binomial observations
# (`n` = 1–10 trials, `x` ~ N(0, 1), logit p = −1 + 0.5x); the port draws
# them once with NumPy (`bas_data.sim_logit`) and Stata reads the same
# draws. Both binomial models are fitted to the data expanded to one 0/1
# row per trial (`bas_data.expand_binomial`, Stata's `expand`), which has
# the same likelihood.
#
# **Priors.** Section 7.2: β ~ N(0, variance 16) for both coefficients.
# Section 7.4: a ~ N(0, variance 4) for the four coefficients, and the
# precision of the plate effect τ ~ gamma(shape 2, scale 2), i.e. the
# variance σ² = 1/τ ~ inverse-gamma(2, 0.5): StatsPAI
# `re_prior=(4, 0.25)` (IG(df/2, df·scale/2)), Stata
# `prior({U0:sigma2}, igamma(2, 0.5))`. The book centres the covariates
# and transforms the intercept back afterwards; the port uses the
# uncentred covariates, which gives the same model.
#
# **Not covered.** Sections 7.1, 7.3 and 7.5–7.7 are about writing,
# timing and speeding up Mata code (the conditional-posterior and
# "efficient" versions of the same sampler).
#
# Original code for this chapter: [`chapter7.do`](original/bas/do/chapter7.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bas_data import expand_binomial, read, sim_logit
from basfit import meglm_fixed, mcse, re_variance

sim = sim_logit()
simx = expand_binomial(sim)
print(len(sim), len(simx), simx["yb"].mean())

# %% [markdown]
# ## Section 7.2 — logistic regression: the maximum of the likelihood
#
# Stata: `logit yb x` on the expanded data.

# %%
sec7_2_logit = sp.logit("yb ~ x", data=simx)
print(sec7_2_logit.summary())

# %% [markdown]
# ## Section 7.2 — the posterior (random-walk Metropolis)
#
# Stata: `bayes, prior({yb:}, normal(0,16)) rseed(7201) mcmcsize(20000)
# burnin(5000): logit yb x`.

# %%
sec7_2_bayes = sp.bayes_regress("yb ~ x", data=simx, model="logit", prior_mean=0, prior_var=16,
                                draws=20000, burnin=5000, seed=7201)
print(sec7_2_bayes.summary())

# %% [markdown]
# ## Section 7.4 — broomrape: binomial logit with plate effects, maximum likelihood
#
# 21 plates, seed type (`seed`), root extract (`root`) and their
# interaction (`sr`). Stata: `melogit y seed root sr || plate:, binomial(n)`
# (adaptive quadrature, 7 points; StatsPAI: Laplace, `nAGQ=1`, and
# adaptive quadrature with `nAGQ=7`).

# %%
br = read("broomrape")
br["plate"] = np.arange(1, len(br) + 1)
br["sr"] = br["seed"] * br["root"]
me = sp.multilevel.melogit(br, y="y", x_fixed=["seed", "root", "sr"], group="plate",
                           trials="n", nAGQ=7)
print(me.summary())
sec7_4_melogit = meglm_fixed(me)
sec7_4_var = re_variance(me, "var_plate")
print(sec7_4_melogit, sec7_4_var, sep="\n")

# %% [markdown]
# ## Section 7.4 — the posterior
#
# Stata: `bayes, prior({yb:}, normal(0,4)) prior({U0:sigma2}, igamma(2,0.5))
# rseed(7401) mcmcsize(20000) burnin(5000): melogit yb seed root sr || plate:`
# on the expanded data. The posterior mean of the plate variance is
# compared with Stata's `{U0:sigma2}`.

# %%
brx = expand_binomial(br)
sec7_4_bayes = sp.bayes_mixed("yb ~ seed + root + sr", data=brx, group="plate", family="logit",
                              prior_mean=0, prior_var=4, re_prior=(4, 0.25),
                              draws=20000, burnin=5000, seed=7401)
print(sec7_4_bayes.summary())
mcse7_4 = mcse(sec7_4_bayes)
print(mcse7_4)

# %%
PARITY_MCMC = {"sec7_2_bayes": True, "sec7_4_bayes": mcse7_4}
