# %% [markdown]
# # Chapter 9 — Model checking: salmonella mutagenicity
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 9. Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# The salmonella data: counts of revertant colonies `y` on 18 plates at
# six doses `x` (three plates each). The book's model (run in WinBUGS) is
# log μᵢ = β₀ + β₁ log(xᵢ + 10) + β₂ xᵢ/100 + uᵢ with a plate-level
# (observation-level) normal effect uᵢ ~ N(0, 1/τ), priors βₖ ~ N(0, 10⁶)
# and τ ~ gamma(0.001, 0.001), i.e. the variance σ² ~ inverse-gamma(0.001,
# 0.001).
#
# | Book | StatsPAI | Stata 18 reference |
# |---|---|---|
# | Poisson regression without the extra effect | `sp.poisson` | `poisson` |
# | the overdispersed model, maximum likelihood | `sp.multilevel.mepoisson` | `mepoisson ... || obs:` |
# | the overdispersed model, posterior (WinBUGS) | — (`sp.bayes_mixed` refuses observation-level effects) | — |
#
# **Not covered.** The posterior of the overdispersed model (priors
# βₖ ~ N(0, 10⁶), σ² ~ inverse-gamma(0.001, 0.001)); the posterior predictive checks of Section 9.3
# (`mcmccheck`: replicated counts, mixed predictive p-values), the
# residual plots and the model without log(x + 10).
#
# Original code for this chapter: [`chapter9.do`](original/bas/do/chapter9.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bas_data import read
from basfit import meglm_fixed, mcse, re_variance

salm = read("salm")
salm["x1"] = np.log(salm["x"] + 10)
salm["x2"] = salm["x"] / 100
salm["obs"] = np.arange(1, len(salm) + 1)

# %% [markdown]
# ## Poisson regression (no overdispersion)
#
# Stata: `poisson y x1 x2`.

# %%
sec9_3_pois = sp.poisson("y ~ x1 + x2", data=salm)
print(sec9_3_pois.summary())

# %% [markdown]
# ## Section 9.3 — the overdispersed model by maximum likelihood
#
# Stata: `mepoisson y x1 x2 || obs:` (7-point adaptive quadrature;
# StatsPAI `nAGQ=7`).

# %%
me = sp.multilevel.mepoisson(salm, y="y", x_fixed=["x1", "x2"], group="obs", nAGQ=7)
print(me.summary())
sec9_3_mepois = meglm_fixed(me)
sec9_3_var = re_variance(me, "var_obs")
print(sec9_3_mepois, sec9_3_var, sep="\n")

# %% [markdown]
# ## Section 9.3 — the posterior (not run)
#
# The book's model has one random effect per observation (an
# observation-level effect for overdispersion). `sp.bayes_mixed` refuses
# it for every family ("Every group has a single observation; the random
# effects are not separable from the errors"), although with a Poisson
# outcome the effect is identified (it is what `mepoisson` fits above).
# The call is shown with the error it raises; the Bayesian fit is not
# compared (see the problem file).

# %%
try:
    sp.bayes_mixed("y ~ x1 + x2", data=salm, group="obs", family="poisson",
                   prior_mean=0, prior_var=1e6, re_prior=(0.002, 1.0),
                   draws=50000, burnin=10000, seed=9301)
except Exception as e:
    print(type(e).__name__, e)
