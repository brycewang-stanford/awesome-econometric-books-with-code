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
# # Chapter 15 — Other generalized linear models
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 15,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch15.do`](stata/ch15.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(y ~ roach100 + treatment + senior, family=neg_binomial_2, offset=log(exposure2))` | `sp.nbreg(..., exposure="exposure2")` (NB2) | `nbreg ..., exposure(exposure2)` |
# | the same with `family=poisson` | `sp.poisson(..., exposure=...)` | `poisson ..., exposure()` |
# | Poisson posterior | `sp.bayes_regress(model="poisson", offset=log(exposure2))` | `bayes: poisson ..., exposure()` |
# | `stan_polr(factor_vote ~ value)` (one player) | `sp.ologit` | `ologit vote value` |
# | logistic part of the two-part earnings model, `stan_glm((earn > 0) ~ height + male, family=binomial)` | `sp.logit` | `logit` |
#
# **How the book's numbers compare.** Maximum likelihood versions of the
# book's `stan_glm` / `stan_polr` fits. rstanarm's negative binomial
# reports the reciprocal dispersion φ (the book's "reciprocal_dispersion",
# about 0.27); Stata and StatsPAI report α = 1/φ, compared here with
# ln α and the log likelihood. `stan_polr` puts an R² prior on the
# ordered logit; the maximum likelihood fit of player 401 (20 votes) is what
# `polr` gives and what both programs compute. The Poisson model of the
# roaches is also compared by MCMC under β ~ N(0, 10²) (🎲).
#
# **Not covered:** the robit model (`stan_glm` with a Student-t link: no
# StatsPAI or Stata counterpart), the overdispersed binomial and the
# risky-behaviour and Lalonde exercises (no code in the repository),
# posterior predictive checks, and the storable-votes fits for all players
# (only player 401 is printed in the book).
#
# Original code for this chapter:
# [`roaches.Rmd`](original/Roaches/roaches.Rmd),
# [`storable.Rmd`](original/Storable/storable.Rmd),
# [`earnings_compound.Rmd`](original/Earnings/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

from ros_data import read
from rosfit import mc, vec

roaches = read("roaches")
roaches["roach100"] = roaches["roach1"] / 100
storable = read("storable2")
p401 = storable[storable["person"] == 401]
earnings = read("earnings")
earnings["earn_pos"] = (earnings["earn"] > 0).astype(int)

# %% [markdown]
# Roaches: negative binomial with exposure (fit_1), its dispersion, and the Poisson (fit_2).

# %%
nb = sp.nbreg("y ~ roach100 + treatment + senior", data=roaches, exposure="exposure2")
sec15_1_roaches_nb = nb
sec15_1_roaches_nb_disp = vec({"log_alpha": np.log(nb.model_info["dispersion"]),
                               "ll": nb.model_info["ll"]},
                              {"log_alpha": nb.model_info["se_lnalpha"], "ll": 0.0})
sec15_2_roaches_pois = sp.poisson("y ~ roach100 + treatment + senior", data=roaches, exposure="exposure2")
nb.summary()

# %% [markdown]
# The Poisson model by MCMC under β ~ N(0, 10²).

# %%
b15 = sp.bayes_regress("y ~ roach100 + treatment + senior", data=roaches, model="poisson",
                       offset=np.log(roaches["exposure2"]), prior_mean=0, prior_var=100,
                       draws=50_000, burnin=5_000, seed=15)
sec15_3_roaches_pois_bayes, mcse15 = mc(b15, {"roach100": "roach100", "treatment": "treatment",
                                              "senior": "senior", "Intercept": "_cons"})
b15.tidy()

# %% [markdown]
# Storable votes: ordered logit of player 401's 20 votes on the value of the
# proposal (the coefficient and the two cutpoints).

# %%
o = sp.ologit("vote ~ value", data=p401)
sec15_4_storable_401 = vec(o.params.to_dict(), o.std_errors.to_dict(), int(o.nobs))
o.summary()

# %% [markdown]
# The two-part earnings model: the probability of positive earnings.

# %%
sec15_5_earn_positive = sp.logit("earn_pos ~ height + male", data=earnings)
sec15_5_earn_positive.summary()

# %%
PARITY_MCMC = {"sec15_3_roaches_pois_bayes": mcse15}
PARITY_NOTES = {"sec15_3_roaches_pois_bayes": "posterior means under beta ~ N(0, 100) on both sides, "
                "offset log(exposure2)"}
