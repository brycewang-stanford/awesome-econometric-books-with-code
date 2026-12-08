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
# # Chapter 10 — Linear regression with multiple predictors
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 10,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch10.do`](stata/ch10.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(kid_score ~ mom_hs + mom_iq)` etc. | `sp.regress(...)` (least squares) | `regress` |
# | `mom_hs:mom_iq` | `mom_hs:mom_iq` | `c.mom_hs#c.mom_iq` |
# | `as.factor(mom_work)` | `C(mom_work)` | `i.mom_work` |
# | `factor(ethnicity)` (base: Black, the first level) | `C(ethnicity)`, listed first (StatsPAI puts categorical terms first) | `encode`, `i.eth` first |
# | `stan_glm(kid_score ~ mom_hs + mom_iq)` (posterior) | `sp.bayes_regress(model="normal")`, explicit prior | `bayes: regress`, the same prior |
#
# **How the book's numbers compare.** As in Chapter 6, the book's posterior
# medians under rstanarm's weakly informative default priors equal the
# least-squares estimates to the printed digits, so each model is compared
# as least squares. One model (mother's education and IQ) is also compared
# by MCMC under the explicit prior β ~ N(0, 100²), σ² ~ IG(0.01, 0.01) on
# both sides (🎲).
#
# **Not covered:** the simulation-based uncertainty for the congressional
# election forecast (Section 10.6: posterior predictive draws), and plots.
#
# Original code for this chapter:
# [`kidiq.Rmd`](original/KidIQ/kidiq.Rmd),
# [`height_and_weight.Rmd`](original/Earnings/),
# [`congress.Rmd`](original/Congress/congress.Rmd),
# [`beauty.Rmd`](original/Beauty/)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp

from ros_data import read
from rosfit import mc

kidiq = read("kidiq")
earnings = read("earnings")
earnings["c_height"] = earnings["height"] - 66
congress = read("congress")
beauty = read("beauty")

# %% [markdown]
# Children's test scores and their mothers' education and IQ (fit_1 to fit_4).

# %%
sec10_1_kid_hs = sp.regress("kid_score ~ mom_hs", data=kidiq)
sec10_2_kid_iq = sp.regress("kid_score ~ mom_iq", data=kidiq)
sec10_3_kid_hs_iq = sp.regress("kid_score ~ mom_hs + mom_iq", data=kidiq)
sec10_4_kid_inter = sp.regress("kid_score ~ mom_hs + mom_iq + mom_hs:mom_iq", data=kidiq)
sec10_4_kid_inter.summary()

# %% [markdown]
# Mother's work history as a categorical predictor (fit_5).

# %%
sec10_5_kid_work = sp.regress("kid_score ~ C(mom_work)", data=kidiq)
sec10_5_kid_work.summary()

# %% [markdown]
# Weight on centred height, sex and ethnicity (fit_4 of the height-and-weight example).

# %%
sec10_6_weight_eth = sp.regress("weight ~ C(ethnicity) + c_height + male", data=earnings)
sec10_6_weight_eth.summary()

# %% [markdown]
# The 1988 congressional elections: Democratic vote share on the 1986 share
# and incumbency.

# %%
data88 = pd.DataFrame({"vote": congress["v88_adj"], "past_vote": congress["v86_adj"],
                       "inc": congress["inc88"]})
sec10_7_congress88 = sp.regress("vote ~ past_vote + inc", data=data88)
sec10_7_congress88.summary()

# %% [markdown]
# Teaching evaluations and instructors' beauty (exercise data): fit_2 and fit_3.

# %%
sec10_8_beauty_female = sp.regress("eval ~ beauty + female", data=beauty)
sec10_9_beauty_inter = sp.regress("eval ~ beauty + female + beauty:female", data=beauty)
sec10_9_beauty_inter.summary()

# %% [markdown]
# Mother's education and IQ by MCMC under the explicit prior.

# %%
b10 = sp.bayes_regress("kid_score ~ mom_hs + mom_iq", data=kidiq, model="normal",
                       prior_mean=[0, 0, 0], prior_var=[100**2] * 3,
                       sigma2_prior=(0.02, 0.02), draws=50_000, burnin=5_000, seed=10)
sec10_10_kid_bayes, mcse10 = mc(b10, {"mom_hs": "mom_hs", "mom_iq": "mom_iq",
                                      "Intercept": "_cons", "sigma2": "sigma2"})
b10.tidy()

# %%
PARITY_MCMC = {"sec10_10_kid_bayes": mcse10}
PARITY_NOTES = {"sec10_10_kid_bayes": "posterior means under beta ~ N(0, 100^2), sigma2 ~ IG(0.01, 0.01) on both sides"}
