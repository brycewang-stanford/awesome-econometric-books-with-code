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
# # Chapter 13 — Logistic regression
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 13,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch13.do`](stata/ch13.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(rvote ~ income, family=binomial(link="logit"))` | `sp.logit` (maximum likelihood) | `logit rvote income` |
# | `stan_glm(switch ~ dist100 + arsenic, family=binomial)` | `sp.logit` | `logit` |
# | the same, posterior | `sp.bayes_regress(model="logit", prior_mean=0, prior_var=100)` | `bayes, prior({switch:...}, normal(0, 100)): logit` |
#
# **How the book's numbers compare.** rstanarm's default priors for logistic
# regression (`normal(0, 2.5/sd(x))`) barely move these estimates; the
# book's posterior medians agree with the maximum likelihood fits to the
# printed digits, and the book itself shows the MLE (`algorithm =
# "optimizing"` with a flat prior) in the companion notebook. The wells
# model with distance and arsenic is also compared by MCMC under the
# explicit prior β ~ N(0, 10²) (🎲).
#
# **Not covered:** the 1992 voters' plots and the simulation of predictive
# probabilities (`posterior_epred` draws).
#
# Original code for this chapter:
# [`nes_logistic.Rmd`](original/NES/nes_logistic.Rmd),
# [`arsenic_logistic_building.Rmd`](original/Arsenic/arsenic_logistic_building.Rmd)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from ros_data import read
from rosfit import mc

nes = read("nes")
ok = (nes["year"] == 1992) & nes["rvote"].notna() & nes["dvote"].notna() & ((nes["rvote"] == 1) | (nes["dvote"] == 1))
nes92 = nes[ok]
wells = read("wells")

# %% [markdown]
# Republican vote for president in 1992 on income (five categories).

# %%
sec13_1_nes92 = sp.logit("rvote ~ income", data=nes92)
sec13_1_nes92.summary()

# %% [markdown]
# Bangladesh wells: switching to a safe well, on distance (metres, then
# hundreds of metres) and the well's arsenic level (fit_1 to fit_3).

# %%
sec13_2_wells_dist = sp.logit("switch ~ dist", data=wells)
sec13_3_wells_dist100 = sp.logit("switch ~ dist100", data=wells)
sec13_4_wells_arsenic = sp.logit("switch ~ dist100 + arsenic", data=wells)
sec13_4_wells_arsenic.summary()

# %% [markdown]
# fit_3 by MCMC under β ~ N(0, 10²).

# %%
b13 = sp.bayes_regress("switch ~ dist100 + arsenic", data=wells, model="logit",
                       prior_mean=0, prior_var=100, draws=50_000, burnin=5_000, seed=13)
sec13_5_wells_bayes, mcse13 = mc(b13, {"dist100": "dist100", "arsenic": "arsenic", "Intercept": "_cons"})
b13.tidy()

# %%
PARITY_MCMC = {"sec13_5_wells_bayes": mcse13}
PARITY_NOTES = {"sec13_5_wells_bayes": "posterior means under beta ~ N(0, 100) on both sides; StatsPAI "
                "Metropolis with mode-based proposals, Stata adaptive Metropolis-Hastings"}
