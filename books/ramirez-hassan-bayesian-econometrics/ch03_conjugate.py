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
# # Chapter 3 — Cornerstone models: conjugate families
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 3
# (§3.2.1 Dirichlet–multinomial, §3.3 linear regression with the conjugate
# normal–inverse-gamma prior). Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R (book) | StatsPAI / Python | Stata |
# |---|---|---|
# | `sirt::dirichlet.mle` | `sp.dirichlet_mle` | Mata `optimize()` |
# | Dirichlet–multinomial posterior and predictive by hand | `sp.dirichlet_multinomial` | Mata closed form |
# | conjugate regression by hand (`solve`, `rinvgamma`, `rmvt`) | `sp.bayes_regress(..., model="conjugate", prior_var=c0, sigma2_prior=(a0, d0))` | Mata closed form |
# | `log_marginal_likelihood(X, c0)` | `res.log_marginal_likelihood()` | Mata closed form |
#
# **Priors.** The book's conjugate prior is β | σ² ~ N(0, σ² c₀ I),
# σ² ~ IG(a₀/2, d₀/2) with a₀ = d₀ = 0.001 and c₀ = 1000;
# `sp.bayes_regress(model="conjugate")` takes exactly these: `prior_var`
# multiplies σ², and `sigma2_prior=(a0, d0)` is IG(a₀/2, d₀/2). The
# posterior is in closed form, so the posterior means, standard deviations
# and the log marginal likelihood are compared exactly (✅).
#
# **How the book's numbers compare.** The book's empirical-Bayes
# Dirichlet hyperparameters are where R's BFGS stops: the
# Dirichlet–multinomial marginal likelihood of y = (2, 2, 1) increases
# without bound as the prior concentrates on (0.4, 0.4, 0.2), so there is
# no maximum to compare. This port uses the hyperparameters fitted to the
# bookmakers' odds (the book's starting values, `alpha0_odds`) for the
# posterior and the predictive probability. The predictive interval of
# §3.3 is from 10,000 draws in the book; here the predictive mean and
# scale are compared in closed form.
#
# **Not covered:** the tangency portfolio of §3.2.1 (live Yahoo prices via
# `quantmod`), the contour plots.
#
# Original code for this chapter: [`sec42.R`](original/chapters/sec42.R),
# [`sec43.R`](original/chapters/sec43.R) ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp

from bhfit import scalars
from bst_data import read

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 3.2.1 — Dirichlet–multinomial: Liverpool vs Manchester City
#
# The implied probabilities (1/odds, normalised) of 24 bookmakers are fitted
# by a Dirichlet distribution by maximum likelihood (the book's
# `sirt::dirichlet.mle`). With that prior and the last five matches
# y = (2, 2, 1) the posterior is Dirichlet(α₀ + y); the predictive
# probability of y₀ = (2, 0, 3) is Dirichlet–multinomial. StatsPAI:
# `sp.dirichlet_mle` and `sp.dirichlet_multinomial`. Stata: the same
# likelihood maximised with Mata `optimize()`.
#
# `sp.dirichlet_mle` runs Minka's fixed point, which converges slowly when
# the Dirichlet is as concentrated as here (sum of α about 5,400): it needs
# about 89,000 iterations, so `maxiter` is raised from the default 1,000.

# %%
odds = read("DataOddsLIVvsMAN")
inv = 1 / odds[["home", "draw", "away"]].to_numpy()
probs = inv / inv.sum(1, keepdims=True)
fit = sp.dirichlet_mle(probs, names=["liv", "draw", "man"], maxiter=200_000)
print(fit.summary())
alpha0 = np.asarray(fit.alpha, dtype=float)
ex3_2 = scalars(a_liv=alpha0[0], a_draw=alpha0[1], a_man=alpha0[2], loglik=fit.loglik)
print(ex3_2)

# %%
y = np.array([2, 2, 1])
y0 = np.array([2, 0, 3])
dm = sp.dirichlet_multinomial(y, prior=alpha0, names=["liv", "draw", "man"])
print(dm.summary())
ex3_2_pred = scalars(post_mean_liv=dm.table["mean"]["liv"], post_mean_draw=dm.table["mean"]["draw"],
                     log_ml=dm.log_marginal_likelihood, pred_y0=dm.predictive(y0))
print(ex3_2_pred)

# %% [markdown]
# ## 3.3 — Demand for electricity: conjugate linear regression
#
# Households with positive electricity spending (`Utilities`); log monthly
# consumption on log price, socio-economic strata, altitude, rooms,
# household members, children and log income. Prior: β | σ² ~ N(0, 1000 σ² I),
# σ² ~ IG(0.0005, 0.0005). Stata: Mata closed form (see `stata/ch03.do`).

# %%
ut = read("Utilities")
ut = ut[ut["Electricity"] != 0].copy()
ut["ly"] = np.log(ut["Electricity"])
xs = ["LnPriceElect", "IndSocio1", "IndSocio2", "Altitude", "Nrooms", "HouseholdMem", "Children", "Lnincome"]
f_full = "ly ~ " + " + ".join(xs)
ex3_3 = sp.bayes_regress(f_full, data=ut, model="conjugate", prior_var=1000, sigma2_prior=(0.001, 0.001))
print(ex3_3.summary())

# %% [markdown]
# ### Log marginal likelihoods and Bayes factors
#
# The book computes the log marginal likelihood for prior scales c₀ =
# 1, 10³, 10⁶, 10¹⁰, 10¹², 10¹⁵, 10²⁰, with and without the price of
# electricity, and the Bayes factors in favour of including it (the
# Jeffreys–Lindley paradox: the evidence for the larger model fades as c₀
# grows).

# %%
c_values = [1, 1e3, 1e6, 1e10, 1e12, 1e15, 1e20]
f_noprice = "ly ~ " + " + ".join(xs[1:])
lml = {}
for j, c0 in enumerate(c_values):
    full = sp.bayes_regress(f_full, data=ut, model="conjugate", prior_var=c0, sigma2_prior=(0.001, 0.001))
    small = sp.bayes_regress(f_noprice, data=ut, model="conjugate", prior_var=c0, sigma2_prior=(0.001, 0.001))
    lml[f"lml_full{j + 1}"] = full.log_marginal_likelihood()
    lml[f"lml_noprice{j + 1}"] = small.log_marginal_likelihood()
    lml[f"log_bf{j + 1}"] = lml[f"lml_full{j + 1}"] - lml[f"lml_noprice{j + 1}"]
ex3_3_lml = scalars(**lml)
print(ex3_3_lml)

# %% [markdown]
# ### Posterior predictive for a new household
#
# A household in stratum 1 at price 0.15, altitude 0, two rooms, three
# members, one child, income 500. The predictive distribution of log kWh is
# Student t with a_n degrees of freedom, location x₀'b_n and scale
# d_n (1 + x₀'B_n x₀) / a_n (sec43.R). The book exponentiates 10,000 draws
# for the expected kWh; here location and scale are compared, and the
# draws are only summarised.

# %%
x0 = np.array([1, np.log(0.15), 1, 0, 0, 2, 3, 1, np.log(500)])  # constant first, as in the design matrix
X = np.column_stack([np.ones(len(ut)), ut[xs].to_numpy()])
yv = ut["ly"].to_numpy()
B_n = np.linalg.inv(np.eye(9) / 1000 + X.T @ X)
b_n = ex3_3.params.iloc[:9].to_numpy()
a_n = 0.001 + len(yv)
d_n = 0.001 + yv @ yv - b_n @ np.linalg.solve(B_n, b_n)
loc, scl = x0 @ b_n, d_n * (1 + x0 @ B_n @ x0) / a_n
ex3_3_pred = scalars(location=loc, scale=scl, dof=a_n)
print(ex3_3_pred)
kwh = np.exp(loc + np.sqrt(scl) * np.random.default_rng(10101).standard_t(a_n, size=10_000))
print("expected kWh, 10,000 draws: mean", kwh.mean().round(2), " 95% HDI",
      np.round(sp.mcmc.hpd_interval(kwh, 0.95) if hasattr(sp, "mcmc") and hasattr(sp.mcmc, "hpd_interval")
               else np.quantile(kwh, [0.025, 0.975]), 2))
