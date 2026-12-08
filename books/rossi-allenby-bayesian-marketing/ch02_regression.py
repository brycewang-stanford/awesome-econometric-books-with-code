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
# # Chapter 2 — Bayesian regression with the conjugate prior (`runireg`)
#
# Rossi, Allenby & McCulloch, *Bayesian Statistics and Marketing*, the
# conjugate normal regression of bayesm's `runireg` (Chapter 2 of the 1st
# edition; the data and code are bayesm 3.1-7, the release for the 2nd
# edition, 2024), re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch02.do`](stata/ch02.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | bayesm (R) | StatsPAI | Stata |
# |---|---|---|
# | `cor(cheese$VOLUME, ...)` | `DataFrame.corr()` | `correlate` |
# | `runireg(Data=list(y, X))`, default prior | `sp.bayes_regress(..., model="conjugate", prior_mean=0, prior_var=100, sigma2_prior=(3, 3 * var(y)))` | the closed-form posterior in Mata |
# | — | the same posterior | `bayesmh` with the same conjugate prior (MCMC) |
#
# **The prior.** bayesm's defaults are β | σ² ~ N(0, σ² A⁻¹) with A = 0.01 I
# (prior variance 100 σ²) and σ² ~ ν s²/χ²_ν with ν = 3 and s² = var(y) (n − 1
# divisor), which is IG(ν/2, ν s²/2). `sp.bayes_regress(model="conjugate")`
# takes the same prior: `prior_var` multiplies σ², and `sigma2_prior=(a, d)`
# is IG(a/2, d/2). Its result is exact (draws from the closed-form
# posterior): the posterior means and standard deviations of β are those of
# the multivariate t, and the log marginal likelihood is the closed form.
# The Stata side computes the same formulas in Mata, and checks them once
# more by MCMC with `bayesmh` under the same prior (🎲, compared within Monte
# Carlo error).
#
# **How the book's numbers compare.** `runireg` draws from the same
# posterior; its printed summaries are Monte Carlo approximations of the
# exact means here. The simulated example of `runireg.Rd` is redrawn with
# NumPy (R's `set.seed(66)` cannot be reproduced), so its numbers differ from
# bayesm's by sampling noise; Stata reads the same draws.
#
# Original code for this chapter:
# [`bayesm_Overview_Vignette.Rmd`](original/vignettes/bayesm_Overview_Vignette.Rmd#L316-L400),
# [`runireg.Rd`](original/man/runireg.Rd#L61-L81)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bsm_data import read
from bsmfit import mc, simfile, vec

cheese = read("cheese")
d = pd.DataFrame({"lvol": np.log(cheese["VOLUME"].astype(float)),
                  "price": cheese["PRICE"].astype(float), "disp": cheese["DISP"].astype(float),
                  "VOLUME": cheese["VOLUME"].astype(float)})
ssq = d["lvol"].var()          # bayesm's ssq = var(y), n - 1 divisor

# %% [markdown]
# ## Example 2.1 — correlations in the cheese data
#
# Stata: `correlate VOLUME PRICE DISP`

# %%
c = d[["VOLUME", "price", "disp"]].corr()
ex2_1_cor = vec({"vol_price": c.loc["VOLUME", "price"], "vol_disp": c.loc["VOLUME", "disp"],
                 "price_disp": c.loc["price", "disp"]})
print(ex2_1_cor.params.round(4))

# %% [markdown]
# ## Example 2.2 — the conjugate posterior for log(volume) on price and display
#
# The vignette's regression, `model.matrix(~ price + disp)`, with bayesm's
# default prior. Stata: the closed form in Mata (b̄ = (X'X + A)⁻¹ X'y,
# s₁ = ν s² + y'y − b̄'(X'X + A) b̄, sd(βⱼ) = √(s₁/(ν + n − 2) [(X'X + A)⁻¹]ⱼⱼ)).

# %%
fit = sp.bayes_regress("lvol ~ price + disp", data=d, model="conjugate", prior_mean=0.0,
                       prior_var=100.0, sigma2_prior=(3.0, 3.0 * ssq), seed=66)
print(fit.summary())
ex2_2 = vec(fit.params[["Intercept", "price", "disp"]], fit.std_errors, nobs=fit.n_obs)
ex2_2_sig2 = vec({"mean": fit.params["sigma2"]}, {"mean": fit.std_errors["sigma2"]})
ex2_2_lml = fit.log_marginal_likelihood()
print("log marginal likelihood", ex2_2_lml)

# %% [markdown]
# ### The same posterior by MCMC in Stata
#
# ```stata
# bayesmh lvol price disp, likelihood(normal({sigma2}))      ///
#     prior({lvol:}, normal(0, 100*{sigma2}))                 ///
#     prior({sigma2}, igamma(1.5, 1.5*ssq)) mcmcsize(20000)
# ```
#
# Stata's posterior means are Monte Carlo estimates of the exact means that
# StatsPAI reports (StatsPAI's MCSE is 0), compared within three Monte Carlo
# standard errors (🎲).

# %%
ex2_2_mcmc, _mcse = mc(fit, {"price": "price", "disp": "disp", "Intercept": "_cons",
                               "sigma2": "sigma2"})
PARITY_MCMC = {"ex2_2_mcmc": _mcse}

# %% [markdown]
# ## Example 2.3 — `runireg` on simulated data
#
# `runireg.Rd`: n = 200, X = (1, U(0, 1)), β = (1, 2), σ² = 0.25, the
# default prior. Data drawn with NumPy (seed 66) and shared with Stata.

# %%
rng = np.random.default_rng(66)
n = 200
x = rng.uniform(size=n)
y = 1 + 2 * x + rng.normal(scale=np.sqrt(0.25), size=n)
sim = pd.DataFrame({"y": y, "x": x})
sim.to_csv(simfile("sim_ch02"), index=False, float_format="%.17g")
fit_sim = sp.bayes_regress("y ~ x", data=sim, model="conjugate", prior_mean=0.0, prior_var=100.0,
                           sigma2_prior=(3.0, 3.0 * sim["y"].var()), seed=66)
print(fit_sim.summary())
ex2_3_sim = vec(fit_sim.params[["Intercept", "x"]], fit_sim.std_errors, nobs=fit_sim.n_obs)
ex2_3_sim_sig2 = vec({"mean": fit_sim.params["sigma2"]}, {"mean": fit_sim.std_errors["sigma2"]})
