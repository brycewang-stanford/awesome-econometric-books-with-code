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
# # Chapter 10 — Bayesian model averaging
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 10.
# Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | enumeration of the 2¹⁰ models under a g-prior (by hand) | `sp.bma(method="gprior", g=1000, search="enumerate")` | `bmaregress ..., gprior(fixed 1000) mprior(uniform)` |
# | `BMA::bicreg`, `BMA::MC3.REG` | `sp.bma(method="bic", occam_ratio=50)`; `search="mc3"` | — |
# | `BMA::bic.glm` (logit, gamma, Poisson) | `sp.bma(family=..., method="bic")` | — |
# | conjugate log marginal likelihood, Bayes factor | `sp.bayes_regress(model="conjugate").log_marginal_likelihood()` | Mata closed form |
#
# **How the book's numbers compare.** The data are simulated: §10.2 and
# §10.4 with NumPy (same designs as the book, see [`bhfit.py`](bhfit.py)),
# §10.3 with the book's fixed `DataSim` templates (`52SimLogitBMA`,
# `53SimGammaBMA`, `54SimPoissonBMA`). The book's enumeration uses
# g_book = 1/N in the inverse form, i.e. Zellner's g = N = 1000 on the
# standardised regressors; the posterior model probabilities are invariant
# to that scaling, so `g=1000` reproduces it. The Gelfand–Dey estimate of
# §10.4 is a Monte Carlo approximation of the analytic marginal likelihood
# compared here.
#
# Original code for this chapter: [`sec102.R`](original/chapters/sec102.R),
# [`sec103.R`](original/chapters/sec103.R), [`sec10_4.R`](original/chapters/sec10_4.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats

from bhfit import Fit, scalars, sim_bma, sim_gelfand_dey
from bst_data import read

warnings.filterwarnings("ignore")
SEED = 10101

# %% [markdown]
# ## 10.2 — Normal linear model: enumeration under a g-prior
#
# N = 1000, ten candidate regressors of which three matter. All 1024 models,
# uniform model prior, g = N. Posterior means and standard deviations of
# the coefficients averaged over models (`ex10_2_enum`), and the posterior
# inclusion probabilities (`ex10_2_pip`).

# %%
bm = sim_bma()
xb = [f"x{j}" for j in range(1, 11)]
fb = "y ~ " + " + ".join(xb)
enum = sp.bma(fb, data=bm, method="gprior", g=1000, search="enumerate")
ex10_2_enum = Fit(enum.params.rename({"Intercept": "_cons"}), enum.std_errors.rename({"Intercept": "_cons"}),
                  len(bm))
ex10_2_pip = scalars(**{f"pip_{k}": enum.pip[k] for k in xb})
print(enum.summary())

# %% [markdown]
# The book's other two runs: `BMA::bicreg` with Occam's window (odds ratio
# 50) and MC³ sampling. Shown, not compared (Stata's `bmaregress` has no
# BIC approximation, and it enumerates this model space instead of
# sampling it).

# %%
bic = sp.bma(fb, data=bm, method="bic", occam_ratio=50)
mc3 = sp.bma(fb, data=bm, method="gprior", g=1000, search="mc3", draws=5000, burnin=500, seed=SEED)
print(pd.DataFrame({"BIC (Occam 50)": bic.pip, "MC3": mc3.pip, "enumeration": enum.pip}).round(3))

# %% [markdown]
# ## 10.3 — Generalised linear models: `bic.glm`
#
# Logit, gamma (inverse link) and Poisson outcomes with 27 candidate
# regressors, three of them relevant, Occam's window 50. Shown only.

# %%
x27 = " + ".join(f"x{j}" for j in range(1, 28))
for name, fam in [("52SimLogitBMA", "binomial"), ("53SimGammaBMA", "gamma"), ("54SimPoissonBMA", "poisson")]:
    d = read(name).rename(columns={"Y": "y"})
    r = sp.bma("y ~ " + x27, data=d, family=fam, method="bic", occam_ratio=50)
    top = r.pip.drop("Intercept", errors="ignore").sort_values(ascending=False).head(5)
    print(name, fam, "— five largest PIPs:", top.round(3).to_dict())

# %% [markdown]
# ## 10.4 — Marginal likelihood and Bayes factors in closed form
#
# N = 500, y = 0.7 + 0.3 x₁ + 0.7 x₂ − 0.2 x₃ + 0.2 x₄ + e. Conjugate prior
# β | σ² ~ N(0, 0.5 σ² I), σ² ~ IG(2, 2) (the book's c₀ = 0.5, a₀ = d₀ = 4).
# Model 2 has all regressors, model 1 drops x₄. The book compares the
# analytic log marginal likelihoods with Gelfand–Dey and Chib estimates
# from simulation; here the analytic values, the Bayes factor and the
# Savage–Dickey density ratio for β₄ = 0 (posterior over prior Student-t
# densities at zero) are compared.

# %%
gd = sim_gelfand_dey()
m2 = sp.bayes_regress("y ~ x1 + x2 + x3 + x4", data=gd, model="conjugate", prior_var=0.5, sigma2_prior=(4, 4))
m1 = sp.bayes_regress("y ~ x1 + x2 + x3", data=gd, model="conjugate", prior_var=0.5, sigma2_prior=(4, 4))
X = np.column_stack([np.ones(len(gd)), gd[["x1", "x2", "x3", "x4"]].to_numpy()])
yv = gd["y"].to_numpy()
Bn = np.linalg.inv(np.eye(5) / 0.5 + X.T @ X)
bn = Bn @ X.T @ yv
an = 4 + len(yv)
dn = 4 + yv @ yv - bn @ np.linalg.solve(Bn, bn)
post0 = stats.t.pdf(0, an, loc=bn[4], scale=np.sqrt(dn * Bn[4, 4] / an))
prior0 = stats.t.pdf(0, 4, loc=0, scale=np.sqrt(4 * 0.5 / 4))
ex10_4 = scalars(lml_m2=m2.log_marginal_likelihood(), lml_m1=m1.log_marginal_likelihood(),
                 two_log_bf21=2 * (m2.log_marginal_likelihood() - m1.log_marginal_likelihood()),
                 sd_ratio_10=post0 / prior0)
print(ex10_4)

# %%
PARITY_NOTES = {"ex10_2_enum": "means, PIPs and slope SDs agree to 1e-11; only the intercept's posterior SD "
                               "differs (3.6e-4 relative), a degrees-of-freedom convention"}
