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
# # Chapter 12 — Posterior simulation via Markov chain Monte Carlo
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 12, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | OLS on the house price data, `ch13q2_000.m` | `sp.regress` | `regress` |
# | Gibbs sampler, independent Normal–Gamma prior (homoskedastic version of `ch13q2_000.m`) | `sp.bayes_regress(..., model="normal")` | `bayes, gibbs: regress` |
# | regression with AR(1) / MA(1) errors (ML anchors for `ch13q4_000.m`, `linreg_ma1.m`) | `sp.arima(y, order=..., exog=X)` | `arima PCT OBP SLG ERA, ar(1)` / `ma(1)` |
# | Cobb–Douglas production function, `manufact_gibbs.m` (OLS anchor) | `sp.regress` | `regress` |
# | Gibbs sampler for a two-equation SUR, `gibbs_sur_000.m` | `sp.bayes_sur` | `bayesmh ..., likelihood(mvnormal())` |
#
# **How MCMC results are compared.** The two sides run different samplers
# with different random numbers, so their posterior means agree only up to
# Monte Carlo error. A posterior mean counts as matching (🎲) when the
# difference is within three Monte Carlo standard errors of the difference
# (StatsPAI's MCSE from `tidy()`, Stata's from `bayesstats summary`).
#
# **Priors.** Koop's Normal–Gamma prior puts h = 1/σ² ~ Gamma(s0⁻², ν0),
# i.e. σ² ~ IG(ν0/2, ν0 s0²/2); in StatsPAI that is
# `sigma2_prior=(ν0, ν0 s0²)` and in Stata `igamma(ν0/2, ν0 s0²/2)`.
#
# **How the numbers compare with the book's.** The house price, Yankees and
# production data are the book's. The SUR data are simulated in
# `gibbs_sur_000.m` from a clock seed; the same design (2,500 observations)
# is drawn once with NumPy (`table("sur")`). The book's MCMC output differs
# from both StatsPAI's and Stata's by Monte Carlo error.
#
# **Not covered.** Exercise 12.3 (a Gibbs sampler for a bivariate normal)
# and 12.4 (slice samplers) are sampler demonstrations with no estimator;
# 12.6 needs `lightbulbdata.mat`, which the book's code archive does not
# include; 12.7 (Poisson change point), the heteroskedastic MH-within-Gibbs
# of 12.13, the Student-t regression with unknown ν of 12.14
# (`model="t"` fixes ν), the Bayesian AR(p)- and MA(1)-error regressions of
# 12.15–12.16, the inequality-constrained Gibbs of 12.17 and the
# convergence diagnostics of 12.19 have no StatsPAI function (the
# maximum-likelihood or OLS fits of the same models are compared instead).
#
# Original code for this chapter: [`ch13q2_000.m`](original/ch12/ch13q2_000.m),
# [`ch13q4_000.m`](original/ch12/ch13q4_000.m), [`linreg_ma1.m`](original/ch12/linreg_ma1.m),
# [`manufact_gibbs.m`](original/ch12/manufact_gibbs.m), [`gibbs_sur_000.m`](original/ch12/gibbs_sur_000.m)
# ([all of Chapter 12](original/ch12/); [sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from bem_data import table
from ckfit import MC, Est

# %% [markdown]
# ## Exercise 12.13 — House prices: OLS and the Gibbs sampler
#
# Price on lot size, bedrooms, bathrooms and storeys (546 houses).
# Stata: `regress price lot_siz bed bath stor`.

# %%
h = table("hprice")
ex12_13_ols = sp.regress("price ~ lot_siz + bed + bath + stor", data=h)
print(ex12_13_ols.summary())

# %% [markdown]
# The independent Normal–Gamma prior of `ch13q2_000.m`: β ~ N(b0, V0) with
# b0 = (0, 10, 5000, 10000, 10000), V0 = diag(10000², 5², 2500², 5000²,
# 10000²), and ν0 = 5, s0² = 1/(4·10⁻⁸). The book's exercise makes the
# error variance depend on the regressors; this is its homoskedastic
# version, which the Gibbs sampler of `sp.bayes_regress` covers.
# Stata: `bayes, gibbs prior(...) : regress ...`, 20,000 draws.

# %%
b0 = [0, 10, 5000, 10000, 10000]
V0 = np.diag([10000.0**2, 25, 2500.0**2, 5000.0**2, 10000.0**2])
nu0, s02 = 5, 1 / 4.0e-8
ex12_13_hom = sp.bayes_regress("price ~ lot_siz + bed + bath + stor", data=h, model="normal", prior="vague",
                               prior_mean=b0, prior_var=V0, sigma2_prior=(nu0, nu0 * s02),
                               draws=20000, burnin=2000, seed=1213)
print(ex12_13_hom.summary())

# %% [markdown]
# ## Exercises 12.15–12.16 — Regression with AR(1) and MA(1) errors (ML)
#
# Yankees winning percentage on on-base percentage, slugging percentage
# and ERA, 1903–1999. The book's Bayesian samplers have no StatsPAI
# counterpart; the maximum-likelihood fits of the same models are compared
# (OPG standard errors, Stata's default). Stata reports σ; σ² and its
# standard error are derived from it.

# %%
y = table("yankees")
X = y[["OBP", "SLG", "ERA"]]


def arma_est(res, key, name):
    p, se = res.params, res.std_errors
    keep = {"OBP": "OBP", "SLG": "SLG", "ERA": "ERA", key: name, "sigma2": "sigma2", "const": "_cons"}
    return Est({v: p[k] for k, v in keep.items()}, {v: se[k] for k, v in keep.items()}, nobs=len(y))


ex12_15_mle = arma_est(sp.arima(y["PCT"], order=(1, 0, 0), exog=X), "ar.L1", "ar1")
ex12_16_mle = arma_est(sp.arima(y["PCT"], order=(0, 0, 1), exog=X), "ma.L1", "ma1")
print(ex12_15_mle, ex12_16_mle, sep="\n\n")

# %% [markdown]
# ## Exercise 12.17 — A Cobb–Douglas production function (OLS)
#
# log output per firm on log labour and log capital (the cleaned data of
# `clean_prodfun.m`). The book's Gibbs sampler under inequality constraints
# has no StatsPAI counterpart. Stata: `regress ly ll lk`.

# %%
ex12_17_ols = sp.regress("ly ~ ll + lk", data=table("prodfun"))
print(ex12_17_ols.params)

# %% [markdown]
# ## Exercise 12.18 — A two-equation SUR by Gibbs sampling
#
# y1 = β11 + β12 x1 + ε1, y2 = β21 + β22 x2 + ε2 with corr(ε1, ε2) = −0.45.
# Priors: β ~ N(0, 1000 I) and Σ ~ IW(3, 0.02 I) (StatsPAI's default; the
# book uses a flat prior, which neither side offers in this form; with
# 2,500 observations the difference is negligible). Stata:
# `bayesmh (y1 x1) (y2 x2), likelihood(mvnormal({Sigma,m}))` with the same
# priors and Gibbs updates.

# %%
sur = sp.bayes_sur(["y1 ~ x1", "y2 ~ x2"], data=table("sur"), prior_mean=0, prior_var=1000,
                   sigma_prior=(3, 0.02), draws=20000, burnin=2000, seed=1218)
ex12_18 = MC(sur, {"y1:x1": "x1", "y1:Intercept": "_cons", "y2:x2": "y2:x2", "y2:Intercept": "y2:_cons",
                   "var(y1)": "Sigma_1_1", "cov(y1,y2)": "Sigma_2_1", "var(y2)": "Sigma_2_2"})
print(ex12_18)

PARITY_MCMC = {"ex12_13_hom": True, "ex12_18": True}
