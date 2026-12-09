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
# # Chapter 6 — Univariate models
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 6 (data
# at commit `349106c` of the BSTApp repository). Stata reference:
# [`stata/ch06.do`](stata/ch06.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `lm` | `sp.regress` | `regress` |
# | `MCMCpack::MCMCregress` | `sp.bayes_regress(model="normal")` | `bayes, gibbs: regress` |
# | `glm(family = binomial)` | `sp.logit` | `logit` |
# | `MCMCpack::MCMClogit`, hand-written MH | `sp.bayes_regress(model="logit")` | `bayes: logit` |
# | `glm(family = binomial(link = "probit"))` | `sp.probit` | `probit` |
# | `bayesm::rbprobitGibbs` | `sp.bayes_regress(model="probit")` | Albert–Chib Gibbs in Mata |
# | multinomial logit by `optim` | `sp.clogit` (long data) | `clogit` |
# | ordered probit MLE | `sp.oprobit` | `oprobit` |
# | `bayesm::rordprobitGibbs` | `sp.bayes_regress(model="oprobit")` | `bayes: oprobit` |
# | negative binomial MLE by `optim` | `sp.nbreg` | `nbreg` |
# | negative binomial by MH | `sp.bayes_regress(model="negbin")` | `bayes: nbreg` |
# | `AER::tobit` | `sp.tobit` | `tobit` |
# | `MCMCpack::MCMCtobit` | `sp.bayes_regress(model="tobit")` | `bayes: tobit` |
# | `quantreg::rq` | `sp.qreg` | `qreg` |
# | `MCMCpack::MCMCquantreg` | `sp.bayes_regress(model="quantile")` | — |
# | Bayesian bootstrap (`lm` with Dirichlet weights) | `sp.bayes_bootstrap` | `regress [aw = w]` per weight vector |
#
# **How the comparisons work.** Maximum-likelihood and OLS "anchors" are
# compared exactly (✅). Posterior means from MCMC are compared with
# Stata's `bayes:` on the same data and priors, within three Monte Carlo
# standard errors of the difference (🎲); the two samplers differ
# (StatsPAI's Gibbs or curvature-shaped Metropolis, Stata's Gibbs or
# adaptive Metropolis–Hastings), so only the posterior is shared, not the
# draws.
#
# **Priors.** MCMCpack's `B0` is a precision and its `c0`, `d0` are halved:
# the book's `c0 = d0 = 0.0005` in §6.1 is σ² ~ IG(0.00025, 0.00025), which
# is `sigma2_prior=(0.0005, 0.0005)` in StatsPAI and `igamma(0.00025,
# 0.00025)` in Stata. β ~ N(0, 1000 I) is `prior_var=1000` and `normal(0,
# 1000)`; bayesm's `A = I` in §6.3 is `prior_var=1` and `normal(0, 1)`.
#
# **Simulated data.** R's `set.seed` draws cannot be reproduced in Python,
# so §6.2, §6.5, §6.7 and §6.10 use data drawn once with NumPy
# ([`bhfit.py`](bhfit.py)); Stata reads the same numbers from CSV. The
# estimates therefore differ from the book's printed ones.
#
# Original code for this chapter: [`sec61.R`](original/chapters/sec61.R),
# [`sec62.R`](original/chapters/sec62.R), [`sec63.R`](original/chapters/sec63.R),
# [`sec65.R`](original/chapters/sec65.R),
# [`negative-binomial-model.R`](original/chapters/negative-binomial-model.R),
# [`sec66.R`](original/chapters/sec66.R), [`sec68.R`](original/chapters/sec68.R),
# [`sec69.R`](original/chapters/sec69.R), [`sec610.R`](original/chapters/sec610.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from bhfit import (Fit, bootstrap_weights, draws_mcse, mcmc_part, scalars, sim_bootstrap, sim_logit,
                   sim_mnl, sim_negbin)
from bst_data import read

warnings.filterwarnings("ignore")
SEED = 10101

# %% [markdown]
# ## 6.1 — The Gaussian linear model: market value of football players
#
# 335 players; log market value on performance, age, age², national team,
# goals, experience and experience². Prior β ~ N(0, 1000 I),
# σ² ~ IG(0.00025, 0.00025). The book runs 5000 draws after 5000 burn-in;
# here both sides keep 10,000 draws after 2000.
# Stata: `regress lvalue ...`; `bayes, gibbs prior({lvalue:}, normal(0, 1000)) prior({sigma2}, igamma(0.00025, 0.00025)) mcmcsize(10000) burnin(2000): regress lvalue ...`.

# %%
fb = read("1ValueFootballPlayers")
fb["lvalue"] = np.log(fb["Value"])
fb["lvc"] = np.log(fb["ValueCens"])
xs = ["Perf", "Age", "Age2", "NatTeam", "Goals", "Exp", "Exp2"]
f61 = "lvalue ~ " + " + ".join(xs)
ex6_1_ols = sp.regress(f61, data=fb)
ex6_1 = sp.bayes_regress(f61, data=fb, model="normal", prior_var=1000, sigma2_prior=(0.0005, 0.0005),
                         draws=10000, burnin=2000, seed=SEED)
print(ex6_1_ols.params, ex6_1.summary(), sep="\n\n")

# %% [markdown]
# ## 6.2 — The logit model (simulated, N = 10,000)
#
# P(y = 1) = logistic(0.5 + 0.8 x₂ − 1.2 x₃). The book starts its
# Metropolis–Hastings sampler at the maximum-likelihood estimate and uses
# β ~ N(0, 1000 I). Stata: `logit y x2 x3`; `bayes, prior({y:}, normal(0, 1000)): logit y x2 x3`.

# %%
lg = sim_logit()
ex6_2_mle = sp.logit("y ~ x2 + x3", data=lg)
ex6_2 = sp.bayes_regress("y ~ x2 + x3", data=lg, model="logit", prior_var=1000, draws=10000, burnin=2000,
                         seed=SEED)
print(ex6_2_mle.params, ex6_2.summary(), sep="\n\n")

# %% [markdown]
# ## 6.3 — The probit model: hospitalisation
#
# 12,975 individuals (`2HealthMed`); hospitalisation on subsidised health
# insurance, sex, age, age², socio-economic strata and self-assessed
# health. Prior β ~ N(0, I) (bayesm's `A = I` is a precision). The book's
# chain is 10,000 Gibbs draws (Albert–Chib data augmentation).
# Stata: `probit Hosp ...` for the anchor. For the posterior, Stata's
# `bayes: probit` (adaptive Metropolis–Hastings) reached an efficiency of
# only 0.0015 even with 50,000 draws, too little for a Monte Carlo
# comparison, so the Stata-side reference is the book's own Albert–Chib
# Gibbs sampler written in Mata ([`stata/bh_gibbs.do`](stata/bh_gibbs.do)),
# 10,000 draws after 2000, MCSE by batch means.

# %%
hm = read("2HealthMed")
x63 = ["SHI", "Female", "Age", "Age2", "Est2", "Est3", "Fair", "Good", "Excellent"]
f63 = "Hosp ~ " + " + ".join(x63)
ex6_3_mle = sp.probit(f63, data=hm)
ex6_3 = sp.bayes_regress(f63, data=hm, model="probit", prior_var=1, draws=10000, burnin=2000, seed=SEED)
print(ex6_3_mle.params, ex6_3.summary(), sep="\n\n")

# %% [markdown]
# ## 6.5 — Multinomial logit with alternative-specific attributes (simulated)
#
# Three alternatives with three alternative-specific attributes (common
# coefficients 0.5, 0.8, −3), an individual characteristic with
# alternative-specific coefficients (−2.5, −3.5, 0) and constants (1, 1,
# 0), N = 1000. In long form (one row per person and alternative) this is
# a conditional logit. Stata: `clogit chosen a1 a2 a3 asc1 asc2 x4a1 x4a2, group(id)`.
#
# The book samples the posterior under β ~ N(0, 1000 I) with its own
# Metropolis–Hastings code (`sec65.R`, an independence chain around the ML
# estimate). `sp.bayes_regress(model="mlogit")` takes case-specific
# regressors only, so the book's log posterior is handed to
# `sp.bayes_custom` (random-walk Metropolis, StatsPAI 1.48.0). Stata:
# `bayes, prior({chosen:}, normal(0, 1000)): clogit ...` (50,000 draws).

# %%
mnl = sim_mnl()
x65 = ["a1", "a2", "a3", "asc1", "asc2", "x4a1", "x4a2"]
ex6_5_mle = sp.clogit("chosen ~ " + " + ".join(x65), data=mnl, group="id")
print(ex6_5_mle.params)


def mnl_logpost(beta, d):
    """The book's log.L (conditional logit, three rows per person) plus the N(0, 1000 I) prior."""
    v = (d[x65].to_numpy() @ beta).reshape(-1, 3)
    chosen = d["chosen"].to_numpy().reshape(-1, 3)
    ll = (v * chosen).sum() - np.log(np.exp(v).sum(axis=1)).sum()
    return ll - beta @ beta / (2 * 1000)


b65 = sp.bayes_custom(mnl_logpost, init=np.zeros(len(x65)), data=mnl, param_names=x65,
                      draws=10000, burnin=2000, seed=SEED)
ex6_5, mcse6_5 = mcmc_part(b65, x65)
print(b65.summary())

# %% [markdown]
# ## 6.6 — The ordered probit model: preventive doctor visits
#
# `MedVisPrevOr` (1 = none … 6 = five or more visits in a year) on the
# §6.3 regressors plus education, no constant. β ~ N(0, 1000 I). The
# book's bayesm sampler puts a N(0, I) prior on the log distances between
# cut points (`dstarbar`, `Ad`); StatsPAI has the same parameterisation
# (`cut_prior_var=1`). Stata's `bayes: oprobit` puts its priors on the
# cut points themselves (flat here), so only the slope coefficients are
# compared. Stata: `oprobit MedVisPrevOr ...`; `bayes, prior({MedVisPrevOr:}, normal(0, 1000)) prior({cut1}...{cut5}, flat): oprobit ...`.

# %%
x66 = x63 + ["PriEd", "HighEd", "VocEd", "UnivEd"]
f66 = "MedVisPrevOr ~ " + " + ".join(x66)
o66 = sp.oprobit(f66, data=hm)
ex6_6_mle = Fit(o66.params[x66], o66.std_errors[x66], int(o66.nobs))
cuts = [t for t in o66.params.index if t.startswith("/cut")]
ex6_6_cuts = Fit(o66.params[cuts].rename(lambda t: t[1:]), o66.std_errors[cuts].rename(lambda t: t[1:]))
b66 = sp.bayes_regress(f66, data=hm, model="oprobit", prior_var=1000, cut_prior_var=1, draws=10000,
                       burnin=2000, seed=SEED)
ex6_6, mcse6_6 = mcmc_part(b66, x66)
print(o66.params, b66.summary(), sep="\n\n")

# %% [markdown]
# ## 6.7 — The negative binomial model (simulated, N = 2000)
#
# log μ = 1 + x₁ + x₂, size exp(1.2). Maximum likelihood (the book uses
# `optim`) and a Bayesian fit with β ~ N(0, 1000 I). The priors on the
# dispersion differ (StatsPAI: gamma on the size 1/α; Stata: normal on
# ln α), so the coefficients are compared and the dispersion is shown.
# Stata: `nbreg y x1 x2`; `bayes, prior({y:}, normal(0, 1000)): nbreg y x1 x2`.

# %%
nbd = sim_negbin()
ex6_7_mle = sp.nbreg("y ~ x1 + x2", data=nbd)
ex6_7_alpha = scalars(alpha_ml=ex6_7_mle.model_info["dispersion"])
b67 = sp.bayes_regress("y ~ x1 + x2", data=nbd, model="negbin", prior_var=1000, draws=10000, burnin=2000,
                       seed=SEED)
ex6_7, mcse6_7 = mcmc_part(b67, ["Intercept", "x1", "x2"])
print(ex6_7_mle.params, ex6_7_alpha, b67.summary(), sep="\n\n")

# %% [markdown]
# ## 6.8 — The tobit model: censored market values
#
# `ValueCens` is the market value censored below at €1 million, so
# log(ValueCens) is censored at 13.82. β ~ N(0, 1000 I), σ² ~ IG(0.0005,
# 0.0005). The book runs 50,000 draws after 10,000; here 10,000 after
# 2000 on both sides. Stata: `tobit lvc ..., ll(13.82)`;
# `bayes, prior({lvc:}, normal(0, 1000)) prior({sigma2}, igamma(0.0005, 0.0005)): tobit lvc ..., ll(13.82)`.

# %%
f68 = "lvc ~ " + " + ".join(xs)
ex6_8_mle = sp.tobit(fb, y="lvc", x=xs, ll=13.82)
ex6_8_sigma = scalars(sigma_e=ex6_8_mle.params["sigma"])  # "sigma" is skipped by tools/compare.py
ex6_8 = sp.bayes_regress(f68, data=fb, model="tobit", lower=13.82, prior_var=1000,
                         sigma2_prior=(0.001, 0.001), draws=10000, burnin=2000, seed=SEED)
print(ex6_8_mle.params, ex6_8.summary(), sep="\n\n")

# %% [markdown]
# ## 6.9 — Quantile regression at q = 0.5 and q = 0.9
#
# Frequentist anchors with `sp.qreg` (Stata: `qreg lvc ..., quantile(.5)`
# and `quantile(.9)`), then the book's Bayesian quantile regression
# (asymmetric Laplace likelihood, MCMCpack's `MCMCquantreg`), which Stata's
# `bayes:` prefix does not support: shown, not compared.

# %%
ex6_9_q50 = sp.qreg(fb, formula=f68, quantile=0.5)
ex6_9_q90 = sp.qreg(fb, formula=f68, quantile=0.9)
bq50 = sp.bayes_regress(f68, data=fb, model="quantile", quantile=0.5, prior_var=1000, draws=5000,
                        burnin=1000, seed=SEED)
bq90 = sp.bayes_regress(f68, data=fb, model="quantile", quantile=0.9, prior_var=1000, draws=5000,
                        burnin=1000, seed=SEED)
print(pd.DataFrame({"qreg 0.5": ex6_9_q50.params, "qreg 0.9": ex6_9_q90.params}),
      bq50.summary(), bq90.summary(), sep="\n\n")

# %% [markdown]
# ## 6.10 — Bayesian bootstrap of least squares (simulated, N = 1000)
#
# Rubin's Bayesian bootstrap: each draw is the weighted least-squares fit
# with Dirichlet(1, …, 1) weights on the observations. Two comparisons:
#
# * `ex6_10`: `sp.bayes_bootstrap` (its own 2000 weight vectors) against
#   Stata's weighted regressions on 2000 weight vectors drawn in NumPy, as
#   posterior means within Monte Carlo error (MCSE = sd / √2000 on each side).
# * `ex6_10_shared`: the same 2000 NumPy weight vectors on both sides, so
#   the means of the draws agree exactly. Stata: `regress y x1 x2 [aw = w_b]`
#   for b = 1, …, 2000 (solved in Mata).

# %%
bs = sim_bootstrap()
ex6_10 = sp.bayes_bootstrap("y ~ x1 + x2", data=bs, draws=2000, seed=SEED)
W = bootstrap_weights(len(bs), 2000)
X = np.column_stack([np.ones(len(bs)), bs[["x1", "x2"]].to_numpy()])
yb = bs["y"].to_numpy()
betas = np.array([np.linalg.solve(X.T @ (w[:, None] * X), X.T @ (w * yb)) for w in W])
m, mc = draws_mcse(pd.DataFrame(betas, columns=["_cons", "x1", "x2"]))
ex6_10_shared = Fit(m, pd.Series(mc), len(bs))
print(ex6_10.summary(), ex6_10_shared, sep="\n\n")

# %%
PARITY_MCMC = {"ex6_1": True, "ex6_2": True, "ex6_3": True, "ex6_5": mcse6_5, "ex6_6": mcse6_6, "ex6_7": mcse6_7,
               "ex6_8": True, "ex6_10": True}
PARITY_NOTES = {"ex6_6": "Stata bayes: oprobit mixes very slowly (efficiency 0.0015 in 50,000 draws) and its "
                         "cut-point prior differs (flat on the cut points; StatsPAI and bayesm: N(0, 1) on their "
                         "log distances); the ML fit matches. Not evidence about StatsPAI."}
