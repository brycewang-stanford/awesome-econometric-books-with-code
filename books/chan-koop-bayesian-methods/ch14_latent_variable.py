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
# # Chapter 14 — Latent variable models
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 14, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch14.do`](stata/ch14.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | probit by data augmentation (Albert–Chib), `gen_probitdat.m`, `clean_affdata.m` | `sp.bayes_regress(..., model="probit")` | `bayes: probit` |
# | probit ML | `sp.probit` | `probit` |
# | ordered probit (ML anchor for `ord_prob.m`) | `sp.oprobit` | `oprobit` |
# | two-limit tobit by data augmentation, `tobit_gibbs_000.m` | `sp.bayes_regress(..., model="tobit", lower=0, upper=52)` | `bayes: tobit ..., ll(0) ul(52)` |
# | two-limit tobit ML | `sp.tobit(..., ll=0, ul=52)` | `tobit ..., ll(0) ul(52)` |
# | stochastic frontier (ML anchor for `ch14q13.m`) | `sp.frontier(..., dist="exponential")` | `frontier ..., distribution(exponential)` |
# | two-part model of trade volumes (ML anchors for `twopart_trade.m`) | `sp.probit("d ~ 1")`, `sp.regress("lny ~ 1")` | `probit d`, `regress lny if d` |
#
# **Priors.** The book's probit and tobit samplers put β ~ N(0, 10² I);
# the tobit's σ² ~ IG(3, 40) (`invgamrnd(a, 1/b)` with a = 3,
# b = 1/40), i.e. `sigma2_prior=(6, 80)` and `igamma(3, 40)`. The
# posterior means are compared within Monte Carlo error (🎲): StatsPAI
# samples by data augmentation (Gibbs), Stata by adaptive
# Metropolis–Hastings.
#
# **How the numbers compare with the book's.** The affairs (Fair 1978),
# unemployment-duration and trade data are the book's. The simulated
# probit, ordered-probit and frontier data of `gen_probitdat.m`,
# `ord_prob.m` and `ch14q13dgp.m` are seeded from the clock in the book;
# the same designs are drawn once with NumPy (`table("probit_sim")`,
# `table("ordprob")`, `table("stochfront")`).
#
# **Not covered.** The Bayesian ordered probit of 14.5 (StatsPAI and
# Stata parameterise and put priors on the cut points differently; the ML
# fit is compared), the multinomial probit of 14.7 (`bayes:` does not
# support `cmmprobit`), the ordered treatment model of 14.13, the Bayesian
# stochastic frontier of 14.14 and the Bayesian two-part model of 14.15
# (no StatsPAI function), and the missing-data sampler of 14.19.
#
# Original code for this chapter: [`gen_probitdat.m`](original/ch14/gen_probitdat.m),
# [`clean_affdata.m`](original/ch14/clean_affdata.m), [`ord_prob.m`](original/ch14/ord_prob.m),
# [`tobit_gibbs_000.m`](original/ch14/tobit_gibbs_000.m), [`ch14q13dgp.m`](original/ch14/ch14q13dgp.m),
# [`twopart_trade.m`](original/ch14/twopart_trade.m)
# ([all of Chapter 14](original/ch14/); [sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from bem_data import table
from ckfit import Est

# %% [markdown]
# ## Exercise 14.2 — Probit by data augmentation (simulated data)
#
# 2,000 observations from a probit with an intercept and one regressor;
# prior β ~ N(0, 100 I). Stata: `bayes, prior({d:}, normal(0, 100)) : probit d x`.

# %%
ex14_2 = sp.bayes_regress("d ~ x", data=table("probit_sim"), model="probit", prior_mean=0,
                          prior_var=100 * np.eye(2), draws=20000, burnin=2000, seed=142)
print(ex14_2.summary())

# %% [markdown]
# ## Exercise 14.3 — Extramarital affairs (Fair 1978)
#
# Whether the respondent had an affair, on sex, years married, children,
# religiosity, education and self-rated happiness of the marriage. The ML
# probit first (Stata `probit affair male ys_married kids religious ed happy`),
# then the posterior under the book's N(0, 100 I) prior.

# %%
aff = table("affairs")
f = "affair ~ male + ys_married + kids + religious + ed + happy"
ex14_3_mle = sp.probit(f, data=aff)
ex14_3 = sp.bayes_regress(f, data=aff, model="probit", prior_mean=0, prior_var=100 * np.eye(7),
                          draws=20000, burnin=2000, seed=143)
print(ex14_3_mle.params, ex14_3.summary(), sep="\n\n")

# %% [markdown]
# ## Exercise 14.5 — Ordered probit (simulated data, ML)
#
# Three ordered outcomes, one regressor, 500 observations. Stata:
# `oprobit y x`.

# %%
op = sp.oprobit("y ~ x", data=table("ordprob"))
ex14_5_mle = Est({"y:x": op.params["x"], "/cut1": op.params["/cut1"], "/cut2": op.params["/cut2"]},
                 {"y:x": op.std_errors["x"], "/cut1": op.std_errors["/cut1"], "/cut2": op.std_errors["/cut2"]},
                 nobs=500)
print(ex14_5_mle)

# %% [markdown]
# ## Exercise 14.9 — A two-limit tobit for weeks worked
#
# Weeks worked in the year (censored at 0 and 52) on four regressors.
# ML: Stata `tobit weeks x1-x4, ll(0) ul(52)`; then the posterior under
# β ~ N(0, 100 I), σ² ~ IG(3, 40).

# %%
tob = table("tobit")
ex14_9_mle = sp.tobit(tob, y="weeks", x=["x1", "x2", "x3", "x4"], ll=0, ul=52)
ex14_9 = sp.bayes_regress("weeks ~ x1 + x2 + x3 + x4", data=tob, model="tobit", lower=0, upper=52,
                          prior="vague", prior_mean=0, prior_var=100 * np.eye(5), sigma2_prior=(6, 80),
                          draws=20000, burnin=2000, seed=149)
print(ex14_9_mle.params, ex14_9.summary(), sep="\n\n")

# %% [markdown]
# ## Exercise 14.14 — A stochastic production frontier (simulated, ML)
#
# 100 firms observed for 5 periods; log output on two log inputs with a
# one-sided exponential inefficiency term. The Bayesian frontier has no
# StatsPAI function; the ML fit is compared. Stata reports
# log variances (`lnsig2v`, `lnsig2u`); StatsPAI log standard deviations,
# which are converted.

# %%
fr = sp.frontier(table("stochfront"), y="y", x=["x1", "x2"], dist="exponential")
p, se = fr.params, fr.std_errors
ex14_14_mle = Est({"y:x1": p["x1"], "y:x2": p["x2"], "y:_cons": p["Intercept"],
                   "lnsig2v:_cons": 2 * p["ln_sigma_v"], "lnsig2u:_cons": 2 * p["ln_sigma_u"]},
                  {"y:x1": se["x1"], "y:x2": se["x2"], "y:_cons": se["Intercept"],
                   "lnsig2v:_cons": 2 * se["ln_sigma_v"], "lnsig2u:_cons": 2 * se["ln_sigma_u"]}, nobs=500)
print(ex14_14_mle)

# %% [markdown]
# ## Exercise 14.15 — A two-part model of trade volumes (ML parts)
#
# Whether two countries trade (probit on a constant) and, when they do,
# the log volume (regression on a constant). Stata: `probit d`,
# `regress lny if d == 1`.

# %%
trade = table("trade")
ex14_15_probit = sp.probit("d ~ 1", data=trade)
ex14_15_ols = sp.regress("lny ~ 1", data=trade[trade["d"] == 1])
print(ex14_15_probit.params, ex14_15_ols.params)

PARITY_MCMC = {"ex14_2": True, "ex14_3": True, "ex14_9": True}
