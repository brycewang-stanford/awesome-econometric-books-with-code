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
# # Chapter 12 — Bayesian methods for counts: a Metropolis–Hastings sampler
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 12, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch12.do`](stata/ch12.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: 100
# draws from a Poisson regression with mean `exp(−0.5 x)`, `x ~ N(0, 1)`.
#
# | Stata | StatsPAI |
# |---|---|
# | `poisson y x` | `sp.poisson("y ~ x", data=d)` |
# | Mata random-walk Metropolis–Hastings loop | the same loop in NumPy |
# | `summarize`, `centile b, centile(2.5 97.5)` | `sp.sumstats`, `sp.mcmc_summary(draws)` |
# | `corrgram b, lags(20)` | `sp.corrgram(b, lags=20)` |
# | `regress b`; `newey b, lag(40)` | `sp.regress("b ~ 1")`; `sp.regress(..., robust="newey", hac_lags=40)` |
# | `bayes, prior({y:x _cons}, normal(0, 100)): poisson y x` | `sp.bayes_regress("y ~ x", data=d, model="poisson", prior_var=100)` |
#
# How the numbers compare: the data and the random numbers of the sampler
# (the normal steps of the random walk and the uniforms of the accept
# decision) are drawn here with NumPy and written to the data cache; the
# Stata run reads them and runs the authors' Mata loop on them, so the two
# chains are the same draw for draw and every posterior summary can be
# compared exactly. The book's own numbers come from Stata's random-number
# generator and differ by Monte Carlo error. The reference run stores the
# draws in double precision (the authors use float). StatsPAI's own
# Bayesian Poisson sampler is compared with Stata's `bayes: poisson` under
# the same prior, within Monte Carlo error (🎲).
#
# Not covered: the graphs (trace plots and posterior density).
#
# Original code for this chapter: [`racd12.do`](original/racd12.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from racdfit import acf, simfile, summ, vec

rng = np.random.default_rng(10101)
n = 100
x = rng.normal(size=n)
y = rng.poisson(np.exp(-0.5 * x))
d = pd.DataFrame({"x": x, "y": y})
d.to_csv(simfile("sim_ch12"), index=False)

S0, S1, SDSCALE = 10_000, 10_000, 0.25
steps = rng.normal(size=(S0 + S1, 2))
unif = rng.uniform(size=S0 + S1)
pd.DataFrame({"e1": steps[:, 0], "e2": steps[:, 1], "u": unif}).to_csv(simfile("sim_ch12_mh"), index=False)

# %% [markdown]
# ## 12.4 Poisson maximum likelihood
#
# ```stata
# poisson y x
# ```

# %%
sec12_4_poisson = sp.poisson("y ~ x", data=d)
print(sec12_4_poisson.summary())

# %% [markdown]
# ## 12.4 Random-walk Metropolis–Hastings (Table 12.1)
#
# With a flat prior the posterior is proportional to the Poisson likelihood.
# Each step proposes `b + 0.25 z`, `z ~ N(0, I)`, and accepts it when
# `ln u < ln L(candidate) − ln L(current)`; 10,000 burn-in draws are
# discarded and 10,000 kept. The loop is the authors' Mata code line for
# line (StatsPAI's sampler is below).
#
# ```stata
# mata: bcandidate = bdraw + $sdscale*rnormal(k,1,0,1) ...
# summarize beta1 beta2
# centile beta1 beta2, centile(2.5 97.5)
# ```

# %%
X = np.column_stack([np.ones(n), x])
bdraw = np.zeros(2)
lpostdraw = -1e10
draws = np.zeros((S1, 2))
accepted = np.zeros(S1)
for irep in range(S0 + S1):
    bcand = bdraw + SDSCALE * steps[irep]
    xb = X @ bcand
    lpostcand = np.sum(-np.exp(xb) + y * xb)
    acc = 0.0
    if np.log(unif[irep]) < lpostcand - lpostdraw:
        lpostdraw, bdraw, acc = lpostcand, bcand, 1.0
    if irep >= S0:
        draws[irep - S0], accepted[irep - S0] = bdraw, acc

post = pd.DataFrame({"beta1": draws[:, 0], "beta2": draws[:, 1]})
sec12_4_post = summ(post, ["beta1", "beta2"])
ms = sp.mcmc_summary(post, quantiles=(0.025, 0.975))
print(ms.round(4))

# %% [markdown]
# Stata's `centile` interpolates between order statistics at `(n + 1) q`;
# `sp.mcmc_summary` reports R's default quantile (`1 + (n − 1) q`). The
# Stata definition is NumPy's `weibull` method.

# %%
sec12_4_centiles = vec({f"{v}_{q}": np.percentile(post[v], float(q), method="weibull")
                        for v in ("beta1", "beta2") for q in ("2.5", "97.5")})
print(sec12_4_centiles.params.round(4))

# %% [markdown]
# ## 12.4 Autocorrelation of the chain and the acceptance rate
#
# ```stata
# corrgram b, lags(20)
# summarize accept
# regress b
# newey b, lag(40)
# ```
# The OLS standard error of the mean treats the draws as independent; the
# Newey–West one allows for the autocorrelation of the chain.

# %%
sec12_4_acf = acf(post.beta2, 20)
sec12_4_accept = float(accepted.mean())
chain = pd.DataFrame({"b": post.beta2, "s": np.arange(1, S1 + 1)})
sec12_4_mean_ols = sp.regress("b ~ 1", data=chain)
sec12_4_mean_newey = sp.regress("b ~ 1", data=chain, robust="newey", hac_lags=40)
print("acceptance rate:", round(sec12_4_accept, 4))
print(pd.Series(sec12_4_acf.params).round(3).head(5))

# %% [markdown]
# ### StatsPAI's Poisson sampler against Stata's `bayes`
#
# `sp.bayes_regress(model="poisson")` uses proposals shaped by the curvature
# at the posterior mode instead of the fixed random walk, so its draws are
# nearly independent. It is compared with Stata's `bayes: poisson` under the
# same explicit prior, N(0, 100) on both coefficients; the two samplers draw
# different random numbers, so the posterior means are compared within three
# Monte Carlo standard errors (🎲), never as identical.
#
# ```stata
# bayes, prior({y:x _cons}, normal(0, 100)) mcmcsize(20000) burnin(5000) rseed(10101): poisson y x
# ```

# %%
sec12_4_bayes = sp.bayes_regress("y ~ x", data=d, model="poisson", prior_mean=0.0, prior_var=100.0,
                                 draws=20_000, burnin=5_000, seed=10101)
print(sp.mcmc_summary(sec12_4_bayes).round(4))
PARITY_MCMC = {"sec12_4_bayes": True}
