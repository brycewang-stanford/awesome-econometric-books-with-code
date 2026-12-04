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
# # Appendix A — Measuring Uncertainty
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# The appendix computes everything by hand — sample means, a bootstrap, and
# Bayesian and empirical-Bayes posteriors on a grid. Each is written in
# NumPy here and in Mata in the do-file, on the same draws.
#
# | R | Python | Stata |
# |---|---|---|
# | `mean`, `sd`, `qnorm`, `pnorm` | NumPy, `statistics.NormalDist` | `summarize`, `invnormal`, `normal` |
# | grid posterior `exp(h + log(g))/sum(exp(h + log(g)))` | NumPy | Mata |
# | `lchoose(N, K)` | `math.lgamma` | `lnfactorial` |
#
# The figures of the sampling distributions for samples of 10 to 10,000
# (`sample_means`) are drawn only.
#
# Original code for this chapter:
# [`LMMwR.R`, lines 2725–2918](original/LMMwR.R#L2725-L2918)
# ([sources and licence](original/README.md)).

# %%
from math import lgamma
from statistics import NormalDist

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adm_data import read, sim
from admfit import bs_index, scalars

rng = np.random.default_rng(121212)
mu, sigma, N = -3, 5, 10

# %% [markdown]
# ## A.2 Classical statistics
#
# R: ten draws from `N(-3, 5^2)`, their mean and standard deviation; 500
# more samples of ten (used for empirical Bayes below); the mean of
# 100,000 draws.

# %%
x = sim("ch12_x", pd.DataFrame({"x": rng.normal(mu, sigma, N)})).x.to_numpy()
sample_est = rng.normal(mu, sigma, size=(500, N))
sim("ch12_est", pd.DataFrame(sample_est, columns=[f"s{j}" for j in range(1, N + 1)]))
sec12_2_sample = scalars(mean=x.mean(), sd=x.std(ddof=1))
big = sim("ch12_big", pd.DataFrame({"x": rng.normal(mu, sigma, 100000)})).x.to_numpy()
sec12_2_big = scalars(mean=big.mean(), sd=big.std(ddof=1))
print(sec12_2_sample.params, sec12_2_big.params)

fig, ax = plt.subplots()
for n in (10, 100, 1000):
    ax.hist(rng.normal(mu, sigma, size=(1000, n)).mean(1), bins=40, histtype="step", density=True, label=f"N={n}")
ax.legend()
plt.show()

# %% [markdown]
# ### Bootstrap and hypothesis test
#
# R: a new sample `x1` of ten, 1,000 bootstrap means (rows drawn with
# `round(runif(N, 1, N))`); then `sd(x)*qnorm(0.05)/sqrt(10)` and
# `pnorm(sqrt(10)*(-3.49)/sd(x))` — at that point the book's `x` is the
# sample of 100,000.

# %%
x1 = sim("ch12_x1", pd.DataFrame({"x": rng.normal(mu, sigma, N)})).x.to_numpy()
idx = bs_index(rng, N, 1000)
sim("ch12_bs", pd.DataFrame(idx.T, columns=[f"i{k}" for k in range(1, 1001)]))
bs_mean = x1[idx - 1].mean(1)
sec12_2_bootstrap = scalars(mean_x1=x1.mean(), mean=bs_mean.mean(), sd=bs_mean.std(ddof=1))
sd_big = big.std(ddof=1)
sec12_2_test = scalars(crit=sd_big * NormalDist().inv_cdf(0.05) / np.sqrt(10),
                       p=NormalDist().cdf(np.sqrt(10) * (-3.49) / sd_big))
print(sec12_2_bootstrap.params, sec12_2_test.params)

# %% [markdown]
# ## A.3 Bayesian statistics
#
# R: a uniform prior on 100 grid points from -9.85 to 5 and the posterior
# given `x1` (known σ = 5).

# %%


def log_norm(x, m, s):
    z = (x - m) / s
    return (-0.5 * z ** 2 - 0.5 * np.log(2 * np.pi) - np.log(s)).sum()


Theta = 15 * np.arange(1, 101) / 100 - 10
h = np.array([log_norm(x1, t, 5) for t in Theta])
gamma = np.exp(h + np.log(1 / 100))
gamma /= gamma.sum()
sec12_3_posterior = scalars(mean=(gamma * Theta).sum(), p_neg=gamma[Theta < 0].sum())
print(sec12_3_posterior.params)

# %% [markdown]
# ## A.4 Empirical Bayes
#
# R: a 300-point grid over the range of the 500 samples, the likelihood of
# each sample at each point, and the prior estimated by iterating
# `g <- colSums(gamma)/sum(gamma)` until it changes by less than 0.001. The
# book's first step divides by `sum(exp(H) + log_G0)` (a typo for
# `sum(exp(H + log_G0))`); it is kept, as the iteration that follows is
# normalised again. Then the posterior for `x1` under the estimated prior.

# %%
lo, hi = sample_est.min(), sample_est.max()
Theta2 = (hi - lo) * np.arange(1, 301) / 300 + lo
H = np.array([[log_norm(s, t, 5) for t in Theta2] for s in sample_est])
g0 = np.full(300, 1 / 300)
gamma0 = np.exp(H + np.log(g0)) / (np.exp(H) + np.log(g0)).sum()
g_old, g_new = g0, gamma0.sum(0) / gamma0.sum()
it = 0
while True:
    gam = np.exp(H + np.log(g_new))
    g2 = (gam / gam.sum()).sum(0)
    g2 = g2 / g2.sum()
    diff = np.abs(g2 - g_new).sum()
    g_new = g2
    it += 1
    if diff <= 1e-3:
        break
h_x1 = np.array([log_norm(x1, t, 5) for t in Theta2])
gx = np.exp(h_x1 + np.log(g_new))
gx /= gx.sum()
sec12_4_eb = scalars(iterations=it, prior_mean=(g_new * Theta2).sum(), post_mean=(gx * Theta2).sum())
print(sec12_4_eb.params)

# %% [markdown]
# ## A.5 The Sultan of the Small Sample Size
#
# R: Jose Paciorek's one hit in three at-bats; with a uniform prior on
# batting averages `(1:999)/1000`, the posterior mean and the probability of
# an average above .341. Then an empirical-Bayes prior from the first 1,000
# players in `bat_ave.csv`, and the posterior under it.

# %%
ThetaB = np.arange(1, 1000) / 1000
log_g = np.log(np.full(999, 1 / 1000))


def log_bin(n, p_hat, p):
    k = np.rint(p_hat * n)
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) + k * np.log(p) + (n - k) * np.log(1 - p)


h_jp = log_bin(3, 1 / 3, ThetaB)
gamma_jp = np.exp(h_jp + log_g) / np.exp(h_jp + log_g).sum()
sec12_5_jp = scalars(post_mean=(gamma_jp * ThetaB).sum(), p_341=gamma_jp[341:].sum())
print(sec12_5_jp.params)

bat = read("bat_ave.csv", nrows=1000)
Hb = np.array([log_bin(np.rint(ab), ave, ThetaB) for ab, ave in zip(bat.AB, bat.AVE)])
G = np.exp(Hb + log_g)
gamma0 = G / G.sum()
g_old, g_new = np.exp(log_g), gamma0.sum(0) / gamma0.sum()
it = 0
while np.abs(g_new - g_old).sum() > 1e-3:
    g_old = g_new
    with np.errstate(divide="ignore"):
        Gm = np.exp(Hb + np.log(g_old))
    Gm = Gm / Gm.sum(1, keepdims=True)
    g_new = Gm.sum(0) / Gm.sum()
    it += 1
with np.errstate(divide="ignore"):  # the estimated prior is exactly 0 at some points, as in R
    gamma_jp2 = np.exp(h_jp + np.log(g_new))
gamma_jp2 /= gamma_jp2.sum()
sec12_5_eb = scalars(iterations=it, prior_mean=(g_new * ThetaB).sum(), post_mean=(gamma_jp2 * ThetaB).sum(),
                     p_341=gamma_jp2[341:].sum())
print(sec12_5_eb.params)

plt.plot(ThetaB, g_new, lw=3, label="estimated prior")
plt.plot(ThetaB, gamma_jp2, lw=2, ls="--", label="posterior, Paciorek")
plt.legend()
plt.show()
