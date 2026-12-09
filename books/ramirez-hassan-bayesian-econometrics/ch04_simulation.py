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
# # Chapter 4 — Simulation methods
#
# Ramírez-Hassan, *Introduction to Bayesian Econometrics*, Chapter 4 (data
# at commit `349106c` of the BSTApp repository). Stata reference:
# [`stata/ch04.do`](stata/ch04.do).
#
# The chapter teaches samplers by hand (Gibbs, Metropolis–Hastings,
# Hamiltonian Monte Carlo, importance sampling, particle filtering, Geweke's
# checks). These algorithms are what the chapter is about; StatsPAI's one
# sampler for user-written models, `sp.bayes_custom` (random-walk
# Metropolis, used in [ch06](ch06_univariate.py) §6.5), is not any of them,
# so the samplers are not ported (see Not covered in the README).
# What can be checked exactly is the posterior the §4.1.1 Gibbs sampler
# targets: in the Poisson change-point model the rates integrate out, so
# the posterior of the change point and the posterior means of the two
# rates are finite sums (✅ against Mata). The book's Gibbs sampler is run
# below in NumPy and agrees with them within simulation error (shown).
#
# Original code for this chapter: [`sec51.R`](original/chapters/sec51.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from scipy import special

from bhfit import scalars
from bst_data import read

SEED = 10101

# %% [markdown]
# ## 4.1.1 — Coal-mining disasters: a Poisson change point
#
# 112 years of disaster counts (`MiningDataCarlin`). yₜ ~ Poisson(θ₁) for
# t ≤ k and Poisson(θ₂) after; θⱼ ~ Gamma(0.5, rate 1), k uniform on
# 1, …, N. Integrating out the rates, p(k | y) ∝ Γ(a₁) b₁^{−a₁} Γ(a₂) b₂^{−a₂}
# with a₁ = 0.5 + Σ_{t≤k} yₜ, b₁ = 1 + k, a₂ = 0.5 + Σ_{t>k} yₜ, b₂ = 1 + N − k,
# and E(θⱼ | y) = Σ_k p(k | y) aⱼ/bⱼ.

# %%
mine = read("MiningDataCarlin")
y = mine["Count"].to_numpy()
N = len(y)
k = np.arange(1, N + 1)
cs = np.cumsum(y)
a1, b1 = 0.5 + cs, 1.0 + k
a2, b2 = 0.5 + (cs[-1] - cs), 1.0 + N - k
lp = special.gammaln(a1) - a1 * np.log(b1) + special.gammaln(a2) - a2 * np.log(b2)
pk = np.exp(lp - lp.max())
pk /= pk.sum()
ex4_1_exact = scalars(theta1_mean=(pk * a1 / b1).sum(), theta2_mean=(pk * a2 / b2).sum(), k_mean=(pk * k).sum(),
                      k_mode=k[pk.argmax()], p_k_mode=pk.max(), year_mode=mine["year"].iloc[pk.argmax()])
print(ex4_1_exact)

# %% [markdown]
# The book's Gibbs sampler (10,000 iterations, started at k = 60), in NumPy:

# %%
rng = np.random.default_rng(SEED)
S, kk = 10_000, 60
th = np.empty((S, 3))
for s in range(S):
    t1 = rng.gamma(0.5 + cs[kk - 1], 1 / (1 + kk))
    t2 = rng.gamma(0.5 + cs[-1] - cs[kk - 1], 1 / (1 + N - kk))
    lw = k * (t2 - t1) + cs * np.log(t1 / t2)
    w = np.exp(lw - lw.max())
    kk = rng.choice(k, p=w / w.sum())
    th[s] = t1, t2, kk
print("Gibbs means (theta1, theta2, k):", th[1000:].mean(0).round(4))
