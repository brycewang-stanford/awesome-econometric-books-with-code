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
# # Chapter 6 — A first look at the Kalman filter
#
# Sargent and Stachurski, *Intermediate Quantitative Economics with Python*
# (QuantEcon), lecture "A First Look at the Kalman Filter" (`kalman.md`),
# exercises 1–4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | Lecture (QuantEcon.py) | StatsPAI | Stata |
# |---|---|---|
# | `Kalman(ss, μ_0, Σ_0)`, `kalman.update(y[t])`, `kalman.x_hat`, `kalman.Sigma` | `sp.kalman_filter(y, F=A, G=G, Q=CC′, R=HH′, x0, P0)`: `predicted_state`, `predicted_cov` | Mata: the prediction and updating recursions |
# | `kn.stationary_values()` (the discrete Riccati equation) | `predicted_cov` of a long run of `sp.kalman_filter` | Mata: Riccati recursion to convergence |
#
# The system matrices are known in every exercise: nothing is estimated, the
# filter is run. Stata's `sspace` estimates state-space models and starts
# the filter from the stationary or a diffuse distribution, so it cannot
# start from the lecture's prior (μ₀, Σ₀); the reference run is the
# filter written out in Mata.
#
# **Timing.** QuantEcon's `x_hat`, `Sigma` before the update with `y[t]` are
# the predictive mean and variance of X_t given y₀, …, y_{t−1}, starting
# from the prior (μ₀, Σ₀). `sp.kalman_filter`'s `x0`, `P0` are the state one
# step *before* the first observation, so the prior of X₀ is
# (F x0, F P0 F′ + Q): x0 = μ₀, P0 = Σ₀ in exercises 1–2 (F = 1, Q = 0),
# and x0 = A⁻¹μ₀, P0 = A⁻¹(Σ₀ − Q)A⁻ᵀ in exercise 3.
#
# **Draws.** QuantEcon's `LinearStateSpace.simulate` draws from NumPy's
# global state; here the observations are drawn once with a fixed seed
# (`qel_data.kalman_draws`) and Stata reads the same numbers.
#
# **Not covered.** The density plots (the numbers plotted are compared).
#
# Original code for this chapter:
# [`kalman.md`](original/lecture-python.myst/kalman.md)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from qel_data import kalman_draws
from qelfit import scalars, vector

draws = kalman_draws()

# %% [markdown]
# ## 6.1 — Exercise 1: the first five predictive densities
#
# ```python
# θ = 10; A, C, G, H = 1, 0, 1, 1; μ_0, Σ_0 = 8, 1
# kalman = Kalman(ss, μ_0, Σ_0); m, v = kalman.x_hat.item(), kalman.Sigma.item(); kalman.update(y[i])
# ```

# %%
y1 = draws["ex1"]["y"].to_numpy()
k5 = sp.kalman_filter(y1[:5], F=1.0, G=1.0, Q=0.0, R=1.0, x0=8.0, P0=1.0, smooth=False)
mu5 = np.asarray(k5.predicted_state).ravel()
sig5 = np.asarray(k5.predicted_cov).ravel()
sec6_1 = scalars(**vector("mu", mu5), **vector("sigma", sig5),
                 mu_f5=np.asarray(k5.filtered_state).ravel()[-1], sigma_f5=np.asarray(k5.filtered_cov).ravel()[-1])
sec6_1

# %% [markdown]
# ## 6.2 — Exercise 2: probability mass outside θ ± ε, T = 600
#
# ```python
# ϵ = 0.1; z[t] = 1 - quad(norm.pdf(x, loc=m, scale=np.sqrt(v)), θ - ϵ, θ + ϵ)
# ```

# %%
theta, eps = 10.0, 0.1
k600 = sp.kalman_filter(y1, F=1.0, G=1.0, Q=0.0, R=1.0, x0=8.0, P0=1.0, smooth=False)
m = np.asarray(k600.predicted_state).ravel()
v = np.asarray(k600.predicted_cov).ravel()
z = 1 - (norm.cdf(theta + eps, m, np.sqrt(v)) - norm.cdf(theta - eps, m, np.sqrt(v)))
picks = [0, 1, 10, 100, 599]
sec6_2 = scalars(**{f"z{t}": z[t] for t in picks}, **{f"mu{t}": m[t] for t in picks},
                 **{f"sigma{t}": v[t] for t in picks}, zsum=z.sum())
sec6_2

# %% [markdown]
# ## 6.3 — Exercise 3: a bivariate state, Kalman filter against the conditional expectation
#
# ```python
# A = [[0.5, 0.4], [0.6, 0.3]]; C = np.sqrt(0.3) * I; G = I; H = np.sqrt(0.5) * I
# μ = [8, 8]; Σ = [[0.9, 0.3], [0.3, 0.9]]; kn = Kalman(ss, μ, Σ)
# for t in range(1, T): kn.update(y[:, t-1]); e1 = |x_t - x_hat|²; e2 = |x_t - A x_{t-1}|²
# ```

# %%
A = np.array([[0.5, 0.4], [0.6, 0.3]])
Q = 0.3 * np.eye(2)
R = 0.5 * np.eye(2)
mu0 = np.array([8.0, 8.0])
Sigma0 = np.array([[0.9, 0.3], [0.3, 0.9]])
Ainv = np.linalg.inv(A)
ex3 = draws["ex3"]
x = ex3[["x1", "x2"]].to_numpy()
y = ex3[["y1", "y2"]].to_numpy()
k3 = sp.kalman_filter(y, F=A, G=np.eye(2), Q=Q, R=R, x0=Ainv @ mu0, P0=Ainv @ (Sigma0 - Q) @ Ainv.T,
                      smooth=False)
xhat = np.asarray(k3.predicted_state)            # row t: E[X_t | y_0..y_{t-1}]
e1 = ((x[1:] - xhat[1:]) ** 2).sum(axis=1)
e2 = ((x[1:] - x[:-1] @ A.T) ** 2).sum(axis=1)
sec6_3 = scalars(e1_sum=e1.sum(), e2_sum=e2.sum(), e1_last=e1[-1], e2_last=e2[-1],
                 **vector("xhat_last", xhat[-1]), **vector("xhat_1_", xhat[1]),
                 **vector("P_last", np.asarray(k3.predicted_cov)[-1]))
sec6_3

# %% [markdown]
# ## 6.4 — Stationary prediction-error variance (exercises 3 and 4)
#
# ```python
# S, K = kn.stationary_values()          # Q = 0.3 I, then 0.3 varied up and down
# ```
#
# `sp.kalman_filter` has no Riccati solver; the predicted covariance of a
# long run converges to it (it does not depend on the observations).

# %%
def stationary(q, T=400):
    k = sp.kalman_filter(np.zeros((T, 2)), F=A, G=np.eye(2), Q=q * np.eye(2), R=R,
                         x0=np.zeros(2), P0=np.eye(2), smooth=False)
    return np.asarray(k.predicted_cov)[-1]


S = {q: stationary(q) for q in (0.1, 0.3, 0.6)}
sec6_4 = scalars(**{f"S{int(q * 10)}_{i}{j}": S[q][i - 1, j - 1] for q in S for i, j in ((1, 1), (1, 2), (2, 2))})
sec6_4
