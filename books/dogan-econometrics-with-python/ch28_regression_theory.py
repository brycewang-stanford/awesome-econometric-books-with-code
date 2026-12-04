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
# # Chapter 28 — The Theory of Linear Regression with One Regressor
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*, Chapter 28
# (Stock and Watson, Chapter 18). The chapter is mostly proofs; its
# computations illustrate Chebychev's inequality, the law of large numbers,
# convergence in distribution and the central limit theorem. They are
# re-done here, with the summaries of the simulated estimators computed by
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) (`sp.sumstats`).
# Stata reference: [`stata/ch28.do`](stata/ch28.do).
#
# The random draws are made once in Python, with a fixed seed, and saved to
# `<cache>/sim/` (see `dg_data.py`); the Stata do-file reads the same draws,
# so the summaries can be compared number by number. The book's law of large
# numbers simulation has no seed; here it uses seed 2024. The central limit
# theorem simulation uses the book's seed, 123, and the same sequence of
# calls, so its draws are the book's.
#
# Original code for this chapter:
# [`Chapter18-TheoryRegression.qmd`](original/Chapter18-TheoryRegression.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from dg_data import CACHE
from dgfit import scalars, summ

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)


def save_draws(matrix, name):
    """An n x R matrix of draws as a Stata dataset with variables y1..yR."""
    pd.DataFrame(matrix, columns=[f"y{j}" for j in range(1, matrix.shape[1] + 1)]).to_stata(
        SIM / f"{name}.dta", write_index=False, version=117)


# %% [markdown]
# ## Convergence in probability
#
# `S_n ~ Exponential(n)` concentrates at zero as `n` grows.

# %%
x = np.linspace(0, 3, 100)
plt.figure(figsize=(5, 4))
for n in [1, 5, 8, 20]:
    plt.plot(x, n * np.exp(-n * x), label=f"n={n}")
plt.xlabel("$S_n$")
plt.ylabel("Density")
plt.legend()
plt.show()

# %% [markdown]
# ## Chebychev's inequality
#
# For `V ~ N(0, 1)`: the Chebychev lower bound `1 - 1 / delta^2` on
# `Pr(|V| < delta)` and the actual probability.

# %%
delta = np.arange(1, 10)
prob = 1 - 1 / delta ** 2
prob_actual = stats.norm.cdf(delta) - stats.norm.cdf(-delta)
# Stata: normal(d) - normal(-d)
sec28_1_chebychev = scalars(**{f"bound{d}": b for d, b in zip(delta, prob)},
                            **{f"actual{d}": a for d, a in zip(delta, prob_actual)})
plt.subplots(figsize=(6, 4))
plt.plot(delta, prob, label="Chebychev bound")
plt.plot(delta, prob_actual, label="Actual probability")
plt.xlabel(r"$\delta$")
plt.ylabel("Probability")
plt.legend()
plt.show()

# %% [markdown]
# ## The law of large numbers
#
# Three estimators of `mu_Y = 0` from `Y_i ~ N(0, 1)`, 1,000 samples of
# size 10, 100 and 1,000:
#
# * `m_a = Y_1`, not consistent;
# * `m_b`, a weighted mean with weights `a^(i-1)`, `a = 0.5`, not
#   consistent (almost all weight is on the first few observations);
# * `m_c = Ybar + 1/n`, biased but consistent.

# %%
a, n_sim, ns = 0.5, 1000, [10, 100, 1000]
np.random.seed(2024)
draws = {n: np.empty((n, n_sim)) for n in ns}
for n in ns:
    for j in range(n_sim):
        draws[n][:, j] = np.random.normal(0, 1, n)
est = {}
for n in ns:
    Y = draws[n]
    save_draws(Y, f"ch28_lln_n{n}")
    w = a ** np.arange(n)
    est[n] = pd.DataFrame({"m_a": Y[0], "m_b": w @ Y / w.sum(), "m_c": Y.mean(axis=0) + 1 / n})
    # Stata: summarize m_a m_b m_c, detail (one dataset per n)
    globals()[f"sec28_2_lln_n{n}"] = summ(est[n], ["m_a", "m_b", "m_c"])
    print(f"n = {n}")
    print(sp.sumstats(est[n], vars=["m_a", "m_b", "m_c"]))

# %%
for m in ["m_a", "m_b", "m_c"]:
    fig, axes = plt.subplots(1, 3, figsize=(7, 3), sharey=True)
    for ax, n in zip(axes, ns):
        ax.hist(est[n][m], bins=30, alpha=0.7, color="steelblue", edgecolor="black")
        ax.axvline(0, color="red", linestyle="--")
        ax.set_xlim(-3, 3)
        ax.set_title(f"{m}, n={n}")
    plt.tight_layout()
    plt.show()

# %% [markdown]
# ## Convergence in distribution
#
# `Binomial(n, 5/n)` converges to `Poisson(5)`: the cumulative distribution
# functions at `t = 0, ..., 14`.

# %%
lam = 5
cdfs = {}
for n in [10, 20, 50]:
    cdfs[f"binom{n}"] = stats.binom.cdf(np.arange(15), n, lam / n)
cdfs["poisson"] = stats.poisson.cdf(np.arange(15), lam)
# Stata: binomial(n, t, 5/n) and poisson(5, t)
sec28_3_cdf = scalars(**{f"{k}_{t}": v[t] for k, v in cdfs.items() for t in range(15)})
plt.figure(figsize=(6, 4))
for k, v in cdfs.items():
    plt.plot(np.arange(15), v, label=k, linestyle="--" if k == "poisson" else "-")
plt.xlabel("t")
plt.ylabel("Cumulative distribution function")
plt.legend()
plt.show()

# %% [markdown]
# ## The central limit theorem
#
# `sqrt(12 n) (Ybar - 1/2)` for `Y_i ~ U(0, 1)`, 1,000 samples of each size.

# %%
n_values = [10, 50, 100, 500, 1000, 5000]
np.random.seed(123)
xg = np.linspace(-4, 4, 1000)
fig, axes = plt.subplots(2, 3, figsize=(10, 6), sharey=True)
for i, n in enumerate(n_values):
    Y = np.random.uniform(0, 1, (n, 1000))
    save_draws(Y, f"ch28_clt_n{n}")
    z = pd.DataFrame({"z": np.sqrt(12 * n) * (Y.mean(axis=0) - 0.5)})
    # Stata: collapse (mean) y1-y1000, then summarize sqrt(12n)(mean - 1/2), detail
    globals()[f"sec28_4_clt_n{n}"] = summ(z, ["z"])
    ax = axes[divmod(i, 3)]
    ax.hist(z["z"], bins=30, alpha=0.7, color="steelblue", edgecolor="black", density=True)
    ax.plot(xg, stats.norm.pdf(xg), color="black")
    ax.set_xlim(-4, 4)
    ax.set_title(f"n={n}")
plt.tight_layout()
plt.show()

# %% [markdown]
# Two probabilities from the exercises: `1 - Phi(0.6661)` and
# `Pr(X > 40)` for `X ~ Binomial(100, e^-1)`.

# %%
p1 = 1 - stats.norm.cdf(0.6661)
p2 = 1 - stats.binom.cdf(40, 100, np.exp(-1))
# Stata: 1 - normal(0.6661)  /  binomialtail(100, 41, exp(-1))
sec28_5_probabilities = scalars(p_normal=p1, p_binomial=p2)
print(round(p1, 4), round(p2, 4))
