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
# # Chapter 4 — Variable selection: the distribution of the post-selection estimator
#
# Gaillac and L'Hour, *Machine Learning for Econometrics*, Figures 4.1 and
# 4.2, from the authors' notebook
# [`ch04_variable_selection/leeb-potscher.ipynb`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch04_variable_selection/leeb-potscher.ipynb).
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# Leeb and Pötscher (2005): in `y = α d + β x + ε` with `corr(d, x) = ρ`,
# the control `x` is kept when its t statistic exceeds `c = sqrt(log n)`.
# The density of `sqrt(n)(α̂ - α)` after this selection is a mixture of two
# normals, which the book plots for `n = 100`, four values of β and three of
# ρ. The densities are closed-form (SciPy's normal cdf and pdf; Stata's
# `normal()` and `normalden()`). No estimation is involved, so there is no
# StatsPAI call in this chapter.
#
# Original code for this chapter:
# [`leeb-potscher.ipynb`](original/ch04_variable_selection/leeb-potscher.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import norm

from glfit import vec


def delta(x, y):
    return norm.cdf(x + y) - norm.cdf(x - y)


def post_selection_density(x, beta=.5, rho=.7, n=100):
    c = np.sqrt(np.log(n))
    proba_r = delta(np.sqrt(n) * beta, c)
    y = proba_r * norm.pdf(x, loc=-rho * np.sqrt(n) * beta, scale=np.sqrt(1 - rho ** 2))
    y += (1 - delta((np.sqrt(n) * beta + rho * x) / np.sqrt(1 - rho ** 2), c / np.sqrt(1 - rho ** 2))) * norm.pdf(x)
    return y


x = np.arange(-3, 3, step=.1)
BETAS = [.5, .3, .2, .1]
STYLES = {.5: "solid", .3: "dashed", .2: "dotted", .1: "dashdot"}
curves = {}
for rho in (.4, .7, .9):
    curves[rho] = {beta: post_selection_density(x, beta, rho=rho) for beta in BETAS}
    fig, ax = plt.subplots(figsize=(6, 4))
    for beta, yv in curves[rho].items():
        ax.plot(x, yv, linestyle=STYLES[beta], color="black", label=f"β = {beta}")
    ax.set_title(f"ρ = {rho}")
    ax.legend()
    plt.show()

# %% [markdown]
# Each example is one value of ρ: the 60 grid values of the density for
# β = 0.5, then 0.3, 0.2 and 0.1 (240 numbers). Figure 4.1 is ρ = 0.4,
# Figure 4.2 is ρ = 0.7; the notebook also draws ρ = 0.9.

# %%
ex4_1_rho04 = vec(np.concatenate([curves[.4][b] for b in BETAS]))
ex4_2_rho07 = vec(np.concatenate([curves[.7][b] for b in BETAS]))
ex4_2_rho09 = vec(np.concatenate([curves[.9][b] for b in BETAS]))
