# %% [markdown]
# # Chapter 4 — Neymanian repeated sampling inference in completely randomized experiments
#
# The book's R code is [`original/chapter04.R`](original/chapter04.R); the
# Stata reference run, which reads the same random draws, is
# [`stata/ch04.do`](stata/ch04.do).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dn_data import data, save_draws
from dnfit import coef, scalars

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 4.5.1 Repeated sampling with fixed potential outcomes
#
# 100 units, 60 treated. The potential outcomes are drawn once; each
# replication re-randomizes the treatment. For each of three couplings of
# `Y(1)` and `Y(0)` (constant effect; negatively correlated; independent)
# the table gives the variance of the difference in means over 10,000
# randomizations, the average of Neyman's variance estimator and the
# coverage of the 95% interval. NumPy draws everything once (seed 4); the
# do-file reads the same draws. The estimator is the difference in means,
# computed for all 10,000 assignments at once (the coefficient of `sp.regress("y ~ z")`).

# %%
rng = np.random.default_rng(4)
n, n1, n0, MC = 100, 60, 40, 10_000
z = np.r_[np.ones(n1), np.zeros(n0)]


def neyman_sim(y1, y0, Z):
    """Difference in means and Neyman's variance for every row of Z."""
    m1 = Z @ y1 / n1
    m0 = (1 - Z) @ y0 / n0
    v1 = (Z @ y1 ** 2 - n1 * m1 ** 2) / (n1 - 1)
    v0 = ((1 - Z) @ y0 ** 2 - n0 * m0 ** 2) / (n0 - 1)
    return m1 - m0, v1 / n1 + v0 / n0


def summarize(y1, y0, Z):
    tau = y1.mean() - y0.mean()
    t, v = neyman_sim(y1, y0, Z)
    cover = (t - 1.96 * np.sqrt(v) <= tau) & (t + 1.96 * np.sqrt(v) >= tau)
    return t, dict(bias=t.mean() - tau, var=t.var(ddof=1), est_var=v.mean(), cover=cover.mean())


y0 = np.sort(rng.exponential(size=n))[::-1].copy()
shuffle = rng.permutation(n)
Zs = [np.array([rng.permutation(z) for _ in range(MC)]) for _ in range(3)]
save_draws("ch04_a", y0, shuffle, *Zs)

res = {}
fig, ax = plt.subplots(1, 3, figsize=(10, 3))
for j, (lab, y0j) in enumerate([("constant", y0), ("negative", np.sort(y0)),
                               ("uncorrelated", np.sort(y0)[shuffle])]):
    y1j = y0 + 1                     # Y(1) stays y0 + 1 (y0 sorted downwards) throughout
    t, res[lab] = summarize(y1j, y0j, Zs[j])
    ax[j].hist(t - (y1j.mean() - y0j.mean()), bins=50, color="grey", density=True)
    ax[j].set_title(lab)
plt.show()
table = pd.DataFrame(res)
print(table.round(3))
sec4_5_constant = scalars(**res["constant"])
sec4_5_negative = scalars(**res["negative"])
sec4_5_uncorrelated = scalars(**res["uncorrelated"])

# %% [markdown]
# ## 4.5.2 Heavy-tailed potential outcomes
#
# `Y(0)` is exponential with probability 1 − ε and Cauchy with probability
# ε; the bias of the difference in means over 10,000 randomizations.

# %%
heavy = {}
draws = []
for eps_p in (0.1, 0.3, 0.5):
    eps = rng.binomial(1, eps_p, n)
    e, c = rng.exponential(size=n), rng.standard_cauchy(n)
    Z = np.array([rng.permutation(z) for _ in range(MC)])
    draws += [eps, e, c, Z]
    y0h = (1 - eps) * e + eps * c
    t, s = summarize(y0h + 1, y0h, Z)
    heavy[f"bias{int(eps_p * 10)}"] = s["bias"]
save_draws("ch04_b", *draws)
sec4_5_heavy = scalars(**heavy)
print(sec4_5_heavy.params)

# %% [markdown]
# ## 4.5.3 LaLonde's experimental data
#
# Neyman's estimator and standard error; the OLS coefficient; and the
# Eicker–Huber–White standard errors of `car::hccm` (its default HC3, then
# HC0 and HC2).
#
# Stata: `ttest re78, by(treat) unequal` · `regress re78 treat, vce(hc3)` ·
# `vce(robust)` rescaled to HC0 · `vce(hc2)`

# %%
lalonde = data("lalonde")
neyman = sp.difference_in_means(lalonde, "re78", "treat")
sec4_5_neyman = scalars(est=neyman.estimate, se=neyman.se)
sec4_5_ols = sp.regress("re78 ~ treat", data=lalonde)
sec4_5_hc3 = coef(sp.regress("re78 ~ treat", data=lalonde, robust="hc3"), "treat")
sec4_5_hc0 = coef(sp.regress("re78 ~ treat", data=lalonde, robust="hc0"), "treat")
sec4_5_hc2 = coef(sp.regress("re78 ~ treat", data=lalonde, robust="hc2"), "treat")
print(neyman.estimate, neyman.se)
print([round(f.std_errors["est"], 2) for f in (sec4_5_hc3, sec4_5_hc0, sec4_5_hc2)])
