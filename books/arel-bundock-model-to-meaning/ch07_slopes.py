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
# # Chapter 7 — Slopes
#
# Vincent Arel-Bundock, *Model to Meaning* (CRC Press, 2026;
# [online](https://marginaleffects.com/chapters/slopes.html)), Chapter 7,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch07.do`](stata/ch07.do) computes the same numbers with
# Stata 18's `margins, dydx()`; [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# | Book (R `marginaleffects`) | StatsPAI | Stata reference |
# |---|---|---|
# | `glm(Y ~ X, family = binomial)` | `sp.logit("Y ~ X")` | `logit Y X` |
# | `slopes(mod, variables = "X", newdata = datagrid(X = c(-5, 0, 10)))` | `sp.slopes(mod, "X", newdata=grid)` | `margins, dydx(X) at(X = (-5 0 10))` |
# | `glm(outcome ~ incentive * distance * I(distance^2), family = binomial)` | `sp.logit("outcome ~ incentive * distance * I(distance**2)")` | `logit outcome c.incentive##c.distance...` (terms written out) |
# | `avg_slopes(mod, variables = "distance", by = "incentive")` | `sp.avg_slopes(mod, "distance", by="incentive")` | `margins, dydx(distance) over(incentive)` |
# | `vcov = ~village` | `sp.logit(..., cluster="village")` | `vce(cluster village)` |
# | `hypothesis = "b1 - b2 = 0"` | `sp.hypotheses(table, "b1 - b2 = 0")` | `margins ..., post` then `lincom` |
#
# **How the numbers compare with the book's.** The first example is a
# simulation (a million draws from a logistic model): it is drawn once with
# NumPy in [`m2m_data.py`](m2m_data.py) and the do-file reads the same draws,
# so its estimates are close to the book's, not equal. The Thornton examples
# use the book's data and reproduce its numbers.
#
# **Not covered.** `inferences(method = "boot")` (each program draws its own
# bootstrap samples; Chapter 14 shows `sp.bootstrap` without a Stata check).
# Pictures (`plot_slopes`, `plot_predictions`) are drawn with matplotlib,
# not compared.
#
# Original code for this chapter: [`slopes.R`](original/r/slopes.R)
# (the online edition prints no Python for this chapter)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from m2m_data import draws_logit, read
from m2mfit import nums, tab

# %% [markdown]
# ## 7.1 — Quantity
#
# ### 7.1.1 — Slopes of simple functions
#
# Three functions and their derivatives.

# %%
x = np.linspace(-5, 5, 200)
fig, axes = plt.subplots(2, 3, figsize=(10, 5))
for ax, (f, title) in zip(axes[0], [(-1 + 0.5 * x, "Y = -1 + 0.5X"), (x ** 2, "Y = X²"),
                                    (np.cos(x), "Y = cos(X)")]):
    ax.plot(x, f)
    ax.set_title(title)
for ax, (f, title) in zip(axes[1], [(np.full_like(x, 0.5), "dY/dX = 0.5"), (2 * x, "dY/dX = 2X"),
                                    (-np.sin(x), "dY/dX = -sin(X)")]):
    ax.plot(x, f)
    ax.axhline(0, ls=":")
    ax.set_title(title)
plt.tight_layout()
plt.show()

# %% [markdown]
# ### 7.1.2 — Slope of a logistic function
#
# A million draws with Pr(Y = 1) = logistic(-1 + 0.5 X). The slope at X is
# b2 · g'(b1 + b2 X), with g' the logistic density.

# %%
sim = draws_logit()
mod = sp.logit("Y ~ X", data=sim)
sec7_1_2_logit = mod
b = mod.params.to_numpy()
dlogis = lambda z: np.exp(-z) / (1 + np.exp(-z)) ** 2
sec7_1_2_byhand = nums(**{f"x{v}": b[1] * dlogis(b[0] + b[1] * v) for v in (-5, 0, 10)})
print(b, sec7_1_2_byhand.params.to_dict())
s = sp.slopes(mod, "X", newdata=pd.DataFrame({"X": [-5.0, 0.0, 10.0]}))
sec7_1_2_slopes = tab(s)
print(s)

# %% [markdown]
# ## 7.2 — Predictors
#
# The Thornton logit with a cubic in distance, interacted with the
# incentive. The slope of distance for a treated participant 1 km away, on
# the mean/mode profile, and for every participant (the first four shown).

# %%
dat = read("thornton")
mod = sp.logit("outcome ~ incentive * distance * I(distance**2)", data=dat)
sec7_2_logit = mod
print(mod.params.round(5))
used = dat.dropna(subset=["outcome", "incentive", "distance"])

sec7_2_1_grid = tab(sp.slopes(mod, "distance", newdata=pd.DataFrame({"incentive": [1],
                                                                      "distance": [1.0]})))
print(sp.slopes(mod, "distance", newdata=pd.DataFrame({"incentive": [1], "distance": [1.0]})))
gm = pd.DataFrame({"incentive": [used["incentive"].mode().iloc[0]],
                   "distance": [used["distance"].mean()]})
sec7_2_2_mean = tab(sp.slopes(mod, "distance", newdata=gm))
print(sp.slopes(mod, "distance", newdata=gm))
s = sp.slopes(mod, "distance")
sec7_2_2_unit = tab(s, rows=range(4))
print(s[["estimate", "std_error"]].head(4))

# %% [markdown]
# ## 7.3 — Aggregation, 7.4 — Uncertainty, 7.5 — Test

# %%
sec7_3_avg = tab(sp.avg_slopes(mod, "distance"))
sec7_3_by_incentive = tab(sp.avg_slopes(mod, "distance", by="incentive"))
print(sp.avg_slopes(mod, "distance"))
print(sp.avg_slopes(mod, "distance", by="incentive"))

mod_cl = sp.logit("outcome ~ incentive * distance * I(distance**2)", data=dat, cluster="village")
sec7_4_cluster = tab(sp.avg_slopes(mod_cl, "distance"))
print(sp.avg_slopes(mod_cl, "distance"))

s = sp.avg_slopes(mod, "distance", by="incentive")
sec7_5_test = tab(sp.hypotheses(s, "b1 - b2 = 0"))
print(sp.hypotheses(s, "b1 - b2 = 0"))

# %% [markdown]
# ## 7.6 — Visualization
#
# Predicted probability and slope along distance (incentive at its mode),
# and by incentive group.

# %%
xs = np.linspace(used["distance"].min(), used["distance"].max(), 60)
fig, axes = plt.subplots(2, 1, figsize=(5, 5), sharex=True)
for inc in (0, 1):
    g = pd.DataFrame({"incentive": [inc] * len(xs), "distance": xs})
    q = sp.predictions(mod, newdata=g)
    d = sp.slopes(mod, "distance", newdata=g)
    axes[0].plot(xs, q["estimate"], label=f"incentive = {inc}")
    axes[1].plot(xs, d["estimate"], label=f"incentive = {inc}")
    axes[1].fill_between(xs, d["conf_low"], d["conf_high"], alpha=0.2)
axes[1].axhline(0, ls=":")
axes[0].set(ylabel="Pr(outcome = 1)")
axes[1].set(xlabel="distance", ylabel="dY/dX")
axes[0].legend()
plt.show()
