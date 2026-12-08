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
# # Chapter 10 — Interactions and polynomials
#
# Vincent Arel-Bundock, *Model to Meaning* (CRC Press, 2026;
# [online](https://marginaleffects.com/chapters/interactions.html)),
# Chapter 10, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch10.do`](stata/ch10.do) computes the same numbers with Stata 18's
# `margins`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R `marginaleffects`) | StatsPAI | Stata reference |
# |---|---|---|
# | `glm(Y ~ X * M, family = binomial)` | `sp.logit("Y ~ X * C(M)")` / `"Y ~ X * M"` | `logit Y i.M i.X i.X#i.M` (factor-variable terms as the data need) |
# | `avg_predictions(mod, by = c("X", "M"))` | `sp.avg_predictions(mod, by=["X", "M"])` | `margins, over(X M)` |
# | `predictions(mod, newdata = datagrid(X = c(0, 1), M = fivenum))` | `sp.predictions(mod, newdata=grid)` | `margins, at(...) at(...)` |
# | `avg_comparisons(mod, variables = "X", by = "M")` | `sp.avg_comparisons(mod, "X", by="M")` | `margins, dydx(X) over(M)` |
# | `slopes(mod, variables = "X", newdata = datagrid(M = range))` | `sp.slopes(mod, "X", newdata=grid)` | `margins, dydx(X) at(...)` |
# | `hypothesis = "b2 - b1 = 0"` | `sp.hypotheses(table, "b2 - b1 = 0")` | `margins ..., post` then `lincom` |
# | `lm(Y ~ M * (X + I(X^2) + I(X^3)))` | `sp.regress("Y ~ M * (X + I(X**2) + I(X**3))")` | `regress Y c.M c.X c.X#c.X ...` |
#
# **How the numbers compare with the book's.** The book's simulated data
# sets (`interaction_01` to `_04`, `polynomial_01` and `_02`) and models;
# the numbers are the book's. `fivenum` is Tukey's five-number summary
# (minimum, lower hinge, median, upper hinge, maximum), computed the same
# way in the script and in the do-file; `range` is the minimum and maximum.
# Variables a grid does not name are held at their mean (numeric) or mode
# (binary), as `datagrid()` does.
#
# **Not covered.** Pictures (`plot_predictions`, `plot_slopes`) are drawn
# with matplotlib, not compared.
#
# Original code for this chapter: [`interactions.R`](original/r/interactions.R)
# and [`interactions.py`](original/python/interactions.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from m2m_data import read
from m2mfit import tab


def fivenum(x) -> np.ndarray:
    """Tukey's five-number summary, as R's fivenum()."""
    x = np.sort(np.asarray(x, dtype=float))
    n = len(x)
    n4 = np.floor((n + 3) / 2) / 2
    d = np.array([1, n4, (n + 1) / 2, n + 1 - n4, n]) - 1
    return 0.5 * (x[np.floor(d).astype(int)] + x[np.ceil(d).astype(int)])


# %% [markdown]
# ## 10.1.1 — Categorical-by-categorical
#
# A binary treatment `X` and a three-level moderator `M`.

# %%
dat = read("interaction_01")
print(dat.head())
mod = sp.logit("Y ~ X * C(M)", data=dat)
sec10_1_1_logit = mod
p = sp.avg_predictions(mod, by=["X", "M"])
sec10_1_1_cells = tab(p)
print(p)
sec10_1_1_ame = tab(sp.avg_comparisons(mod, "X"))
cmp = sp.avg_comparisons(mod, "X", by="M")
sec10_1_1_by_m = tab(cmp)
sec10_1_1_test = tab(sp.hypotheses(cmp, "b3 - b1 = 0"))
print(sp.avg_comparisons(mod, "X"))
print(cmp)
print(sp.hypotheses(cmp, "b3 - b1 = 0"))

# %% [markdown]
# ## 10.1.2 — Categorical-by-continuous
#
# A binary treatment and a continuous moderator.

# %%
dat = read("interaction_02")
mod = sp.logit("Y ~ X * M", data=dat)
sec10_1_2_logit = mod
fm = fivenum(dat["M"])
g = pd.DataFrame({"X": np.repeat([0, 1], 5), "M": np.tile(fm, 2)})
p = sp.predictions(mod, newdata=g)
sec10_1_2_grid = tab(p)
print(p[["X", "M", "estimate", "std_error"]])
sec10_1_2_ame = tab(sp.avg_comparisons(mod, "X"))
print(sp.avg_comparisons(mod, "X"))
gr = pd.DataFrame({"X": [dat["X"].mode().iloc[0]] * 2, "M": [dat["M"].min(), dat["M"].max()]})
cmp = sp.comparisons(mod, "X", newdata=gr)
sec10_1_2_range = tab(cmp)
sec10_1_2_test = tab(sp.hypotheses(cmp, "b2 - b1 = 0"))
print(cmp)
print(sp.hypotheses(cmp, "b2 - b1 = 0"))

xs = np.linspace(dat["M"].min(), dat["M"].max(), 50)
fig, ax = plt.subplots(figsize=(5, 3))
for x in (0, 1):
    q = sp.predictions(mod, newdata=pd.DataFrame({"X": [x] * 50, "M": xs}))
    ax.plot(xs, q["estimate"], label=f"X = {x}")
ax.set(xlabel="M", ylabel="Pr(Y = 1)")
ax.legend()
plt.show()

# %% [markdown]
# ## 10.1.3 — Continuous-by-continuous

# %%
dat = read("interaction_03")
mod = sp.logit("Y ~ X * M", data=dat)
sec10_1_3_logit = mod
g = pd.DataFrame({"X": np.repeat([-2.0, 2.0], 3), "M": np.tile([-1.0, 0.0, 1.0], 2)})
sec10_1_3_grid = tab(sp.predictions(mod, newdata=g))
print(sp.predictions(mod, newdata=g)[["X", "M", "estimate", "std_error"]])
sec10_1_3_ame = tab(sp.avg_slopes(mod, "X"))
print(sp.avg_slopes(mod, "X"))
xm = dat["X"].mean()
g5 = pd.DataFrame({"X": [xm] * 5, "M": fivenum(dat["M"])})
sec10_1_3_fivenum = tab(sp.slopes(mod, "X", newdata=g5))
print(sp.slopes(mod, "X", newdata=g5)[["M", "estimate", "std_error"]])
gr = pd.DataFrame({"X": [xm] * 2, "M": [dat["M"].min(), dat["M"].max()]})
s = sp.slopes(mod, "X", newdata=gr)
sec10_1_3_range = tab(s)
sec10_1_3_test = tab(sp.hypotheses(s, "b2 - b1 = 0"))
print(s[["M", "estimate", "std_error"]])
print(sp.hypotheses(s, "b2 - b1 = 0"))

# %% [markdown]
# ## 10.1.4 — Multiple interactions
#
# A binary treatment and two binary moderators.

# %%
dat = read("interaction_04")
mod = sp.logit("Y ~ X * M1 * M2", data=dat)
sec10_1_4_logit = mod
sec10_1_4_cell = tab(sp.avg_predictions(mod, newdata=pd.DataFrame({"X": [0], "M1": [0], "M2": [0]})))
sec10_1_4_ame = tab(sp.avg_comparisons(mod, "X"))
print(sp.avg_comparisons(mod, "X"))
c1 = sp.avg_comparisons(mod, "X", by="M1")
sec10_1_4_by_m1 = tab(c1)
sec10_1_4_test_m1 = tab(sp.hypotheses(c1, "b2 - b1 = 0"))
print(c1)
c2 = sp.avg_comparisons(mod, "X", by=["M2", "M1"])
sec10_1_4_by_m2m1 = tab(c2)
h = sp.hypotheses(c2, ["b2 - b1 = 0", "b4 - b3 = 0", "(b2 - b1) - (b4 - b3) = 0"])
sec10_1_4_tests = tab(h)
print(c2)
print(h)

# %% [markdown]
# ## 10.2 — Polynomial regression
#
# A cubic in `X`, then a cubic interacted with a binary `M`; the slope of `X`
# at several points.

# %%
dat = read("polynomial_01")
mod_linear = sp.regress("Y ~ X", data=dat)
mod_cubic = sp.regress("Y ~ X + I(X**2) + I(X**3)", data=dat)
sec10_2_cubic = mod_cubic
s = sp.slopes(mod_cubic, "X", newdata=pd.DataFrame({"X": [-2.0, 0.0, 2.0]}))
sec10_2_slopes = tab(s)
print(s[["X", "estimate", "std_error"]])

xs = np.linspace(dat["X"].min(), dat["X"].max(), 100)
fig, axes = plt.subplots(1, 2, figsize=(9, 3))
for ax, m, t in zip(axes, [mod_linear, mod_cubic], ["Linear", "Cubic"]):
    ax.scatter(dat["X"], dat["Y"], s=2, alpha=0.2)
    ax.plot(xs, sp.predictions(m, newdata=pd.DataFrame({"X": xs}))["estimate"], c="k")
    ax.set_title(t)
plt.show()

dat = read("polynomial_02")
mod = sp.regress("Y ~ M * (X + I(X**2) + I(X**3))", data=dat)
sec10_2_cubic_m = mod
g = pd.DataFrame({"M": np.repeat([0, 1], 5), "X": np.tile(fivenum(dat["X"]), 2)})
s = sp.slopes(mod, "X", newdata=g)
sec10_2_slopes_m = tab(s)
print(s[["M", "X", "estimate", "std_error"]])
