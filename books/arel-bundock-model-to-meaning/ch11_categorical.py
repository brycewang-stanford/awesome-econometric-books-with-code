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
# # Chapter 11 — Categorical and ordinal outcomes
#
# Vincent Arel-Bundock, *Model to Meaning* (CRC Press, 2026;
# [online](https://marginaleffects.com/chapters/categorical.html)),
# Chapter 11, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch11.do`](stata/ch11.do) computes the same numbers with Stata 18's
# `oprobit` and `margins`; [`parity/PARITY.md`](parity/PARITY.md) compares
# the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `MASS::polr(affairs ~ children + yearsmarried + gender, method = "probit")` | `sp.oprobit("affairs ~ C(children) + yearsmarried + C(gender)")` | `oprobit affairs i.children i.gender yearsmarried` |
# | `predictions(mod, newdata = datagrid(...))` | `sp.predictions(mod, newdata=grid)` (one row per outcome level) | `margins, at(...) predict(outcome(#k))` |
# | `avg_predictions(mod, by = "children")` | `sp.avg_predictions(mod, by="children")` | `margins, over(children) predict(outcome(#k))` |
# | `avg_predictions(mod, by = "children", hypothesis = hyp)` (Pr(0) and Pr(>0)) | `sp.hypotheses(table, ["b1 = 0", "b2 + ... + b6 = 0", ...])` | `margins, over(children) expression(...)` |
# | `avg_comparisons(mod, variables = list(yearsmarried = 5))` | `sp.avg_comparisons(mod, {"yearsmarried": 5})` | `margins, at(yearsmarried = generate(yearsmarried)) at(yearsmarried = generate(yearsmarried + 5))` |
# | `avg_comparisons(mod, variables = "gender")` | `sp.avg_comparisons(mod, "gender")` | `margins, dydx(gender) predict(outcome(#k))` |
#
# **How the numbers compare with the book's.** The book's data (Fair's
# affairs survey; the number of affairs is an ordered factor with six
# levels, `0` to `>10`) and model. `polr` and `oprobit` estimate the same
# coefficients and cut points.
#
# **Not covered.** Pictures (`plot_predictions`) are not compared.
#
# Original code for this chapter: [`categorical.R`](original/r/categorical.R)
# (the online edition prints no Python for this chapter)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from m2m_data import read
from m2mfit import tab

# %% [markdown]
# ## The ordered probit

# %%
dat = read("affairs")
print(dat["affairs"].value_counts(sort=False))
mod = sp.oprobit("affairs ~ C(children) + yearsmarried + C(gender)", data=dat)
sec11_1_oprobit = mod
print(mod.summary())

# %% [markdown]
# ## 11.1 — Predictions
#
# The probability of each number of affairs for a woman with children,
# married ten years; the average probabilities, overall and by children.

# %%
g = pd.DataFrame({"children": ["yes"], "yearsmarried": [10], "gender": ["woman"]})
p = sp.predictions(mod, newdata=g)
sec11_1_grid = tab(p)
print(p[["group", "estimate", "std_error"]])
p = sp.avg_predictions(mod)
sec11_1_avg = tab(p)
print(p)
p = sp.avg_predictions(mod, by="children")
sec11_1_by_children = tab(p)
print(p[["group", "children", "estimate", "std_error"]])

fig, ax = plt.subplots(figsize=(6, 3))
for i, (c, d) in enumerate(p.groupby("children")):
    ax.bar([j + 0.4 * i for j in range(6)], d["estimate"], width=0.4, label=f"children = {c}")
ax.set(xticks=[j + 0.2 for j in range(6)], xticklabels=list(dat["affairs"].cat.categories),
       xlabel="Number of affairs", ylabel="Average predicted probability")
ax.legend()
plt.show()

# %% [markdown]
# The book collapses the outcome into "0" and ">0" with a custom
# `hypothesis` function that sums the probabilities; here the sums are
# written out for the rows of the table above (no children: rows 1-6; with
# children: rows 7-12).

# %%
h = sp.hypotheses(p, ["b1 = 0", "b2 + b3 + b4 + b5 + b6 = 0", "b7 = 0",
                      "b8 + b9 + b10 + b11 + b12 = 0"])
sec11_1_collapse = tab(h)
print(h)

# %% [markdown]
# ## 11.2 — Counterfactual comparisons
#
# Five more years of marriage, and women against men.

# %%
cmp = sp.avg_comparisons(mod, {"yearsmarried": 5})
sec11_2_years5 = tab(cmp)
print(cmp[["contrast", "group", "estimate", "std_error"]])
# the same contrast from two counterfactual average predictions
d5 = sp.avg_predictions(mod, newdata=dat.assign(yearsmarried=dat["yearsmarried"] + 5))
d0 = sp.avg_predictions(mod)
print((d5["estimate"] - d0["estimate"]).round(5).tolist())

cmp = sp.avg_comparisons(mod, "gender")
sec11_2_gender = tab(cmp)
print(cmp[["contrast", "group", "estimate", "std_error"]])

# %%
PARITY_NOTES = {
    "sec11_2_years5": (
        "StatsPAI problem: after sp.oprobit, sp.avg_comparisons(mod, {'yearsmarried': 5}) "
        "ignores the size of the change and returns the +1 contrast (label '+1'; the same for "
        "5, (0, 10) or 'sd'), without a warning. Stata (yearsmarried + 5): Pr(0) changes by "
        "-0.0562 (0.0194); the difference of the two counterfactual sp.avg_predictions gives "
        "the same -0.0562."),
}
