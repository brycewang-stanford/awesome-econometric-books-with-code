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
# # Chapter 5 — Predictions
#
# Vincent Arel-Bundock, *Model to Meaning* (CRC Press, 2026;
# [online](https://marginaleffects.com/chapters/predictions.html)), Chapter 5,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch05.do`](stata/ch05.do) computes the same numbers with
# Stata 18's `margins`; [`parity/PARITY.md`](parity/PARITY.md) compares the
# two.
#
# | Book (R `marginaleffects`) | StatsPAI | Stata reference |
# |---|---|---|
# | `glm(outcome ~ incentive + agecat, family = binomial)` | `sp.logit("outcome ~ incentive + C(agecat)")` | `logit outcome i.agecat incentive` |
# | `predictions(mod, newdata = grid, type = "link")` | `sp.predictions(mod, newdata=grid, type="link")` | `margins, at(...) at(...) predict(xb)` |
# | `predictions(mod)` (fitted values) | `sp.predictions(mod)` | `predictnl invlogit(xb()), se()` |
# | `datagrid(...)`, `newdata = "mean"`, `"balanced"` | the grid built with pandas, passed as `newdata` | `margins, at(...)` |
# | `avg_predictions(mod)` | `sp.avg_predictions(mod)` | `margins` |
# | `avg_predictions(mod, by = "agecat")` | `sp.avg_predictions(mod, by="agecat")` | `margins, over(agecat)` |
# | `avg_predictions(mod, variables = list(incentive = 0:1), by = "incentive")` | `sp.avg_predictions(mod, variables={"incentive": [0, 1]}, by="incentive")` | `margins, at(incentive = (0 1))` |
# | `vcov = ~village` | `sp.logit(..., cluster="village")` | `logit ..., vce(cluster village)` |
# | `hypothesis = "b3 - b2 = 0"`, `difference ~ sequential` | `sp.hypotheses(table, ...)` | `margins ..., post` then `lincom` |
#
# **How the numbers compare with the book's.** Same data, same model: the
# estimates and standard errors are the book's. Stata's `margins` uses the
# same delta method, holding the regressors fixed (its default `vce(delta)`).
# `datagrid()` fills the variables it is not given with their mean (numeric)
# or mode (factors and 0/1 variables) in the estimation sample; the script
# builds those grids with pandas.
#
# **Not covered.**
#
# - `vcov = "HC3"` after a logit: `sp.logit` offers `hc0`/`hc1`/`robust` and
#   clustering, not HC3 (Stata has no HC3 for `logit` either).
# - `inferences(method = "boot")`: a bootstrap draws different samples in each
#   program; Chapter 14 shows `sp.bootstrap` without a Stata check.
# - Equivalence tests (`equivalence = c(-0.1, 0.1)`): no counterpart in
#   `sp.avg_predictions` or `sp.hypotheses`.
# - `hypothesis = ... ~ ...` formulas are written out as `"b2 - b1 = 0"` etc.
# - Pictures (`plot_predictions`) are drawn with matplotlib from the StatsPAI
#   tables; they are not compared.
#
# Original code for this chapter: [`predictions.R`](original/r/predictions.R)
# and [`predictions.py`](original/python/predictions.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from m2m_data import read
from m2mfit import nums, tab

dat = read("thornton")
LEVELS = list(dat["agecat"].cat.categories)


def grid(**cols) -> pd.DataFrame:
    """A data frame of predictor values; agecat keeps the book's factor levels."""
    g = pd.DataFrame(cols)
    if "agecat" in g:
        g["agecat"] = pd.Categorical(g["agecat"], categories=LEVELS)
    return g


# %% [markdown]
# ## 5.1 — Quantity: link and response scales
#
# A logit of the decision to travel to learn one's HIV status on the
# monetary incentive and age. The prediction for a treated participant aged
# 18 to 35, and for an untreated one over 35, by hand from the coefficients
# and with `sp.predictions`.

# %%
mod = sp.logit("outcome ~ incentive + C(agecat)", data=dat)
sec5_1_logit = mod
b = mod.params
print(b.round(6))

lin_ty = b["Intercept"] + b["incentive"] * 1 + b["C(agecat)[T.18 to 35]"] * 1
lin_co = b["Intercept"] + b["incentive"] * 0 + b["C(agecat)[T.>35]"] * 1
logistic = lambda x: 1 / (1 + np.exp(-x))
sec5_1_byhand = nums(link_ty=lin_ty, link_co=lin_co, pr_ty=logistic(lin_ty),
                     pr_co=logistic(lin_co))
print(sec5_1_byhand.params)

g = grid(agecat=["18 to 35", ">35"], incentive=[1, 0])
sec5_1_link = tab(sp.predictions(mod, newdata=g, type="link"))
sec5_1_pr = tab(sp.predictions(mod, newdata=g))
print(sp.predictions(mod, newdata=g, type="link"))
print(sp.predictions(mod, newdata=g))

# %% [markdown]
# ## 5.2 — Predictors: grids
#
# The model now adds the distance to the test centre. The default grid is the
# estimation sample itself: one fitted value per participant.

# %%
mod = sp.logit("outcome ~ incentive + C(agecat) + distance", data=dat)
sec5_2_logit = mod
used = dat.dropna(subset=["outcome", "incentive", "agecat", "distance"])
p = sp.predictions(mod)
print(p.shape)
print(p[["estimate", "std_error", "conf_low", "conf_high"]].head(4))
sec5_2_1_fitted = tab(p, rows=range(4))

# %% [markdown]
# ### 5.2.2 — Interesting grids
#
# `datagrid(agecat = "18 to 35", incentive = c(0, 1))`: the variables not
# named (`distance`) are held at their mean.

# %%
dist_mean = used["distance"].mean()
g = grid(distance=[dist_mean] * 2, agecat=["18 to 35"] * 2, incentive=[0, 1])
sec5_2_2_grid = tab(sp.predictions(mod, newdata=g))
print(sp.predictions(mod, newdata=g))

g = grid(distance=[2.0] * 3, agecat=LEVELS, incentive=[used["incentive"].max()] * 3)
sec5_2_2_grid2 = tab(sp.predictions(mod, newdata=g))
print(sp.predictions(mod, newdata=g))

# %% [markdown]
# ### 5.2.3–5.2.4 — Representative and balanced grids
#
# `newdata = "mean"`: distance at its mean, the age category and the
# incentive at their modes. `newdata = "balanced"`: every combination of the
# factor levels, distance at its mean.

# %%
mode_age = used["agecat"].mode().iloc[0]
mode_inc = used["incentive"].mode().iloc[0]
g = grid(distance=[dist_mean], agecat=[mode_age], incentive=[mode_inc])
sec5_2_3_mean = tab(sp.predictions(mod, newdata=g))
print(sp.predictions(mod, newdata=g))

balanced = grid(agecat=np.repeat(LEVELS, 2), incentive=[0, 1] * 3, distance=[dist_mean] * 6)
sec5_2_4_balanced = tab(sp.predictions(mod, newdata=balanced))
print(sp.predictions(mod, newdata=balanced))

# %% [markdown]
# ### 5.2.5 — Counterfactual grid
#
# Every participant twice, once without and once with the incentive.

# %%
p = sp.predictions(mod, variables={"incentive": [0, 1]})
print(p.shape)
wide = pd.DataFrame({"Control": p.loc[p["incentive"] == 0, "estimate"].to_numpy(),
                     "Treatment": p.loc[p["incentive"] == 1, "estimate"].to_numpy()})
fig, ax = plt.subplots(figsize=(4, 4))
ax.scatter(wide["Control"], wide["Treatment"], s=4)
ax.plot([0, 1], [0, 1], ls="--", c="grey")
ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="Pr(outcome=1) when incentive = 0",
       ylabel="Pr(outcome=1) when incentive = 1")
plt.show()

# %% [markdown]
# ## 5.3 — Aggregation
#
# The average of the fitted values, overall and by age category; the same on
# the balanced grid; by incentive group (observed) and with the incentive set
# to 0 and to 1 for everyone (counterfactual).

# %%
print(sp.predictions(mod)["estimate"].mean())
sec5_3_avg = tab(sp.avg_predictions(mod))
sec5_3_by_agecat = tab(sp.avg_predictions(mod, by="agecat"))
sec5_3_balanced_agecat = tab(sp.avg_predictions(mod, newdata=balanced, by="agecat"))
sec5_3_by_incentive = tab(sp.avg_predictions(mod, by="incentive"))
sec5_3_cf_incentive = tab(sp.avg_predictions(mod, variables={"incentive": [0, 1]},
                                             by="incentive"))
print(sp.avg_predictions(mod))
print(sp.avg_predictions(mod, by="agecat"))
print(sp.avg_predictions(mod, newdata=balanced, by="agecat"))
print(used["incentive"].value_counts())
print(sp.avg_predictions(mod, by="incentive"))
print(sp.avg_predictions(mod, variables={"incentive": [0, 1]}, by="incentive"))

# the same counterfactual averages by hand
p0 = sp.predictions(mod, newdata=used.assign(incentive=0))
p1 = sp.predictions(mod, newdata=used.assign(incentive=1))
sec5_3_byhand = nums(p0=p0["estimate"].mean(), p1=p1["estimate"].mean())
print(sec5_3_byhand.params)

# %% [markdown]
# ## 5.4 — Uncertainty
#
# Standard errors clustered by village (`vcov = ~village`): the logit is
# refitted with clustered standard errors and the predictions inherit them.
# (The book also shows HC3 and a bootstrap; see "Not covered".)

# %%
mod_cl = sp.logit("outcome ~ incentive + C(agecat) + distance", data=dat, cluster="village")
sec5_4_cluster = tab(sp.avg_predictions(mod_cl, by="incentive", conf_level=0.9))
print(sp.avg_predictions(mod_cl, by="incentive", conf_level=0.9))

# %% [markdown]
# ## 5.5 — Tests
#
# ### 5.5.1 — Null hypothesis tests
#
# Differences between the average predictions of the age categories.

# %%
p = sp.avg_predictions(mod, by="agecat")
print(p["estimate"].iloc[2] - p["estimate"].iloc[1])
sec5_5_1_diff32 = tab(sp.hypotheses(p, "b3 - b2 = 0"))
sec5_5_1_seq = tab(sp.hypotheses(p, ["b2 - b1 = 0", "b3 - b2 = 0"]))
sec5_5_1_ref = tab(sp.hypotheses(p, ["b2 - b1 = 0", "b3 - b1 = 0"]))
print(sp.hypotheses(p, ["b3 - b2 = 0", "b2 - b1 = 0", "b3 - b1 = 0"]))

p2 = sp.avg_predictions(mod, by=["incentive", "agecat"])
sec5_5_1_by2 = tab(p2)
print(p2)
# difference ~ sequential | incentive: consecutive age categories within each incentive group
seq_inc = sp.hypotheses(p2, ["b2 - b1 = 0", "b3 - b2 = 0", "b5 - b4 = 0", "b6 - b5 = 0"])
sec5_5_1_seqby = tab(seq_inc)
print(seq_inc)

# %% [markdown]
# ### 5.5.2 — Equivalence tests
#
# The difference between the oldest and the youngest group. The equivalence
# test the book adds (`equivalence = c(-0.1, 0.1)`) is not covered.

# %%
sec5_5_2_diff31 = tab(sp.hypotheses(p, "b3 - b1 = 0"))
print(sp.hypotheses(p, "b3 - b1 = 0"))

# %% [markdown]
# ## 5.6 — Visualization
#
# Unit-level predictions by incentive group, and the predicted probability
# along distance (other variables at their mean or mode).

# %%
p = sp.predictions(mod)
fig, axes = plt.subplots(1, 2, figsize=(10, 3))
for v, d in p.groupby("incentive"):
    axes[0].hist(d["estimate"], bins=30, alpha=0.6, label=f"incentive = {v:g}")
    x = np.sort(d["estimate"])
    axes[1].step(x, np.arange(1, len(x) + 1) / len(x), label=f"incentive = {v:g}")
axes[0].set(xlabel="Pr(outcome = 1)", ylabel="Count")
axes[1].set(xlabel="Pr(outcome = 1)", ylabel="Cumulative probability")
axes[0].legend()
plt.show()

xs = np.linspace(used["distance"].min(), used["distance"].max(), 50)
fig, ax = plt.subplots(figsize=(5, 3))
for inc in (0, 1):
    g = grid(distance=xs, agecat=[mode_age] * len(xs), incentive=[inc] * len(xs))
    q = sp.predictions(mod, newdata=g)
    ax.plot(xs, q["estimate"], label=f"incentive = {inc}")
    ax.fill_between(xs, q["conf_low"], q["conf_high"], alpha=0.2)
ax.set(xlabel="distance", ylabel="Pr(outcome = 1)")
ax.legend()
plt.show()
