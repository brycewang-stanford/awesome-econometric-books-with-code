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
# # Chapter 6 — Counterfactual comparisons
#
# Vincent Arel-Bundock, *Model to Meaning* (CRC Press, 2026;
# [online](https://marginaleffects.com/chapters/comparisons.html)), Chapter 6,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch06.do`](stata/ch06.do) computes the same numbers with
# Stata 18's `margins`; [`parity/PARITY.md`](parity/PARITY.md) compares the
# two.
#
# | Book (R `marginaleffects`) | StatsPAI | Stata reference |
# |---|---|---|
# | `glm(outcome ~ incentive * (agecat + distance), family = binomial)` | `sp.logit("outcome ~ incentive * (C(agecat) + distance)")` | `logit outcome i.agecat i.incentive i.incentive#i.agecat c.distance i.incentive#c.distance` |
# | `comparisons(mod, variables = "incentive", newdata = grid)` | `sp.comparisons(mod, "incentive", newdata=grid)` | `margins, dydx(incentive) at(...)` |
# | `comparison = "ratio"` | `comparison="ratio"` | `margins incentive, at(...) post` then `nlcom` |
# | `comparison = "lift"` | `sp.hypotheses` on the two predictions, `"(b2 - b1) / b1 = 0"` | `nlcom` |
# | `comparison = lnor` (log odds ratio of the average predictions) | `sp.avg_comparisons(..., comparison="lnoravg")` | `margins incentive, post` then `nlcom` |
# | `variables = list(distance = 5)`, `"sd"`, `c(0, 3)`, `"iqr"`, `"minmax"` | `variables={"distance": 5}` etc. | `margins, at(...) at(...)` then `lincom` |
# | `cross = TRUE` | `sp.predictions` at the two profiles, then `sp.hypotheses(..., "b2 - b1 = 0")` | `margins, at() at()` then `lincom` |
# | `avg_comparisons(mod, variables = "incentive", by = "agecat")` | `sp.avg_comparisons(mod, "incentive", by="agecat")` | `margins, dydx(incentive) over(agecat)` |
# | `newdata = subset(incentive == 1)` | `newdata=` the treated rows | `margins if incentive == 1, dydx(incentive)` |
# | `avg_comparisons(fit, variables = list(species = "sequential"))` | `sp.hypotheses` on `sp.avg_predictions(fit, variables="species", by="species")` | `margins species, post` then `lincom` |
#
# **How the numbers compare with the book's.** Same data and models; the
# estimates and delta-method standard errors are the book's. A numeric
# variable's default comparison is an increase of one unit from each row's
# value; Stata's `dydx()` of a continuous variable is a derivative, so the
# do-file builds those contrasts from two `at()` profiles. `"sd"` is the mean
# ± half a standard deviation and `"iqr"` the quartiles (R's type 7) of the
# estimation sample, as in `marginaleffects`.
#
# **Not covered.**
#
# - `comparisons(mod, variables = "agecat", newdata = grid)` with a
#   one-row grid fails in `sp.comparisons` (see the note on
#   `sec6_2_1_2_agecat`); the specific and sequential contrasts of a factor
#   (`list(agecat = c("18 to 35", ">35"))`, `"sequential"`) have no
#   counterpart in `sp.comparisons`, which contrasts each level with the
#   first.
# - `variables = list(distance = "sd")`, `"iqr"` and `"minmax"` on a grid
#   are run but give wrong numbers (❌ `sec6_2_1_3_sd`, `_iqr`, `_minmax`):
#   `sp.comparisons` takes the standard deviation, quartiles and range from
#   `newdata` (here one row) instead of the estimation sample.
# - `cross = TRUE` and `comparison = "lift"` are not options of
#   `sp.comparisons`; the script computes them from predictions with
#   `sp.hypotheses`, as the book does by hand.
# - `vcov = "HC3"` after a logit and `inferences("boot")` (Section 6.4): see
#   Chapter 5.
# - Pictures (`plot_comparisons`) are drawn with matplotlib, not compared.
#
# Original code for this chapter: [`comparisons.R`](original/r/comparisons.R)
# and [`comparisons.py`](original/python/comparisons.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from m2m_data import read
from m2mfit import tab

dat = read("thornton")
LEVELS = list(dat["agecat"].cat.categories)


def grid(**cols) -> pd.DataFrame:
    g = pd.DataFrame(cols)
    if "agecat" in g:
        g["agecat"] = pd.Categorical(g["agecat"], categories=LEVELS)
    return g


# %% [markdown]
# ## 6.1 — Quantity: risk difference, ratio, lift, odds ratio
#
# The logit now lets the effect of the incentive vary with age and distance.
# The profile of interest: a treated participant aged 18 to 35 who lives 2 km
# from the test centre.

# %%
mod = sp.logit("outcome ~ incentive * (C(agecat) + distance)", data=dat)
sec6_1_logit = mod
print(mod.params.round(6))
used = dat.dropna(subset=["outcome", "incentive", "agecat", "distance"])
g = grid(distance=[2.0], agecat=["18 to 35"], incentive=[1])

# counterfactual predictions and their difference, by hand
pt = sp.predictions(mod, newdata=g.assign(incentive=1))["estimate"].iloc[0]
pc = sp.predictions(mod, newdata=g.assign(incentive=0))["estimate"].iloc[0]
print(pt - pc)

sec6_1_1_rd = tab(sp.comparisons(mod, "incentive", newdata=g))
sec6_1_2_ratio = tab(sp.comparisons(mod, "incentive", newdata=g, comparison="ratio"))
print(sp.comparisons(mod, "incentive", newdata=g))
print(sp.comparisons(mod, "incentive", newdata=g, comparison="ratio"))

# lift: (p1 - p0) / p0, from the two counterfactual predictions
both = sp.predictions(mod, newdata=grid(distance=[2.0, 2.0], agecat=["18 to 35"] * 2,
                                        incentive=[0, 1]))
sec6_1_2_lift = tab(sp.hypotheses(both, "(b2 - b1) / b1 = 0"))
print(sp.hypotheses(both, "(b2 - b1) / b1 = 0"))

# log odds ratio of the average counterfactual predictions (the book's lnor function)
sec6_1_2_lnor = tab(sp.avg_comparisons(mod, "incentive", comparison="lnoravg"))
print(sp.avg_comparisons(mod, "incentive", comparison="lnoravg"))

# %% [markdown]
# ## 6.2 — Predictors
#
# ### 6.2.1 — Focal variables
#
# A binary predictor in the other direction (from 1 to 0), a categorical
# predictor, and a numeric predictor changed in several ways.

# %%
sec6_2_1_1_rev = tab(sp.comparisons(mod, {"incentive": (1, 0)}, newdata=g))
print(sp.comparisons(mod, {"incentive": (1, 0)}, newdata=g))

try:
    cmp_age = sp.comparisons(mod, "agecat", newdata=g)
    sec6_2_1_2_agecat = tab(cmp_age)
    print(cmp_age)
except Exception as e:
    print("sp.comparisons(mod, 'agecat', newdata=<one-row grid>) fails:", e)

# %%
sec6_2_1_3_distance = tab(sp.comparisons(mod, "distance", newdata=g))
sec6_2_1_3_d5 = tab(sp.comparisons(mod, {"distance": 5}, newdata=g))
sec6_2_1_3_sd = tab(sp.comparisons(mod, {"distance": "sd"}, newdata=g))
sec6_2_1_3_0to3 = tab(sp.comparisons(mod, {"distance": (0, 3)}, newdata=g))
sec6_2_1_3_iqr = tab(sp.comparisons(mod, {"distance": "iqr"}, newdata=g))
sec6_2_1_3_minmax = tab(sp.comparisons(mod, {"distance": "minmax"}, newdata=g))
for v in [1, 5, "sd", (0, 3), "iqr", "minmax"]:
    print(sp.comparisons(mod, {"distance": v}, newdata=g)[["contrast", "estimate", "std_error"]])

# %% [markdown]
# Cross-comparison: the incentive from 0 to 1 and distance from 2 to 3 at the
# same time.

# %%
lo_hi = sp.predictions(mod, newdata=grid(distance=[2.0, 3.0], agecat=["18 to 35"] * 2,
                                         incentive=[0, 1]))
sec6_2_1_4_cross = tab(sp.hypotheses(lo_hi, "b2 - b1 = 0"))
print(sp.hypotheses(lo_hi, "b2 - b1 = 0"))

# %% [markdown]
# ### 6.2.2 — Adjustment variables
#
# The effect of the incentive for every participant (the first four shown),
# then on an interesting grid (each age category, distance at its mean), on
# the mean/mode profile and on the balanced grid.

# %%
cmp = sp.comparisons(mod, "incentive")
sec6_2_2_1_unit = tab(cmp, rows=range(4))
print(cmp[["estimate", "std_error"]].head(4))
print(sp.comparisons(mod).shape)
fig, axes = plt.subplots(1, 4, figsize=(12, 2.5))
for ax, ((term, contrast), d) in zip(axes, sp.comparisons(mod).groupby(["term", "contrast"])):
    ax.hist(d["estimate"], bins=30)
    ax.set_title(f"{term}: {contrast}", fontsize=9)
plt.show()

dm = used["distance"].mean()
g3 = grid(agecat=LEVELS, distance=[dm] * 3, incentive=[1] * 3)
sec6_2_2_2_grid = tab(sp.comparisons(mod, "incentive", newdata=g3))
print(sp.comparisons(mod, "incentive", newdata=g3))
gm = grid(distance=[dm], agecat=[used["agecat"].mode().iloc[0]],
          incentive=[used["incentive"].mode().iloc[0]])
sec6_2_2_3_mean = tab(sp.comparisons(mod, "incentive", newdata=gm))
print(sp.comparisons(mod, "incentive", newdata=gm))
balanced = grid(agecat=np.repeat(LEVELS, 2), incentive=[0, 1] * 3, distance=[dm] * 6)
cb = sp.comparisons(mod, "incentive", newdata=balanced)
sec6_2_2_4_balanced = tab(cb, rows=[0, 2, 4])   # the rows with incentive 0 and 1 are equal
print(cb)

# %% [markdown]
# ## 6.3 — Aggregation
#
# The average effect of the incentive, by age, and among the treated.

# %%
sec6_3_avg = tab(sp.avg_comparisons(mod, "incentive"))
print(sp.avg_comparisons(mod, "incentive"))
print(sp.comparisons(mod, "incentive")["estimate"].mean())
sec6_3_by_agecat = tab(sp.avg_comparisons(mod, "incentive", by="agecat"))
print(sp.avg_comparisons(mod, "incentive", by="agecat"))
sec6_3_att = tab(sp.avg_comparisons(mod, "incentive", newdata=used[used["incentive"] == 1]))
print(sp.avg_comparisons(mod, "incentive", newdata=used[used["incentive"] == 1]))

# %% [markdown]
# ### 6.3.1 — Average predictions vs. average comparisons
#
# Penguins: flipper length on body mass, with a slope for each species. The
# average prediction in each species' own rows differs from the average
# prediction when every penguin is assigned that species.

# %%
penguins = read("penguins")
print(penguins.groupby("species")[["body_mass_g", "flipper_length_mm"]].mean())
fit = sp.regress("flipper_length_mm ~ body_mass_g * C(species)", data=penguins)
sec6_3_1_lm = fit
sec6_3_1_by_species = tab(sp.avg_predictions(fit, by="species"))
print(sp.avg_predictions(fit, by="species"))
p = sp.avg_predictions(fit, variables="species", by="species")
sec6_3_1_cf = tab(p)
print(p)
print(np.diff(p["estimate"]))
sec6_3_1_seq = tab(sp.hypotheses(p, ["b2 - b1 = 0", "b3 - b2 = 0"]))
print(sp.hypotheses(p, ["b2 - b1 = 0", "b3 - b2 = 0"]))

# %% [markdown]
# ## 6.4 — Uncertainty
#
# Every average comparison with standard errors clustered by village. (HC3
# and the bootstrap of the book's table: see "Not covered".)

# %%
mod_cl = sp.logit("outcome ~ incentive * (C(agecat) + distance)", data=dat, cluster="village")
acl = sp.avg_comparisons(mod_cl)
sec6_4_cluster = tab(acl)
print(acl[["term", "contrast", "estimate", "std_error", "conf_low", "conf_high"]])

# %% [markdown]
# ## 6.5 — Test
#
# Is the effect of the incentive the same for the youngest and the oldest?

# %%
cmp = sp.avg_comparisons(mod, "incentive", by="agecat")
sec6_5_test = tab(sp.hypotheses(cmp, "b1 - b3 = 0"))
print(sp.hypotheses(cmp, "b1 - b3 = 0"))

# %% [markdown]
# ## 6.6 — Visualization
#
# The average risk difference by age, and the conditional risk difference
# along distance (age at its mode).

# %%
fig, axes = plt.subplots(1, 2, figsize=(10, 3))
axes[0].errorbar(range(3), cmp["estimate"], yerr=1.96 * cmp["std_error"], fmt="o")
axes[0].set(xticks=range(3), xticklabels=LEVELS, xlabel="Age", ylabel="Average risk difference")
xs = np.linspace(used["distance"].min(), used["distance"].max(), 50)
for a in LEVELS:
    q = sp.comparisons(mod, "incentive", newdata=grid(distance=xs, agecat=[a] * 50, incentive=[1] * 50))
    axes[1].plot(xs, q["estimate"], label=a)
axes[1].set(xlabel="distance", ylabel="Conditional risk difference")
axes[1].legend()
plt.show()

# %%
PARITY_NOTES = {
    "sec6_2_1_2_agecat": (
        "StatsPAI problem: sp.comparisons(mod, 'agecat', newdata=grid) raises "
        "'ValueError: need at least one array to concatenate' when the grid's agecat column "
        "holds a single value (here the book's one-row grid), although the fitted factor has "
        "three levels: the levels are taken from newdata, not from the model (with two "
        "levels in the grid it runs, but contrasts them with the grid's first level instead "
        "of the reference '<18'). Stata: "
        "margins, dydx(agecat) at(...) gives 0.0036 (0.0294) and 0.0359 (0.0294)."),
    "sec6_2_1_3_sd": (
        "StatsPAI problem: variables={'distance': 'sd'} takes the mean and standard deviation "
        "from newdata, not from the estimation sample as marginaleffects does; on the book's "
        "one-row grid the standard deviation is NaN and so is the estimate. Stata (mean +/- "
        "sd/2 of the estimation sample, 2.0145 +/- 0.6341): -0.03508 (0.00867)."),
    "sec6_2_1_3_iqr": (
        "StatsPAI problem: 'iqr' takes the quartiles of newdata, not of the estimation "
        "sample; on a one-row grid both quartiles are the grid's value and StatsPAI returns "
        "0 with standard error 0, without a warning. Stata (quartiles of the estimation "
        "sample, R's type 7): -0.04834 (0.01184)."),
    "sec6_2_1_3_minmax": (
        "StatsPAI problem: 'minmax' takes the range of newdata, not of the estimation "
        "sample; on a one-row grid it returns 0 with standard error 0, without a warning. "
        "Stata (0.0329 to 5.1916): -0.15001 (0.03864)."),
}
