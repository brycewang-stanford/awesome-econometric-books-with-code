# %% [markdown]
# # Chapter 14. Outcome Regression and Standardization
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Outcome Regression and Standardization](https://brycewang-stanford.github.io/statspai-book/chapters/14-outcome-regression.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/14-outcome-regression.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# nh = sp.load_dataset("nhefs").dropna(subset=["wt82_71"])
# x = ["sex", "race", "age", "I(age**2)", "C(education)", "smokeintensity",
#      "I(smokeintensity**2)", "smokeyrs", "I(smokeyrs**2)", "C(exercise)",
#      "C(active)", "wt71", "I(wt71**2)", "qsmk:smokeintensity"]
# fit = sp.regress("wt82_71 ~ qsmk + " + " + ".join(x), nh)
# for q, who in [(1, "everyone"), (0, "nobody")]:
#     print(f"if {who} had quit: {fit.predict(nh.assign(qsmk=q)).mean():.1f} kg")
# gc = sp.g_computation(nh, y="wt82_71", treat="qsmk", covariates=x, n_boot=1000, seed=14)
# print(f"average effect: {gc.estimate:.1f} kg ({gc.ci[0]:.1f} to {gc.ci[1]:.1f})")
# print(f"coefficient on qsmk: {fit.params['qsmk']:.1f}")
# ```

# %%
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import patsy
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN = "#2a9d6f"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## The question: what if everyone had quit smoking?

# %%
nhefs = sp.load_dataset("nhefs")
nh = nhefs[nhefs.wt82_71.notna()].copy()
nh["qsmk"] = nh.qsmk.astype(int)

crude = sp.regress("wt82_71 ~ qsmk", nh, robust="hc2")
print(f"{len(nh):,} people, {nh.qsmk.sum()} quit")
print(f"mean change: {nh.wt82_71[nh.qsmk == 1].mean():.2f} kg (quit), "
      f"{nh.wt82_71[nh.qsmk == 0].mean():.2f} kg (did not)")
print(f"difference : {crude.params['qsmk']:.2f} kg, standard error {crude.std_errors['qsmk']:.2f}")

# %%
# Figure: Mean weight change by age group, for people who quit and people who did not.
nh["age_group"] = pd.cut(nh.age, [24, 34, 44, 54, 64, 74],
                         labels=["25-34", "35-44", "45-54", "55-64", "65-74"])
by_age = (nh.groupby(["age_group", "qsmk"], observed=True).wt82_71
          .agg(["mean", "size"]).reset_index())

fig, ax = plt.subplots(figsize=(8, 3.6))
for q, colour, name in [(0, ORANGE, "did not quit"), (1, BLUE, "quit")]:
    g = by_age[by_age.qsmk == q]
    ax.plot(range(5), g["mean"], color=colour, lw=1.6, zorder=1)
    ax.scatter(range(5), g["mean"], s=g["size"] * 1.2, color=colour, zorder=2,
               edgecolor="white", linewidth=1)
    ax.text(-0.05, g["mean"].iloc[0] + (1.0 if q else -1.3), name, color=colour, fontsize=9, va="center")
ax.axhline(0, color="#bbbbbb", lw=0.8)
ax.set_xticks(range(5))
ax.set_xticklabels(by_age.age_group.unique())
ax.set_xlim(-0.4, 5.1)
ax.set_xlabel("age in 1971")
ax.set_ylabel("mean weight change, kg")
fig.tight_layout()
plt.show()

print(nh.groupby("qsmk").age_group.value_counts(normalize=True).unstack().round(2).to_string())

# %% [markdown]
# ## The target trial: randomize quitting within levels of the confounders

# %% [markdown]
# ### One hundred smokers by hand

# %%
cells = pd.DataFrame({
    "age": ["older", "older", "younger", "younger"],
    "quit": [1, 0, 1, 0],
    "people": [30, 30, 10, 30],
    "mean_gain": [3.0, 1.0, 6.0, 2.0],
})
cells


# %%
def wmean(d):
    return np.average(d.mean_gain, weights=d.people)

crude_100 = wmean(cells[cells.quit == 1]) - wmean(cells[cells.quit == 0])

effect = cells.pivot(index="age", columns="quit", values="mean_gain")
effect = effect[1] - effect[0]                               # 2 kg and 4 kg
everyone = cells.groupby("age").people.sum()                 # 60 and 40
quitters = cells[cells.quit == 1].set_index("age").people    # 30 and 10

print(f"crude difference                     : {crude_100:.2f} kg")
print(f"standardized to all 100 (ATE)        : {np.average(effect, weights=everyone):.2f} kg")
print(f"standardized to the 40 quitters (ATT): {np.average(effect, weights=quitters):.2f} kg")

# %% [markdown]
# ### The same answer as weighting

# %%
cells["p_treatment_received"] = [0.50, 0.50, 0.25, 0.75]
cells["weight"] = 1 / cells.p_treatment_received
cells["weighted_people"] = cells.people * cells.weight

ipw = {q: np.average(g.mean_gain, weights=g.weighted_people) for q, g in cells.groupby("quit")}
print(cells.to_string(index=False))
print(f"\nweighted mean if quit {ipw[1]:.2f}, if not {ipw[0]:.2f}, difference {ipw[1] - ipw[0]:.2f}")

# %%
# Figure: The four cells of the 100 smokers.
fig, ax = plt.subplots(figsize=(8, 3.4))
xpos = {"older": 0, "younger": 1}
for _, c in cells.iterrows():
    colour = BLUE if c.quit else ORANGE
    ax.scatter(xpos[c.age], c.mean_gain, s=c.people * 22, color=colour, zorder=3,
               edgecolor="white", linewidth=1.2)
    ax.text(xpos[c.age] + 0.1, c.mean_gain, f"{c.people} people", fontsize=8.5,
            color=colour, va="center")
for age, x in xpos.items():
    y0 = cells[(cells.age == age) & (cells.quit == 0)].mean_gain.iloc[0]
    y1 = cells[(cells.age == age) & (cells.quit == 1)].mean_gain.iloc[0]
    ax.annotate("", xy=(x - 0.07, y1 - 0.25), xytext=(x - 0.07, y0 + 0.25),
                arrowprops=dict(arrowstyle="->", color=INK, lw=1.2))
    ax.text(x - 0.11, (y0 + y1) / 2, f"+{y1 - y0:.0f} kg", ha="right", va="center",
            fontsize=9, color=INK)
for q, colour, name in [(1, BLUE, "all quitters: 3.75"), (0, ORANGE, "all others: 1.50")]:
    m = wmean(cells[cells.quit == q])
    ax.axhline(m, color=colour, lw=1.1, ls="--", zorder=1)
    ax.text(1.72, m + 0.12, name, color=colour, fontsize=8.5, ha="right")
ax.set_xticks([0, 1])
ax.set_xticklabels(["older (60)", "younger (40)"])
ax.set_xlim(-0.5, 1.75)
ax.set_ylim(0, 7)
ax.set_ylabel("mean weight gain, kg")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### One real stratification

# %%
strata = nh.groupby(["age_group", "qsmk"], observed=True).wt82_71.mean().unstack()
strata["effect"] = strata[1] - strata[0]
strata["share of everyone"] = nh.age_group.value_counts(normalize=True).sort_index()
strata["share of quitters"] = nh.age_group[nh.qsmk == 1].value_counts(normalize=True).sort_index()
print(strata.round(3).to_string())
print(f"\nstandardized by age, ATE: {np.average(strata.effect, weights=strata['share of everyone']):.2f} kg")
print(f"standardized by age, ATT: {np.average(strata.effect, weights=strata['share of quitters']):.2f} kg")

# %% [markdown]
# ## What replaces randomization: conditional exchangeability and a correct outcome model

# %% [markdown]
# ### There are more cells than people

# %%
grid = nh.copy()
grid["age4"] = pd.cut(grid.age, [0, 34, 44, 54, 100], labels=False)
for v in ["smokeintensity", "smokeyrs", "wt71"]:
    grid[v + "3"] = pd.qcut(grid[v], 3, labels=False, duplicates="drop")
order = ["sex", "age4", "race", "education", "exercise", "active",
         "smokeintensity3", "smokeyrs3", "wt713"]

rows = []
for k in range(1, len(order) + 1):
    g = grid.groupby(order[:k]).qsmk.agg(["size", "sum"])
    usable = (g["sum"] > 0) & (g["sum"] < g["size"])       # has quitters and non-quitters
    rows.append({"covariates": k, "added": order[k - 1],
                 "possible cells": int(np.prod([grid[v].nunique() for v in order[:k]])),
                 "cells with anyone": len(g),
                 "cells with both groups": int(usable.sum()),
                 "people in those cells": g["size"][usable].sum() / len(grid)})
cell_table = pd.DataFrame(rows).set_index("covariates")
cell_table.round(2)

# %%
# Figure: As covariates are added to the stratification, the number of possible cells grows by multiplication and the share of people who sit in a cell containing both...
fig, axes = plt.subplots(1, 2, figsize=(8, 3.3))
k = cell_table.index
axes[0].plot(k, cell_table["possible cells"], color=MUTED, lw=1.8, marker="o", ms=4)
axes[0].plot(k, cell_table["cells with both groups"], color=BLUE, lw=1.8, marker="o", ms=4)
axes[0].axhline(len(nh), color=INK, lw=0.9, ls=":")
axes[0].text(1, len(nh) * 1.25, "1,566 people", fontsize=8.5, color=INK)
axes[0].text(9.1, cell_table["possible cells"].iloc[-1], "possible", color=MUTED, fontsize=8.5, va="center")
axes[0].text(9.1, cell_table["cells with both groups"].iloc[-1], "usable", color=BLUE, fontsize=8.5, va="center")
axes[0].set_yscale("log")
axes[0].set_xlim(0.7, 10.6)
axes[0].set_ylabel("cells (log scale)")
axes[1].plot(k, 100 * cell_table["people in those cells"], color=BLUE, lw=1.8, marker="o", ms=4)
axes[1].set_ylim(0, 105)
axes[1].set_ylabel("% of people in a usable cell")
for ax in axes:
    ax.set_xticks(k)
    ax.set_xlabel("covariates in the stratification")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### A model fills the empty cells

# %% [markdown]
# ### What a wrong shape does

# %%
def curved_world(n=600, gap=1.6, curve=0.6, seed=14):
    """Outcome curved in x, treated shifted to the right by `gap`. True effect 1."""
    r = np.random.default_rng(seed)
    a = r.binomial(1, 0.5, n)
    x = r.normal(a * gap, 1)
    y = 1.0 * a + x + curve * x ** 2 + r.normal(0, 1, n)
    return pd.DataFrame({"y": y, "a": a, "x": x})

def standardize(formula, d, over=None, treatment="a"):
    """Fit the model, predict everyone in `over` under 1 and under 0, average."""
    fit = sp.regress(formula, d)
    over = d if over is None else over
    return (fit.predict(over.assign(**{treatment: 1}))
            - fit.predict(over.assign(**{treatment: 0}))).mean()

world = curved_world()
treated_w, untreated_w = world[world.a == 1], world[world.a == 0]
shapes = {"straight line in each group": "y ~ a * x",
          "with the square of x as well": "y ~ a * (x + I(x**2))"}
table = pd.DataFrame({
    name: [standardize(f, world, treated_w), standardize(f, world, untreated_w), standardize(f, world)]
    for name, f in shapes.items()
}, index=["effect on the treated", "effect on the untreated", "effect on everyone"]).T
print(f"crude difference: {treated_w.y.mean() - untreated_w.y.mean():.2f}; the truth is 1.00 in every column")
table.round(2)

# %%
# Figure: A simulated world in which treatment adds exactly 1 at every x (the two dotted curves are one unit apart).
straight = sp.regress("y ~ a * x", world)
xs = np.linspace(-3, 5, 200)

fig, ax = plt.subplots(figsize=(8, 3.8))
for a, colour, name in [(0, ORANGE, "untreated"), (1, BLUE, "treated")]:
    g = world[world.a == a]
    ax.scatter(g.x, g.y, s=9, color=colour, alpha=0.35, linewidth=0)
    ax.plot(xs, a + xs + 0.6 * xs ** 2, color=colour, lw=1.1, ls=":")
    line = straight.predict(pd.DataFrame({"a": a, "x": xs}))
    inside = (xs >= g.x.quantile(0.02)) & (xs <= g.x.quantile(0.98))
    ax.plot(xs, line, color=colour, lw=1, alpha=0.55)
    ax.plot(xs[inside], np.asarray(line)[inside], color=colour, lw=2.6)
at = 3.6
guess = float(np.asarray(straight.predict(pd.DataFrame({"a": [0], "x": [at]})))[0])
ax.annotate("", xy=(at, guess + 0.2), xytext=(at, at + 0.6 * at ** 2 - 0.2),
            arrowprops=dict(arrowstyle="<->", color=INK, lw=1))
ax.text(at + 0.1, 7.2, "the untreated line\nis this far below\nthe untreated truth", fontsize=8.5,
        color=INK, va="center")
ax.text(2.2, -1.6, "untreated line, extended to where the treated are", color=ORANGE, fontsize=8.5)
ax.set_ylim(-3, 22)
ax.set_xlim(-3, 5.6)
ax.set_xlabel("covariate x")
ax.set_ylabel("outcome")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Doing it by hand: standardization: predict under each treatment, then average

# %% [markdown]
# ### One covariate, so that it can be drawn

# %%
age_fit = sp.regress("wt82_71 ~ qsmk * age", nh)
nh["if_quit_age"] = age_fit.predict(nh.assign(qsmk=1))
nh["if_not_age"] = age_fit.predict(nh.assign(qsmk=0))
age_effect = (nh.if_quit_age - nh.if_not_age).mean()

print(age_fit.params.round(3).to_string())
print(f"\nmean prediction if everyone quit: {nh.if_quit_age.mean():.2f} kg")
print(f"mean prediction if nobody quit  : {nh.if_not_age.mean():.2f} kg")
print(f"standardized difference         : {age_effect:.2f} kg")

# %%
sample = nh.sample(70, random_state=14).sort_values("age").sample(frac=1, random_state=3)
ages = np.array([25, 74])

# %% [markdown]
# ### All nine covariates

# %%
formula = ("wt82_71 ~ qsmk + sex + race + age + I(age**2) + C(education)"
           " + smokeintensity + I(smokeintensity**2) + smokeyrs + I(smokeyrs**2)"
           " + C(exercise) + C(active) + wt71 + I(wt71**2) + qsmk:smokeintensity")
fit = sp.regress(formula, nh)

nh["if_quit"] = fit.predict(nh.assign(qsmk=1))       # step 2, treatment set to 1
nh["if_not"] = fit.predict(nh.assign(qsmk=0))        # step 2, treatment set to 0
nh[["qsmk", "age", "smokeintensity", "wt82_71", "if_quit", "if_not"]].head(6).round(2)

# %%
ate = nh.if_quit.mean() - nh.if_not.mean()
print(f"if everyone had quit: {nh.if_quit.mean():.3f} kg")
print(f"if nobody had quit  : {nh.if_not.mean():.3f} kg")
print(f"difference          : {ate:.3f} kg")

# %%
y_frame, X_frame = patsy.dmatrices(formula, nh, return_type="dataframe")
y, X = y_frame.to_numpy().ravel(), X_frame.to_numpy()
design = X_frame.design_info
X1 = np.asarray(patsy.build_design_matrices([design], nh.assign(qsmk=1))[0])
X0 = np.asarray(patsy.build_design_matrices([design], nh.assign(qsmk=0))[0])

beta = np.linalg.lstsq(X, y, rcond=None)[0]            # step 1
print(f"{X.shape[1]} coefficients; standardized difference: {(X1 @ beta).mean() - (X0 @ beta).mean():.6f}")

# %% [markdown]
# ### When the coefficient is the effect, and when it is not

# %%
no_product = sp.regress(formula.replace(" + qsmk:smokeintensity", ""), nh, robust="hc1")
b_q, b_qs = fit.params["qsmk"], fit.params["qsmk:smokeintensity"]

print("model without the product term")
print(f"  coefficient on qsmk          : {no_product.params['qsmk']:.4f}")
print(f"  standardized difference      : {standardize(formula.replace(' + qsmk:smokeintensity', ''), nh, treatment='qsmk'):.4f}")
print("model with the product term")
print(f"  coefficient on qsmk          : {b_q:.4f}")
print(f"  coefficient on the product   : {b_qs:.4f}")
print(f"  mean cigarettes a day        : {nh.smokeintensity.mean():.2f}")
print(f"  {b_q:.4f} + {b_qs:.4f} x {nh.smokeintensity.mean():.2f} = {b_q + b_qs * nh.smokeintensity.mean():.4f}")

# %%
# Figure: The model's effect of quitting for each of the 1,566 people, against the number of cigarettes they smoked a day in 1971.
fig, ax = plt.subplots(figsize=(8, 3.5))
jitter = np.random.default_rng(1).uniform(-0.4, 0.4, len(nh))
ax.scatter(nh.smokeintensity + jitter, nh.if_quit - nh.if_not, s=8, color=BLUE, alpha=0.25, linewidth=0)
xs = np.array([0, 82])
ax.plot(xs, b_q + b_qs * xs, color=BLUE, lw=1)
ax.scatter([0], [b_q], color=ORANGE, s=45, zorder=3)
ax.annotate("coefficient on qsmk: 2.56\n(nobody smokes zero)", xy=(0, b_q), xytext=(6, 1.75),
            fontsize=8.5, color=ORANGE, arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
ax.axhline(ate, color=INK, lw=1, ls=":")
ax.text(82, ate - 0.13, f"average over everyone: {ate:.2f}", fontsize=8.5, color=INK, ha="right", va="top")
ax.set_xlim(-3, 84)
ax.set_ylim(1.5, 6.6)
ax.set_xlabel("cigarettes a day in 1971")
ax.set_ylabel("predicted effect of quitting, kg")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Whose effect

# %%
arrows = nh.if_quit - nh.if_not
print(f"everyone (ATE)                 : {arrows.mean():.3f}")
print(f"those who quit (ATT)           : {arrows[nh.qsmk == 1].mean():.3f}")
print(f"those who did not (ATC)        : {arrows[nh.qsmk == 0].mean():.3f}")
print(f"cigarettes a day: quitters {nh.smokeintensity[nh.qsmk == 1].mean():.1f}, others {nh.smokeintensity[nh.qsmk == 0].mean():.1f}")

# %% [markdown]
# ### A standard error

# %%
delta = X1 - X0                                        # each person's arrow, as a row of regressors

def standardized_effect(rows):
    b = np.linalg.lstsq(X[rows], y[rows], rcond=None)[0]
    return (delta[rows] @ b).mean()

draw = np.random.default_rng(14)
boot = np.array([standardized_effect(draw.integers(0, len(y), len(y))) for _ in range(1000)])
se_boot = boot.std(ddof=1)
lo_boot, hi_boot = np.percentile(boot, [2.5, 97.5])
print(f"estimate {standardized_effect(np.arange(len(y))):.3f}, bootstrap SE {se_boot:.3f}, "
      f"95% interval {lo_boot:.2f} to {hi_boot:.2f}")

# %%
# Figure: Estimates of the effect of quitting on weight change from the same 1,566 people, with 95 per cent intervals.
ps_formula = formula.replace("wt82_71 ~ qsmk + ", "qsmk ~ ").replace(" + qsmk:smokeintensity", "")
ps = np.asarray(sp.logit(ps_formula, nh).predict(nh))
w = np.where(nh.qsmk == 1, nh.qsmk.mean() / ps, (1 - nh.qsmk.mean()) / (1 - ps))
ipw_fit = sp.regress("wt82_71 ~ qsmk", nh.assign(w=w), weights="w", robust="hc2")

estimates = pd.DataFrame([
    ("difference in means", crude.params["qsmk"], crude.std_errors["qsmk"]),
    ("regression coefficient, no product term", no_product.params["qsmk"], no_product.std_errors["qsmk"]),
    ("standardization, bootstrap", ate, se_boot),
    ("inverse probability weighting", ipw_fit.params["qsmk"], ipw_fit.std_errors["qsmk"]),
], columns=["method", "estimate", "se"]).set_index("method")

fig, ax = plt.subplots(figsize=(8, 3))
for i, (name, r) in enumerate(estimates.iloc[::-1].iterrows()):
    colour = MUTED if name == "difference in means" else BLUE
    ax.plot([r.estimate - 1.96 * r.se, r.estimate + 1.96 * r.se], [i, i], color=colour, lw=2)
    ax.scatter(r.estimate, i, color=colour, s=45, zorder=3)
    ax.text(r.estimate, i + 0.28, f"{r.estimate:.2f}", ha="center", fontsize=8.5, color=colour)
ax.set_yticks(range(len(estimates)))
ax.set_yticklabels(estimates.index[::-1])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.5, len(estimates) - 0.3)
ax.set_xlabel("effect of quitting on weight change, kg")
fig.tight_layout()
plt.show()
print(estimates.round(3).to_string())

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.g_computation and sp.margins; teffects ra and margins; avg_comparisons

# %% [markdown]
# ### A continuous outcome

# %%
covariates = ["sex", "race", "age", "I(age**2)", "C(education)",
              "smokeintensity", "I(smokeintensity**2)", "smokeyrs", "I(smokeyrs**2)",
              "C(exercise)", "C(active)", "wt71", "I(wt71**2)"]

gc = sp.g_computation(nh, y="wt82_71", treat="qsmk",
                      covariates=covariates + ["qsmk:smokeintensity"], n_boot=1000, seed=14)
print(f"g-computation, ATE: {gc.estimate:.4f}   bootstrap SE {gc.se:.4f}   "
      f"95% interval {gc.ci[0]:.2f} to {gc.ci[1]:.2f}")

# the same number from the fitted regression, with a delta-method standard error
fit_factor = sp.regress(formula.replace("qsmk", "C(qsmk)"), nh, robust="hc1")
print(sp.margins(fit_factor, data=nh, variables=["qsmk"]).round(4).to_string(index=False))

plain = sp.margins(sp.regress(formula.replace("qsmk", "C(qsmk)"), nh), data=nh, variables=["qsmk"])
print(f"delta-method SE without robust errors: {plain.se.iloc[0]:.4f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use nhefs14, clear
# regress wt82_71 i.qsmk##c.smokeintensity c.smokeintensity#c.smokeintensity ///
#     i.sex i.race c.age##c.age i.education c.smokeyrs##c.smokeyrs ///
#     i.exercise i.active c.wt71##c.wt71, vce(robust)
# margins, dydx(qsmk)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(marginaleffects)
#
# nh <- as.data.frame(read_dta("nhefs14.dta"))
# for (v in c("sex", "race", "education", "exercise", "active")) nh[[v]] <- factor(nh[[v]])
#
# fit <- lm(wt82_71 ~ qsmk * smokeintensity + I(smokeintensity^2) + sex + race +
#             age + I(age^2) + education + smokeyrs + I(smokeyrs^2) +
#             exercise + active + wt71 + I(wt71^2), data = nh)
# print(avg_comparisons(fit, variables = "qsmk", vcov = "HC1"), digits = 6)
# ```

# %%
ra = {e: sp.g_computation(nh, y="wt82_71", treat="qsmk", covariates=covariates,
                          estimand=e, by_arm=True, se_method="analytic")
      for e in ["ATE", "ATT"]}
for e, r in ra.items():
    print(f"{e}: {r.estimate:.6f}   SE {r.se:.6f}   95% interval {r.ci[0]:.4f} to {r.ci[1]:.4f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# teffects ra (wt82_71 i.sex i.race c.age##c.age i.education ///
#     c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
#     i.exercise i.active c.wt71##c.wt71) (qsmk)
# teffects ra (wt82_71 i.sex i.race c.age##c.age i.education ///
#     c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
#     i.exercise i.active c.wt71##c.wt71) (qsmk), atet
# ```

# %% [markdown]
# *R:*
#
# ```r
# # a separate regression in each arm: every term interacted with the treatment
# x <- wt82_71 ~ sex + race + age + I(age^2) + education + smokeintensity +
#   I(smokeintensity^2) + smokeyrs + I(smokeyrs^2) + exercise + active + wt71 + I(wt71^2)
# by_arm <- lm(update(x, . ~ qsmk * (.)), data = nh)
# ate <- avg_comparisons(by_arm, variables = "qsmk", vcov = "HC0")
# att <- avg_comparisons(by_arm, variables = "qsmk", vcov = "HC0", newdata = subset(nh, qsmk == 1))
# rbind(ATE = c(estimate = ate$estimate, se = ate$std.error), ATT = c(att$estimate, att$std.error))
#
# # add the variance that comes from averaging over a sample of people
# each <- comparisons(by_arm, variables = "qsmk", vcov = FALSE)$estimate
# c(ATE = sqrt(ate$std.error^2 + var(each) / nrow(nh)),
#   ATT = sqrt(att$std.error^2 + var(each[nh$qsmk == 1]) / sum(nh$qsmk)))
# ```

# %% [markdown]
# ### A binary outcome

# %%
print(nh.groupby("qsmk").death.agg(["size", "mean"]).round(3).to_string())

death_covariates = ["sex", "race", "age", "I(age**2)", "C(education)", "smokeintensity",
                    "smokeyrs", "C(exercise)", "C(active)", "wt71"]
death_formula = "death ~ qsmk + " + " + ".join(death_covariates)
logit = sp.logit(death_formula, nh)
crude_logit = sp.logit("death ~ qsmk", nh)
print(f"\nodds ratio, no covariates  : {np.exp(crude_logit.params['qsmk']):.3f}")
print(f"odds ratio, with covariates: {np.exp(logit.params['qsmk']):.3f}   "
      f"(coefficient {logit.params['qsmk']:.4f}, SE {logit.std_errors['qsmk']:.4f})")

# %%
risk_quit = np.asarray(logit.predict(nh.assign(qsmk=1))).mean()      # steps 2 and 3
risk_not = np.asarray(logit.predict(nh.assign(qsmk=0))).mean()
print(f"by hand: risk if everyone quit {risk_quit:.4f}, if nobody quit {risk_not:.4f}, "
      f"difference {risk_quit - risk_not:.4f}")

logit_factor = sp.logit(death_formula.replace("qsmk", "C(qsmk)"), nh)
print(sp.margins(logit_factor, data=nh, variables=["qsmk"]).round(4).to_string(index=False))

for contrast in ["difference", "ratio", "odds_ratio"]:
    r = sp.g_computation(nh, y="death", treat="qsmk", covariates=death_covariates,
                         outcome_model="logit", contrast=contrast, n_boot=500, seed=14)
    print(f"sp.g_computation, {contrast:<11}: {r.estimate:.4f}   "
          f"95% interval {r.ci[0]:.3f} to {r.ci[1]:.3f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# logit death i.qsmk i.sex i.race c.age##c.age i.education ///
#     smokeintensity smokeyrs i.exercise i.active wt71
# margins qsmk
# margins, dydx(qsmk)
# ```

# %% [markdown]
# *R:*
#
# ```r
# death_fit <- glm(death ~ qsmk + sex + race + age + I(age^2) + education + smokeintensity +
#                    smokeyrs + exercise + active + wt71, data = nh, family = binomial)
# summary(death_fit)$coefficients["qsmk", ]
# print(avg_predictions(death_fit, variables = "qsmk"), digits = 6)
# print(avg_comparisons(death_fit, variables = "qsmk"), digits = 6)
# ```

# %% [markdown]
# ## Asking the agent, and where agents go wrong: reporting a logit coefficient as the effect

# %% [markdown]
# ### Two strata by hand

# %%
strata2 = pd.DataFrame({"risk untreated": [0.1, 0.5], "risk treated": [0.5, 0.9]},
                       index=["low-risk half", "high-risk half"])
strata2.loc["everyone"] = strata2.mean()

def odds(p):
    return p / (1 - p)

strata2["risk difference"] = strata2["risk treated"] - strata2["risk untreated"]
strata2["risk ratio"] = strata2["risk treated"] / strata2["risk untreated"]
strata2["odds ratio"] = odds(strata2["risk treated"]) / odds(strata2["risk untreated"])
strata2.round(3)


# %%
# Figure: Why the odds ratio does not collapse.
def expit(v):
    return 1 / (1 + np.exp(-v))

def log_odds(p):
    return np.log(odds(p))

fig, ax = plt.subplots(figsize=(8, 3.9))
grid_x = np.linspace(-3.2, 3.2, 200)
ax.plot(grid_x, expit(grid_x), color="#bbbbbb", lw=1.5)
for col, colour, name in [("risk untreated", ORANGE, "untreated"), ("risk treated", BLUE, "treated")]:
    p = strata2[col].iloc[:2].to_numpy()
    ax.plot(log_odds(p), p, color=colour, lw=1.3, ls="--")
    ax.scatter(log_odds(p), p, color=colour, s=50, zorder=3)
    mid = p.mean()
    ax.scatter(log_odds(p).mean(), mid, color=colour, s=60, zorder=4, marker="D", edgecolor="white")
    ax.plot([log_odds(p).mean(), log_odds(mid)], [mid, mid], color=colour, lw=1, ls=":")
    ax.scatter(log_odds(mid), mid, facecolor="white", edgecolor=colour, s=45, zorder=4, linewidth=1.6)
ax.text(-2.3, 0.06, "low-risk,\nuntreated", color=ORANGE, fontsize=8.5, ha="right", va="top")
ax.text(0.12, 0.47, "high-risk, untreated", color=ORANGE, fontsize=8.5, va="top")
ax.text(-0.12, 0.54, "low-risk, treated", color=BLUE, fontsize=8.5, ha="right")
ax.text(2.3, 0.86, "high-risk,\ntreated", color=BLUE, fontsize=8.5, va="top")
ax.text(-1.3, 0.33, "everyone, untreated: 0.30", color=ORANGE, fontsize=8.5, ha="right")
ax.text(1.3, 0.66, "everyone, treated: 0.70", color=BLUE, fontsize=8.5, ha="left")
ax.annotate("", xy=(log_odds(0.7), 0.04), xytext=(log_odds(0.3), 0.04),
            arrowprops=dict(arrowstyle="<->", color=INK, lw=1))
ax.text(0, 0.065, "log 5.44 between the open circles", ha="center", fontsize=8.5, color=INK)
ax.annotate("", xy=(log_odds(0.5), 0.96), xytext=(log_odds(0.1), 0.96),
            arrowprops=dict(arrowstyle="<->", color=MUTED, lw=1))
ax.text(-1.1, 0.9, "log 9 for each half", ha="center", fontsize=8.5, color=MUTED)
ax.set_xlabel("log-odds")
ax.set_ylabel("risk")
ax.set_xlim(-3.2, 3.2)
ax.set_ylim(0, 1)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The errors, and what to ask for

# %% [markdown]
# ## Against the experimental benchmark: the NSW experiment and a known-truth simulation

# %%
panel = sp.load_dataset("lalonde_panel")
earnings = (panel.pivot(index="id", columns="year", values="re")
            .rename(columns={1975: "re75", 1978: "re78"}))
people = panel[panel.year == 1975].drop(columns=["year", "re"]).merge(earnings, on="id")

nsw = people[(people["sample"] == 1) & (people.dwincl == 1)]
trained = nsw[nsw.treated == 1].assign(treat=1)
controls = nsw[nsw.treated == 0].assign(treat=0)
psid = people[people["sample"] == 3].assign(treat=0)
cps = people[people["sample"] == 2].assign(treat=0)

experiment = sp.regress("re78 ~ treat", pd.concat([trained, controls]), robust="hc2")
benchmark, benchmark_se = experiment.params["treat"], experiment.std_errors["treat"]
print(f"simulated data: {panel.attrs['simulated']}")
print(f"trained {len(trained)}, randomized controls {len(controls)}, PSID {len(psid):,}, CPS {len(cps):,}")
print(f"experimental estimate: {benchmark:,.0f} dollars, standard error {benchmark_se:,.0f}")

# %%
x_nsw = ["age", "educ", "black", "hisp", "married", "nodegree", "re74", "re75"]
squares = ["I(age**2)", "I(educ**2)", "I(re74**2)", "I(re75**2)"]

def att_by_regression(treated_rows, comparison_rows, covariates):
    d = pd.concat([treated_rows.assign(treat=1), comparison_rows.assign(treat=0)])
    r = sp.g_computation(d, y="re78", treat="treat", covariates=covariates,
                         estimand="ATT", by_arm=True, se_method="analytic")
    return r.estimate, r.se

rows = []
for comparison_name, comparison in [("PSID", psid), ("CPS", cps)]:
    for who, treated_rows in [("trained", trained), ("randomized controls", controls)]:
        raw = treated_rows.re78.mean() - comparison.re78.mean()
        for spec, covs in [("linear", x_nsw), ("with squares", x_nsw + squares)]:
            est, se = att_by_regression(treated_rows, comparison, covs)
            rows.append({"comparison group": comparison_name, "in place of the treated": who,
                         "model": spec, "difference in means": raw, "standardized": est, "se": se})
nsw_table = pd.DataFrame(rows)
nsw_table.round(0)

# %%
# Figure: Standardized estimates of the effect of NSW training from survey comparison groups, with 95 per cent intervals.
fig, axes = plt.subplots(1, 2, figsize=(8, 3.6), sharey=True)
for ax, who, target in [(axes[0], "trained", benchmark), (axes[1], "randomized controls", 0.0)]:
    part = nsw_table[nsw_table["in place of the treated"] == who].reset_index(drop=True)
    if who == "trained":
        ax.axvspan(benchmark - 1.96 * benchmark_se, benchmark + 1.96 * benchmark_se, color=GREEN, alpha=0.13)
    ax.axvline(target, color=GREEN, lw=1.8)
    for i, r in part.iterrows():
        yy = len(part) - 1 - i
        ax.plot([r.standardized - 1.96 * r.se, r.standardized + 1.96 * r.se], [yy, yy], color=BLUE, lw=2)
        ax.scatter(r.standardized, yy, color=BLUE, s=42, zorder=3)
    ax.set_yticks(range(len(part)))
    ax.set_yticklabels((part["comparison group"] + ", " + part["model"])[::-1])
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-0.6, len(part) - 0.4)
    ax.set_xlim(-2600, 3600)
    ax.set_xlabel("dollars of 1978 earnings")
    ax.set_title("the trained men" if who == "trained" else "placebo: the randomized controls",
                 fontsize=9.5, color=INK, loc="left")
axes[0].text(benchmark + 90, 3.42, "experiment", color=GREEN, fontsize=8.5)
axes[1].text(90, 3.42, "zero", color=GREEN, fontsize=8.5)
fig.tight_layout()
plt.show()

# %%
est, se = att_by_regression(trained, psid, x_nsw)
print(f"trained against PSID, linear: ATT {est:.4f}, standard error {se:.4f}")
print(f"1978 earnings: trained {trained.re78.mean():,.0f}, randomized controls {controls.re78.mean():,.0f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use nsw14, clear
# teffects ra (re78 age educ black hisp married nodegree re74 re75) (treat), atet
# ```

# %% [markdown]
# *R:*
#
# ```r
# nsw <- as.data.frame(read_dta("nsw14.dta"))
# covs <- c("age", "educ", "black", "hisp", "married", "nodegree", "re74", "re75")
# untreated <- lm(reformulate(covs, "re78"), data = subset(nsw, treat == 0))
# men <- subset(nsw, treat == 1)
# c(without_training = mean(predict(untreated, men)), earned = mean(men$re78),
#   ATT = mean(men$re78 - predict(untreated, men)))
# ```

# %% [markdown]
# ### The same calculation as a decomposition

# %%
both_groups = pd.concat([trained, psid])
parts = {}
for whose, reference in [("PSID men's coefficients", 0), ("trained men's coefficients", 1)]:
    r = sp.oaxaca(both_groups, y="re78", group="treat", x=x_nsw, reference=reference)
    parts[whose] = {"gap": r.overall["gap"], "explained": r.overall["explained"],
                    "unexplained": r.overall["unexplained"]}
pd.DataFrame(parts).T.round(0)


# %% [markdown]
# ### A simulation where the truth is known

# %%
def regression_adjustment(d):
    """Standardized effect from a straight-line model in each arm, with NumPy."""
    Z = np.column_stack([np.ones(len(d)), d.x1, d.x2])
    t = d.treatment.to_numpy() == 1
    b1 = np.linalg.lstsq(Z[t], d.y.to_numpy()[t], rcond=None)[0]
    b0 = np.linalg.lstsq(Z[~t], d.y.to_numpy()[~t], rcond=None)[0]
    return (Z @ (b1 - b0)).mean()

sim = []
for hidden in [None, 0.5]:
    for strength in [0, 0.5, 1, 1.5, 2, 2.5, 3]:
        for seed in range(200):
            d = sp.dgp_observational(n=1000, effect=0.5, confounding=strength,
                                     hidden_confounding=hidden, seed=seed)
            sim.append({"hidden": "none" if hidden is None else "0.5", "confounding": strength,
                        "difference in means": d.y[d.treatment == 1].mean() - d.y[d.treatment == 0].mean(),
                        "standardized": regression_adjustment(d)})
sim = pd.DataFrame(sim)
summary = sim.groupby(["hidden", "confounding"])[["difference in means", "standardized"]].mean()
summary.loc[pd.IndexSlice[:, [0, 1, 3]], :].round(3)

# %%
# Figure: Average estimate over 200 simulated samples of 1,000, as the measured confounder drives treatment more strongly.
fig, axes = plt.subplots(1, 2, figsize=(8, 3.4), sharey=True)
for ax, hidden, title in [(axes[0], "none", "all confounders measured"),
                          (axes[1], "0.5", "one confounder not measured")]:
    part = sim[sim.hidden == hidden].groupby("confounding")
    ax.axhline(0.5, color=GREEN, lw=1.8)
    ax.plot(part["difference in means"].mean(), color=ORANGE, lw=2, marker="o", ms=4)
    ax.plot(part["standardized"].mean(), color=BLUE, lw=2, marker="o", ms=4)
    ax.fill_between(part["standardized"].mean().index, part["standardized"].quantile(0.025),
                    part["standardized"].quantile(0.975), color=BLUE, alpha=0.15, linewidth=0)
    ax.set_title(title, fontsize=9.5, color=INK, loc="left")
    ax.set_xlabel("strength of measured confounding")
axes[0].set_ylabel("average estimate")
axes[0].text(3, part["difference in means"].mean().iloc[-1] - 0.5, "difference\nin means", color=ORANGE,
             fontsize=8.5, ha="right", va="top")
axes[0].text(3, 0.29, "standardized", color=BLUE, fontsize=8.5, ha="right")
axes[0].text(1.25, 0.53, "truth", color=GREEN, fontsize=8.5)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: four cells, three questions
#
# A telephone quitline follows 200 smokers for a year. Of the 80 heavy
# smokers, 20 quit; of the 120 light smokers, 60 quit. Mean weight gain in
# kilograms is
#
# |               | quit | did not quit |
# |---------------|-----:|-------------:|
# | heavy smokers |    5 |            2 |
# | light smokers |    3 |            2 |
#
# Assume that within each row quitting was as good as random.
#
# \(a\) Compute the crude difference between all quitters and all others.
# (b) Standardize to all 200 people, to the 80 who quit and to the 120 who
# did not. (c) The crude difference equals one of the three. Is that a
# coincidence? (d) Compute the inverse probability weights of
# [Section](https://brycewang-stanford.github.io/statspai-book/chapters/10-target-trial.html#sec-target-trial) for the four cells and check that the weighted
# difference is the answer to one part of (b).

# %% [markdown]
# ### Compute: one coefficient for two effects
#
# An analyst fits a regression to the 200 people of [Exercise](https://brycewang-stanford.github.io/statspai-book/chapters/14-outcome-regression.html#exr-std-four-cells):
# weight gain on an indicator for quitting and an indicator for heavy
# smoking, with no product term. The chapter says that in such a model the
# coefficient on treatment equals the standardized effect.
#
# \(a\) Before running anything, which of 1.5, 1.8 and 2.0 do you expect?
# (b) Build the 200 rows, fit the model, and fit it again with the product
# term, standardizing each. (c) Explain the coefficient of the first model
# as a weighted average of 3 and 1.

# %%
quitline = pd.DataFrame({"heavy": [1, 1, 0, 0], "quit": [1, 0, 1, 0],
                         "people": [20, 60, 60, 60], "gain": [5.0, 2.0, 3.0, 2.0]})
callers = quitline.loc[quitline.index.repeat(quitline.people)]          # one row per person
one_slope = sp.regress("gain ~ quit + heavy", callers)
print(f"coefficient on quit, no product term: {one_slope.params['quit']:.4f}")
print(f"standardized from the same model    : {standardize('gain ~ quit + heavy', callers, treatment='quit'):.4f}")
print(f"standardized, with the product term : {standardize('gain ~ quit * heavy', callers, treatment='quit'):.4f}")

p_quit = callers.groupby("heavy").quit.mean()
ols_weight = callers.groupby("heavy").size() * p_quit * (1 - p_quit)
print("weights on light and heavy:", (ols_weight / ols_weight.sum()).round(3).tolist())

# %% [markdown]
# ### Which assumption fails?
#
# The chapter rests on conditional exchangeability, positivity and a
# correctly specified outcome model. For each story about the NHEFS analysis
# of weight change, say which of the three fails, if any, whether the
# standardized estimate is biased, and whether anything in the output would
# show it.
#
# \(a\) Nobody who smoked more than 60 cigarettes a day kept smoking: all
# such people in the file quit.
#
# \(b\) Some people quit because a doctor had found an illness that also
# makes people lose weight. The illness is not in the file.
#
# \(c\) Weight gain falls with age along a curve, and the model has age as a
# straight line. Quitters and non-quitters have the same age distribution.
#
# \(d\) The same curve and the same straight-line model, but quitters are
# on average ten years older.

# %% [markdown]
# ### Compute: two shortcuts
#
# \(a\) The chapter says that centring the covariate in a product term
# makes the coefficient on treatment equal the average of the arrows. Refit
# the nine-covariate model `formula` with `qsmk` multiplied by
# `smokeintensity` minus its mean, and read the coefficient on `qsmk`. Then
# centre at the mean among the quitters instead. Which estimands are these?
#
# \(b\) The chapter warns against "predictions at the means". For the
# mortality model `logit`, compute the risk of death for one imaginary
# person who has the mean of every column of the design matrix, with `qsmk`
# set to 1 and to 0, and compare with the standardized risks `risk_quit`
# and `risk_not`. Why does the first shortcut work and the second fail?

# %%
for name, centre in [("everyone", nh.smokeintensity.mean()),
                     ("the quitters", nh.smokeintensity[nh.qsmk == 1].mean())]:
    centred = sp.regress(formula.replace("qsmk:smokeintensity", "qsmk:cigs_c"),
                         nh.assign(cigs_c=nh.smokeintensity - centre))
    print(f"centred at the mean of {name:<12} ({centre:.2f}): coefficient on qsmk {centred.params['qsmk']:.4f}")
print(f"standardized: ATE {arrows.mean():.4f}, ATT {arrows[nh.qsmk == 1].mean():.4f}\n")

D = patsy.dmatrix(death_formula.split("~")[1], nh, return_type="dataframe")
average_person = D.mean()                                   # the mean of every column
others = average_person.drop("qsmk") @ logit.params[average_person.index].drop("qsmk")
for q, standardized_risk in [(1, risk_quit), (0, risk_not)]:
    print(f"qsmk = {q}: risk of the average person {expit(others + logit.params['qsmk'] * q):.4f}, "
          f"average risk {standardized_risk:.4f}")

# %% [markdown]
# ### Simulation: an odds ratio in an experiment
#
# Simulate a randomized experiment with 100,000 people: a fair coin for
# treatment $A$, a covariate $X \sim N(0, 1)$ that the coin ignores, and a
# binary outcome with $\Pr(Y = 1) = \operatorname{expit}(-1 + A + 2X)$. Fit
# two logistic regressions, `y ~ a` and `y ~ a + x`. For each, report the
# exponential of the coefficient on `a`, and standardize: the risk if all
# were treated, the risk if none were, their difference and the ratio of
# their odds.
#
# \(a\) There is no confounding. Why do the two coefficients differ? (b)
# Which of the numbers in your table would you report as "the effect of
# treatment in this population"? (c) An agent's summary says "adjusting for
# x strengthened the effect from 1.8 to 2.7". Rewrite the sentence.

# %%
rng_or = np.random.default_rng(1406)
n_or = 100_000
rct = pd.DataFrame({"a": rng_or.binomial(1, 0.5, n_or), "x": rng_or.normal(0, 1, n_or)})
rct["y"] = rng_or.binomial(1, expit(-1 + 1.0 * rct.a + 2.0 * rct.x))

or_rows = {}
for f in ["y ~ a", "y ~ a + x"]:
    r = sp.logit(f, rct)
    p1 = np.asarray(r.predict(rct.assign(a=1))).mean()
    p0 = np.asarray(r.predict(rct.assign(a=0))).mean()
    or_rows[f] = {"exp(coefficient)": np.exp(r.params["a"]), "risk if all treated": p1,
                  "risk if none": p0, "risk difference": p1 - p0,
                  "odds ratio of the two risks": odds(p1) / odds(p0)}
pd.DataFrame(or_rows).T.round(3)


# %% [markdown]
# ### Simulation: the cancellation that was an accident
#
# In the curved world of [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/14-outcome-regression.html#fig-extrapolate) the straight-line model put the
# effect on the treated near 3 and the effect on the untreated below zero,
# and their average, the effect on everyone, at 1.18 when the truth is 1.
# The chapter called that an accident of equal group sizes. Check it. Write
# a generator like `curved_world` that takes the share treated, and for
# shares of 50, 30, 20 and 10 per cent average the three straight-line
# estimates over 500 samples of 600. What happens to each column, and why?

# %%
def curved_draw(r, share, n=600, gap=1.6, curve=0.6):
    a = r.binomial(1, share, n)
    x = r.normal(a * gap, 1)
    return pd.DataFrame({"y": 1.0 * a + x + curve * x ** 2 + r.normal(0, 1, n), "a": a, "x": x})

def line_in_each_group(d):
    Z = np.column_stack([np.ones(len(d)), d.x])
    t = d.a.to_numpy() == 1
    arrow = Z @ (np.linalg.lstsq(Z[t], d.y[t], rcond=None)[0]
                 - np.linalg.lstsq(Z[~t], d.y[~t], rcond=None)[0])
    return {"effect on the treated": arrow[t].mean(), "effect on the untreated": arrow[~t].mean(),
            "effect on everyone": arrow.mean()}

rng_sizes = np.random.default_rng(1407)
pd.DataFrame({f"{share:.0%} treated": pd.DataFrame([line_in_each_group(curved_draw(rng_sizes, share))
                                                     for _ in range(500)]).mean()
              for share in [0.5, 0.3, 0.2, 0.1]}).T.round(2)

# %% [markdown]
# ### Compute: a placebo outcome
#
# The chapter's placebo put the randomized controls in place of the trained.
# That needs an experiment. A placebo that needs none uses an outcome
# measured before treatment, on which training cannot have had an effect.
# Take earnings in 1975 as the outcome. With `att_by_regression` as a
# pattern, estimate the "effect" of training on `re75` for the trained men
# against the PSID and against the CPS, adjusting for the other seven
# covariates (leave `re75` out of the covariates), with and without squares
# of age, schooling and 1974 earnings.
#
# \(a\) What should the estimates be? (b) What do you find? (c) Does the
# result condemn the estimates of [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/14-outcome-regression.html#fig-ra-benchmark), which adjusted for
# `re75`?

# %%
pre = ["age", "educ", "black", "hisp", "married", "nodegree", "re74"]
pre_squares = ["I(age**2)", "I(educ**2)", "I(re74**2)"]
pre_rows = []
for comparison_name, comparison in [("PSID", psid), ("CPS", cps)]:
    for spec, covs in [("linear", pre), ("with squares", pre + pre_squares)]:
        r = sp.g_computation(pd.concat([trained, comparison]), y="re75", treat="treat",
                             covariates=covs, estimand="ATT", by_arm=True, se_method="analytic")
        pre_rows.append({"comparison group": comparison_name, "model": spec, "'effect' on re75": r.estimate,
                         "se": r.se, "in standard errors": r.estimate / r.se})
print(pd.DataFrame(pre_rows).round({"'effect' on re75": 0, "se": 0, "in standard errors": 1}).to_string(index=False))
print(f"\nmean 1975 earnings of the trained: {trained.re75.mean():,.0f} dollars")

# %% [markdown]
# ### By hand and compute: admissions at Berkeley
#
# In 1973 the graduate school at Berkeley admitted a larger share of its male than of its female
# applicants (bickel1975sex). These are the
# six largest departments.
#
# | Department | men applied | admitted | women applied | admitted |
# |:--|--:|--:|--:|--:|
# | A | 825 | 512 | 108 | 89 |
# | B | 560 | 353 | 25 | 17 |
# | C | 325 | 120 | 593 | 202 |
# | D | 417 | 138 | 375 | 131 |
# | E | 191 | 53 | 393 | 94 |
# | F | 373 | 22 | 341 | 24 |
#
# \(a\) What share of the men was admitted, and what share of the women? (b) Give the men the
# women's mix of departments: what would their admission rate have been? Then use the
# men's mix, and the mix of everybody. Why do the three gaps differ? (c) Which department makes the three gaps differ?
# (d) Draw the graph. Department lies between sex and admission. What question does (b) answer, and what does it
# leave out?

# %%
berkeley = pd.DataFrame({"men": [825, 560, 325, 417, 191, 373], "men_in": [512, 353, 120, 138, 53, 22],
                         "women": [108, 25, 593, 375, 393, 341], "women_in": [89, 17, 202, 131, 94, 24]},
                        index=list("ABCDEF"))
rate_m, rate_w = berkeley.men_in / berkeley.men, berkeley.women_in / berkeley.women
print(pd.DataFrame({"men": rate_m, "women": rate_w, "women minus men": rate_w - rate_m}).mul(100).round(1).T)
print(f"\ncrude: men {berkeley.men_in.sum() / berkeley.men.sum():.1%}, women {berkeley.women_in.sum() / berkeley.women.sum():.1%}")
for name, mix in [("women's", berkeley.women), ("men's", berkeley.men), ("everybody's", berkeley.men + berkeley.women)]:
    m_std, w_std = np.average(rate_m, weights=mix), np.average(rate_w, weights=mix)
    print(f"{name:>11} mix: men {m_std:.1%}, women {w_std:.1%}, gap {100 * (w_std - m_std):+.1f} points")

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent for "the effect of quitting smoking on weight
# change in NHEFS, adjusted for confounders, allowing the effect to vary".
# It returns this.
#
# > I fitted a linear regression of `wt82_71` on `qsmk` and the available
# > health variables: the nine baseline covariates with squares, systolic
# > and diastolic blood pressure, and the change in cigarettes smoked per
# > day. To allow heterogeneity I interacted `qsmk` with smoking intensity
# > and with age. N = 1,533. The effect of quitting is 3.06 kg (robust SE
# > 1.87, p = 0.10), not significant at the 5 per cent level. As a check I
# > predicted each person's weight change with and without quitting: the
# > mean difference is 3.89 kg (paired t-test, SE 0.02, p < 0.001), which
# > confirms a positive effect.
#
# Find five problems. Then write the instruction you would have given at
# the start to prevent them.

# %%
f_agent = formula + " + qsmk:age + smkintensity82_71 + sbp + dbp"
used = nh.dropna(subset=["sbp", "dbp", "smkintensity82_71"])
agent_fit = sp.regress(f_agent, used, robust="hc1")
agent_arrows = agent_fit.predict(used.assign(qsmk=1)) - agent_fit.predict(used.assign(qsmk=0))
print(f"rows used: {len(used):,} of {len(nh):,}")
print(f"coefficient on qsmk: {agent_fit.params['qsmk']:.2f} (SE {agent_fit.std_errors['qsmk']:.2f})")
print(f"mean of the arrows : {agent_arrows.mean():.2f}; 't-test' SE {agent_arrows.std(ddof=1) / np.sqrt(len(used)):.3f}")
print(nh.groupby("qsmk")[["smkintensity82_71", "sbp", "dbp"]].mean().round(1).to_string())

honest = formula + " + qsmk:age"
print(f"\nbaseline covariates only, same two products: coefficient on qsmk "
      f"{sp.regress(honest, nh).params['qsmk']:.2f}, standardized {standardize(honest, nh, treatment='qsmk'):.2f}")
