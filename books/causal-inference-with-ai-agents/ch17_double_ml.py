# %% [markdown]
# # Chapter 17. Double/Debiased Machine Learning
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Double/Debiased Machine Learning](https://brycewang-stanford.github.io/statspai-book/chapters/17-double-ml.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/17-double-ml.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import numpy as np
# import pandas as pd
# import statspai as sp
# from sklearn.ensemble import RandomForestRegressor
#
# r = np.random.default_rng(17)          # simulated data: the true effect is 1
# df = pd.DataFrame({"earn": r.normal(size=1000), "age": r.normal(size=1000)})
# weak = 1 / (1 + np.exp(3 * df.earn))   # the curve: weak attachment to work
# df["train"] = r.binomial(1, 1 / (1 + np.exp(1.2 - 2.4 * weak + 0.5 * df.age)))
# df["y"] = df.train + df.earn - 4 * weak + 0.5 * df.age + r.normal(size=1000)
#
# ols = sp.regress("y ~ train + earn + age", df, robust="hc2")
# forest = RandomForestRegressor(200, min_samples_leaf=10, random_state=0)
# dml = sp.dml(df, y="y", treat="train", covariates=["earn", "age"],
#              ml_g=forest, ml_m=forest, random_state=0)
# print(f"straight lines  {ols.params['train']:.2f}  (se {ols.std_errors['train']:.2f})")
# print(f"double ML       {dml.estimate:.2f}  (se {dml.se:.2f})")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp
from scipy import stats
from sklearn.dummy import DummyRegressor
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import LassoCV, LinearRegression
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.neighbors import KNeighborsRegressor, NearestNeighbors
from sklearn.tree import DecisionTreeRegressor

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN, PURPLE = "#2a9d6f", "#8e5bd0"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})


# %% [markdown]
# ## The question: what is the effect once many controls enter flexibly?

# %% [markdown]
# ### A simulated training programme

# %%
def world(n, seed, effect=1.0, extra=0):
    """A simulated training programme. Earnings are in thousands of dollars."""
    r = np.random.default_rng(seed)
    earn, age = r.normal(size=n), r.normal(size=n)   # prior earnings and age
    weak = 1 / (1 + np.exp(3 * earn))                # weak attachment to work
    m0 = 1 / (1 + np.exp(-(-1.2 + 2.4 * weak - 0.5 * age)))   # P(train | earn, age)
    g0 = earn - 4 * weak + 0.5 * age                 # expected earnings, untrained
    train = r.binomial(1, m0)
    y = effect * train + g0 + r.normal(size=n)
    out = pd.DataFrame({"earn": earn, "age": age, "train": train, "y": y,
                        "m0": m0, "g0": g0})
    for j in range(extra):                           # controls that affect nothing
        out[f"z{j + 1}"] = r.normal(size=n)
    return out

sim = world(1000, seed=17)
print(f"{sim.train.mean():.0%} trained")
sim.groupby("train")[["earn", "age", "y"]].mean().round(2)

# %%
# Figure: The simulated programme.
grid = np.linspace(-3, 3, 200)
weak_grid = 1 / (1 + np.exp(3 * grid))
bins = pd.qcut(sim.earn, 20)
shares = sim.groupby(bins, observed=True).agg(x=("earn", "mean"), p=("train", "mean"))
untrained = sim[sim.train == 0]
slope, intercept = np.polyfit(untrained.earn, untrained.y, 1)

fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.4))
a.plot(grid, 1 / (1 + np.exp(-(-1.2 + 2.4 * weak_grid))), color=INK, lw=1.4)
a.scatter(shares.x, shares.p, color=BLUE, s=22, zorder=3)
a.set_ylim(0, 1)
a.set_xlabel("prior earnings (standardized)")
a.set_ylabel("share trained")
b.scatter(untrained.earn, untrained.y, s=5, color=ORANGE, alpha=0.35, lw=0)
b.plot(grid, grid - 4 * weak_grid, color=INK, lw=1.4)
b.plot(grid, intercept + slope * grid, color=INK, lw=1, ls="--")
b.text(-2.9, 2.6, "dashed: straight line\nsolid: the truth", fontsize=8.5, color=INK, va="top")
b.set_xlabel("prior earnings (standardized)")
b.set_ylabel("earnings if untrained, thousands")
fig.tight_layout()
plt.show()

# %%
forms = {
    "no controls": "y ~ train",
    "earn and age": "y ~ train + earn + age",
    "+ squares": "y ~ train + earn + age + I(earn**2) + I(age**2)",
    "+ cubes": "y ~ train + earn + age + I(earn**2) + I(age**2) + I(earn**3) + I(age**3)",
}
ols = {name: sp.regress(f, sim, robust="hc2") for name, f in forms.items()}
pd.DataFrame({name: {"estimate": fit.params["train"], "se": fit.std_errors["train"]}
              for name, fit in ols.items()}).T.round(3)

# %% [markdown]
# ### A learner that predicts well, used in the obvious way

# %%
X = sim[["earn", "age"]].to_numpy()
y, d = sim.y.to_numpy(), sim.train.to_numpy().astype(float)
on = d == 1
KS = [1, 2, 3, 5, 10, 20, 40, 80, 160]

shuffled = KFold(5, shuffle=True, random_state=0)
cv_error = pd.Series({k: np.sqrt(np.mean(
    (y[~on] - cross_val_predict(KNeighborsRegressor(k), X[~on], y[~on], cv=shuffled)) ** 2))
    for k in KS})
plug_in = pd.Series({k: np.mean(y[on] - KNeighborsRegressor(k).fit(X[~on], y[~on]).predict(X[on]))
                     for k in KS})
k_best = int(cv_error.idxmin())
print(f"k with the smallest prediction error: {k_best}")
pd.DataFrame({"prediction error (RMSE)": cv_error, "plug-in estimate": plug_in}).round(3).T


# %%
def knn_predict(X_train, y_train, X_test, ks):
    """k-nearest-neighbour predictions for every k in ks, from one neighbour search."""
    nearest = (NearestNeighbors(n_neighbors=max(ks)).fit(X_train)
               .kneighbors(X_test, return_distance=False))
    running = np.cumsum(y_train[nearest], axis=1)
    return {k: running[:, k - 1] / k for k in ks}

def arrays(w):
    return w[["earn", "age"]].to_numpy(), w.y.to_numpy(), w.train.to_numpy().astype(float)

def plug_in_world(seed):
    Xw, yw, dw = arrays(world(1000, seed))
    t = dw == 1
    g_hat = knn_predict(Xw[~t], yw[~t], Xw[t], KS)
    return {k: np.mean(yw[t] - g_hat[k]) for k in KS}

WORLDS = range(1000, 1200)
plug_worlds = pd.DataFrame([plug_in_world(s) for s in WORLDS])
plug_worlds.agg(["mean", "std"]).round(3)

# %%
# Figure: The plug-in estimate in 200 simulated datasets of 1,000 people, with the number of neighbours that predicts best.
naive = plug_worlds[k_best]
fig, ax = plt.subplots(figsize=(7, 3))
ax.hist(naive, bins=np.arange(0.3, 1.5, 0.04), color=ORANGE, alpha=0.8, edgecolor="white", linewidth=0.5)
ax.axvline(1, color=INK, lw=1.4)
ax.axvline(naive.mean(), color=ORANGE, lw=1.4, ls="--")
top = ax.get_ylim()[1]
ax.text(1.01, top * 0.94, "truth", color=INK, fontsize=9)
ax.text(naive.mean() - 0.01, top * 0.94, f"mean {naive.mean():.2f}", color=ORANGE, fontsize=9, ha="right")
ax.set_xlabel("plug-in estimate of the effect of training")
ax.set_ylabel("datasets")
fig.tight_layout()
plt.show()

bias = naive.mean() - 1
print(f"bias {bias:.3f}, standard deviation {naive.std():.3f}, ratio {bias / naive.std():.1f}")
print(f"share of datasets with the truth inside estimate ± 1.96 sd: "
      f"{(np.abs(naive - 1) < 1.96 * naive.std()).mean():.2f}")

# %% [markdown]
# ## The target trial: randomize within cells too many to list

# %% [markdown]
# ### Two cells by hand

# %%
cells = pd.DataFrame({"cell": ["A"] * 100 + ["B"] * 100,
                      "d": [1] * 50 + [0] * 50 + [1] * 10 + [0] * 90})
cells["y"] = np.where(cells.cell == "A", 10 + 2 * cells.d, 20 + 4 * cells.d)

y_res = cells.y - cells.groupby("cell").y.transform("mean")
d_res = cells.d - cells.groupby("cell").d.transform("mean")
print(f"difference in means:              {cells.y[cells.d == 1].mean() - cells.y[cells.d == 0].mean():.3f}")
print(f"residual on residual:             {(y_res @ d_res) / (d_res @ d_res):.3f}")
print(f"regression with a cell dummy:     {sp.regress('y ~ d + C(cell)', cells).params['d']:.3f}")

# %% [markdown]
# ### Why the cells cannot be listed

# %%
panel = sp.load_dataset("lalonde_panel")
print("simulated:", panel.attrs["simulated"])

earnings = (panel.pivot(index="id", columns="year", values="re")
            .rename(columns={1975: "re75", 1978: "re78"}))
people = (panel[panel.year == 1975].drop(columns=["year", "re"])
          .merge(earnings, on="id"))
people["source"] = people["sample"].map({1: "NSW", 2: "CPS", 3: "PSID"})
dw = people[(people.source == "NSW") & (people.dwincl == 1)].copy()
dw["treat"] = dw.treated.astype(int)
trained, controls = dw[dw.treat == 1], dw[dw.treat == 0]
psid = people[people.source == "PSID"].assign(treat=0)
cps = people[people.source == "CPS"].assign(treat=0)
covs = ["age", "educ", "black", "hisp", "married", "nodegree", "re74", "re75"]

# %%
# Figure: Exact stratification on the NSW trained and the PSID respondents.
both = pd.concat([trained, psid])
keys = both[covs].copy()
keys[["re74", "re75"]] = keys[["re74", "re75"]] // 1000
order = ["black", "married", "nodegree", "hisp", "age", "educ", "re75", "re74"]
rows = []
for j in range(1, len(order) + 1):
    mixed = both.treat.groupby([keys[c] for c in order[:j]]).transform("nunique") == 2
    rows.append({"added": order[j - 1],
                 "cells": keys.groupby(order[:j]).ngroups,
                 "matched": mixed[both.treat == 1].mean()})
cell_counts = pd.DataFrame(rows)

fig, ax = plt.subplots(figsize=(7, 3.2))
ax.bar(range(8), cell_counts.matched, color=BLUE, alpha=0.85, width=0.7)
for x, row in cell_counts.iterrows():
    ax.text(x, row.matched + 0.03, f"{row.cells:,}", ha="center", fontsize=8.5, color=INK)
ax.set_xticks(range(8), ["black", "+ married", "+ no degree", "+ Hispanic", "+ age",
                         "+ schooling", "+ earnings\n1975", "+ earnings\n1974"], fontsize=8)
ax.set_ylim(0, 1.15)
ax.set_yticks([0, 0.5, 1], ["0", "50%", "100%"])
ax.set_ylabel("trained with a PSID\nrespondent in their cell")
fig.tight_layout()
plt.show()
print(cell_counts.assign(matched=cell_counts.matched.round(2)).T.to_string())

# %% [markdown]
# ## What replaces randomization: unconfoundedness given high-dimensional controls

# %%
sim["spend"] = 0.5 * sim.y + np.random.default_rng(171).normal(size=len(sim))
control_sets = {"prior earnings and age": ["earn", "age"],
                "age only": ["age"],
                "prior earnings, age and later spending": ["earn", "age", "spend"]}
rows = {}
for name, cols in control_sets.items():
    fit = sp.dml(sim, y="y", treat="train", covariates=cols,
                 ml_g=KNeighborsRegressor(10), ml_m=KNeighborsRegressor(20))
    rows[name] = {"estimate": fit.estimate, "se": fit.se,
                  "R² of the outcome learner": fit.model_info["diagnostics"]["ml_g_within_r2"]}
pd.DataFrame(rows).T.round(3)

# %% [markdown]
# ## Doing it by hand: orthogonal scores and cross-fitting

# %% [markdown]
# ### Partialling out with straight lines

# %%
line = LinearRegression()
y_res = y - line.fit(X, y).predict(X)
d_res = d - line.fit(X, d).predict(X)
print(f"residual on residual:              {(y_res @ d_res) / (d_res @ d_res):.6f}")
print(f"regression on train, earn and age: {ols['earn and age'].params['train']:.6f}")

# %% [markdown]
# ### Two estimating equations and a deliberate error

# %%
g0, m0 = sim.g0.to_numpy(), sim.m0.to_numpy()
l0 = g0 + 1.0 * m0                          # E[Y | X] = g(X) + theta m(X), theta = 1

def shrink(f, delta):
    """A function with its departures from the mean scaled by 1 - delta."""
    return f.mean() + (1 - delta) * (f - f.mean())

def plug_in_at(delta):
    return np.mean((y - shrink(g0, delta))[on])

def partial_out_at(delta):
    y_res, d_res = y - shrink(l0, delta), d - shrink(m0, delta)
    return (y_res @ d_res) / (d_res @ d_res)

deltas = [0, 0.05, 0.1, 0.2, 0.5, 1]
print(f"mean of g among the trained, minus its overall mean: {np.mean((g0 - g0.mean())[on]):.3f}")
pd.DataFrame({"plug-in": [plug_in_at(t) for t in deltas],
              "partialling out": [partial_out_at(t) for t in deltas]},
             index=pd.Index(deltas, name="delta")).round(3).T

# %%
# Figure: The two estimators on one simulated dataset when both nuisance functions miss a share delta of their variation.
dgrid = np.linspace(-0.5, 1, 151)
exact = partial_out_at(0)
psi0 = ((y - l0) - exact * (d - m0)) * (d - m0)
se0 = np.sqrt(np.mean(psi0 ** 2) / np.mean((d - m0) ** 2) ** 2 / len(y))

fig, ax = plt.subplots(figsize=(7, 3.4))
ax.axhspan(exact - 1.96 * se0, exact + 1.96 * se0, color=BLUE, alpha=0.10, lw=0)
ax.axvline(0, color="#bbbbbb", lw=0.8)
ax.plot(dgrid, [plug_in_at(t) for t in dgrid], color=ORANGE, lw=2)
ax.plot(dgrid, [partial_out_at(t) for t in dgrid], color=BLUE, lw=2)
ax.text(-0.46, 1.62, "plug-in", color=ORANGE, fontsize=9)
ax.text(0.42, -0.6, "partialling out", color=BLUE, fontsize=9)
ax.set_ylim(-1.15, 1.8)
ax.set_xlabel("share of each function's variation the learner misses (delta)")
ax.set_ylabel("estimate")
fig.tight_layout()
plt.show()


# %%
def perturb_terms(seed):
    w = world(1000, seed)
    yw, dw = w.y.to_numpy(), w.train.to_numpy().astype(float)
    gw, mw = w.g0.to_numpy(), w.m0.to_numpy()
    lw = gw + mw
    t = dw == 1
    a, b = yw - lw, lw - lw.mean()            # outcome residual = a + delta b
    c, e = dw - mw, mw - mw.mean()            # treatment residual = c + delta e
    return [np.mean((yw - gw)[t]), np.mean((gw - gw.mean())[t]),
            a @ c, a @ e + b @ c, b @ e, c @ c, 2 * (c @ e), e @ e]

pt_terms = np.array([perturb_terms(s) for s in WORLDS])

# %%
pop = world(1_000_000, seed=1701)               # stands in for the population
g_pop, m_pop = pop.g0.to_numpy(), pop.m0.to_numpy()
pop_c = {"cov(g, m)": np.cov(g_pop, m_pop)[0, 1], "P(D = 1)": m_pop.mean(),
         "E[m(1 - m)]": np.mean(m_pop * (1 - m_pop)), "var(m)": m_pop.var()}
print({name: round(float(v), 4) for name, v in pop_c.items()})

def bias_in_se(n, rate, delta_1000=0.1):
    """Bias of each estimator in its own standard errors, and the coverage of its 95% interval."""
    c, p, v, vm = pop_c.values()
    delta = delta_1000 * (n / 1000) ** -rate         # the learner's error at n people
    ratios = {"plug-in": delta * c / p * np.sqrt(n * p),
              "partialling out": delta ** 2 * c / (v + delta ** 2 * vm) * np.sqrt(n * v)}
    return {**{f"{k}: bias / se": r for k, r in ratios.items()},
            **{f"{k}: coverage": stats.norm.cdf(1.96 - abs(r)) - stats.norm.cdf(-1.96 - abs(r))
               for k, r in ratios.items()}}

print(f"standard errors at n = 1,000, formula against the 200 datasets: "
      f"plug-in {1 / np.sqrt(1000 * pop_c['P(D = 1)']):.4f} vs {pt_terms[:, 0].std(ddof=1):.4f}, "
      f"partialling out {1 / np.sqrt(1000 * pop_c['E[m(1 - m)]']):.4f} vs "
      f"{(pt_terms[:, 2] / pt_terms[:, 5]).std(ddof=1):.4f}")
pd.DataFrame({(f"1/{round(1 / a)}", n): bias_in_se(n, a) for a in (1/2, 1/3, 1/4, 1/5, 1/10)
              for n in (1_000, 1_000_000)}).round(3)

# %% [markdown]
# ### A real learner: too smooth, too wiggly, and the fix for the second

# %%
KD = 20

def dml_world(seed, n_folds=5):
    Xw, yw, dw = arrays(world(1000, seed))
    n = len(yw)
    fold = np.random.default_rng(seed).integers(0, n_folds, n)
    l_in = knn_predict(Xw, yw, Xw, KS)                 # trained on everyone
    m_in = knn_predict(Xw, dw, Xw, [KD])[KD]
    l_out, m_out = {k: np.empty(n) for k in KS}, np.empty(n)
    for f in range(n_folds):                           # cross-fitting
        test = fold == f
        l_test = knn_predict(Xw[~test], yw[~test], Xw[test], KS)
        for k in KS:
            l_out[k][test] = l_test[k]
        m_out[test] = knn_predict(Xw[~test], dw[~test], Xw[test], [KD])[KD]
    row = {}
    for k in KS:
        for name, l_hat, m_hat in (("same people", l_in[k], m_in), ("cross-fitted", l_out[k], m_out)):
            y_res, d_res = yw - l_hat, dw - m_hat
            theta = (y_res @ d_res) / max(d_res @ d_res, 1e-12)
            psi = (y_res - theta * d_res) * d_res
            row[name, k] = theta
            row["se, " + name, k] = np.sqrt(np.mean(psi ** 2) / np.mean(d_res ** 2) ** 2 / n)
    return row

dml_worlds = pd.DataFrame([dml_world(s) for s in WORLDS])
dml_worlds.columns = pd.MultiIndex.from_tuples(dml_worlds.columns)
summary = pd.DataFrame({
    "plug-in": plug_worlds.mean(),
    "partialling out, same people": dml_worlds["same people"].mean(),
    "partialling out, cross-fitted": dml_worlds["cross-fitted"].mean(),
    "sd of the cross-fitted": dml_worlds["cross-fitted"].std(),
    "its 95% interval covers 1": (np.abs(dml_worlds["cross-fitted"] - 1)
                                  < 1.96 * dml_worlds["se, cross-fitted"]).mean(),
})
summary.round(3).T

# %%
# Figure: Mean of three estimators over 200 simulated datasets, by the number of neighbours in the outcome learner.
fig, ax = plt.subplots(figsize=(7, 3.8))
series = [("plug-in", plug_worlds, ORANGE), ("same people", dml_worlds["same people"], PURPLE),
          ("cross-fitted", dml_worlds["cross-fitted"], BLUE)]
for name, est, colour in series:
    ax.fill_between(KS, est.quantile(0.025), est.quantile(0.975), color=colour, alpha=0.12, lw=0)
    ax.plot(KS, est.mean(), color=colour, lw=2, marker="o", ms=3.5)
ax.axhline(1, color=INK, lw=0.9, ls=":")
ax.axvline(k_best, color="#bbbbbb", lw=0.8)
ax.text(k_best * 1.08, -0.42, "predicts best", color=MUTED, fontsize=8.5)
ax.text(45, 0.62, "plug-in", color=ORANGE, fontsize=9)
ax.text(2.6, 0.42, "partialling out,\nlearners trained on\nthe same people", color=PURPLE, fontsize=9, va="top")
ax.text(3.2, 1.22, "partialling out, cross-fitted", color=BLUE, fontsize=9)
ax.set_xscale("log")
ax.set_xticks(KS, [str(k) for k in KS])
ax.minorticks_off()
ax.set_ylim(-0.5, 1.4)
ax.set_xlabel("neighbours in the outcome learner (more = smoother)")
ax.set_ylabel("estimate")
fig.tight_layout()
plt.show()

# %%
share = pd.DataFrame({"simulated mean": dml_worlds["same people"].mean().loc[[1, 2, 3, 5, 10]]})
share["(1 - 1/k) / (1 - 1/20)"] = [(1 - 1 / k) / (1 - 1 / KD) for k in share.index]
share.round(3).T

# %%
# Figure: Partialling out with a two-neighbour outcome learner in 200 simulated datasets.
edges = np.arange(0.2, 1.42, 0.04)
fig, axes = plt.subplots(2, 1, figsize=(7, 3.8), sharex=True)
for ax, name, colour in zip(axes, ["same people", "cross-fitted"], [PURPLE, BLUE]):
    ax.hist(dml_worlds[name][2], bins=edges, color=colour, alpha=0.8, edgecolor="white", linewidth=0.5)
    ax.axvline(1, color=INK, lw=1.4)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.text(1.42, ax.get_ylim()[1] * 0.8,
            "trained on the same people" if name == "same people" else "cross-fitted",
            color=colour, fontsize=9, ha="right")
se_2 = dml_worlds["se, cross-fitted"][2].mean()
xs = np.linspace(0.6, 1.4, 200)
axes[1].plot(xs, stats.norm.pdf(xs, 1, se_2) * len(dml_worlds) * 0.04, color=INK, lw=1)
axes[1].set_xlabel("estimate of the effect of training")
fig.tight_layout()
plt.show()
print(dml_worlds[["same people", "cross-fitted", "se, same people", "se, cross-fitted"]].xs(
    2, axis=1, level=1).agg(["mean", "std"]).round(3).to_string())


# %% [markdown]
# ### The whole estimator in a dozen lines

# %%
def dml_plr(y, d, X, learner_y, learner_d, n_folds=5, seed=0):
    """Partially linear DML: cross-fitted residuals, then residual on residual."""
    folds = KFold(n_folds, shuffle=True, random_state=seed)
    y_res = y - cross_val_predict(learner_y, X, y, cv=folds)   # Y minus l-hat(X)
    d_res = d - cross_val_predict(learner_d, X, d, cv=folds)   # D minus m-hat(X)
    theta = (y_res @ d_res) / (d_res @ d_res)
    psi = (y_res - theta * d_res) * d_res                      # one score per person
    se = np.sqrt(np.mean(psi ** 2) / np.mean(d_res ** 2) ** 2 / len(y))
    return theta, se, y_res, d_res

forest = RandomForestRegressor(n_estimators=200, min_samples_leaf=10, random_state=0)
theta, se, y_res, d_res = dml_plr(y, d, X, forest, forest)
print(f"estimate {theta:.4f}, standard error {se:.4f}, "
      f"95% interval {theta - 1.96 * se:.3f} to {theta + 1.96 * se:.3f}")

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.dml; ddml and xporegress; hdm

# %% [markdown]
# ### sp.dml against the hand calculation

# %%
same_folds = list(KFold(5, shuffle=True, random_state=0).split(X))
fit = sp.dml(sim, y="y", treat="train", covariates=["earn", "age"], model="plr",
             ml_g=forest, ml_m=forest, fold_indices=same_folds)
print(fit.summary())
print(f"\nby hand: {theta:.6f} ({se:.6f})    sp.dml: {fit.estimate:.6f} ({fit.se:.6f})")

# %%
default = sp.dml(sim, y="y", treat="train", covariates=["earn", "age"])
print(f"estimate {default.estimate:.3f} ({default.se:.3f})")
print(default.model_info["learner_note"])
stack = default.model_info["stacking"]
pd.DataFrame({"weight, outcome": stack["ml_g"]["weights"], "error, outcome": stack["ml_g"]["mse"],
              "weight, treatment": stack["ml_m"]["weights"], "error, treatment": stack["ml_m"]["mse"]}).round(3).T

# %% [markdown]
# ### Many controls, and which learner

# %%
big = world(2000, seed=1717, extra=18)
twenty = ["earn", "age"] + [f"z{j}" for j in range(1, 19)]
terms = twenty + [f"{c}_{p}" for c in twenty for p in (2, 3)]
for c in twenty:
    big[f"{c}_2"], big[f"{c}_3"] = big[c] ** 2, big[c] ** 3
big["fold"] = np.random.default_rng(5).permutation(np.arange(len(big)) % 5) + 1


# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# big[["y", "train"] + terms + ["fold"]].to_stata("sim17.dta", write_index=False)
# ```

# %%
def fit_big(cols, learner):
    return sp.dml(big, y="y", treat="train", covariates=cols, ml_g=learner, ml_m=learner,
                  fold_indices=big.fold.to_numpy())

fits = {"straight lines, 20 controls": fit_big(twenty, "linear"),
        "rigorous lasso, 60 terms": fit_big(terms, sp.RlassoRegressor()),
        "boosted trees, 20 controls": fit_big(twenty, "gbm")}
table = pd.DataFrame({name: {"estimate": f.estimate, "se": f.se,
                             "R² outcome": f.model_info["diagnostics"]["ml_g_within_r2"],
                             "R² treatment": f.model_info["diagnostics"]["ml_m_within_r2"]}
                      for name, f in fits.items()}).T

yb, db = big.y.to_numpy(), big.train.to_numpy().astype(float)
y_true, d_true = yb - (big.g0 + big.m0).to_numpy(), db - big.m0.to_numpy()
table.loc["the true functions"] = [(y_true @ d_true) / (d_true @ d_true), np.nan,
                                   1 - y_true.var() / yb.var(), 1 - d_true.var() / db.var()]
table.round(3)

# %% [markdown]
# ### What the result object checks

# %%
boosted = fits["boosted trees, 20 controls"]
print(sp.dml_diagnostics(boosted).summary())

# %%
sens = sp.dml_sensitivity(boosted, cf_y=0.03, cf_d=0.03)
print(sens.summary())

# %% [markdown]
# ### The other model: averages over people

# %%
for score in ("ATE", "ATTE"):
    irm = sp.dml(sim, y="y", treat="train", covariates=["earn", "age"], model="irm",
                 score=score, ml_g="gbm", ml_m="gbm")
    print(f"{score}: {irm.estimate:.3f} ({irm.se:.3f})")

# %% [markdown]
# ### What the kept variables do not say

# %%
from sklearn.linear_model import Lasso

g_lot = np.random.default_rng(1717)
matters = np.arange(60) % 5 < 2

def families(n):
    """Sixty columns in twelve families of five close relatives, and an outcome."""
    common = g_lot.normal(size=(n, 12))[:, np.repeat(np.arange(12), 5)]
    cols = 0.95 * common + np.sqrt(1 - 0.95**2) * g_lot.normal(size=(n, 60))
    return cols, cols @ (0.4 * matters) + g_lot.normal(0, 3, n)

new_cols, new_out = families(20_000)
kept, r2_new = [], []
for part in range(10):
    cols, out = families(1_000)
    lasso = Lasso(alpha=0.1).fit(cols, out)
    kept.append(lasso.coef_ != 0)
    r2_new.append(1 - np.mean((new_out - lasso.predict(new_cols)) ** 2) / new_out.var())
kept = np.array(kept)
print(f"variables kept in each sample: {kept.sum(1).min()} to {kept.sum(1).max()} of 60")
print(f"kept in all ten: {kept.all(0).sum()}   never kept: {(~kept.any(0)).sum()}")
print(f"kept, of those that matter: {kept[:, matters].mean():.0%}   of those that do not: {kept[:, ~matters].mean():.0%}")
print(f"R-squared on new data: {min(r2_new):.3f} to {max(r2_new):.3f}")

# %% [markdown]
# ### Lasso, with and without cross-fitting

# %%
T = big[terms].to_numpy()
kept_y = sp.rlasso(T, yb, colnames=terms)
kept_d = sp.rlasso(T, db, colnames=terms)
print("selected for earnings:", [t for t, keep in zip(terms, kept_y.index) if keep])
print("selected for training:", [t for t, keep in zip(terms, kept_d.index) if keep])

# %%
ds = sp.rlasso_effect(terms, "y", "train", data=big, method="double selection")
po = sp.rlasso_effect(terms, "y", "train", data=big, method="partialling out", robust=True)
xf = fits["rigorous lasso, 60 terms"]
pd.DataFrame({"estimate": [ds.alpha, po.alpha, xf.estimate], "se": [ds.se, po.se, xf.se]},
             index=["double selection, full sample", "partialling out, full sample",
                    "partialling out, cross-fitted (sp.dml)"]).round(6)

# %% [markdown]
# *Stata:*
#
# ```stata
# use sim17, clear
# dsregress y train, controls(earn-z18_3)
# xporegress y train, controls(earn-z18_3) xfolds(5) rseed(17)
#
# ddml init partial, foldvar(fold)
# ddml E[Y|X]: rlasso y earn-z18_3, robust ols
# ddml E[D|X]: rlasso train earn-z18_3, robust ols
# ddml crossfit
# ddml estimate, robust
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(hdm)
#
# big <- as.data.frame(read_dta("sim17.dta"))
# X <- as.matrix(big[, setdiff(names(big), c("y", "train", "fold"))])
#
# # the full sample, as dsregress and the first two rows of the Python table
# ds <- rlassoEffect(X, big$y, big$train, method = "double selection")
# po <- rlassoEffect(X, big$y, big$train, method = "partialling out")
# rbind("double selection" = c(estimate = ds$alpha, se = ds$se),
#       "partialling out" = c(po$alpha, po$se))
# ```

# %% [markdown]
# *R:*
#
# ```r
# # cross-fitted on the fold column of the file, with the rigorous lasso of hdm
# rx <- ry <- numeric(nrow(big))
# for (k in unique(big$fold)) {
#   out <- big$fold == k
#   ry[out] <- big$y[out] - predict(rlasso(X[!out, ], big$y[!out]), X[out, ])
#   rx[out] <- big$train[out] - predict(rlasso(X[!out, ], big$train[!out]), X[out, ])
# }
# alpha <- sum(rx * ry) / sum(rx^2)
# se <- sqrt(sum(rx^2 * (ry - alpha * rx)^2)) / sum(rx^2)
# c(estimate = alpha, se = se)
# ```

# %% [markdown]
# ## Asking the agent, and where agents go wrong: tuning learners until the estimate is significant

# %%
null = world(600, seed=31, effect=0.0)
Xn, yn, dn = arrays(null)

candidates = {"straight lines": LinearRegression(),
              "forest": RandomForestRegressor(40, min_samples_leaf=5, random_state=0),
              "boosting": GradientBoostingRegressor(n_estimators=100, max_depth=2, random_state=0)}
for k in (5, 20, 80):
    candidates[f"neighbours, k = {k}"] = KNeighborsRegressor(k)
for depth in (2, 4, 8):
    candidates[f"tree, depth {depth}"] = DecisionTreeRegressor(max_depth=depth, random_state=0)

rows = []
for name, learner in candidates.items():
    for n_folds in (2, 5):
        for seed in range(5):
            est, s_e, y_res, d_res = dml_plr(yn, dn, Xn, learner, learner, n_folds, seed)
            rows.append({"learner": name, "folds": n_folds, "seed": seed, "estimate": est, "se": s_e,
                         "error, outcome": np.sqrt(np.mean(y_res ** 2)),
                         "error, treatment": np.sqrt(np.mean(d_res ** 2))})
search = pd.DataFrame(rows)
search["p"] = 2 * stats.norm.sf(np.abs(search.estimate / search.se))

print(f"{len(search)} specifications, {(search.p < 0.05).sum()} with p < 0.05, "
      f"smallest p = {search.p.min():.4f}")
by_learner = search.groupby("learner").agg(
    lowest=("estimate", "min"), highest=("estimate", "max"),
    significant=("p", lambda p: int((p < 0.05).sum())),
    error_outcome=("error, outcome", "mean"), error_treatment=("error, treatment", "mean"))
by_learner.sort_values("error_outcome").round(3)

# %%
# Figure: Ninety DML estimates from one simulated dataset in which training has no effect, sorted, with 95 per cent intervals.
ordered = search.sort_values("estimate").reset_index(drop=True)
hit = ordered.p < 0.05
fig, ax = plt.subplots(figsize=(7, 3.2))
for flag, colour in ((False, "#9aa0a8"), (True, ORANGE)):
    part = ordered[hit == flag]
    ax.vlines(part.index, part.estimate - 1.96 * part.se, part.estimate + 1.96 * part.se,
              color=colour, lw=1.1)
    ax.scatter(part.index, part.estimate, color=colour, s=9, zorder=3)
ax.axhline(0, color=INK, lw=1)
ax.set_xlabel("specification, sorted by estimate")
ax.set_ylabel("estimated effect of training")
ax.set_xticks([])
fig.tight_layout()
plt.show()

# %%
best_y = by_learner.error_outcome.idxmin()
best_d = by_learner.error_treatment.idxmin()
est, s_e, _, _ = dml_plr(yn, dn, Xn, candidates[best_y], candidates[best_d], 5, 0)
print(f"outcome learner: {best_y};  treatment learner: {best_d}")
print(f"estimate {est:.3f} ({s_e:.3f}), p = {2 * stats.norm.sf(abs(est / s_e)):.2f}")


# %% [markdown]
# ## Against the experimental benchmark: machine-learning adjustment in a trial, where the truth is known

# %%
def prepare(d):
    return d.assign(u74=(d.re74 == 0).astype(int), u75=(d.re75 == 0).astype(int)).reset_index(drop=True)

experiment = prepare(pd.concat([trained, controls]))
with_psid, with_cps = prepare(pd.concat([trained, psid])), prepare(pd.concat([trained, cps]))
nsw_x = covs + ["u74", "u75"]
exp_t = sp.ttest(experiment, "re78", by="treat", unequal=True, reverse=True)
print(f"experimental difference in means: {exp_t.estimate:,.0f} (SE {exp_t.se:,.0f})")


# %% [markdown]
# ### In the trial

# %%
def trial_fit(ml_g, ml_m):
    return sp.dml(experiment, y="re78", treat="treat", covariates=nsw_x, ml_g=ml_g, ml_m=ml_m,
                  n_rep=15, random_state=0, store_oof=True)

trial = {"straight lines for both": trial_fit("linear", "linear"),
         "boosting for earnings,\nknown share for treatment": trial_fit("gbm", DummyRegressor()),
         "boosting for both": trial_fit("gbm", "gbm")}
pd.DataFrame({name.replace("\n", " "): {
    "lowest split": min(f.model_info["theta_all_reps"]),
    "highest split": max(f.model_info["theta_all_reps"]),
    "median (reported)": f.estimate, "se": f.se,
    "R² outcome": f.model_info["diagnostics"]["ml_g_within_r2"],
    "R² treatment": f.model_info["diagnostics"]["ml_m_within_r2"]} for name, f in trial.items()}).T.round(2)

# %%
# Figure: DML in the NSW experiment: the estimate in each of 15 random splits into folds, for three choices of learners.
fig, ax = plt.subplots(figsize=(7, 2.8))
ax.axvspan(exp_t.ci[0], exp_t.ci[1], color=BLUE, alpha=0.10, lw=0)
ax.axvline(exp_t.estimate, color=BLUE, lw=1)
for row, (name, f) in enumerate(trial.items()):
    yy = len(trial) - 1 - row
    ax.scatter(f.model_info["theta_all_reps"], [yy] * 15, color=INK, alpha=0.55, s=22, zorder=3)
    ax.plot([f.estimate] * 2, [yy - 0.28, yy + 0.28], color=INK, lw=2.2)
ax.set_yticks(range(len(trial)), list(trial)[::-1])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, len(trial) - 0.4)
ax.set_xlim(900, 2900)
ax.set_xlabel("estimated effect on 1978 earnings, dollars")
ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()

# %%
# Figure: Out-of-fold predictions of treatment in the NSW experiment from boosted trees, one split.
oof = trial["boosting for both"].get_residuals()
m_hat = oof.m_hat[oof.rep == 0]
fig, ax = plt.subplots(figsize=(7, 2.8))
ax.hist(m_hat, bins=np.arange(-0.2, 1.4, 0.05), color=BLUE, alpha=0.8, edgecolor="white", linewidth=0.5)
ax.axvline(experiment.treat.mean(), color=INK, lw=1.6)
for edge in (0, 1):
    ax.axvline(edge, color=MUTED, lw=0.9, ls=":")
ax.text(experiment.treat.mean() + 0.02, ax.get_ylim()[1] * 0.9, "true probability,\nfor everyone", fontsize=8.5, color=INK, va="top")
ax.set_xlabel("out-of-fold predicted probability of being assigned to training")
ax.set_ylabel("participants")
fig.tight_layout()
plt.show()

with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    aipw = sp.dml(experiment, y="re78", treat="treat", covariates=nsw_x, model="irm",
                  ml_g="gbm", ml_m="gbm")
print(caught[0].category.__name__ + ":", str(caught[0].message)[:118])
print(f"predictions from {m_hat.min():.2f} to {m_hat.max():.2f}; "
      f"share outside 0.2 to 0.6: {((m_hat < 0.2) | (m_hat > 0.6)).mean():.2f}")
print(f"model='irm' with boosting for both: {aipw.estimate:,.0f} (SE {aipw.se:,.0f})")

# %% [markdown]
# ### With survey respondents as the comparison group

# %%
for name, rows_ in (("as stacked", with_psid), ("shuffled", with_psid.sample(frac=1, random_state=0))):
    lasso = LassoCV(cv=5, random_state=42).fit(rows_[nsw_x], rows_.treat)
    print(f"{name:<11} controls kept: {int((lasso.coef_ != 0).sum())}   "
          f"R² for treatment: {lasso.score(rows_[nsw_x], rows_.treat):.2f}")

# %%
rows = []
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for group, data in (("PSID", with_psid), ("CPS", with_cps)):
        for learner_name, learner in (("straight lines", "linear"), ("boosting", "gbm")):
            plr = sp.dml(data, y="re78", treat="treat", covariates=nsw_x, ml_g=learner, ml_m=learner)
            att = sp.dml(data, y="re78", treat="treat", covariates=nsw_x, model="irm", score="ATTE",
                         ml_g=learner, ml_m=learner)
            info = att.model_info["diagnostics"]
            rows.append({"comparison": group, "learners": learner_name,
                         "partially linear": plr.estimate, "se": plr.se,
                         "ATT (irm)": att.estimate, "se ": att.se,
                         "propensity below 0.01": info["n_clipped_below"] / len(data),
                         "sd of treatment residual": plr.model_info["diagnostics"]["d_resid_std"]})
observational = pd.DataFrame(rows).set_index(["comparison", "learners"])
observational.round({"partially linear": 0, "se": 0, "ATT (irm)": 0, "se ": 0,
                     "propensity below 0.01": 2, "sd of treatment residual": 3})

# %%
# Figure: DML estimates of the effect of NSW training on 1978 earnings with 95 per cent intervals, against the experimental benchmark (band).
med = trial["boosting for earnings,\nknown share for treatment"]
plot_rows = [("Experiment: difference in means", exp_t.estimate, exp_t.se, BLUE),
             ("Experiment: DML, known share", med.estimate, med.se, BLUE)]
for (group, learner_name), r in observational.iterrows():
    colour = GREEN if group == "PSID" else PURPLE
    plot_rows.append((f"{group}: partially linear, {learner_name}", r["partially linear"], r["se"], colour))
    plot_rows.append((f"{group}: ATT, {learner_name}", r["ATT (irm)"], r["se "], colour))

fig, ax = plt.subplots(figsize=(7, 4))
ax.axvspan(exp_t.ci[0], exp_t.ci[1], color=BLUE, alpha=0.10, lw=0)
ax.axvline(exp_t.estimate, color=BLUE, lw=1)
ax.axvline(0, color="#bbbbbb", lw=0.8)
for yy, (name, est, s_e, colour) in enumerate(plot_rows[::-1]):
    ax.plot([est - 1.96 * s_e, est + 1.96 * s_e], [yy, yy], color=colour, lw=1.6)
    ax.scatter(est, yy, color=colour, s=34, zorder=3)
ax.set_yticks(range(len(plot_rows)), [r[0] for r in plot_rows[::-1]], fontsize=8.5)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlim(-5000, 7000)
ax.set_xlabel("estimated effect on 1978 earnings, dollars")
ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()
inside = sum(abs(est - exp_t.estimate) < 1.96 * s_e for _, est, s_e, _ in plot_rows[2:])
print(f"intervals of the eight survey rows that contain {exp_t.estimate:,.0f}: {inside}")


# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: three numbers called the effect
#
# Three hundred people are in two cells.
#
# | Cell | People | Trained | Share trained $p$ | Mean if untrained | Effect |
# |---|---|---|---|---|---|
# | A | 200 | 100 | 0.5 | 12 | 1 |
# | B | 100 | 80 | 0.8 | 6 | 4 |
#
# \(a\) Compute the difference in means between all trained and all
# untrained. (b) Compute the average effect over everyone (the ATE), the
# average effect over the trained (the ATT), and what the regression of
# residual on residual returns. (c) The programme expands in cell B until
# all 100 people there are trained. Which of the three numbers in (b) can
# still be estimated from the data, and what does the residual regression
# return now?

# %% [markdown]
# ### What does DML repair?
#
# For each analysis of a training programme, say which row of the table of
# assumptions in this chapter is in question, and whether an orthogonal
# score, cross-fitting, a better learner, or none of them deals with it.
#
# \(a\) Earnings without training are predicted by a forest tuned by
# cross-validation, and the effect is the mean gap between the trained
# workers' earnings and their predictions.
#
# \(b\) Workers who are more determined both enrol more often and earn more.
# Nothing in the file measures determination.
#
# \(c\) The analyst adds earnings in the six months after the programme to
# the controls. The out-of-fold $R^2$ of the outcome learner rises from 0.4
# to 0.7.
#
# \(d\) The analyst adds the caseworker's referral to the controls. Referred
# workers almost always enrol and others almost never do. A referral has no
# effect of its own on earnings.
#
# \(e\) In a randomized trial the out-of-fold $R^2$ of the treatment learner
# is slightly negative.

# %% [markdown]
# ### By hand, then compute: two leaks
#
# The chapter found that without cross-fitting, a nearest-neighbour outcome
# learner with $k$ neighbours and a treatment learner with 20 give the
# truth times $(1 - 1/k)/(1 - 1/20)$.
#
# \(a\) By that formula, what does the estimate centre on with 4 neighbours
# for the outcome and 20 for treatment? (b) Apply the same reasoning to 4
# neighbours for both learners, and to 20 for the outcome with 4 for
# treatment. (c) Check all three in the 200 simulated datasets, with
# `world`, `arrays` and `knn_predict`. One of the three predictions fails.
# Which, and what does that say about skipping cross-fitting when "both
# learners are the same"?

# %%
def leak_world(seed, pairs):
    """Partialling out with both learners trained on the people they predict."""
    Xw, yw, dw = arrays(world(1000, seed))
    ks = sorted({k for pair in pairs for k in pair})
    l_in, m_in = knn_predict(Xw, yw, Xw, ks), knn_predict(Xw, dw, Xw, ks)
    return {f"outcome {ky}, treatment {kd}":
            ((yw - l_in[ky]) @ (dw - m_in[kd])) / ((dw - m_in[kd]) @ (dw - m_in[kd]))
            for ky, kd in pairs}

leaks = pd.DataFrame([leak_world(s, [(4, 20), (4, 4), (2, 2), (20, 4)]) for s in WORLDS])
leaks.agg(["mean", "std"]).round(3).T


# %% [markdown]
# ### Compute: a forest that has seen the answers
#
# The chapter says that with a forest and no cross-fitting "the residuals
# are far too small and nothing in the output says so". Show it on `sim`,
# with a forest of 200 fully grown trees (`min_samples_leaf=1`) for the
# outcome. Compute the partialling-out estimate, its standard error and the
# standard deviation of both residuals four ways: the forest for both
# nuisances or the forest for the outcome with a linear regression for
# treatment, each cross-fitted with `dml_plr` or fitted and predicted on
# the same people. (a) By how much do the residuals shrink without
# cross-fitting? (b) Which of the four estimates is badly wrong, and why
# that one? (c) What does its standard error say?

# %%
def residual_fit(y_res, d_res):
    theta = (y_res @ d_res) / (d_res @ d_res)
    psi = (y_res - theta * d_res) * d_res
    return theta, np.sqrt(np.mean(psi ** 2) / np.mean(d_res ** 2) ** 2 / len(y_res))

deep = RandomForestRegressor(n_estimators=200, min_samples_leaf=1, random_state=0)
line = LinearRegression()
y_seen, d_seen = y - deep.fit(X, y).predict(X), d - deep.fit(X, d).predict(X)   # no cross-fitting
d_line = d - line.fit(X, d).predict(X)
_, _, y_out, d_out = dml_plr(y, d, X, deep, deep)                               # cross-fitted
_, _, _, d_line_out = dml_plr(y, d, X, deep, line)

pd.DataFrame({
    "forest for both, cross-fitted": [*residual_fit(y_out, d_out), y_out.std(), d_out.std()],
    "forest for both, same people": [*residual_fit(y_seen, d_seen), y_seen.std(), d_seen.std()],
    "forest and line, cross-fitted": [*residual_fit(y_out, d_line_out), y_out.std(), d_line_out.std()],
    "forest and line, same people": [*residual_fit(y_seen, d_line), y_seen.std(), d_line.std()]},
    index=["estimate", "se", "sd of outcome residual", "sd of treatment residual"]).T.round(3)

# %% [markdown]
# ### Simulation: one dataset, three right answers
#
# Simulate 4,000 people with two covariates. The probability of training
# rises with the first covariate, and the effect of training falls with
# it, from about 3 for people who are rarely trained to about 1 for people
# who usually are:
#
# $$
# m(X) = \frac{1}{1 + e^{\,1 - 1.5 X_1}}, \qquad
# \tau(X) = 1 + \frac{2}{1 + e^{\,2 X_1}}, \qquad
# Y = \tau(X)\,D + X_1 + 0.5\,X_2 + \varepsilon .
# $$
#
# \(a\) From the simulation's own columns, compute the ATE, the ATT and the
# average of $\tau$ weighted by $m(1-m)$. (b) Estimate the effect with
# `sp.dml` three times: `model="plr"`, and `model="irm"` with
# `score="ATE"` and with `score="ATTE"`, using boosted trees for both
# nuisances. (c) An agent runs the partially linear model and reports its
# estimate as "the average treatment effect". The estimate has a small
# standard error and the learners fit well. What is wrong?

# %%
rng_het = np.random.default_rng(1705)
n_het = 4000
x1, x2 = rng_het.normal(size=n_het), rng_het.normal(size=n_het)
m_het = 1 / (1 + np.exp(1 - 1.5 * x1))                 # P(train | x)
tau_het = 1 + 2 / (1 + np.exp(2 * x1))                 # effect of training at x
d_het = rng_het.binomial(1, m_het)
het = pd.DataFrame({"x1": x1, "x2": x2, "d": d_het,
                    "y": tau_het * d_het + x1 + 0.5 * x2 + rng_het.normal(size=n_het)})

truth = {"plr": np.average(tau_het, weights=m_het * (1 - m_het)),
         "ATE": tau_het.mean(), "ATTE": tau_het[d_het == 1].mean()}
rows = {}
for name, options in (("plr", {"model": "plr"}), ("ATE", {"model": "irm", "score": "ATE"}),
                      ("ATTE", {"model": "irm", "score": "ATTE"})):
    fit_het = sp.dml(het, y="y", treat="d", covariates=["x1", "x2"], ml_g="gbm", ml_m="gbm",
                     random_state=0, **options)
    rows[name] = {"target in this sample": truth[name], "estimate": fit_het.estimate, "se": fit_het.se}
print(f"{d_het.mean():.0%} trained")
pd.DataFrame(rows).T.round(3)

# %% [markdown]
# ### Compute: use the known probability
#
# In the NSW experiment, `model="irm"` with boosted trees for both
# nuisances returned 314 dollars with a standard error of 1,911. The
# chapter ended that passage with "when the assignment probability is
# known, use it". Do so: run the same model on `experiment` with
# `ml_m=DummyClassifier(strategy="prior")`, which predicts the share
# trained in the training folds for everyone, and `n_rep=15`. Compare the
# result with the first attempt and with the difference in means. What
# changed, and what did not need to?

# %%
from sklearn.dummy import DummyClassifier

known = sp.dml(experiment, y="re78", treat="treat", covariates=nsw_x, model="irm",
               ml_g="gbm", ml_m=DummyClassifier(strategy="prior"), n_rep=15, random_state=0)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    boosted = sp.dml(experiment, y="re78", treat="treat", covariates=nsw_x, model="irm",
                     ml_g="gbm", ml_m="gbm", n_rep=15, random_state=0)
print(f"boosting, one split:          {aipw.estimate:,.0f} (SE {aipw.se:,.0f})")
for name, fit in (("boosting, median of 15:   ", boosted), ("known share, median of 15:", known)):
    splits = fit.model_info["theta_all_reps"]
    print(f"{name}    {fit.estimate:,.0f} (SE {fit.se:,.0f}); splits from {min(splits):,.0f} to {max(splits):,.0f}")
print(f"difference in means:          {exp_t.estimate:,.0f} (SE {exp_t.se:,.0f})")
print(f"fitted propensities from {known.model_info['diagnostics']['pscore_min']:.3f} "
      f"to {known.model_info['diagnostics']['pscore_max']:.3f}")

# %% [markdown]
# ### Compute: a placebo outcome
#
# Training began after 1975, so it cannot have changed earnings in 1975.
# Estimate the "effect" of training on `re75` with the partially linear
# model, controlling for the six demographic covariates, `re74` and `u74`,
# with straight lines and with boosted trees, and `n_rep=5`. Do it for the
# trained against the randomized controls and for the trained against the
# PSID respondents. (a) What should the estimates be if the controls are
# enough for unconfoundedness? (b) What do you find? (c) Does the more
# flexible learner help, and what does that say about where the problem
# lies?

# %%
earlier = ["age", "educ", "black", "hisp", "married", "nodegree", "re74", "u74"]
rows = {}
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for group, data in (("randomized controls", experiment), ("PSID", with_psid)):
        for learner_name, learner in (("straight lines", "linear"), ("boosting", "gbm")):
            pl = sp.dml(data, y="re75", treat="treat", covariates=earlier,
                        ml_g=learner, ml_m=learner, n_rep=5, random_state=0)
            rows[group, learner_name] = {
                "'effect' on 1975 earnings": pl.estimate, "se": pl.se,
                "lowest split": min(pl.model_info["theta_all_reps"]),
                "highest split": max(pl.model_info["theta_all_reps"])}
pd.DataFrame(rows).T.round(0).astype(int)

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent the file of NSW trainees and PSID respondents and
# ask for "the effect of training on 1978 earnings, using double machine
# learning". It returns this.
#
# > I used double machine learning with all 14 available covariates. A
# > random forest predicts earnings (R² = 0.93) and a logistic regression
# > predicts treatment; I fitted both on the full sample and regressed the
# > residuals. I compared four learners for the outcome and kept the
# > forest, which gave the most stable and significant result. The average
# > treatment effect is 2,310 dollars (SE 410, p < 0.001, random_state =
# > 42). Because the forest captures non-linearities and interactions
# > automatically, the estimate is robust to confounding.
#
# Find at least five problems. Then write the instruction you would have
# given at the start to prevent them.
