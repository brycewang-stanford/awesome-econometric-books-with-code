# %% [markdown]
# # Chapter 18. Heterogeneous Effects and Policy Learning
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Heterogeneous Effects and Policy Learning](https://brycewang-stanford.github.io/statspai-book/chapters/18-heterogeneous-effects.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/18-heterogeneous-effects.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# th = sp.datasets.thornton_hiv(complete_case=True).dropna(subset=["age"])
# th["far"] = th["over"].astype(int)          # lives more than 1.5 km away
# fit = sp.regress("got ~ any * far", th, robust="hc2")
# b, (low, high) = fit.params, fit.conf_int().loc["any:far"]
# print(f"effect of the offer, near  {b['any']:.3f}")
# print(f"effect of the offer, far   {b['any'] + b['any:far']:.3f}")
# print(f"far minus near             {b['any:far']:.3f}  ({low:.3f} to {high:.3f})")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp
from scipy import stats
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold

BLUE, ORANGE, INK, MUTED, GREEN = "#257de0", "#f47230", "#1c2333", "#666666", "#2a9d6f"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## The question: who benefits most from treatment?

# %%
th = sp.datasets.thornton_hiv(complete_case=True).dropna(subset=["age"]).reset_index(drop=True)
th["district"] = np.where(th["rumphi"] == 1, "Rumphi",
                          np.where(th["balaka"] == 1, "Balaka", "Mchinji"))
for col in ["any", "got", "male", "rumphi", "balaka"]:
    th[col] = th[col].astype(int)
th["far"] = th["over"].astype(int)                 # more than 1.5 km from the centre
th["hiv"] = (th["hiv2004"] == 1).astype(int)

print(f"{len(th):,} people; {th['any'].sum():,} offered an incentive; "
      f"{th['far'].sum():,} live more than 1.5 km from the centre")


# %% [markdown]
# ### One table, two effects

# %%
def effect(g, y="got", d="any"):
    """Difference in means between the arms of g, with the Neyman standard error."""
    y1, y0 = g.loc[g[d] == 1, y], g.loc[g[d] == 0, y]
    n1, n0 = len(y1), len(y0)
    se = np.sqrt(y1.var(ddof=1) / n1 + y0.var(ddof=1) / n0) if min(n1, n0) > 1 else np.nan
    return pd.Series({"treated": n1, "untreated": n0, "mean, treated": y1.mean(),
                      "mean, untreated": y0.mean(), "effect": y1.mean() - y0.mean(), "se": se})

counts = th.groupby(["far", "any"])["got"].agg(people="size", collected="sum").unstack("any")
counts.index = ["near", "far"]
print(counts.to_string(), "\n")

by_far = th.groupby("far").apply(effect, include_groups=False)
by_far.index = ["near", "far"]
by_far.astype({"treated": int, "untreated": int}).round(4)

# %%
# Figure: The conditional effect as the gap between two curves.
th["dist_group"] = pd.qcut(th["distvct"], 5, labels=False)
mid = th.groupby("dist_group")["distvct"].mean()
by_dist = th.groupby("dist_group").apply(effect, include_groups=False)

fig, (ax, ax_gap) = plt.subplots(2, 1, figsize=(7, 4.6), sharex=True,
                                 gridspec_kw={"height_ratios": [1.5, 1]})
ax.fill_between(mid, by_dist["mean, untreated"], by_dist["mean, treated"], color=BLUE, alpha=0.08, lw=0)
ax.plot(mid, by_dist["mean, treated"], "o-", color=BLUE, lw=2)
ax.plot(mid, by_dist["mean, untreated"], "o-", color=ORANGE, lw=2)
ax.text(mid.iloc[-1] + 0.1, by_dist["mean, treated"].iloc[-1], r"offered: $\hat\mu_1(x)$", color=BLUE, va="center")
ax.text(mid.iloc[-1] + 0.1, by_dist["mean, untreated"].iloc[-1], r"not offered: $\hat\mu_0(x)$", color=ORANGE, va="center")
ax.annotate("", xy=(mid.iloc[2], by_dist["mean, treated"].iloc[2] - 0.02),
            xytext=(mid.iloc[2], by_dist["mean, untreated"].iloc[2] + 0.02),
            arrowprops=dict(arrowstyle="<->", color=INK, lw=1))
ax.text(mid.iloc[2] + 0.07, 0.57, r"$\hat\tau(x)$", color=INK)
ax.set_ylim(0, 1)
ax.set_ylabel("share collecting")

ax_gap.axhline(effect(th)["effect"], color=MUTED, lw=1, ls="--")
ax_gap.errorbar(mid, by_dist["effect"], yerr=1.96 * by_dist["se"], fmt="o", color=INK, lw=1.2, capsize=3)
ax_gap.set_ylim(0.2, 0.65)
ax_gap.set_ylabel("effect of the offer")
ax_gap.set_xlabel("distance from the results centre, km")
ax_gap.set_xlim(0, 5.6)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Two cautions about what a conditional effect means

# %% [markdown]
# ## The target trial: a trial large enough to estimate effects by subgroup

# %%
overall = effect(th)
gap = by_far.loc["far", "effect"] - by_far.loc["near", "effect"]
gap_se = np.hypot(by_far.loc["far", "se"], by_far.loc["near", "se"])
print(f"overall effect       {overall['effect']:.4f}   se {overall['se']:.4f}")
print(f"far minus near       {gap:.4f}   se {gap_se:.4f}   z = {gap / gap_se:.2f}")
print(f"se of the difference / se of the overall effect: {gap_se / overall['se']:.2f}")

# %%
z_80 = stats.norm.ppf(0.975) + stats.norm.ppf(0.80)       # 80% power: the effect is 2.80 standard errors
planned_n = int(np.ceil((2 * z_80 / 0.2) ** 2))           # half treated, outcome sd 1: se = 2 / sqrt(n)

def power_by_formula(true_value, se):
    return stats.norm.cdf(true_value / se - 1.96) + stats.norm.cdf(-true_value / se - 1.96)

def share_significant(n, reps, draw):
    """Share of simulated trials in which the average effect, and the gap between two halves, are significant."""
    hits = np.zeros(2)
    for _ in range(reps):
        treated = draw.permutation(n) < n // 2
        group = draw.random(n) < 0.5                       # measured before the draw, unrelated to anything
        outcome = draw.normal(0, 1, n) + np.where(group, 0.25, 0.15) * treated

        def diff(rows):
            a, b = outcome[rows & treated], outcome[rows & ~treated]
            return a.mean() - b.mean(), a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)

        (e_all, v_all), (e_1, v_1), (e_0, v_0) = diff(np.ones(n, bool)), diff(group), diff(~group)
        hits += [abs(e_all) > 1.96 * np.sqrt(v_all), abs(e_1 - e_0) > 1.96 * np.sqrt(v_1 + v_0)]
    return hits / reps

power_rng = np.random.default_rng(1801)
size_check = {}
for times in (1, 2, 4, 8, 16, 32):
    people = times * planned_n
    sim_average, sim_gap = share_significant(people, 1000, power_rng)
    size_check[f"{times} x {planned_n}"] = {
        "people": people, "average, simulated": sim_average, "average, formula": power_by_formula(0.2, 2 / np.sqrt(people)),
        "gap, simulated": sim_gap, "gap, formula": power_by_formula(0.1, 4 / np.sqrt(people))}
size_check = pd.DataFrame(size_check).T
size_check.round(3).astype({"people": int})

# %% [markdown]
# ## What replaces randomization: unconfoundedness within each subgroup

# %%
pd.DataFrame({
    "share offered": th.groupby("district")["any"].mean(),
    "share far": th.groupby("district")["far"].mean(),
    "collected, not offered": th[th["any"] == 0].groupby("district")["got"].mean(),
}).round(3)

# %%
rows = {}
for name, value in [("near", 0), ("far", 1)]:
    g = th[th["far"] == value]
    blocked = sp.difference_in_means(g, "got", "any", blocks="district")
    rows[name] = {"ignoring district": by_far.loc[name, "effect"],
                  "within district": blocked.estimate, "se": blocked.se}
blocked_far = pd.DataFrame(rows).T
blocked_far.round(4)

# %% [markdown]
# ## Doing it by hand: effect modification by stratification, then meta-learners: S, T and X

# %% [markdown]
# ### Stratification

# %%
six = th.groupby(["district", "far"]).apply(effect, include_groups=False)
six.astype({"treated": int, "untreated": int}).round(3)

# %%
th["age_group"] = pd.qcut(th["age"], 4, labels=["11-22", "23-32", "33-43", "44-80"])
steps = {"district, distance": ["district", "far"]}
steps["+ sex"] = steps["district, distance"] + ["male"]
steps["+ age in four groups"] = steps["+ sex"] + ["age_group"]
steps["+ HIV status"] = steps["+ age in four groups"] + ["hiv"]

cells = {name: th.groupby(keys, observed=True).apply(effect, include_groups=False)
         for name, keys in steps.items()}
pd.DataFrame({name: {"cells": len(c),
                     "smallest number untreated": c["untreated"].min(),
                     "cells with fewer than 10 untreated": (c["untreated"] < 10).sum(),
                     "cells with nobody untreated": (c["untreated"] == 0).sum()}
              for name, c in cells.items()}).T.astype(int)

# %%
# Figure: Stratification running out of data.
c48 = cells["+ age in four groups"].reset_index()
district_effect = th.groupby("district").apply(effect, include_groups=False)["effect"]
colours = {"Balaka": BLUE, "Mchinji": ORANGE, "Rumphi": GREEN}

fig, ax = plt.subplots(figsize=(7, 3.8))
for name, g in c48.groupby("district"):
    ax.errorbar(g["untreated"], g["effect"], yerr=1.96 * g["se"], fmt="o", ms=4.5, lw=0.8,
                color=colours[name], alpha=0.8)
    ax.plot([1.7, 62], [district_effect[name]] * 2, color=colours[name], lw=1, ls="--")
    ax.text(72, district_effect[name], name, color=colours[name], va="center", fontsize=9)
ax.set_xscale("log")
ax.set_xticks([2, 5, 10, 20, 50], ["2", "5", "10", "20", "50"])
ax.set_xlim(1.7, 110)
ax.set_ylim(-0.45, 1.15)
ax.set_xlabel("untreated people in the cell (log scale)")
ax.set_ylabel("estimated effect in the cell")
fig.tight_layout()
plt.show()

c48["deviation"] = c48["effect"] - c48["district"].map(district_effect)
print(f"cell estimates run from {c48['effect'].min():.2f} to {c48['effect'].max():.2f}")
print(f"standard deviation of the 48 deviations from the district effect: {c48['deviation'].std():.3f}")
print(f"root mean square of their standard errors:                       {np.sqrt((c48['se']**2).mean()):.3f}")

# %% [markdown]
# ### From cells to regressions

# %% [markdown]
# ### A trial with a known effect function

# %%
features = ["prior", "attendance", "home", "school", "age"]

def tutoring_trial(n, share_tutored, seed):
    r = np.random.default_rng(seed)
    t = pd.DataFrame(r.uniform(0, 1, (n, 5)), columns=features)
    untreated_mean = (50 + 20 * np.sin(np.pi * t["prior"] * t["attendance"])
                      + 15 * (t["home"] - 0.5) ** 2 + 8 * t["school"])
    t["tau"] = 4 / (1 + np.exp(10 * (t["prior"] - 0.4)))          # the true CATE
    t["d"] = r.binomial(1, share_tutored, n)
    noise0, noise1 = r.normal(0, 4, (2, n))
    t["y0"], t["y1"] = untreated_mean + noise0, untreated_mean + t["tau"] + noise1
    t["y"] = np.where(t["d"] == 1, t["y1"], t["y0"])
    return t

pupils = tutoring_trial(8000, 0.10, seed=18)
learn = pupils.iloc[:4000].reset_index(drop=True)      # estimate on these
test = pupils.iloc[4000:].reset_index(drop=True)       # judge on these

X, d, y = learn[features].to_numpy(), learn["d"].to_numpy(), learn["y"].to_numpy()
X_test = test[features].to_numpy()
print(f"learning half: {d.sum()} tutored, {(1 - d).sum()} not; "
      f"difference in means {effect(learn, 'y', 'd')['effect']:.2f}, true average effect {learn['tau'].mean():.2f}")


# %%
def forest():
    return RandomForestRegressor(n_estimators=100, min_samples_leaf=10, random_state=0, n_jobs=1)

def rmse(estimate, truth=test["tau"]):
    return float(np.sqrt(np.mean((estimate - truth) ** 2)))


# %% [markdown]
# ### The S-learner: one regression

# %%
def s_learner(X, d, y):
    model = forest().fit(np.column_stack([X, d]), y)
    cate = lambda Z: (model.predict(np.column_stack([Z, np.ones(len(Z))]))
                      - model.predict(np.column_stack([Z, np.zeros(len(Z))])))
    return cate, model

s_cate, s_model = s_learner(X, d, y)
tau_s = s_cate(X_test)
print(f"S-learner: mean estimate {tau_s.mean():.2f} (truth {test['tau'].mean():.2f}), RMSE {rmse(tau_s):.2f}")
print("share of the forest's splitting gain that goes to each column:")
print(pd.Series(s_model.feature_importances_, index=features + ["d"]).round(3).to_string())


# %% [markdown]
# ### The T-learner: two regressions

# %%
def arm_models(X, d, y):
    return forest().fit(X[d == 1], y[d == 1]), forest().fit(X[d == 0], y[d == 0])

def t_learner(X, d, y):
    m1, m0 = arm_models(X, d, y)
    return lambda Z: m1.predict(Z) - m0.predict(Z)

t_cate = t_learner(X, d, y)
tau_t = t_cate(X_test)
print(f"T-learner: mean estimate {tau_t.mean():.2f} (truth {test['tau'].mean():.2f}), RMSE {rmse(tau_t):.2f}")

# %% [markdown]
# ### The X-learner: let the large arm help the small one

# %%
m1, m0 = arm_models(X, d, y)
i = int(np.flatnonzero(d == 1)[0])
print(f"pupil {i}: prior score {learn.loc[i, 'prior']:.2f}, tutored, scored {y[i]:.1f}")
print(f"  the untreated model predicts {m0.predict(X[[i]])[0]:.1f} for a pupil like this one")
print(f"  imputed effect: {y[i]:.1f} - {m0.predict(X[[i]])[0]:.1f} = {y[i] - m0.predict(X[[i]])[0]:.1f}"
      f"   (true CATE {learn.loc[i, 'tau']:.1f})")


# %%
def x_learner(X, d, y):
    m1, m0 = arm_models(X, d, y)
    effect_treated = y[d == 1] - m0.predict(X[d == 1])       # observed minus imputed
    effect_control = m1.predict(X[d == 0]) - y[d == 0]       # imputed minus observed
    g1 = forest().fit(X[d == 1], effect_treated)
    g0 = forest().fit(X[d == 0], effect_control)
    share = d.mean()                                         # chance of treatment, known in a trial
    return lambda Z: share * g0.predict(Z) + (1 - share) * g1.predict(Z)

x_cate = x_learner(X, d, y)
tau_x = x_cate(X_test)
print(f"X-learner: mean estimate {tau_x.mean():.2f} (truth {test['tau'].mean():.2f}), RMSE {rmse(tau_x):.2f}")

# %%
# Figure: Estimated effect for each of the 4,000 test pupils, against the prior score, for three meta-learners fitted to the same data with the same base learner.
grid = np.linspace(0, 1, 200)
truth_curve = 4 / (1 + np.exp(10 * (grid - 0.4)))
estimates = {"S-learner": tau_s, "T-learner": tau_t, "X-learner": tau_x}

fig, axes = plt.subplots(1, 3, figsize=(7, 3.3), sharey=True)
for ax, (name, est) in zip(axes, estimates.items()):
    ax.scatter(test["prior"], est, s=3, color=BLUE, alpha=0.25, linewidths=0, rasterized=True)
    ax.plot(grid, truth_curve, color=INK, lw=2)
    ax.axhline(0, color="#bbbbbb", lw=0.8)
    ax.set_title(f"{name}\nRMSE {rmse(est):.2f}", loc="left", fontsize=10, color=INK)
    ax.set_xlabel("prior score")
    ax.set_ylim(-6, 10)
axes[0].set_ylabel("estimated effect of tutoring")
fig.tight_layout()
plt.show()

# %%
rows = {}
for share in (0.5, 0.25, 0.1):
    sim = tutoring_trial(8000, share, seed=18)
    a, b = sim.iloc[:4000], sim.iloc[4000:]
    Xa, da, ya = a[features].to_numpy(), a["d"].to_numpy(), a["y"].to_numpy()
    Xb, truth = b[features].to_numpy(), b["tau"].to_numpy()
    rows[f"{share:.0%} tutored"] = {
        "S-learner": rmse(s_learner(Xa, da, ya)[0](Xb), truth),
        "T-learner": rmse(t_learner(Xa, da, ya)(Xb), truth),
        "X-learner": rmse(x_learner(Xa, da, ya)(Xb), truth)}
pd.DataFrame(rows).T.round(2)

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.metalearner, sp.causal_forest and sp.policy_tree; interactions with margins; feols and avg_slopes

# %% [markdown]
# ### sp.metalearner

# %%
known_share = DummyClassifier(strategy="prior")       # a trial: the chance of treatment is one number
fits, rows = {}, {}
for code, by_hand in [("s", s_cate), ("t", t_cate), ("x", x_cate)]:
    fits[code] = sp.metalearner(learn, y="y", treat="d", covariates=features, learner=code,
                                outcome_model=forest(), cate_model=forest(),
                                propensity_model=known_share)
    rows[f"learner='{code}'"] = {
        "largest gap from the hand version": np.abs(sp.predict_cate(fits[code], test) - by_hand(X_test)).max(),
        "mean of the fitted CATEs": fits[code].model_info["cate_mean"],
        "estimate": fits[code].estimate, "se": fits[code].se}
pd.DataFrame(rows).T.round(4)

# %% [markdown]
# ### sp.causal_forest

# %%
cf = sp.causal_forest(data=learn, y="y", d="d", x=features, n_estimators=2000, random_state=18)
tau_cf = np.ravel(cf.effect(X_test))
lower, upper = (np.ravel(a) for a in cf.effect_interval(X_test))
covered = (lower <= test["tau"]) & (test["tau"] <= upper)
fifth = pd.cut(test["prior"], 5, labels=False)

print(cf.ate())
print(f"RMSE on the test half: {rmse(tau_cf):.2f}")
print("share of splits, weighted by depth:", cf.variable_importance().round(2).to_dict())
print(f"95% intervals that contain the true CATE: {covered.mean():.1%}; average width {np.mean(upper - lower):.2f}")
print("  by fifth of the prior score:", covered.groupby(fifth).mean().round(2).tolist())
print("  mean error by fifth:        ", (pd.Series(tau_cf) - test["tau"]).groupby(fifth).mean().round(2).tolist())

# %%
# Figure: The causal forest on the tutoring trial.
fig, (ax, ax_i) = plt.subplots(1, 2, figsize=(7, 3.4), sharey=True)
ax.scatter(test["prior"], tau_cf, s=3, color=BLUE, alpha=0.25, linewidths=0, rasterized=True)
ax.plot(grid, truth_curve, color=INK, lw=2)
ax.set_title(f"Causal forest, RMSE {rmse(tau_cf):.2f}", loc="left", fontsize=10, color=INK)
ax.set_ylabel("estimated effect of tutoring")
ax.set_ylim(-2, 6.5)
show = test.sort_values("prior").index[::len(test) // 60][:60]
for i in show:
    ax_i.plot([test.loc[i, "prior"]] * 2, [lower[i], upper[i]], color=BLUE if covered[i] else ORANGE, lw=1.6)
ax_i.scatter(test.loc[show, "prior"], test.loc[show, "tau"], s=9, color=INK, zorder=3)
ax_i.set_title("Intervals for 60 pupils", loc="left", fontsize=10, color=INK)
for a in (ax, ax_i):
    a.axhline(0, color="#bbbbbb", lw=0.8)
    a.set_xlabel("prior score")
fig.tight_layout()
plt.show()

# %%
th_covs = ["distvct", "age", "male", "hiv", "rumphi", "balaka"]
th_forest = sp.causal_forest(data=th, y="got", d="any", x=th_covs, n_estimators=2000, random_state=18)
th_fitted = np.ravel(th_forest.oob_effect())
th_lower, _ = th_forest.effect_interval(th[th_covs].to_numpy())

print(th_forest.ate())
print(f"fitted effects: from {th_fitted.min():.2f} to {th_fitted.max():.2f}, standard deviation {th_fitted.std():.3f}")
print(f"people whose interval lies above zero: {(np.ravel(th_lower) > 0).mean():.0%}\n")
print(th_forest.best_linear_projection(th[th_covs].to_numpy()).round(3).to_string(), "\n")
print(th_forest.group_effects(by=th["district"].to_numpy())[
    ["n_rows", "estimate", "ci_low", "ci_high", "forest_mean"]].round(3).to_string())

# %% [markdown]
# ### Individual effects: sp.conformal_ite

# %%
effect_a = learn["tau"]                      # world A: same luck under both treatments
effect_b = learn["y1"] - learn["y0"]         # world B: separate luck
pd.DataFrame({"world A": effect_a, "world B": effect_b}).agg(
    ["mean", "std", lambda s: (s < 0).mean()]).set_axis(
    ["mean individual effect", "standard deviation", "share harmed by tutoring"]).round(2)

# %%
conformal = sp.conformal_ite(learn, y="y", d="d", X=features, model=forest())
info = conformal.model_info
c_lower, c_upper = info["cate_lower"], info["cate_upper"]
cf_lower, cf_upper = (np.ravel(a) for a in cf.effect_interval(X))

inside = lambda lo, hi, target: float(((lo <= target) & (target <= hi)).mean())
print(f"band for a tutored score: +/- {info['q_treated']:.1f}; for an untutored score: +/- {info['q_control']:.1f}")
pd.DataFrame({
    "average width": [np.mean(c_upper - c_lower), np.mean(cf_upper - cf_lower)],
    "contains the CATE": [inside(c_lower, c_upper, learn["tau"]), inside(cf_lower, cf_upper, learn["tau"])],
    "contains the individual effect, world B": [inside(c_lower, c_upper, effect_b), inside(cf_lower, cf_upper, effect_b)],
}, index=["sp.conformal_ite", "causal forest interval"]).round(3)

# %%
# Figure: Individual effects are not identified.
fig, (ax, ax_i) = plt.subplots(1, 2, figsize=(7, 3.4))
bins = np.linspace(-18, 22, 61)
ax.hist(effect_b, bins=bins, color=ORANGE, alpha=0.55, density=True)
ax.hist(effect_a, bins=bins, color=GREEN, alpha=0.75, density=True)
ax.text(5, 0.30, "world A:\nsame luck", color=GREEN, fontsize=8.5)
ax.text(8.5, 0.07, "world B:\nseparate luck", color=ORANGE, fontsize=8.5)
ax.set_xlabel("individual effect of tutoring, points")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
some = np.arange(0, 4000, 80)
for k, i in enumerate(some):
    ax_i.plot([k, k], [c_lower[i], c_upper[i]], color="#c9ccd1", lw=2.2)
    ax_i.plot([k, k], [cf_lower[i], cf_upper[i]], color=BLUE, lw=2.2)
ax_i.scatter(range(len(some)), effect_b.iloc[some], s=10, color=ORANGE, zorder=3)
ax_i.set_xticks([])
ax_i.set_xlabel("50 pupils")
ax_i.set_ylabel("effect of tutoring, points")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Checking the estimates without the truth: sp.cate_eval

# %%
test["cate_cf"] = tau_cf
test["quarter"] = pd.qcut(test["cate_cf"], 4, labels=["lowest", "second", "third", "highest"])
by_quarter = test.groupby("quarter", observed=True)
calibration = by_quarter.apply(effect, y="y", d="d", include_groups=False)[["treated", "effect", "se"]]
calibration.insert(1, "mean estimate", by_quarter["cate_cf"].mean())
calibration["true mean effect"] = by_quarter["tau"].mean()
calibration.astype({"treated": int}).round(2)

# %%
m1_test, m0_test = m1.predict(X_test), m0.predict(X_test)
rankings = {"S-learner": tau_s, "T-learner": tau_t, "X-learner": tau_x, "causal forest": tau_cf,
            "the truth": test["tau"].to_numpy(),
            "random numbers": np.random.default_rng(18).normal(size=len(test))}
evals = {name: sp.cate_eval(score, test["y"].to_numpy(), test["d"].to_numpy(),
                            e_hat=np.full(len(test), 0.1), mu1_hat=m1_test, mu0_hat=m0_test)
         for name, score in rankings.items()}
pd.DataFrame({name: {"AUTOC": ev.autoc, "se": ev.autoc_se, "Qini": ev.qini, "se ": ev.qini_se,
                     "RMSE against the truth": rmse(rankings[name])}
              for name, ev in evals.items()}).T.round(2)

# %%
# Figure: Two checks of the causal forest on the test half.
fig, (ax, ax_t) = plt.subplots(1, 2, figsize=(7, 3.4))
ax.plot([0, 4], [0, 4], color="#bbbbbb", lw=1, ls="--")
ax.errorbar(calibration["mean estimate"], calibration["effect"], yerr=1.96 * calibration["se"],
            fmt="o", color=BLUE, capsize=3, lw=1.3)
ax.scatter(calibration["mean estimate"], calibration["true mean effect"], marker="_", s=160, color=INK, zorder=3)
ax.text(0.1, 5.4, "blue: difference in means\nblack: true mean effect", fontsize=8.5, color=MUTED, va="top")
ax.set_xlabel("mean estimated effect in the quarter")
ax.set_ylabel("effect in the quarter, from outcomes")

toc = evals["causal forest"].toc_curve
toc = toc[toc["q"] >= 0.05]
ranked = test["tau"].to_numpy()[np.argsort(-tau_cf)]
true_toc = np.cumsum(ranked) / np.arange(1, len(test) + 1) - ranked.mean()
ax_t.fill_between(toc["q"], toc["ci_lower"], toc["ci_upper"], color=BLUE, alpha=0.15, lw=0)
ax_t.plot(toc["q"], toc["toc"], color=BLUE, lw=2)
ax_t.plot(np.arange(200, len(test)) / len(test), true_toc[200:], color=INK, lw=1.3, ls="--")
ax_t.axhline(0, color="#bbbbbb", lw=0.8)
ax_t.text(0.98, 0.93, "estimated from outcomes", color=BLUE, fontsize=8.5, ha="right", transform=ax_t.transAxes)
ax_t.text(0.98, 0.84, "from the true effects", color=INK, fontsize=8.5, ha="right", transform=ax_t.transAxes)
ax_t.set_xlabel("share treated, highest estimates first")
ax_t.set_ylabel("their average effect minus everyone's")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### From estimates to a rule: sp.policy_tree

# %%
cost = 1.5

def true_value(rule, pupils=test):
    """Average net gain per pupil, against tutoring nobody. Needs the true effects."""
    return float(((pupils["tau"] - cost) * rule).mean())

threshold = 0.4 + np.log(4 / cost - 1) / 10
best_rule = test["prior"] < threshold
print(f"tutor everybody: {true_value(1):.3f};  best rule, prior score below {threshold:.2f}: "
      f"{true_value(best_rule):.3f}, tutoring {best_rule.mean():.0%} of pupils")

# %%
learn["net"] = learn["y"] - cost * learn["d"]
trees = {}
with warnings.catch_warnings():
    warnings.simplefilter("ignore")              # each fit warns that its gain is uncertain
    for depth in (1, 2, 3):
        trees[depth] = sp.policy_tree(learn, y="net", treat="d", covariates=features,
                                      max_depth=depth, split_step=40, random_state=18)
print(trees[1]["rules"])
policy_table = pd.DataFrame({f"depth {depth}": {
    "share tutored": tree["fraction_treated"],
    "value, in sample": tree["value_policy_in_sample"],
    "value, cross-fitted": tree["value_policy"], "se": tree["value_policy_se"],
    "true value on the test half": true_value(tree["tree"].predict(X_test))}
    for depth, tree in trees.items()}).T
policy_table.round(3)

# %%
# Figure: The value of the learned rule by tree depth, computed three ways.
fig, ax = plt.subplots(figsize=(7, 3.4))
depths = np.array(list(trees))
ax.axhline(true_value(best_rule), color=GREEN, lw=1.2, ls="--")
ax.axhline(true_value(1), color=MUTED, lw=1.2, ls=":")
ax.plot(depths, policy_table["value, in sample"], "o-", color=ORANGE, lw=2)
ax.errorbar(depths + 0.03, policy_table["value, cross-fitted"], yerr=1.96 * policy_table["se"],
            fmt="o-", color=BLUE, lw=2, capsize=3, elinewidth=1)
ax.plot(depths, policy_table["true value on the test half"], "o-", color=INK, lw=2)
for column, label, colour in [("value, in sample", "in sample", ORANGE), ("value, cross-fitted", "cross-fitted", BLUE),
                              ("true value on the test half", "true", INK)]:
    ax.text(3.1, policy_table[column].iloc[-1], label, color=colour, va="center")
ax.text(1.5, true_value(best_rule) + 0.04, "best possible rule", color=GREEN, fontsize=8.5, ha="center")
ax.text(1.5, true_value(1) + 0.04, "tutor everybody", color=MUTED, fontsize=8.5, ha="center")
ax.set_xticks(depths)
ax.set_xlim(0.8, 3.6)
ax.set_xlabel("depth of the policy tree")
ax.set_ylabel("value per pupil, net of cost")
fig.tight_layout()
plt.show()


# %%
def by_percentile(score):
    return test["tau"].to_numpy()[np.argsort(-score, kind="stable")].reshape(100, -1).mean(axis=1).round(4).tolist()



# %% [markdown]
# ### In Stata and R: interactions and margins

# %%
binary = sp.regress("got ~ any * far", th, robust="hc2")
print(pd.DataFrame({"coef": binary.params, "se": binary.std_errors}).round(4).to_string())


# %% [markdown]
# *Stata:*
#
# ```stata
# use thornton18, clear
# regress got i.any##i.far, vce(hc2)
# margins far, dydx(any)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
# library(marginaleffects)
#
# th <- as.data.frame(read_dta("thornton18.dta"))
# feols(got ~ any * far, data = th, vcov = "HC2")
# print(avg_slopes(lm(got ~ any * far, data = th), variables = "any", by = "far", vcov = "HC2"),
#       digits = 6)
# ```

# %% [markdown]
# ## Asking the agent, and where agents go wrong: subgroup fishing

# %% [markdown]
# ### A trial in which nothing differs

# %%
def subgroup_tests(y, d, G):
    """For each column of G: the effect in its two groups, their standard errors, and z for the gap."""
    est, var = [], []
    for side in (G, ~G):
        t1, t0 = side & d[:, None], side & ~d[:, None]
        n1, n0 = t1.sum(0), t0.sum(0)
        m1, m0 = (y[:, None] * t1).sum(0) / n1, (y[:, None] * t0).sum(0) / n0
        var.append(((y[:, None] - m1) ** 2 * t1).sum(0) / (n1 - 1) / n1
                   + ((y[:, None] - m0) ** 2 * t0).sum(0) / (n0 - 1) / n0)
        est.append(m1 - m0)
    est, var = np.array(est), np.array(var)
    return est, np.sqrt(var), (est[0] - est[1]) / np.sqrt(var.sum(0))

sim = np.random.default_rng(18)
n_trials, n, k = 2000, 2000, 20
z, gap, z_fresh, z_groups = np.empty((n_trials, k)), np.empty((n_trials, k)), np.empty(n_trials), np.empty((n_trials, 2))
half = np.arange(n) < n // 2
for i in range(n_trials):
    arm = sim.permutation(n) < n // 2
    outcome = 50 + 0.5 * arm + sim.normal(0, 4, n)
    flags = sim.random((n, k)) < 0.5
    est, se, z[i] = subgroup_tests(outcome, arm, flags)
    gap[i], z_groups[i] = est[0] - est[1], est[:, 0] / se[:, 0]
    pick = np.abs(subgroup_tests(outcome[half], arm[half], flags[half])[2]).argmax()        # search one half,
    z_fresh[i] = subgroup_tests(outcome[~half], arm[~half], flags[~half][:, [pick]])[2][0]  # test in the other

significant = np.abs(z) > 1.96
winner = np.abs(gap[np.arange(n_trials), np.abs(z).argmax(axis=1)])
print(f"one characteristic named in advance: significant in {significant[:, 0].mean():.1%} of trials")
print(f"at least one of 20 significant:      {significant.any(axis=1).mean():.1%} of trials")
print(f"average size of the largest of the 20 estimated gaps: {winner.mean():.2f} (true gap 0, true effect 0.5)")
print(f"the winning characteristic, tested on the other half: significant in {(np.abs(z_fresh) > 1.96).mean():.1%}")

# %%
# Figure: Subgroup search in a trial with a constant effect.
example = int(np.flatnonzero(significant.sum(axis=1) == 1)[0])
width = 1.96 * gap[example] / z[example]
ks = np.arange(1, k + 1)
found = [significant[:, :j].any(axis=1).mean() for j in ks]
bonferroni = [(np.abs(z[:, :j]) > stats.norm.ppf(1 - 0.025 / j)).any(axis=1).mean() for j in ks]

fig, (ax, ax_k) = plt.subplots(1, 2, figsize=(7, 3.4))
for j in range(k):
    colour = ORANGE if significant[example, j] else MUTED
    ax.plot([gap[example, j] - width[j], gap[example, j] + width[j]], [j, j], color=colour, lw=1.6)
    ax.scatter(gap[example, j], j, color=colour, s=16, zorder=3)
ax.axvline(0, color=INK, lw=0.9)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("difference in effect between the two groups")
ax.set_title(f"Trial {example + 1}: 20 characteristics", loc="left", fontsize=10, color=INK)
ax_k.plot(ks, 1 - 0.95 ** ks, color=ORANGE, lw=1)
ax_k.scatter(ks, found, color=ORANGE, s=18)
ax_k.scatter(ks, bonferroni, color=BLUE, s=18)
ax_k.text(12, 0.58, "any p < 0.05", color=ORANGE, fontsize=9, ha="right")
ax_k.text(20, 0.10, "any p < 0.05 / k", color=BLUE, fontsize=9, ha="right")
ax_k.set_xticks([1, 5, 10, 15, 20])
ax_k.set_ylim(0, 0.75)
ax_k.set_xlabel("characteristics examined, k")
ax_k.set_ylabel("share of trials with a finding")
fig.tight_layout()
plt.show()

# %%
each = np.abs(z_groups) > 1.96
print(f"significant in both groups {each.all(axis=1).mean():.1%}, in exactly one "
      f"{(each.sum(axis=1) == 1).mean():.1%}, in neither {(~each.any(axis=1)).mean():.1%}")

# %%
last = pd.DataFrame(flags, columns=[f"g{j}" for j in range(k)]).astype(int).assign(outcome=outcome, arm=arm.astype(int))
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    p_values = [sp.regress(f"outcome ~ arm * g{j}", last, robust="hc2").pvalues[f"arm:g{j}"] for j in range(k)]
print(f"smallest of {k} interaction p-values: {min(p_values):.3f}\n")
print(caught[-1].category.__name__ + ":", str(caught[-1].message).split(" Refits")[0])

# %% [markdown]
# ### What agents do, and what to ask for

# %% [markdown]
# ## Against the experimental benchmark: pre-specified subgroups in a trial, and calibration on experimental data

# %% [markdown]
# ### Three splits, written down first

# %%
panel = sp.load_dataset("lalonde_panel")
earnings = panel.pivot(index="id", columns="year", values="re").rename(columns={1975: "re75", 1978: "re78"})
people = panel[panel.year == 1975].drop(columns=["year", "re"]).merge(earnings, on="id")
dw = people[(people["sample"] == 1) & (people["dwincl"] == 1)].assign(treat=lambda t: t["treated"].astype(int))
obs = pd.concat([dw[dw.treat == 1], people[people["sample"] == 3].assign(treat=0)])   # trained + PSID
nsw_covs = ["age", "educ", "black", "hisp", "married", "nodegree", "re74", "re75"]
print(f"simulated: {panel.attrs['simulated']};  trained {dw.treat.sum()}, controls {(1 - dw.treat).sum()}, "
      f"PSID {(obs.treat == 0).sum():,}\n")

splits = {"no earnings in 1974": lambda t: t["re74"] == 0, "some earnings in 1974": lambda t: t["re74"] > 0,
          "no degree": lambda t: t["nodegree"] == 1, "degree": lambda t: t["nodegree"] == 0,
          "under 25": lambda t: t["age"] < 25, "25 or older": lambda t: t["age"] >= 25}
rows = {}
for name, member in splits.items():
    trial, g = effect(dw[member(dw)], "re78", "treat"), obs[member(obs)]
    fit = sp.regress("re78 ~ treat + " + " + ".join(c for c in nsw_covs if g[c].nunique() > 1), g, robust="hc2")
    rows[name] = {"trained": trial["treated"], "controls": trial["untreated"], "experiment": trial["effect"],
                  "se": trial["se"], "PSID regression": fit.params["treat"], "se ": fit.std_errors["treat"]}
nsw = pd.DataFrame(rows).T
print(nsw.round(0).astype(int).to_string(), "\n")
for a, b in zip(nsw.index[::2], nsw.index[1::2]):
    diff, se = nsw.loc[a, "experiment"] - nsw.loc[b, "experiment"], np.hypot(nsw.loc[a, "se"], nsw.loc[b, "se"])
    print(f"{a} minus {b}: experiment {diff:,.0f} (se {se:,.0f}, z = {diff / se:.2f}); "
          f"PSID {nsw.loc[a, 'PSID regression'] - nsw.loc[b, 'PSID regression']:,.0f}")

# %%
# Figure: Subgroup effects of NSW training on 1978 earnings.
bench = effect(dw, "re78", "treat")
fig, ax = plt.subplots(figsize=(7, 3.5))
ax.axvspan(bench["effect"] - 1.96 * bench["se"], bench["effect"] + 1.96 * bench["se"], color=BLUE, alpha=0.10, lw=0)
ax.axvline(0, color="#bbbbbb", lw=0.8)
positions = [6.2, 5.4, 3.7, 2.9, 1.2, 0.4]
for pos, (name, row) in zip(positions, nsw.iterrows()):
    for shift, column, se, colour in [(0.13, "experiment", "se", BLUE), (-0.13, "PSID regression", "se ", ORANGE)]:
        ax.plot([row[column] - 1.96 * row[se], row[column] + 1.96 * row[se]], [pos + shift] * 2, color=colour, lw=1.6)
        ax.scatter(row[column], pos + shift, color=colour, s=30, zorder=3)
ax.set_yticks(positions, nsw.index)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.text(-7200, 4.75, "experiment", color=BLUE, fontsize=8.5)
ax.text(-7200, 4.35, "PSID comparison, regression", color=ORANGE, fontsize=8.5)
ax.set_xlim(-7500, 8500)
ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
ax.set_xlabel("estimated effect on 1978 earnings, dollars")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Calibration against experimental outcomes

# %%
Xn, yn, dn = dw[nsw_covs].to_numpy(), dw["re78"].to_numpy(), dw["treat"].to_numpy()
dw["predicted"] = 0.0
for fit_rows, held_out in KFold(5, shuffle=True, random_state=18).split(Xn):
    dw.iloc[held_out, dw.columns.get_loc("predicted")] = t_learner(Xn[fit_rows], dn[fit_rows], yn[fit_rows])(Xn[held_out])
dw["third"] = pd.qcut(dw["predicted"], 3, labels=["lowest", "middle", "highest"])
thirds = dw.groupby("third", observed=True)
nsw_cal = thirds.apply(effect, y="re78", d="treat", include_groups=False)[["treated", "untreated", "effect", "se"]]
nsw_cal.insert(2, "mean predicted effect", thirds["predicted"].mean())
print(nsw_cal.round(0).astype(int).to_string())

check = sp.cate_eval(dw["predicted"].to_numpy(), yn, dn, e_hat=np.full(len(dw), dn.mean()),
                     mu1_hat=np.full(len(dw), yn[dn == 1].mean()), mu0_hat=np.full(len(dw), yn[dn == 0].mean()))
print(f"\nAUTOC {check.autoc:,.0f} (se {check.autoc_se:,.0f})")

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: a subgroup table
#
# A trial offers an incentive to half of 400 people, 200 women and 200 men,
# at random within each sex. The numbers who collect their result are
#
# |       | offered | collected | not offered | collected |
# |-------|--------:|----------:|------------:|----------:|
# | women |     100 |        80 |         100 |        50 |
# | men   |     100 |        60 |         100 |        30 |
#
# \(a\) Compute the effect of the offer for women and for men as a
# difference and as a ratio. Is sex an effect modifier? (b) Compute the
# standard error of each of the two differences, of the gap between them,
# and of the overall effect, using $p(1-p)/n$ for the variance of a
# proportion. (c) Suppose the true gap between women and men were 10
# points. How many people would each of the four cells need for the gap to
# be 2.8 standard errors from zero, which gives a test at the 5 per cent
# level a power of 80 per cent?

# %% [markdown]
# ### What has been shown?
#
# Each sentence comes from a report on a randomized trial of an incentive.
# Say what is wrong with it, or that nothing is.
#
# \(a\) "Distance from the centre is the strongest predictor of collecting
# a result, so the incentive should be targeted by distance."
#
# \(b\) "The effect is 53 points in Balaka and 32 in Mchinji. Living in
# Balaka makes people more responsive to money."
#
# \(c\) "The effect is significant among men (p = 0.01) and not among women
# (p = 0.20). The incentive works for men."
#
# \(d\) "Among people who attended the follow-up interview, the effect on
# condom purchases is twice as large for those who had collected their
# result."
#
# \(e\) "The forest estimates this person's effect at 0.41, with a 95 per
# cent interval from 0.33 to 0.49. Her chance of collecting rises by
# between 33 and 49 points if she is offered money."
#
# \(f\) "Without the incentive a quarter collect in Balaka and more than
# half in Mchinji. With it about four in five collect in both. The effect
# in percentage points is therefore larger in Balaka."

# %% [markdown]
# ### Compute: the district contrast
#
# The chapter tested the gap between near and far and then remarked that
# "what does differ is the district", on the evidence of the forest's best
# linear projection alone. (a) With `effect`,
# compute the effect of the offer in each district with its standard
# error, and for each of the three pairs of districts the gap, its
# standard error and its z statistic. The district contrast was not named
# in advance. Does the largest gap survive a Bonferroni correction for
# three tests? For twenty? (b) For each district also compute the ratio of
# the two rates, and the effect divided by the share who do not collect
# without the offer. What happens to the district differences on that last
# scale, and what does it suggest?

# %%
from itertools import combinations

by_district = th.groupby("district").apply(effect, include_groups=False)
by_district["ratio"] = by_district["mean, treated"] / by_district["mean, untreated"]
by_district["effect / share not collecting"] = by_district["effect"] / (1 - by_district["mean, untreated"])
print(by_district.drop(columns=["treated", "untreated"]).round(3).to_string(), "\n")

for a, b in combinations(by_district.index, 2):
    diff = by_district.loc[a, "effect"] - by_district.loc[b, "effect"]
    diff_se = np.hypot(by_district.loc[a, "se"], by_district.loc[b, "se"])
    print(f"{a} minus {b}: {diff:.3f} (se {diff_se:.3f}), z = {diff / diff_se:.2f}")
print(f"Bonferroni thresholds for z: {stats.norm.ppf(1 - 0.025 / 3):.2f} with 3 tests, "
      f"{stats.norm.ppf(1 - 0.025 / 20):.2f} with 20")


# %% [markdown]
# ### Compute: calibrate the S- and T-learners
#
# The chapter calibrated the causal forest by quarters of its estimate, and
# said that the targeting measures "look only at the order of the
# estimates" while "the calibration table is the check that looks at
# size". Make the calibration table on the test half for the S-learner
# (`tau_s`) and the T-learner (`tau_t`): the mean estimate in each quarter
# beside the difference in means among the pupils of that quarter. What is
# wrong with each learner, and could you have seen it without the column
# `tau`?

# %%
def calibrate(score):
    order = pd.Series(np.round(score, 6)).rank(method="first")       # ties are broken in row order
    quarter = pd.qcut(order, 4, labels=["lowest", "second", "third", "highest"])
    groups = test.groupby(quarter, observed=True)
    table = groups.apply(effect, y="y", d="d", include_groups=False)[["effect", "se"]]
    table.insert(0, "mean estimate", pd.Series(score).groupby(quarter, observed=True).mean())
    table["true mean effect"] = groups["tau"].mean()
    return table

pd.concat({"S-learner": calibrate(tau_s), "T-learner": calibrate(tau_t)}).round(2)

# %% [markdown]
# ### Simulation: heterogeneity from nothing
#
# Simulate a tutoring trial of 4,000 pupils with the five covariates of the
# chapter, half of them tutored, in which tutoring adds exactly 2 points to
# every pupil's score and the untreated score depends on the prior score,
# attendance and school as before. Fit the chapter's `t_learner` on the
# first 2,000. (a) What is the standard deviation of its estimated effects,
# and what is the true one? (b) Sort the first 2,000 pupils into quarters by
# estimated effect and compute the difference in means in each quarter. (c)
# Do the same for the other 2,000, using the same fitted learner. Why do
# (b) and (c) disagree, and which mistake from the chapter's list is (b)?

# %%
rng_flat = np.random.default_rng(1805)
flat = pd.DataFrame(rng_flat.uniform(0, 1, (4000, 5)), columns=features)
flat["d"] = rng_flat.binomial(1, 0.5, 4000)
flat["y"] = (50 + 20 * np.sin(np.pi * flat["prior"] * flat["attendance"]) + 8 * flat["school"]
             + 2 * flat["d"] + rng_flat.normal(0, 4, 4000))          # the effect is 2 for everyone
fitted_on, held_out = flat.iloc[:2000].copy(), flat.iloc[2000:].copy()
t_flat = t_learner(fitted_on[features].to_numpy(), fitted_on["d"].to_numpy(), fitted_on["y"].to_numpy())

tables = {}
for name, part in (("pupils the learner was fitted on", fitted_on), ("held-out pupils", held_out)):
    part["estimate"] = t_flat(part[features].to_numpy())
    part["quarter"] = pd.qcut(part["estimate"], 4, labels=["lowest", "second", "third", "highest"])
    groups = part.groupby("quarter", observed=True)
    tables[name] = groups.apply(effect, y="y", d="d", include_groups=False)[["effect", "se"]]
    tables[name].insert(0, "mean estimate", groups["estimate"].mean())
print(f"standard deviation of the estimated effects: {fitted_on['estimate'].std():.2f} (fitted on), "
      f"{held_out['estimate'].std():.2f} (held out); true: 0")
pd.concat(tables).round(2)

# %% [markdown]
# ### Compute: a good ranking and a useless rule
#
# Tutoring costs 1.5 points per pupil. For each of the four estimators
# (`tau_s`, `tau_t`, `tau_x`, `tau_cf`), form the rule "tutor a test pupil
# if the estimated effect exceeds the cost" and compute the share tutored
# and the rule's true value with `true_value`. Then, for each estimator,
# compute the true value of tutoring the 45 per cent of pupils it ranks
# highest, which is the share the best possible rule tutors. Compare with
# the depth-one policy tree and with the best rule. (a) Which rule is
# nearly worthless, and why, given that its AUTOC was positive? (b) Why
# does a single threshold found by `sp.policy_tree` beat rules built from
# much more detailed estimates?

# %%
rows = {}
for name in ["S-learner", "T-learner", "X-learner", "causal forest"]:
    score = rankings[name]
    top = score >= np.quantile(score, 0.55)
    rows[name] = {"share with estimate above cost": (score > cost).mean(),
                  "true value of that rule": true_value(score > cost),
                  "true value, top 45% by rank": true_value(top),
                  "AUTOC": evals[name].autoc}
rules = pd.DataFrame(rows).T
rules.loc["policy tree, depth 1"] = [trees[1]["tree"].predict(X_test).mean(),
                                     true_value(trees[1]["tree"].predict(X_test)), np.nan, np.nan]
rules.loc["best possible rule"] = [best_rule.mean(), true_value(best_rule), true_value(best_rule), np.nan]
rules.round(3)

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent Thornton's data and ask "does the effect of the
# incentive differ across groups?". It returns this.
#
# > Yes. I examined splits by sex, age band, district, distance (at the
# > median and at the quartiles), HIV status and whether the person bought
# > condoms at the follow-up visit, and combinations of them. The clearest
# > results: the incentive is highly effective for men under 23 in Rumphi
# > (effect 0.58, p < 0.001) but does not work for HIV-positive women
# > (effect 0.21, p = 0.14). Distance is the main driver of heterogeneity:
# > it has the highest importance in a random forest for `got`. A causal
# > forest gives individual treatment effects from 0.29 to 0.54, each with
# > a 95 per cent confidence interval. A depth-3 policy tree that targets
# > the incentive raises the value by 0.12 over offering it to everyone.
#
# Find at least six problems. Then write the instruction you would have
# given at the start to prevent them.
