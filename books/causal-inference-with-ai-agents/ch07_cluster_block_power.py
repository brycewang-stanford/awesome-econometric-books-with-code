# %% [markdown]
# # Chapter 7. Blocked and Cluster-Randomized Experiments, and Power
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Blocked and Cluster-Randomized Experiments, and Power](https://brycewang-stanford.github.io/statspai-book/chapters/07-cluster-block-power.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/07-cluster-block-power.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# plan = dict(cluster_size=25, icc=0.10)
# naive = sp.power_rct(n=1000, effect_size=0.25)
# real = sp.power_cluster_rct(n_clusters=40, effect_size=0.25, **plan)
# smallest = sp.mde("cluster_rct", n=40, **plan)
# need = sp.power("cluster_rct", effect_size=0.25, power_target=0.80, **plan)
# print(f"power, if children were assigned : {naive.power:.2f}")
# print(f"power, villages assigned         : {real.power:.2f}")
# print(f"effect detected with 80% power   : {smallest.effect_size:.2f}")
# print(f"villages needed for 0.25         : {need.n}")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## The question: how many villages does the trial need?

# %%
naive = sp.power_rct(n=1000, effect_size=0.25)
print(f"power with 1,000 independent children: {naive.power:.3f}")


# %% [markdown]
# ## The design: blocks, matched pairs and clusters as the unit of randomization

# %%
# Figure: One draw from each of three designs for the same twelve villages, placed by their baseline score.
def draw_three_designs(seed=9):
    gen = np.random.default_rng(seed)
    base = np.sort(gen.normal(0, 1, 12))
    complete_arm = np.zeros(12, bool)
    complete_arm[gen.choice(12, 6, replace=False)] = True
    block_arm = np.zeros(12, bool)
    for start in range(0, 12, 4):                     # two of each four
        block_arm[start + gen.choice(4, 2, replace=False)] = True
    pair_arm = np.zeros(12, bool)
    for start in range(0, 12, 2):                     # one of each two
        pair_arm[start + gen.integers(0, 2)] = True
    return base, [("complete randomization", complete_arm, 12),
                  ("blocks of four", block_arm, 4),
                  ("matched pairs", pair_arm, 2)]


base12, designs12 = draw_three_designs()
edges = np.concatenate([[base12[0] - 0.15], (base12[:-1] + base12[1:]) / 2,
                        [base12[-1] + 0.15]])
fig, ax = plt.subplots(figsize=(7, 3.0))
for row, (name, arm, width) in enumerate(designs12):
    level = 2 - row
    for start in range(0, 12, width):
        if width < 12:
            ax.fill_between([edges[start] + 0.02, edges[start + width] - 0.02],
                            level - 0.22, level + 0.22, color="#e9ebef", lw=0)
    ax.scatter(base12, np.full(12, level), s=70, zorder=3,
               color=np.where(arm, BLUE, ORANGE))
    ax.text(edges[0], level + 0.33, name, fontsize=9, color=INK)
    gap = base12[arm].mean() - base12[~arm].mean()
    ax.text(edges[-1] + 0.1, level, f"gap {gap:+.2f}", fontsize=9, color=INK,
            va="center")
ax.set_ylim(-0.4, 2.6)
ax.set_xlim(edges[0] - 0.05, edges[-1] + 0.75)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("baseline score of the village")
fig.tight_layout()
plt.show()

# %%
villages = pd.DataFrame({"village": range(40),
                         "region": np.repeat(["north", "south"], 20)})
plan = sp.randomize(villages, cluster="village", strata="region", seed=2026)
plan.data.groupby("region")["treatment"].agg(["sum", "size"])


# %% [markdown]
# ## Doing it by hand: the design effect and the minimum detectable effect

# %% [markdown]
# ### Why clusters cost precision

# %%
# Figure: Growth scores of 25 children in each of eight villages, with a low and a high intraclass correlation.
def village_scores(icc_value, z_village, z_child):
    return np.sqrt(icc_value) * z_village[:, None] + np.sqrt(1 - icc_value) * z_child


gen_icc = np.random.default_rng(31)
z_village = gen_icc.normal(0, 1, 8)
z_child = gen_icc.normal(0, 1, (8, 25))
jitter = gen_icc.uniform(-0.22, 0.22, (8, 25))

fig, axes = plt.subplots(1, 2, figsize=(7, 3.3), sharey=True)
for ax, icc_value in zip(axes, [0.02, 0.40]):
    scores = village_scores(icc_value, z_village, z_child)
    ax.scatter(np.arange(1, 9)[:, None] + jitter, scores, s=7, color=MUTED,
               alpha=0.55, lw=0)
    ax.hlines(scores.mean(1), np.arange(1, 9) - 0.36, np.arange(1, 9) + 0.36,
              color=BLUE, lw=2.5, zorder=3)
    ax.set_title(f"intraclass correlation {icc_value:.2f}\n"
                 f"SD of the village means: {scores.mean(1).std(ddof=1):.2f}",
                 fontsize=9, color=INK)
    ax.set_xticks(range(1, 9))
    ax.set_xlabel("village")
    ax.set_ylim(-3.2, 3.2)
axes[0].set_ylabel("growth score")
fig.tight_layout()
plt.show()

# %%
between_part = 0.10                               # variance of the village level
within_part = (1 - 0.10) / 25                     # variance of the average of 25 deviations
print(f"village level                 : {between_part:.3f}")
print(f"average of 25 child deviations: {within_part:.3f}")
print(f"variance of a village mean    : {between_part + within_part:.3f}")
print(f"mean of 25 independent children: {1 / 25:.3f}")
print(f"ratio                         : {(between_part + within_part) * 25:.1f}")

# %%
J, m, rho, sigma = 40, 25, 0.10, 1.0
deff = 1 + (m - 1) * rho
se_individual = np.sqrt(4 * sigma**2 / (J * m))
se_cluster = se_individual * np.sqrt(deff)
print(f"design effect: {deff:.1f}")
print(f"standard error, children assigned: {se_individual:.4f}")
print(f"standard error, villages assigned: {se_cluster:.4f}")
print(f"effective sample size: {J * m / deff:.0f} of {J * m} children")

# %%
sizes = [5, 10, 25, 50, 100, 1000]
pd.DataFrame({f"rho = {r:.2f}": [size_ / (1 + (size_ - 1) * r) for size_ in sizes]
              for r in (0.02, 0.10, 0.30)},
             index=pd.Index(sizes, name="children surveyed")).round(1)


# %% [markdown]
# ### What the standard error is a standard deviation of

# %%
# Figure: The difference in means in 4,000 simulated trials of a programme with no effect, on the same 1,000 children.
def repeat_trials(reps=4000, seed=71):
    gen = np.random.default_rng(seed)
    y = (gen.normal(0, np.sqrt(rho), (reps, J, 1))
         + gen.normal(0, np.sqrt(1 - rho), (reps, J, m)))
    # villages assigned: 20 random villages of the 40 in each repetition
    village_arm = gen.random((reps, J)).argsort(1) < J // 2
    means = y.mean(2)
    by_village = ((means * village_arm).sum(1) - (means * ~village_arm).sum(1)) / (J // 2)
    # children assigned: 500 random children of the 1,000
    flat = y.reshape(reps, -1)
    child_arm = gen.random(flat.shape).argsort(1) < J * m // 2
    by_child = ((flat * child_arm).sum(1) - (flat * ~child_arm).sum(1)) / (J * m // 2)
    return by_child, by_village


by_child, by_village = repeat_trials()
narrow_cut = stats.norm.ppf(0.975) * se_individual
outside = (np.abs(by_village) > narrow_cut).mean()
print(f"children assigned: SD of the estimates {by_child.std():.4f}, formula {se_individual:.4f}")
print(f"villages assigned: SD of the estimates {by_village.std():.4f}, formula {se_cluster:.4f}")
print(f"village-assigned estimates beyond +/-{narrow_cut:.3f}: {outside:.3f}")

fig, ax = plt.subplots(figsize=(7, 3.3))
bins = np.linspace(-0.45, 0.45, 61)
ax.hist(by_village, bins=bins, color=ORANGE, alpha=0.55)
ax.hist(by_child, bins=bins, color=BLUE, alpha=0.6)
for cut in (-narrow_cut, narrow_cut):
    ax.axvline(cut, color=INK, lw=1, ls=":")
ax.text(0.05, 0.93, f"children assigned\nSD {by_child.std():.3f}", color=BLUE,
        fontsize=9, transform=ax.transAxes, va="top")
ax.text(0.76, 0.5, f"villages assigned\nSD {by_village.std():.3f}", color=ORANGE,
        fontsize=9, transform=ax.transAxes, va="top")
ax.set_xlabel("difference in means, true effect zero")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()


# %% [markdown]
# ### Power and the minimum detectable effect

# %%
# Figure: Sampling distributions of the estimate with 40 villages, under no effect (orange) and under a true effect (blue).
def power_panel(ax, effect, se):
    grid = np.linspace(-0.45, 0.8, 600)
    cut = stats.norm.ppf(0.975) * se
    null_curve = stats.norm.pdf(grid, 0, se)
    alt_curve = stats.norm.pdf(grid, effect, se)
    ax.plot(grid, null_curve, color=ORANGE, lw=2)
    ax.plot(grid, alt_curve, color=BLUE, lw=2)
    ax.fill_between(grid, alt_curve, where=grid >= cut, color=BLUE, alpha=0.3, lw=0)
    ax.fill_between(grid, null_curve, where=grid >= cut, color=ORANGE, alpha=0.6, lw=0)
    ax.fill_between(grid, null_curve, where=grid <= -cut, color=ORANGE, alpha=0.6, lw=0)
    ax.axvline(cut, color=INK, lw=1, ls="--")
    top = null_curve.max()
    ax.text(-0.43, top * 0.97, "no effect", color=ORANGE, fontsize=9)
    ax.text(effect + 0.16, top * 0.97, f"effect {effect:.3f}", color=BLUE, fontsize=9)
    share = 1 - stats.norm.cdf(cut, effect, se)
    ax.text(effect + 0.17, top * 0.45, f"power\n{share:.0%}", color=BLUE, fontsize=10)
    ax.set_ylim(-top * 0.3, top * 1.08)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("estimated effect, SD")
    return cut, top


fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.5), sharey=True)
cut, top = power_panel(axes[0], 0.25, se_cluster)
axes[0].text(cut - 0.02, -top * 0.12, f"critical value {cut:.3f}", fontsize=8,
             color=INK, ha="right")
mde_cluster = (stats.norm.ppf(0.975) + stats.norm.ppf(0.80)) * se_cluster
cut, top = power_panel(axes[1], mde_cluster, se_cluster)
for left, right in ((0, cut), (cut, mde_cluster)):
    axes[1].annotate("", xy=(right, -top * 0.1), xytext=(left, -top * 0.1),
                     arrowprops=dict(arrowstyle="<->", color=INK, lw=0.9,
                                     shrinkA=0, shrinkB=0))
axes[1].text(cut / 2, -top * 0.24, "1.96 se", fontsize=8, color=INK, ha="center")
axes[1].text(mde_cluster + 0.02, -top * 0.1, "0.84 se", fontsize=8, color=INK,
             va="center")
fig.tight_layout()
plt.show()


# %%
def power(effect, se, alpha=0.05):
    z = stats.norm.ppf(1 - alpha / 2)
    return stats.norm.cdf(effect / se - z) + stats.norm.cdf(-effect / se - z)


print(f"power, children assigned: {power(0.25, se_individual):.4f}")
print(f"power, villages assigned: {power(0.25, se_cluster):.4f}")

# %%
multiplier = stats.norm.ppf(0.975) + stats.norm.ppf(0.80)
print(f"multiplier: {multiplier:.3f}")
print(f"MDE, children assigned: {multiplier * se_individual:.4f}")
print(f"MDE, villages assigned: {multiplier * se_cluster:.4f}")

# %% [markdown]
# ### More villages or more children?

# %%
# Figure: Minimum detectable effect at 80 per cent power, intraclass correlation 0.10.
clusters = np.arange(10, 161, 2)
fig, ax = plt.subplots(figsize=(8, 3.6))
for size, colour, label_y in zip([10, 25, 100], [MUTED, BLUE, ORANGE],
                                [0.225, 0.170, 0.115]):
    mde = multiplier * np.sqrt(4 * (1 + (size - 1) * rho) / (clusters * size))
    ax.plot(clusters, mde, color=colour, lw=2)
    ax.text(164, label_y, f"{size} per village", color=colour, va="center",
            fontsize=9)
floor = multiplier * np.sqrt(4 * rho / clusters)
ax.plot(clusters, floor, color=INK, lw=1, ls=":")
ax.text(164, 0.045, "limit: villages\nof any size", color=INK,
        va="center", fontsize=8)
ax.scatter([40], [multiplier * se_cluster], color=BLUE, zorder=3, s=30)
ax.annotate("our design: 0.33", xy=(40, multiplier * se_cluster),
            xytext=(52, 0.52), fontsize=9, color=INK,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
ax.axhline(0.25, color=MUTED, lw=0.8)
ax.text(199, 0.262, "expected effect, 0.25", color=MUTED, fontsize=8, ha="right")
ax.set_xlabel("number of villages")
ax.set_ylabel("minimum detectable effect, SD")
ax.set_xlim(8, 200)
ax.set_ylim(0, 0.8)
fig.tight_layout()
plt.show()


# %% [markdown]
# ### Checking the formula against a simulation

# %%
def analyse(trial):
    """t statistics: ignoring clusters, cluster-robust, cluster means."""
    y = trial["y"].to_numpy()
    a = trial["treatment"].to_numpy()
    g = trial["cluster_id"].to_numpy()
    est = y[a == 1].mean() - y[a == 0].mean()
    n1, n0 = (a == 1).sum(), (a == 0).sum()
    se_naive = np.sqrt(y[a == 1].var(ddof=1) / n1 + y[a == 0].var(ddof=1) / n0)

    resid = y - np.where(a == 1, y[a == 1].mean(), y[a == 0].mean())
    score = pd.Series(resid * (a / n1 - (1 - a) / n0)).groupby(g).sum()
    G = len(score)
    se_cluster = np.sqrt((score**2).sum() * G / (G - 1) * (len(y) - 1) / (len(y) - 2))

    means = trial.groupby("cluster_id").agg(y=("y", "mean"), a=("treatment", "first"))
    t_means = stats.ttest_ind(means.y[means.a == 1], means.y[means.a == 0])
    return (abs(est / se_naive) > 1.96,
            abs(est / se_cluster) > stats.t.ppf(0.975, G - 1),
            t_means.pvalue < 0.05)


def rejection_rates(effect, n_clusters=40, reps=2000):
    out = np.array([analyse(sp.dgp_cluster_rct(n_clusters=n_clusters,
                                               cluster_size=25, effect=effect,
                                               icc=0.10, seed=s))
                    for s in range(reps)])
    return out.mean(0)


rates = pd.DataFrame(
    {"true effect 0: false positives": rejection_rates(0.0),
     "true effect 0.25: power": rejection_rates(0.25)},
    index=["ignoring villages", "cluster-robust", "t test on village means"])
rates.round(3)

# %% [markdown]
# ### What blocking buys

# %%
from itertools import combinations, product

four = np.array([1, 2, 9, 10])


def estimate_four(treated_villages):
    chosen = np.isin(four, treated_villages)
    return four[chosen].mean() - four[~chosen].mean()


any_two = {pick: estimate_four(pick) for pick in combinations(four.tolist(), 2)}
one_per_pair = {pick: estimate_four(pick) for pick in product([1, 2], [9, 10])}
print("any two of four :", {k: float(v) for k, v in any_two.items()})
print("one from each pair:", {k: float(v) for k, v in one_per_pair.items()})
print(f"SD of the estimate: {np.std(list(any_two.values())):.2f} "
      f"and {np.std(list(one_per_pair.values())):.2f}")

# %%
rng = np.random.default_rng(2026)
baseline = rng.normal(0, 1, 40)
village_y0 = 0.25 * baseline + rng.normal(0, 0.2, 40)   # village mean, no programme
village_y1 = village_y0 + 0.25

order = np.argsort(baseline)
pairs = order.reshape(20, 2)

complete, paired = [], []
for _ in range(5000):
    a = np.zeros(40, bool)
    a[rng.choice(40, 20, replace=False)] = True
    complete.append(village_y1[a].mean() - village_y0[~a].mean())

    first = rng.integers(0, 2, 20).astype(bool)
    treated = np.where(first, pairs[:, 0], pairs[:, 1])
    control = np.where(first, pairs[:, 1], pairs[:, 0])
    paired.append(village_y1[treated].mean() - village_y0[control].mean())

print(f"true SE, complete randomization of villages: {np.std(complete):.4f}")
print(f"true SE, matched pairs on the baseline     : {np.std(paired):.4f}")


# %%
# Figure: The estimate over 5,000 assignments of the same 40 villages under three designs.
def blocked_estimates(n_blocks, reps=5000, seed=404):
    gen = np.random.default_rng(seed)
    members = order.reshape(n_blocks, -1)            # villages sorted on the baseline
    half = members.shape[1] // 2
    out = np.empty(reps)
    for r in range(reps):
        picks = gen.random(members.shape).argsort(1)
        treated_ids = np.take_along_axis(members, picks[:, :half], 1).ravel()
        control_ids = np.take_along_axis(members, picks[:, half:], 1).ravel()
        out[r] = village_y1[treated_ids].mean() - village_y0[control_ids].mean()
    return out


blocked = blocked_estimates(4)
explained = np.corrcoef(baseline, village_y0)[0, 1] ** 2
print(f"true SE, four blocks of ten: {blocked.std():.4f}")
print(f"share of the variance of village means explained by the baseline: {explained:.2f}")
print(f"variance under pairs / variance under complete randomization: "
      f"{np.var(paired) / np.var(complete):.2f}")

fig, axes = plt.subplots(3, 1, figsize=(7, 4.2), sharex=True, sharey=True)
bins = np.linspace(-0.15, 0.65, 65)
for ax, (name, draws_, colour_) in zip(axes, [
        ("complete randomization", complete, MUTED),
        ("four blocks of ten", blocked, ORANGE),
        ("twenty matched pairs", paired, BLUE)]):
    ax.hist(draws_, bins=bins, color=colour_, alpha=0.8)
    ax.axvline(0.25, color=INK, lw=1)
    ax.text(0.01, 0.75, f"{name}\nSD {np.std(draws_):.3f}", transform=ax.transAxes,
            fontsize=9, color=INK)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
axes[-1].set_xlabel("estimate (true effect 0.25)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.power_rct and sp.wild_cluster_bootstrap; power and boottest; feols and boottest

# %% [markdown]
# ### Power

# %%
cluster = sp.power_cluster_rct(n_clusters=40, cluster_size=25,
                               effect_size=0.25, icc=0.10)
mde = sp.mde("cluster_rct", n=40, cluster_size=25, icc=0.10)
needed = sp.power("cluster_rct", effect_size=0.25, power_target=0.80,
                  cluster_size=25, icc=0.10)
print(f"power with 40 villages          : {cluster.power:.4f}")
print(f"minimum detectable effect       : {mde.effect_size:.4f}")
print(f"villages needed for 80% power   : {needed.n}")

# %% [markdown]
# *Stata:*
#
# ```stata
# * power for 20 + 20 villages of 25
# power twomeans 0 0.25, cluster k1(20) k2(20) m1(25) m2(25) rho(0.1)
#
# * minimum detectable effect at 80% power
# power twomeans 0, cluster k1(20) k2(20) m1(25) m2(25) rho(0.1) power(0.8)
#
# * villages needed
# power twomeans 0 0.25, cluster m1(25) m2(25) rho(0.1) power(0.8)
# ```

# %% [markdown]
# *R:*
#
# ```r
# # R's power.t.test has no option for clusters, so write the formula once
# J <- 40; m <- 25; rho <- 0.10
# se <- function(J) sqrt(4 * (1 + (m - 1) * rho) / (J * m))  # outcome with SD 1
# z <- qnorm(0.975)
#
# power <- function(J, d) pnorm(d / se(J) - z) + pnorm(-d / se(J) - z)
# power(40, 0.25)  # 20 + 20 villages of 25
# (z + qnorm(0.80)) * se(40)  # minimum detectable effect
# villages <- 10:200
# min(villages[power(villages, 0.25) >= 0.80])  # villages needed
#
# power.t.test(n = 500, delta = 0.25)$power  # 1,000 people, no clusters
# ```

# %% [markdown]
# ### The intraclass correlation

# %%
trial = sp.dgp_cluster_rct(n_clusters=40, cluster_size=25, effect=0.25,
                           icc=0.10, seed=2026)
icc = sp.loneway(trial, "y", "cluster_id")
est = icc.estimates
print(f"intraclass correlation: {est['icc']:.5f}   se {est['icc_se']:.5f}   "
      f"95% CI {est['icc_ci'][0]:.5f} to {est['icc_ci'][1]:.5f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# loneway y cluster_id
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
#
# trial <- read_dta("trial07.dta")
# ms <- summary(aov(y ~ factor(cluster_id), data = trial))[[1]][["Mean Sq"]]
# (ms[1] - ms[2]) / (ms[1] + (25 - 1) * ms[2])
# ```

# %%
by_village_y = trial.groupby("cluster_id")["y"]
between_ms = 25 * by_village_y.mean().var(ddof=1)     # m x variance of village means
within_ms = by_village_y.var(ddof=1).mean()           # variance within villages
icc_hand = (between_ms - within_ms) / (between_ms + (25 - 1) * within_ms)
print(f"25 x variance of village means: {between_ms:.3f}")
print(f"variance within villages      : {within_ms:.3f}")
print(f"intraclass correlation        : {icc_hand:.5f}")

# %% [markdown]
# ### Analysing the trial

# %%
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    wrong = sp.regress("y ~ treatment", trial, robust="hc2")
print("warning:", str(caught[0].message)[:230], "...\n")

right = sp.regress("y ~ treatment", trial, cluster="cluster_id")
design = sp.difference_in_means(trial, "y", "treatment", cluster="cluster_id")

pd.DataFrame(
    {"estimate": [wrong.params["treatment"], right.params["treatment"],
                  design.estimate],
     "se": [wrong.std_errors["treatment"], right.std_errors["treatment"],
            design.se]},
    index=["robust, not clustered", "clustered (CR1)",
           "difference in means, clustered (CR2)"]).round(4)


# %% [markdown]
# *Stata:*
#
# ```stata
# regress y treatment, vce(hc2)
# regress y treatment, vce(cluster cluster_id)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(estimatr)
# library(fixest)
#
# feols(y ~ treatment, data = trial, vcov = "HC2")
# feols(y ~ treatment, data = trial, cluster = ~cluster_id)
#
# # the CR2 variance of the last row of the Python table
# cr2 <- lm_robust(y ~ treatment, data = trial, clusters = cluster_id, se_type = "CR2")
# unlist(tidy(cr2)[2, c("estimate", "std.error", "df", "p.value")])
# ```

# %%
def clustered(village_means, arm, size):
    """Difference in means and its clustered (CR1) standard error.
    `village_means` has one column per village; rows are data sets."""
    G = len(arm)
    n_obs = G * size
    k1, k0 = arm.sum(), (1 - arm).sum()
    mean1 = (village_means * arm).sum(-1) / k1
    mean0 = (village_means * (1 - arm)).sum(-1) / k0
    resid = village_means - np.where(arm == 1, mean1[..., None], mean0[..., None])
    # village total of residuals, over the number of children in its arm
    piece = resid * (arm / k1 - (1 - arm) / k0)
    variance = (piece**2).sum(-1) * G / (G - 1) * (n_obs - 1) / (n_obs - 2)
    return mean1 - mean0, np.sqrt(variance)


trial_villages = trial.groupby("cluster_id").agg(y=("y", "mean"),
                                                 arm=("treatment", "first"))
est_hand, se_hand = clustered(trial_villages["y"].to_numpy()[None, :],
                              trial_villages["arm"].to_numpy(), 25)
print(f"by hand from 40 village means: estimate {est_hand[0]:.4f}, "
      f"clustered se {se_hand[0]:.4f}")

# %% [markdown]
# ### Few clusters

# %%
small = sp.dgp_cluster_rct(n_clusters=10, cluster_size=25, effect=0.25,
                           icc=0.10, seed=7)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")        # sp.regress warns: only 10 clusters
    cr1 = sp.regress("y ~ treatment", small, cluster="cluster_id")
wild = sp.wild_cluster_bootstrap(small, "y", ["treatment"], "cluster_id",
                                 n_boot=9999, seed=2026)
ri = sp.ri_test(small, y="y", treat="treatment", cluster="cluster_id",
                n_perms=10_000, seed=2026)
print(f"estimate {cr1.params['treatment']:.3f}, 10 villages")
print(f"p-value, clustered standard error : {wild['p_cluster']:.3f}")
print(f"p-value, wild cluster bootstrap   : {wild['p_boot']:.3f}  "
      f"(all {wild['n_boot']} sign patterns: {wild['enumerated']})")
print(f"p-value, randomization test       : {ri['p_value']:.3f}  "
      f"(all {ri['n_perms']} assignments: {ri['exact']})")


# %% [markdown]
# *Stata:*
#
# ```stata
# regress y treatment, vce(cluster cluster_id)
#
# * community command: ssc install boottest
# boottest treatment, reps(9999) seed(2026)
#
# * community command: ssc install ritest
# ritest treatment _b[treatment], cluster(cluster_id) reps(10000) seed(2026): ///
#     regress y treatment
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(fwildclusterboot)
# library(ri2)
#
# small <- as.data.frame(read_dta("small07.dta"))
# feols(y ~ treatment, data = small, cluster = ~cluster_id)
#
# set.seed(2026)
# # boottest() warns that ten villages allow only 1,024 sign patterns; it uses them all
# boot <- suppressWarnings(suppressMessages(
#   boottest(lm(y ~ treatment, data = small), clustid = "cluster_id", param = "treatment", B = 9999)))
# c(p_wild_bootstrap = boot$p_val)
#
# villages <- declare_ra(clusters = small$cluster_id, m = 6)
# summary(conduct_ri(y ~ treatment, assignment = "treatment", declaration = villages,
#                    sharp_hypothesis = 0, data = small))
# ```

# %% [markdown]
# ### Why ten villages are too few

# %%
# Figure: The clustered standard error in 10,000 simulated trials, as a ratio to the true standard error.
def se_ratio(n_villages, gen, reps=10_000):
    arm = (np.arange(n_villages) < n_villages // 2).astype(float)
    true_se = np.sqrt(4 * (rho + (1 - rho) / m) / n_villages)
    means = gen.normal(0, np.sqrt(rho + (1 - rho) / m), (reps, n_villages))
    return clustered(means, arm, m)[1] / true_se


gen_se = np.random.default_rng(88)
ratio40, ratio10 = se_ratio(40, gen_se), se_ratio(10, gen_se)
for name, ratio in (("40 villages", ratio40), ("10 villages", ratio10)):
    print(f"{name}: clustered se below 80% of the true se in "
          f"{(ratio < 0.8).mean():.3f} of trials")

fig, ax = plt.subplots(figsize=(7, 3.2))
bins = np.linspace(0.2, 2.0, 73)
ax.hist(ratio10, bins=bins, color=ORANGE, alpha=0.6, density=True)
ax.hist(ratio40, bins=bins, color=BLUE, alpha=0.6, density=True)
ax.axvline(1, color=INK, lw=1)
ax.text(1.17, 3.0, "40 villages", color=BLUE, fontsize=9)
ax.text(1.42, 0.9, "10 villages", color=ORANGE, fontsize=9)
ax.set_xlabel("clustered standard error / true standard error")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What the wild cluster bootstrap does

# %%
small_villages = small.groupby("cluster_id").agg(y=("y", "mean"),
                                                 arm=("treatment", "first"))
means10 = small_villages["y"].to_numpy()
arm10 = small_villages["arm"].to_numpy()

est10, se10 = clustered(means10[None, :], arm10, 25)
t_obs = est10[0] / se10[0]

signs = np.array(list(product([-1.0, 1.0], repeat=10)))        # 1,024 patterns
centre = means10.mean()                                        # step 1
flipped = centre + signs * (means10 - centre)                  # step 2
est_star, se_star = clustered(flipped, arm10, 25)              # step 3
t_star = est_star / se_star
same_data = np.abs(signs.sum(1)) == 10       # all kept or all flipped: t* = +/- t
beyond = (np.abs(t_star) > abs(t_obs)) & ~same_data            # step 4
print(f"t statistic of the trial: {t_obs:.3f}")
print(f"patterns with |t*| beyond it: {beyond.sum()} of {len(signs)}")
print(f"wild cluster bootstrap p-value: {beyond.mean():.3f}")
print(f"share of |t*| above the t(9) critical value {stats.t.ppf(0.975, 9):.2f}: "
      f"{(np.abs(t_star) > stats.t.ppf(0.975, 9)).mean():.3f}")

# %%
# Figure: The 1,024 bootstrap t statistics for the ten-village trial, with the t distribution with 9 degrees of freedom (line).
fig, ax = plt.subplots(figsize=(7, 3.2))
bins = np.arange(-7, 7.01, 0.25)
ax.hist(t_star[np.abs(t_star) <= abs(t_obs)], bins=bins, color=MUTED, alpha=0.7)
ax.hist(t_star[np.abs(t_star) > abs(t_obs)], bins=bins, color=BLUE, alpha=0.85)
grid = np.linspace(-7, 7, 400)
ax.plot(grid, stats.t.pdf(grid, 9) * len(t_star) * 0.25, color=INK, lw=1.2)
for cut in (-t_obs, t_obs):
    ax.axvline(cut, color=INK, lw=1, ls="--")
ax.text(t_obs + 0.15, 78, f"observed t = {t_obs:.2f}", fontsize=9, color=INK)
ax.text(3.2, 22, f"{beyond.sum()} of 1,024\npatterns beyond", fontsize=9, color=BLUE)
ax.text(-6.9, 60, "t distribution,\n9 degrees of freedom", fontsize=9, color=INK)
ax.set_xlabel("bootstrap t statistic")
ax.set_ylabel("sign patterns")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### How often each method is wrong

# %%
# Figure: False-positive rate of a nominal 5 per cent test in simulated cluster-randomized trials with no effect, by number of villages.
def null_rejections(n_villages, n_treated, gen, reps=3000, boot=999):
    """Rejection rates under no effect: clustered se with the t table,
    and the wild cluster bootstrap."""
    arm = (np.arange(n_villages) < n_treated).astype(float)
    means = gen.normal(0, np.sqrt(rho + (1 - rho) / m), (reps, n_villages))
    est_, se_ = clustered(means, arm, m)
    t_ = est_ / se_
    reject_table = np.abs(t_) > stats.t.ppf(0.975, n_villages - 1)

    all_patterns = 2**n_villages <= boot
    if all_patterns:
        flips = np.array(list(product([-1.0, 1.0], repeat=n_villages)))
    reject_boot = np.zeros(reps, bool)
    for r in range(reps):
        if not all_patterns:
            flips = gen.choice([-1.0, 1.0], (boot, n_villages))
        mid = means[r].mean()
        e_star, s_star = clustered(mid + flips * (means[r] - mid), arm, m)
        exceed = np.abs(e_star / s_star) > abs(t_[r])
        exceed &= np.abs(flips.sum(1)) < n_villages
        reject_boot[r] = exceed.mean() < 0.05
    return reject_table.mean(), reject_boot.mean()


gen_few = np.random.default_rng(606)
village_counts = [8, 12, 16, 20, 24, 32, 40]
few = {}
for label, share in (("half treated", 0.5), ("a quarter treated", 0.25)):
    few[label] = pd.DataFrame(
        [null_rejections(n, int(n * share), gen_few) for n in village_counts],
        index=pd.Index(village_counts, name="villages"),
        columns=["clustered se", "wild bootstrap"])
print(pd.concat(few, axis=1).round(3))

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.4), sharey=True)
for ax, (label, table) in zip(axes, few.items()):
    ax.axhline(0.05, color=MUTED, lw=0.8)
    ax.plot(table.index, table["clustered se"], color=ORANGE, marker="o", ms=4, lw=1.8)
    ax.plot(table.index, table["wild bootstrap"], color=BLUE, marker="o", ms=4, lw=1.8)
    ax.set_title(label, fontsize=9, color=INK)
    ax.set_xlabel("number of villages")
    ax.set_xticks(village_counts)
    ax.set_ylim(0, 0.16)
axes[0].set_ylabel("false-positive rate")
axes[0].text(39.5, 0.056, "nominal 5%", color=MUTED, fontsize=8, ha="right")
axes[1].text(14, 0.118, "clustered se, t table", color=ORANGE, fontsize=9)
axes[1].text(14, 0.022, "wild cluster bootstrap", color=BLUE, fontsize=9)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Matched pairs

# %%
rows = []
first = rng.integers(0, 2, 20).astype(bool)
for p, (v1, v2) in enumerate(pairs):
    for village, treated in ((v1, first[p]), (v2, not first[p])):
        mean = village_y1[village] if treated else village_y0[village]
        rows.append(pd.DataFrame({"pair": p, "village": village,
                                  "treatment": int(treated),
                                  "y": mean + rng.normal(0, 0.95, 25)}))
paired_trial = pd.concat(rows, ignore_index=True)

mp = sp.cluster_matched_pair(paired_trial, y="y", cluster="village",
                             treat="treatment", pair="pair")
ignoring = sp.difference_in_means(paired_trial, "y", "treatment", cluster="village")
print(f"analysed as pairs          : {mp.estimate:.3f}  se {mp.se:.3f}")
print(f"analysed ignoring the pairs: {ignoring.estimate:.3f}  se {ignoring.se:.3f}")


# %% [markdown]
# *Stata:*
#
# ```stata
# * Stata: one row per pair, then a paired t test
# collapse (mean) y, by(pair village treatment)
# drop village
# reshape wide y, i(pair) j(treatment)
# ttest y1 == y0
# ```

# %% [markdown]
# *R:*
#
# ```r
# paired <- read_dta("paired07.dta")
# means <- aggregate(y ~ pair + treatment, data = paired, FUN = mean)
# wide <- reshape(means, idvar = "pair", timevar = "treatment", direction = "wide")
# t.test(wide$y.1, wide$y.0, paired = TRUE)
# ```

# %% [markdown]
# ## Asking the agent, and where agents go wrong: standard errors at the wrong level

# %%
# Figure: False-positive rate of a nominal 5 per cent test that ignores the villages, by intraclass correlation and village size.
def unit_level_rejection(icc_value, gen, reps=4000):
    y = (gen.normal(0, np.sqrt(icc_value), (reps, J, 1))
         + gen.normal(0, np.sqrt(1 - icc_value), (reps, J, m)))
    treated_y = y[:, :J // 2].reshape(reps, -1)
    control_y = y[:, J // 2:].reshape(reps, -1)
    diff = treated_y.mean(1) - control_y.mean(1)
    se_unit = np.sqrt(treated_y.var(1, ddof=1) / treated_y.shape[1]
                      + control_y.var(1, ddof=1) / control_y.shape[1])
    return (np.abs(diff / se_unit) > 1.96).mean()


gen_unit = np.random.default_rng(909)
icc_points = [0.0, 0.02, 0.05, 0.10, 0.20, 0.30]
simulated = pd.Series([unit_level_rejection(v, gen_unit) for v in icc_points],
                      index=pd.Index(icc_points, name="intraclass correlation"),
                      name="false-positive rate, simulated")
formula = 2 * stats.norm.cdf(-1.96 / np.sqrt(1 + (m - 1) * np.array(icc_points)))
print(pd.DataFrame({"simulated": simulated, "formula": formula}).round(3))

icc_grid = np.linspace(0, 0.3, 200)
fig, ax = plt.subplots(figsize=(7, 3.4))
for size_, colour_ in zip([10, 25, 100], [MUTED, BLUE, ORANGE]):
    rate = 2 * stats.norm.cdf(-1.96 / np.sqrt(1 + (size_ - 1) * icc_grid))
    ax.plot(icc_grid, rate, color=colour_, lw=2)
    ax.text(0.304, rate[-1], f"{size_} per village", color=colour_, fontsize=9,
            va="center")
ax.scatter(simulated.index, simulated.values, facecolor="white", edgecolor=INK,
           s=26, zorder=3)
ax.axhline(0.05, color=MUTED, lw=0.8)
ax.text(0.2, 0.065, "nominal 5%", color=MUTED, fontsize=8)
ax.set_xlim(0, 0.37)
ax.set_ylim(0, 0.8)
ax.set_xlabel("intraclass correlation")
ax.set_ylabel("false-positive rate")
fig.tight_layout()
plt.show()


# %%
# Figure: From the unit of randomization to the unit of clustering.
def decision_diagram():
    fig, ax = plt.subplots(figsize=(7, 4.9))
    question = dict(boxstyle="round,pad=0.45", fc="#f1f2f4", ec=MUTED, lw=0.8)
    answer = dict(boxstyle="round,pad=0.45", fc="#e3effc", ec=BLUE, lw=0.9)
    boxes = [
        (5.0, 9.3, "What was assigned to treatment?", question),
        (2.5, 7.6, "Groups: villages,\nschools, markets", question),
        (7.5, 7.6, "Individuals", question),
        (2.5, 5.7, "Cluster at the\nassigned group", answer),
        (2.5, 3.8, "Fewer than about 30 groups,\nor few of them treated?", question),
        (1.05, 1.7, "Add a wild cluster\nbootstrap or a\nrandomization test", answer),
        (3.95, 1.7, "Clustered standard\nerrors are enough", answer),
        (7.5, 5.7, "Sampled in clusters from a\nlarger population that the\nresults are meant for?",
         question),
        (6.2, 3.3, "Cluster at the\nsampling unit", answer),
        (8.8, 3.3, "Robust standard\nerrors, no clustering", answer),
    ]
    for x, y, text, style in boxes:
        ax.text(x, y, text, ha="center", va="center", fontsize=8.5, color=INK,
                bbox=style, linespacing=1.3)
    arrows = [
        ((4.0, 8.85), (2.9, 8.15), ""), ((6.0, 8.85), (7.3, 7.95), ""),
        ((2.5, 7.05), (2.5, 6.3), ""), ((2.5, 5.1), (2.5, 4.4), ""),
        ((1.9, 3.2), (1.25, 2.5), "yes"), ((3.1, 3.2), (3.8, 2.3), "no"),
        ((7.5, 7.25), (7.5, 6.6), ""),
        ((7.0, 4.8), (6.4, 3.9), "yes"), ((8.0, 4.8), (8.7, 3.9), "no"),
    ]
    for start, end, text in arrows:
        ax.annotate("", xy=end, xytext=start,
                    arrowprops=dict(arrowstyle="->", color=MUTED, lw=1))
        if text:
            side = -0.28 if text == "yes" else 0.28
            ax.text((start[0] + end[0]) / 2 + side, (start[1] + end[1]) / 2 + 0.1,
                    text, fontsize=8, color=MUTED, ha="center")
    ax.text(5.0, 0.1, "Blocks or pairs used in the randomization stay in the analysis "
            "on every branch.", ha="center", fontsize=8.5, color=INK)
    ax.set_xlim(-0.6, 10.4)
    ax.set_ylim(-0.3, 10)
    ax.axis("off")
    fig.tight_layout()
    plt.show()


decision_diagram()


# %% [markdown]
# ## Where this returns in observational data: clustering in panels and matched designs

# %%
def placebo_laws(reps=2000, states=50, years=20, adopters=12, persistence=0.8,
                 seed=2004):
    gen = np.random.default_rng(seed)
    shocks = np.empty((reps, states, years))
    shocks[:, :, 0] = gen.normal(0, 1, (reps, states))
    for year in range(1, years):
        shocks[:, :, year] = (persistence * shocks[:, :, year - 1]
                              + gen.normal(0, np.sqrt(1 - persistence**2), (reps, states)))
    law = np.zeros((reps, states, years))
    adopt = gen.random((reps, states)).argsort(1) < adopters
    law[:, :, years // 2:] = adopt[:, :, None]

    def two_way(x):                       # remove state and year means
        return (x - x.mean(2, keepdims=True) - x.mean(1, keepdims=True)
                + x.mean((1, 2), keepdims=True))

    d, y = two_way(law), two_way(shocks)
    denominator = (d**2).sum((1, 2))
    beta = (d * y).sum((1, 2)) / denominator
    resid = y - beta[:, None, None] * d
    se_rows = np.sqrt((d**2 * resid**2).sum((1, 2))) / denominator
    se_states = (np.sqrt(((d * resid).sum(2) ** 2).sum(1) * states / (states - 1))
                 / denominator)
    return pd.Series({
        "robust, by row": (np.abs(beta / se_rows) > 1.96).mean(),
        "clustered by state": (np.abs(beta / se_states)
                               > stats.t.ppf(0.975, states - 1)).mean(),
    }, name="share of placebo laws found significant")


placebo_laws().round(3)

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: thirty schools
#
# A reading programme is to be tried in 30 schools, 15 of them treated, with
# 40 pupils tested in each. The test score has standard deviation one and the
# intraclass correlation is 0.15. Use 2.8 as the multiplier for the minimum
# detectable effect.
#
# \(a\) Compute the design effect, the effective sample size, the standard
# error of the difference in means and the minimum detectable effect. (b) A
# donor will pay for one of two extensions: testing 80 pupils in each of the
# 30 schools, or adding 10 schools of 40 pupils. Compute the minimum
# detectable effect of each. (c) What is the smallest minimum detectable
# effect that 30 schools can reach, however many pupils are tested? Which
# extension should the team take?

# %% [markdown]
# ### By hand: three ways to pair four villages
#
# Take the four villages of the section on blocking, with untreated scores 1,
# 2, 9 and 10 and a programme that does nothing. There are three ways to put
# four villages into two pairs.
#
# \(a\) For each pairing, list the four assignments that treat one village of
# each pair, the estimate each gives, and the variance of the estimate.
# (b) Average the three variances and compare the result with the variance
# under complete randomization, which is $4.65^2 = 21.67$. (c) The chapter
# says that blocking can only help precision. What do (a) and (b) add to
# that sentence?

# %% [markdown]
# ### At which level?
#
# For each study, say at which level the standard errors should be clustered,
# and how many independent units the design has.
#
# \(a\) In each of 60 villages, half of the 30 surveyed households are chosen
# by lottery for a cash grant. An agent clusters by village "to be safe".
#
# \(b\) In 25 schools, two of the four classes in each school are assigned by
# lottery to a new textbook. The file has one row per pupil.
#
# \(c\) Forty villages are assigned to the health-worker programme. Each of
# the 1,000 children is measured in three survey rounds, and the file has
# 3,000 rows.
#
# \(d\) A programme runs in one district and a neighbouring district serves
# as the control. The survey has 5,000 people in each.

# %% [markdown]
# ### Compute: the plan across the range of the intraclass correlation
#
# The estimate of $\rho$ from one simulated trial had a 95 per cent interval
# from 0.05 to 0.16, and the chapter advised computing power over a range.
#
# \(a\) With `sp.power_cluster_rct`, `sp.mde` and `sp.power`, compute for
# $\rho$ = 0.05, 0.10 and 0.16 the power of the 40-village design for an
# effect of 0.25, its minimum detectable effect, and the number of villages
# needed for 80 per cent power. (b) What should the team tell the ministry?
# (c) The chapter warned that pooling the two arms of a trial with an effect
# inflates the estimate of $\rho$. Re-estimate $\rho$ from `trial` after
# subtracting each arm's mean from its children's scores, and then separately
# in each arm. What do the three numbers tell you?

# %%
rho_range = [0.05, 0.10, 0.16]
pd.DataFrame({
    "design effect": [1 + (25 - 1) * r for r in rho_range],
    "power, 40 villages": [sp.power_cluster_rct(n_clusters=40, cluster_size=25,
                                                effect_size=0.25, icc=r).power
                           for r in rho_range],
    "MDE, 40 villages": [sp.mde("cluster_rct", n=40, cluster_size=25,
                                icc=r).effect_size for r in rho_range],
    "villages for 80% power": [sp.power("cluster_rct", effect_size=0.25,
                                        power_target=0.80, cluster_size=25,
                                        icc=r).n for r in rho_range],
}, index=pd.Index(rho_range, name="rho")).round(3)

# %%
centred = trial.assign(y=trial["y"] - trial.groupby("treatment")["y"].transform("mean"))
print(f"pooled over arms       : {est['icc']:.3f}")
print(f"arm means removed      : {sp.loneway(centred, 'y', 'cluster_id').estimates['icc']:.3f}")
for arm_value, name in ((0, "control villages only  "), (1, "programme villages only")):
    one_arm = trial[trial["treatment"] == arm_value]
    print(f"{name}: {sp.loneway(one_arm, 'y', 'cluster_id').estimates['icc']:.3f}"
          f"  ({one_arm['cluster_id'].nunique()} villages)")

# %% [markdown]
# ### Compute: the randomization test, one assignment at a time
#
# The ten-village trial `small` has six programme villages and four controls.
# `sp.ri_test` reported an exact p-value of 0.110 from all 210 assignments.
#
# \(a\) Reproduce it from the ten village means `means10` and the arms
# `arm10`: list every way to choose six villages of ten, compute the
# difference in means for each, and count. (b) Without a computer: what is
# the smallest two-sided p-value this test could ever return with six of ten
# villages treated? With three of six? With four of eight? What does that say
# about very small cluster trials?

# %%
all_arms = np.array([np.isin(np.arange(10), pick)
                     for pick in combinations(range(10), 6)])
diffs = (all_arms * means10).sum(1) / 6 - (~all_arms * means10).sum(1) / 4
observed = means10[arm10 == 1].mean() - means10[arm10 == 0].mean()
as_far = np.abs(diffs) >= abs(observed) - 1e-12      # the real assignment counts
print(f"assignments: {len(all_arms)}")
print(f"observed difference in village means: {observed:.4f}")
print(f"assignments with a difference at least as large: {as_far.sum()}")
print(f"randomization p-value: {as_far.mean():.3f}")

# %% [markdown]
# ### Simulation: pairs in the design, not in the analysis
#
# The chapter says that ignoring the pairs of a matched-pair trial gives a
# standard error that is too large. Check it. In each of 4,000 simulated
# trials, draw 40 villages with a baseline score $b \sim N(0, 1)$ and an
# untreated village mean $0.25\,b + e$ with $e \sim N(0, 0.28^2)$. Sort on
# the baseline, pair neighbours, and toss a coin within each pair. Analyse
# each trial twice: by a paired t test on the 20 differences, and by a
# two-sample t test on 20 treated and 20 control village means. Do it with a
# true effect of zero and of 0.25.
#
# \(a\) Compare the average of each standard error with the true standard
# deviation of the estimate. (b) What are the false-positive rate and the
# power of each analysis? (c) An analyst argues that the unpaired analysis is
# the safe choice because it is conservative. Answer.

# %%
rng_pairs = np.random.default_rng(701)


def paired_trials(effect, reps=4000, n_pairs=20):
    base = np.sort(rng_pairs.normal(0, 1, (reps, 2 * n_pairs)), axis=1)
    y0 = 0.25 * base + rng_pairs.normal(0, 0.28, base.shape)
    y0 = y0.reshape(reps, n_pairs, 2)                    # neighbours form a pair
    first = rng_pairs.integers(0, 2, (reps, n_pairs)).astype(bool)
    y_treated = np.where(first, y0[:, :, 0], y0[:, :, 1]) + effect
    y_control = np.where(first, y0[:, :, 1], y0[:, :, 0])
    diff = y_treated - y_control
    est_ = diff.mean(1)
    se_pairs = diff.std(1, ddof=1) / np.sqrt(n_pairs)
    se_ignore = np.sqrt((y_treated.var(1, ddof=1) + y_control.var(1, ddof=1)) / n_pairs)
    return {"true SD of the estimate": est_.std(),
            "mean standard error, pairs": se_pairs.mean(),
            "mean standard error, pairs ignored": se_ignore.mean(),
            "rejects, pairs": (np.abs(est_ / se_pairs)
                               > stats.t.ppf(0.975, n_pairs - 1)).mean(),
            "rejects, pairs ignored": (np.abs(est_ / se_ignore)
                                       > stats.t.ppf(0.975, 2 * n_pairs - 2)).mean()}


pd.DataFrame({"true effect 0": paired_trials(0.0),
              "true effect 0.25": paired_trials(0.25)}).round(3)

# %% [markdown]
# ### Simulation: a pilot in eight villages
#
# The chapter says a pilot in eight villages would say much less about $\rho$
# than a full trial. Simulate 5,000 pilots of 8 villages and 5,000 baseline
# surveys of 40 villages, each with 25 children per village, no programme and
# a true $\rho$ of 0.10. Estimate $\rho$ in each by the formula of the
# chapter's by-hand calculation.
#
# \(a\) Describe the two distributions of the estimate. (b) For each pilot of
# eight villages, compute the number of villages the team would plan for,
# from $J = 2.8^2 \times 4\,[1 + (m - 1)\hat\rho\,] / (m \times 0.25^2)$,
# setting a negative $\hat\rho$ to zero. How often is the plan below 60
# villages, when 69 are needed? (c) What should a team with a pilot of eight
# villages do?

# %%
# Figure: Estimates of the intraclass correlation from 5,000 simulated pilots of 8 villages and 5,000 surveys of 40 villages, 25 children in each village.
rng_pilot = np.random.default_rng(702)


def pilot_icc(n_villages, reps=5000, size=25, true_icc=0.10):
    y = (rng_pilot.normal(0, np.sqrt(true_icc), (reps, n_villages, 1))
         + rng_pilot.normal(0, np.sqrt(1 - true_icc), (reps, n_villages, size)))
    between = size * y.mean(2).var(1, ddof=1)        # m x variance of village means
    within = y.var(2, ddof=1).mean(1)                # variance within villages
    return (between - within) / (between + (size - 1) * within)


def villages_needed(icc_value, size=25, effect=0.25):
    deff_ = 1 + (size - 1) * np.clip(icc_value, 0, None)
    return np.ceil(multiplier**2 * 4 * deff_ / (size * effect**2))


pilots = {n: pilot_icc(n) for n in (8, 40)}
points = [5, 25, 50, 75, 95]
print(pd.DataFrame({f"{n} villages": np.percentile(v, points) for n, v in pilots.items()},
                   index=[f"percentile {p}" for p in points]).round(3))
plan = villages_needed(pilots[8])
print(f"\npilots of 8 villages with an estimate of zero or less: {(pilots[8] <= 0).mean():.3f}")
print(f"villages planned at percentiles 5, 50 and 95 of the pilot: "
      f"{np.percentile(plan, [5, 50, 95])}")
print(f"villages needed at the true value: {villages_needed(0.10):.0f}")
print(f"share of pilots that lead to a plan below 60 villages: {(plan < 60).mean():.3f}")

fig, ax = plt.subplots(figsize=(7, 3.0))
bins = np.linspace(-0.06, 0.40, 70)
ax.hist(pilots[8], bins=bins, color=ORANGE, alpha=0.6, density=True)
ax.hist(pilots[40], bins=bins, color=BLUE, alpha=0.6, density=True)
ax.axvline(0.10, color=INK, lw=1)
ax.text(0.135, 14, "40 villages", color=BLUE, fontsize=9)
ax.text(0.20, 3.2, "8 villages", color=ORANGE, fontsize=9)
ax.set_xlabel("estimated intraclass correlation (true value 0.10)")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### By hand: the design effect inside a published table
#
# Table 2 of banerjee2010improving, shown in [Section](https://brycewang-stanford.github.io/statspai-book/chapters/05-randomized-experiments.html#sec-nobel-2019), reports for
# each arm the share of children fully immunised, with a 95 per cent interval
# that allows for villages. The lot fell on villages.
#
# | arm | villages | children | share | 95% interval |
# |---|---:|---:|---:|---|
# | control | 74 | 860 | 0.06 | 0.03 to 0.09 |
# | A, reliable camp | 30 | 379 | 0.18 | 0.11 to 0.25 |
# | B, camp and incentive | 30 | 382 | 0.39 | 0.30 to 0.47 |
#
# \(a\) Recover each arm's standard error from its interval, compute the
# standard error that would hold if the children were independent, and divide
# the squares to get the design effect. (b) What intraclass correlation does
# each design effect imply? The authors had assumed 0.25 when they planned the
# trial. (c) The same table gives the difference between B and the control
# group as 0.34, with an interval from 0.30 to 0.38. Build that interval
# yourself from the standard errors of the two arms. What do you notice?

# %% [markdown]
# ### By hand: what the rate was divided by
#
# In the mask trial of abaluck2022impact, 300 villages were assigned to mask
# promotion and 300 to control. chikina2022reanalysis count, from the trial's
# public data:
#
# | | adults enrolled | symptoms and antibodies |
# |---|---:|---:|
# | mask promotion | 170,497 | 1,086 |
# | control | 156,938 | 1,106 |
#
# \(a\) Compute the rate in each arm, the ratio of the rates, and the ratio of
# the counts. (b) How much of the log of the first ratio comes from the
# denominators? (c) The treated arm has 13,559 more people. Suppose first that
# none of them had symptoms and antibodies, and then that they had them at the
# control group's rate. What does each supposition say about the people who
# would have been enrolled in either arm? (d) What would you change in the
# design?

# %% [markdown]
# ### Agent: review a report
#
# A team runs a village trial with a coding agent. The agent's final report
# reads:
#
# > At the design stage I computed that 506 children give 80 per cent power
# > to detect 0.25 SD, so we surveyed 21 children in each of 24 villages
# > (N = 504). Villages were randomized within 12 pairs matched on the
# > baseline score. The regression of the growth score on treatment gives an
# > effect of 0.21 SD (robust standard error 0.088, p = 0.017). The pairs are
# > not needed in a regression, so I left them out. The intraclass
# > correlation in the endline data is 0.12, which is small, so clustering is
# > not a concern. Three villages had fewer than 15 children at endline; I
# > dropped them to keep the clusters balanced.
#
# Find five problems. Using the report's own numbers, compute the power the
# design really had and a rough clustered standard error. Then write the
# instruction that would have prevented the problems.

# %%
deff_report = 1 + (21 - 1) * 0.12
real = sp.power_cluster_rct(n_clusters=24, cluster_size=21, effect_size=0.25, icc=0.12)
se_rough = 0.088 * np.sqrt(deff_report)
print(f"design effect: {deff_report:.1f}")
print(f"power of 24 villages of 21 for an effect of 0.25: {real.power:.3f}")
print(f"robust se times the root of the design effect: {se_rough:.3f}, "
      f"t = {0.21 / se_rough:.2f}")
print(f"villages needed: {sp.power('cluster_rct', effect_size=0.25, power_target=0.80, cluster_size=21, icc=0.12).n}")
