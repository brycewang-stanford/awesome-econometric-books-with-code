# %% [markdown]
# # Chapter 9. Online Experiments: A/B Tests at Scale
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Online Experiments: A/B Tests at Scale](https://brycewang-stanford.github.io/statspai-book/chapters/09-online-experiments.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/09-online-experiments.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import numpy as np, pandas as pd, statspai as sp
#
# rng, n = np.random.default_rng(2026), 20_000       # simulated; true effect 1.0
# habit = rng.gamma(2.0, 1.0, n)
# before = (rng.poisson(30 * habit) + rng.normal(0, 4, n).round()).clip(0)
# old = (0.85 * before + 10 + rng.normal(0, 20, n)).clip(0)
# new = (old + 1.0 + rng.normal(0, 2, n)).clip(0)
# arm = rng.binomial(1, 0.5, n)
# ab = pd.DataFrame({"arm": arm, "y": np.where(arm, new, old), "before": before})
#
# print(f"sample-ratio check: p = {sp.srm_test(ab, 'arm').p_value:.2f}")
# for name, fit in [("raw", sp.difference_in_means(ab, "y", "arm")),
#                   ("CUPED", sp.cuped(ab, "y", "arm", ["before"]))]:
#     print(f"{name:6s}{fit.estimate:5.2f}  ({fit.ci[0]:.2f} to {fit.ci[1]:.2f})")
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
# ## The question: did the new ranking raise engagement?

# %%
rng = np.random.default_rng(2026)
n = 20_000
habit = rng.gamma(2.0, 1.0, n)                           # how much a user watches
before = np.clip(rng.poisson(30 * habit) + rng.normal(0, 4, n).round(), 0, None)
y0 = np.clip(0.85 * before + 10 + rng.normal(0, 20, n), 0, None)
y1 = np.clip(y0 + 1.0 + rng.normal(0, 2, n), 0, None)    # minutes cannot be negative

arm = rng.binomial(1, 0.5, n)
ab = pd.DataFrame({"user": np.arange(n), "new_ranking": arm,
                   "minutes": np.where(arm == 1, y1, y0),
                   "minutes_before": before})
true_effect = np.mean(y1 - y0)
print(f"true average effect: {true_effect:.3f} minutes")
print(f"mean minutes: {ab['minutes'].mean():.1f}   sd: {ab['minutes'].std():.1f}")

# %%
# Figure: Minutes watched in the two arms.
fig, ax = plt.subplots(figsize=(7, 3))
edges = np.arange(0, 261, 10)
for value, shade in ((0, ORANGE), (1, BLUE)):
    ax.hist(ab.loc[ab["new_ranking"] == value, "minutes"], bins=edges,
            histtype="step", color=shade, lw=1.6)
ax.text(150, 500, "old ranking", color=ORANGE, fontsize=9)
ax.text(150, 420, "new ranking", color=BLUE, fontsize=9)
outcome_sd = ab["minutes"].std()
ax.plot([120, 120 + outcome_sd], [860, 860], color=INK, lw=3, solid_capstyle="butt")
ax.text(124 + outcome_sd, 860, f"one standard deviation, {outcome_sd:.0f} minutes",
        va="center", fontsize=9, color=INK)
ax.plot([120, 121], [740, 740], color=INK, lw=3, solid_capstyle="butt")
ax.text(125, 740, "the effect, 1 minute", va="center", fontsize=9, color=INK)
ax.set_xlim(0, 260)
ax.set_xlabel("minutes watched in the week of the experiment")
ax.set_ylabel("users")
fig.tight_layout()
plt.show()

# %%
raw = sp.difference_in_means(ab, "minutes", "new_ranking")
print(f"difference in means: {raw.estimate:.3f}   se {raw.se:.3f}   "
      f"95% CI {raw.ci[0]:.2f} to {raw.ci[1]:.2f}")

# %%
mde_multiplier = stats.norm.ppf(0.975) + stats.norm.ppf(0.80)
mde_raw = mde_multiplier * raw.se
print(f"minimum detectable effect, 20,000 users: {mde_raw:.2f} minutes")
print(f"users needed to detect one minute      : {n * mde_raw**2:,.0f}"
      f"   ({mde_raw**2:.1f} times as many)")

# %% [markdown]
# ## The design: randomized traffic, checked for sample ratio mismatch

# %% [markdown]
# ### How assignment is done

# %%
import hashlib


def bucket(user, experiment, buckets=100):
    digest = hashlib.sha256(f"{experiment}:{user}".encode()).hexdigest()
    return int(digest[:8], 16) % buckets


ten = pd.DataFrame({"user": range(1001, 1011)})
ten["hash, first 8 digits"] = [
    hashlib.sha256(f"home-ranking:{u}".encode()).hexdigest()[:8] for u in ten["user"]]
ten["bucket"] = [bucket(u, "home-ranking") for u in ten["user"]]
ten["arm"] = np.where(ten["bucket"] < 50, "new ranking", "old ranking")
ten["bucket in 'autoplay'"] = [bucket(u, "autoplay") for u in ten["user"]]
ten

# %%
in_new = np.array([bucket(u, "home-ranking") < 50 for u in range(n)])
in_auto = np.array([bucket(u, "autoplay") < 50 for u in range(n)])
print(f"new ranking: {in_new.sum():,} of {n:,} users\n")
print(pd.crosstab(pd.Series(in_new, name="new ranking"),
                  pd.Series(in_auto, name="autoplay on")))

# %%
views, view_icc = 12, 0.3
view_deff = 1 + (views - 1) * view_icc
print(f"rows: {n * views:,}   design effect: {view_deff:.1f}   "
      f"standard errors too small by a factor of {np.sqrt(view_deff):.2f}")


# %% [markdown]
# ### Sample ratio mismatch

# %%
def srm_by_hand(control, treated_count):
    expected = (control + treated_count) / 2
    chi2 = ((control - expected) ** 2 + (treated_count - expected) ** 2) / expected
    return chi2, stats.chi2.sf(chi2, 1)


for pair in [(530, 470), (5300, 4700)]:
    chi2_hand, p_hand = srm_by_hand(*pair)
    print(f"{pair[0]:>5,} and {pair[1]:>5,}: sd of the count {np.sqrt(sum(pair)) / 2:5.1f}, "
          f"chi2(1) = {chi2_hand:5.1f}, p = {p_hand:.2g}")
alarm = np.sqrt(stats.chi2.isf(0.001, 1)) * np.sqrt(n) / 2
print(f"\n20,000 users: p < 0.001 when an arm is {alarm:.0f} users from 10,000")

# %%
srm = sp.srm_test(ab, "new_ranking")
print(srm.table[["observed", "expected"]].astype(int))
print(f"\nchi2(1) = {srm.statistic:.3f}, p = {srm.p_value:.3f}, "
      f"mismatch: {srm.mismatch}")

# %%
treated = ab[ab["new_ranking"] == 1]
light = treated.nsmallest(int(0.3 * len(treated)), "minutes")
lost = light.sample(int(0.04 * len(treated)), random_state=1).index
logged = ab.drop(index=lost)

srm_bad = sp.srm_test(logged, "new_ranking")
bad = sp.cuped(logged, "minutes", "new_ranking", ["minutes_before"])
print(srm_bad.table[["observed", "expected"]].round(0).astype(int))
print(f"\nchi2(1) = {srm_bad.statistic:.2f}, p = {srm_bad.p_value:.1e}, "
      f"mismatch: {srm_bad.mismatch}")
print(f"all users, CUPED estimate    : {sp.cuped(ab, 'minutes', 'new_ranking', ['minutes_before']).estimate:.2f}")
print(f"logged users, CUPED estimate : {bad.estimate:.2f}   (truth {true_effect:.2f})")

# %% [markdown]
# ### Who was lost decides the bias

# %%
loss_rng = np.random.default_rng(909)
heavy = treated.nlargest(int(0.3 * len(treated)), "minutes")
loss_order = {   # the first 396 light users to go are the ones lost above
    "lightest users": np.concatenate(
        [lost.to_numpy(), loss_rng.permutation(light.index.difference(lost).to_numpy())]),
    "heaviest users": loss_rng.permutation(heavy.index.to_numpy()),
    "users at random": loss_rng.permutation(treated.index.to_numpy()),
}


def after_loss(kind, per_cent):
    gone = loss_order[kind][:int(per_cent / 100 * len(treated))]
    kept = ab.drop(index=gone)
    test = sp.srm_test(kept, "new_ranking")
    fit = sp.cuped(kept, "minutes", "new_ranking", ["minutes_before"])
    return {"lost from": kind, "per cent lost": per_cent, "users lost": len(gone),
            "control": int((kept["new_ranking"] == 0).sum()),
            "treated": int((kept["new_ranking"] == 1).sum()),
            "chi2": test.statistic, "p": test.p_value,
            "estimate": fit.estimate, "se": fit.se}


loss_grid = pd.DataFrame([after_loss(kind, per_cent) for kind in loss_order
                          for per_cent in np.arange(0, 8.5, 0.5)])
flagged_from = loss_grid.loc[loss_grid["p"] < 0.001, "per cent lost"].min()
print(f"the SRM test rejects from a loss of {flagged_from:.1f} per cent\n")
show = loss_grid[loss_grid["per cent lost"].isin([0, 2.5, 4, 6])]
print(show.pivot(index="per cent lost", columns="lost from", values="estimate")
      [list(loss_order)].round(2))
print("\np-value of the SRM test:")
print(show[show["lost from"] == "lightest users"]
      .set_index("per cent lost")["p"].map("{:.1e}".format).to_string())

# %%
# Figure: The estimated effect as more of the treated arm goes missing, for three kinds of missing user.
fig, ax = plt.subplots(figsize=(7, 3.5))
ax.axvspan(flagged_from, 8, color="#bbbbbb", alpha=0.25, lw=0)
ax.text(flagged_from + 0.1, 2.28, "SRM test rejects", fontsize=9, color=INK)
ax.text(flagged_from - 0.1, 2.28, "SRM test silent", fontsize=9, color=INK, ha="right")
ax.axhline(true_effect, color=INK, lw=1, ls="--")
ax.text(0.05, true_effect + 0.05, "true effect", fontsize=8.5, color=INK)
for kind, shade in zip(loss_order, (BLUE, ORANGE, MUTED)):
    part = loss_grid[loss_grid["lost from"] == kind]
    ax.plot(part["per cent lost"], part["estimate"], color=shade, lw=2)
    ax.text(8.1, part["estimate"].iloc[-1], kind + " lost", color=shade,
            va="center", fontsize=9)
ax.axhline(0, color="#bbbbbb", lw=0.8)
ax.set_xlim(0, 10.3)
ax.set_xticks(range(0, 9))
ax.set_ylim(-0.6, 2.5)
ax.set_xlabel("treated users missing from the log, per cent")
ax.set_ylabel("estimated effect, minutes")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Doing it by hand: CUPED as regression adjustment with a pre-period outcome

# %% [markdown]
# ### Four users by hand

# %%
x4 = np.array([20.0, 40, 60, 80])
y4 = np.array([35.0, 45, 75, 85])
theta4 = np.cov(y4, x4)[0, 1] / np.var(x4, ddof=1)
adjusted4 = y4 - theta4 * (x4 - x4.mean())
print(f"covariance {np.cov(y4, x4)[0, 1]:.0f}, variance of last week {np.var(x4, ddof=1):.0f}, "
      f"theta {theta4:.2f}")
print(f"adjusted outcomes: {adjusted4}, mean {adjusted4.mean():.0f}")
print(f"variance before {np.var(y4, ddof=1):.1f}, after {np.var(adjusted4, ddof=1):.1f}, "
      f"share left {np.var(adjusted4, ddof=1) / np.var(y4, ddof=1):.3f}, "
      f"1 - rho squared {1 - np.corrcoef(y4, x4)[0, 1] ** 2:.3f}")

# %% [markdown]
# ### The general statement

# %%
x, y, a = (ab[c].to_numpy() for c in ("minutes_before", "minutes", "new_ranking"))
theta = np.cov(y, x)[0, 1] / np.var(x, ddof=1)
y_cuped = y - theta * (x - x.mean())

est = y_cuped[a == 1].mean() - y_cuped[a == 0].mean()
se = np.sqrt(y_cuped[a == 1].var(ddof=1) / (a == 1).sum()
             + y_cuped[a == 0].var(ddof=1) / (a == 0).sum())
rho = np.corrcoef(y, x)[0, 1]
print(f"theta = {theta:.4f}, correlation of minutes with minutes before = {rho:.3f}")
print(f"CUPED estimate: {est:.3f}   se {se:.3f}   "
      f"95% CI {est - 1.96 * se:.2f} to {est + 1.96 * se:.2f}")
print(f"variance removed: {1 - (se / raw.se) ** 2:.3f}   rho squared: {rho**2:.3f}")

# %%
# Figure: CUPED on 400 users.
pick_rng = np.random.default_rng(912)
shown = pick_rng.choice(n, 400, replace=False)
heavy_shown = shown[(x[shown] > x.mean() + 50) & (y[shown] < 235)]
light_shown = shown[x[shown] < x.mean() - 40]
moved = np.concatenate([pick_rng.choice(heavy_shown, 5, replace=False),
                        pick_rng.choice(light_shown, 4, replace=False)])

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.8), sharey=True,
                         gridspec_kw={"width_ratios": [2.1, 1]})
ax = axes[0]
ax.scatter(x[shown], y[shown], c=np.where(a[shown] == 1, BLUE, ORANGE), s=9,
           alpha=0.55, lw=0)
line_x = np.array([0, 245])
ax.plot(line_x, y.mean() + theta * (line_x - x.mean()), color=INK, lw=1.3)
ax.axvline(x.mean(), color=INK, lw=0.8, ls=":")
for j in moved:
    ax.annotate("", xy=(x.mean(), y_cuped[j]), xytext=(x[j], y[j]),
                arrowprops=dict(arrowstyle="->", color=INK, lw=0.8, alpha=0.8))
ax.text(150, 22, f"slope $\\theta$ = {theta:.2f}", fontsize=9, color=INK)
ax.text(x.mean() + 3, 242, "mean pre-period", fontsize=8.5, color=INK)
ax.set_xlim(0, 245)
ax.set_ylim(-5, 255)
ax.set_xlabel("minutes the week before")
ax.set_ylabel("minutes in the experiment week")

ax = axes[1]
for pos, values, sample_sd in ((0, y, y.std(ddof=1)), (1.1, y_cuped, y_cuped.std(ddof=1))):
    ax.scatter(pos + pick_rng.uniform(-0.16, 0.16, 400), values[shown],
               c=np.where(a[shown] == 1, BLUE, ORANGE), s=7, alpha=0.45, lw=0)
    ax.plot([pos + 0.3, pos + 0.3], [values.mean() - sample_sd, values.mean() + sample_sd],
            color=INK, lw=2)
    ax.text(pos + 0.36, values.mean(), f"SD\n{sample_sd:.1f}",
            fontsize=8.5, color=INK, ha="left", va="center")
ax.set_xticks([0, 1.1])
ax.set_xticklabels(["outcome", "after\nCUPED"])
ax.set_xlim(-0.4, 1.95)
fig.tight_layout()
plt.show()

# %%
worth = 1 / (1 - rho**2)
print(f"variance left: {1 - rho**2:.3f}   multiplier: {worth:.2f}   "
      f"20,000 adjusted users are worth {n * worth:,.0f} unadjusted")
print(f"minimum detectable effect after CUPED: {mde_multiplier * se:.2f} minutes")

# %%
# Figure: The same experiment analysed two ways.
fig, ax = plt.subplots(figsize=(8, 2.6))
rows = [("difference in means", raw.estimate, raw.se, MUTED),
        ("CUPED", est, se, BLUE)]
for i, (label, b, s, colour) in enumerate(rows):
    ax.plot([b - 1.96 * s, b + 1.96 * s], [i, i], color=colour, lw=2)
    ax.scatter([b], [i], color=colour, s=40, zorder=3)
    ax.text(b + 1.96 * s + 0.08, i, f"{b:.2f}  (se {s:.2f})", va="center",
            fontsize=9, color=INK)
ax.axvline(true_effect, color=ORANGE, lw=1.5)
ax.text(true_effect + 0.06, 1.55, "true effect", color=ORANGE, ha="left", fontsize=9)
ax.axvline(0, color="#bbbbbb", lw=0.8)
ax.set_yticks([0, 1])
ax.set_yticklabels([r[0] for r in rows])
ax.set_ylim(-0.6, 1.8)
ax.set_xlim(-2.2, 3.4)
ax.set_xlabel("effect on minutes watched")
ax.spines["left"].set_visible(False)
ax.tick_params(left=False)
fig.tight_layout()
plt.show()


# %% [markdown]
# ### What the two standard errors measure

# %%
# Figure: Both estimators in 2,000 re-randomizations of the same users.
def cuped_estimate(outcome, covariate, assigned):
    slope = np.cov(outcome, covariate)[0, 1] / np.var(covariate, ddof=1)
    adjusted = outcome - slope * (covariate - covariate.mean())
    return adjusted[assigned == 1].mean() - adjusted[assigned == 0].mean()


redo_rng = np.random.default_rng(910)
# minutes in the first two days of the experiment, used in the section after next
first_days_noise = redo_rng.normal(0, 5, n)
first_days0, first_days1 = 2 / 7 * y0 + first_days_noise, 2 / 7 * y1 + first_days_noise

redo = np.empty((2000, 3))
for i_redo in range(len(redo)):
    new_arm = redo_rng.binomial(1, 0.5, n)
    outcome = np.where(new_arm == 1, y1, y0)
    redo[i_redo] = (outcome[new_arm == 1].mean() - outcome[new_arm == 0].mean(),
                    cuped_estimate(outcome, before, new_arm),
                    cuped_estimate(outcome, np.where(new_arm == 1, first_days1, first_days0),
                                   new_arm))

print(f"difference in means: mean {redo[:, 0].mean():.3f}, SD {redo[:, 0].std():.3f}, "
      f"|estimate| > 1.96 se in {(np.abs(redo[:, 0]) > 1.96 * raw.se).mean():.1%}")
print(f"CUPED              : mean {redo[:, 1].mean():.3f}, SD {redo[:, 1].std():.3f}, "
      f"|estimate| > 1.96 se in {(np.abs(redo[:, 1]) > 1.96 * se).mean():.1%}")

fig, ax = plt.subplots(figsize=(7, 3.3))
redo_bins = np.linspace(-1.2, 3.2, 67)
ax.hist(redo[:, 0], bins=redo_bins, color=MUTED, alpha=0.5)
ax.hist(redo[:, 1], bins=redo_bins, color=BLUE, alpha=0.65)
ax.axvline(true_effect, color=ORANGE, lw=1.5)
ax.scatter([raw.estimate, est], [4, 4], marker="^", s=70, color=[MUTED, BLUE],
           edgecolor=INK, lw=0.6, zorder=4, clip_on=False)
ax.text(0.03, 0.9, f"difference in means\nSD {redo[:, 0].std():.2f}", color=MUTED,
        fontsize=9, transform=ax.transAxes, va="top")
ax.text(0.62, 0.9, f"CUPED\nSD {redo[:, 1].std():.2f}", color=BLUE, fontsize=9,
        transform=ax.transAxes, va="top")
ax.set_xlabel("estimated effect on minutes watched")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### CUPED is the regression of [Section](https://brycewang-stanford.github.io/statspai-book/chapters/06-regression-in-experiments.html#sec-regression-in-experiments)

# %%
ols = sp.regress("minutes ~ new_ranking + minutes_before", ab, robust="hc2")
lin = sp.lm_lin(ab, "minutes", "new_ranking", ["minutes_before"])
pd.DataFrame(
    {"estimate": [est, ols.params["new_ranking"], lin.estimate],
     "se": [se, ols.std_errors["new_ranking"], lin.se]},
    index=["CUPED by hand", "regression, additive", "regression, interacted (Lin)"]
).round(4)

# %% [markdown]
# ### A covariate measured too late

# %%
# Figure: CUPED in 2,000 re-randomizations with a covariate from before the experiment and with one from its first two days.
late = ab.assign(first_days=np.where(ab["new_ranking"] == 1, first_days1, first_days0))
late_fit = sp.cuped(late, "minutes", "new_ranking", ["first_days"])
print(f"our experiment, late covariate: estimate {late_fit.estimate:.2f}, se {late_fit.se:.2f}, "
      f"theta {late_fit.model_info['theta']['first_days']:.2f}, "
      f"variance reduction {late_fit.model_info['variance_reduction']:.3f}")
late_shift = np.mean(first_days1 - first_days0)
print(f"effect of the ranking on the covariate: {late_shift:.2f} minutes, "
      f"times theta: {late_shift * late_fit.model_info['theta']['first_days']:.2f}")
print(f"re-randomizations: mean {redo[:, 2].mean():.2f}, SD {redo[:, 2].std():.2f}   "
      f"(true effect {true_effect:.2f})")

fig, ax = plt.subplots(figsize=(7, 3.1))
late_bins = np.linspace(-0.8, 2.0, 71)
ax.hist(redo[:, 1], bins=late_bins, color=BLUE, alpha=0.6)
ax.hist(redo[:, 2], bins=late_bins, color=ORANGE, alpha=0.6)
ax.axvline(true_effect, color=INK, lw=1, ls="--")
ax.text(true_effect + 0.03, 0.93, "true effect", fontsize=8.5, color=INK,
        transform=ax.get_xaxis_transform())
ax.text(1.45, 0.6, "covariate from\nthe week before", color=BLUE, fontsize=9,
        transform=ax.get_xaxis_transform())
ax.text(-0.75, 0.6, "covariate from\nthe first two days", color=ORANGE, fontsize=9,
        transform=ax.get_xaxis_transform())
ax.set_xlabel("CUPED estimate of the effect on minutes watched")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.cuped, sp.srm_test and sp.group_sequential; regress and gsbounds; t.test and gsDesign

# %% [markdown]
# ### Variance reduction

# %%
cuped = sp.cuped(ab, "minutes", "new_ranking", ["minutes_before"])
info = cuped.model_info
print(f"unadjusted : {info['estimate_unadjusted']:.4f}   se {info['se_unadjusted']:.4f}")
print(f"CUPED      : {cuped.estimate:.4f}   se {cuped.se:.4f}   "
      f"95% CI {cuped.ci[0]:.4f} to {cuped.ci[1]:.4f}")
print(f"theta      : {info['theta']['minutes_before']:.4f}")
print(f"variance reduction: {info['variance_reduction']:.3f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# * CUPED in two steps
# quietly regress minutes minutes_before
# scalar theta = _b[minutes_before]
# quietly summarize minutes_before
# generate minutes_cuped = minutes - theta * (minutes_before - r(mean))
# ttest minutes_cuped, by(new_ranking) unequal
#
# * the same adjustment in one step
# regress minutes new_ranking minutes_before, vce(hc2)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
#
# ab <- read_dta("ab09.dta")
#
# # CUPED in two steps
# theta <- coef(lm(minutes ~ minutes_before, data = ab))["minutes_before"]
# ab$minutes_cuped <- ab$minutes - theta * (ab$minutes_before - mean(ab$minutes_before))
# t.test(minutes_cuped ~ new_ranking, data = ab)
#
# # the same adjustment in one step
# feols(minutes ~ new_ranking + minutes_before, data = ab, vcov = "HC2")
# ```

# %% [markdown]
# ### The sample-ratio check

# %%
counts = logged["new_ranking"].value_counts().sort_index()
check = sp.srm_test({"control": int(counts[0]), "treated": int(counts[1])})
print(f"chi2(1) = {check.statistic:.4f}, p = {check.p_value:.2e}")

# %% [markdown]
# *Stata:*
#
# ```stata
# * chi-square from the counts
# scalar chi2 = (10087 - 9802)^2 / 9802 + (9517 - 9802)^2 / 9802
# display "chi2(1) = " %7.4f chi2 "   p = " %9.2e chi2tail(1, chi2)
#
# * or the exact binomial test
# bitesti 19604 9517 0.5
# ```

# %% [markdown]
# *R:*
#
# ```r
# chisq.test(c(10087, 9517))  # equal shares are the default
# binom.test(9517, 19604, p = 0.5)$p.value
# ```

# %% [markdown]
# ### Sequential designs

# %%
gs = sp.group_sequential(5, efficacy="obfleming")
print(gs.summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# gsbounds, nlooks(5) efficacy(obfleming)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(gsDesign)
#
# gs <- gsDesign(k = 5, test.type = 2, alpha = 0.025, beta = 0.2, sfu = "OF")
# data.frame(look = 1:5, share = gs$timing, upper = round(gs$upper$bound, 4),
#            p = round(2 * pnorm(-gs$upper$bound), 4))
# max(gs$n.I)  # maximum sample, fixed design = 1
# ```

# %% [markdown]
# ### The error budget and how to spend it

# %%
pocock = sp.group_sequential(5, efficacy="pocock")
spend = pd.DataFrame({
    "share of sample": gs.boundaries["info_frac"],
    "Pocock boundary": pocock.boundaries["efficacy_upper"],
    "Pocock, spent so far": pocock.boundaries["alpha_spent"],
    "O'Brien-Fleming boundary": gs.boundaries["efficacy_upper"],
    "O'Brien-Fleming, spent so far": gs.boundaries["alpha_spent"],
}).set_index(gs.boundaries["look"].rename("look"))
print(spend.round(4).to_string())
print(f"\nmaximum sample, relative to a fixed design: Pocock {pocock.info_ratio:.3f}, "
      f"O'Brien-Fleming {gs.info_ratio:.3f}")
print(f"expected sample if the effect is real      : Pocock {pocock.expected_info_h1:.3f}, "
      f"O'Brien-Fleming {gs.expected_info_h1:.3f}")
print(f"sum of the nominal p-values, O'Brien-Fleming: {gs.boundaries['p_efficacy'].sum():.3f}")

# %%
# Figure: Two ways to spend 5 per cent over five looks.
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.2))
for name, shade in (("Pocock", ORANGE), ("O'Brien-Fleming", BLUE)):
    axes[0].plot(spend.index, spend[f"{name} boundary"], color=shade, lw=2, marker="o", ms=4)
    axes[1].plot(spend.index, spend[f"{name}, spent so far"], color=shade, lw=2,
                 marker="o", ms=4)
axes[0].axhline(1.96, color=INK, lw=0.8, ls=":")
axes[0].text(5.05, 1.84, "1.96", fontsize=8, color=INK, ha="right", va="top")
axes[0].text(1.25, 4.3, "O'Brien-Fleming", color=BLUE, fontsize=9)
axes[0].text(1.0, 2.55, "Pocock", color=ORANGE, fontsize=9)
axes[0].set_ylim(1.5, 4.8)
axes[0].set_ylabel("critical value for |z|")
axes[1].axhline(0.05, color=INK, lw=0.8, ls=":")
axes[1].text(1.0, 0.0515, "the budget, 0.05", fontsize=8, color=INK)
axes[1].text(1.6, 0.031, "Pocock", color=ORANGE, fontsize=9)
axes[1].text(3.55, 0.008, "O'Brien-Fleming", color=BLUE, fontsize=9)
axes[1].set_ylim(0, 0.056)
axes[1].set_ylabel("error spent so far")
for ax in axes:
    ax.set_xticks(range(1, 6))
    ax.set_xlabel("look")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Asking the agent, and where agents go wrong: peeking at results and stopping early

# %%
days, per_day, reps = 14, 500, 2000
obf = sp.group_sequential(days, efficacy="obfleming").boundaries["efficacy_upper"].to_numpy()

crossed = np.zeros((reps, 3), bool)
z_paths = np.empty((reps, days))
for r in range(reps):
    arm = rng.binomial(1, 0.5, days * per_day)
    out = rng.normal(0, 1, days * per_day)
    for t in range(days):
        k = (t + 1) * per_day
        a, o = arm[:k], out[:k]
        diff = o[a == 1].mean() - o[a == 0].mean()
        z_paths[r, t] = diff / np.sqrt(1 / (a == 1).sum() + 1 / (a == 0).sum())
    z = np.abs(z_paths[r])
    crossed[r] = [(z > 1.96).any(), z[-1] > 1.96, (z > obf).any()]

pd.Series(crossed.mean(0),
          index=["stop the first day |z| > 1.96",
                 "one test on day 14",
                 "O'Brien-Fleming boundaries, 14 looks"]
          ).round(3).to_frame("share of A/A tests declared significant")

# %% [markdown]
# ### Why every look costs

# %%
# Figure: The false-positive rate of stopping at the first |z| above 1.96, by the number of equally spaced looks.
look_rng = np.random.default_rng(911)
look_number = np.arange(1, 51)
walks = look_rng.normal(0, 1, (40_000, 50)).cumsum(axis=1) / np.sqrt(look_number)
caught = (np.maximum.accumulate(np.abs(walks), axis=1) > 1.96).mean(axis=0)
print("looks              :", "  ".join(f"{k_look:>5}" for k_look in (1, 2, 5, 14, 30, 50)))
print("false-positive rate:", "  ".join(f"{caught[k_look - 1]:.3f}"
                                         for k_look in (1, 2, 5, 14, 30, 50)))

fig, ax = plt.subplots(figsize=(7, 3.3))
ax.plot(look_number, 1 - 0.95 ** look_number, color=MUTED, lw=1.2, ls=":")
ax.plot(look_number, caught, color=BLUE, lw=2)
for k_look in (1, 2, 5, 14):
    ax.scatter([k_look], [caught[k_look - 1]], color=BLUE, s=22, zorder=3)
    ax.text(k_look + 0.6, caught[k_look - 1] - 0.022, f"{caught[k_look - 1]:.0%}",
            fontsize=8.5, color=INK)
ax.axhline(0.05, color=INK, lw=0.8)
ax.text(40, 0.062, "5 per cent", fontsize=8.5, color=INK)
ax.text(17.5, 0.47, "if every look used new users", color=MUTED, fontsize=9)
ax.text(33, 0.235, "looks at accumulating data", color=BLUE, fontsize=9)
ax.set_xlim(0, 53)
ax.set_ylim(0, 0.6)
ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
ax.set_yticklabels(["0", "10%", "20%", "30%", "40%", "50%", "60%"])
ax.set_xlabel("number of looks")
ax.set_ylabel("A/A tests declared significant")
fig.tight_layout()
plt.show()

# %%
# Figure: The z statistic over 14 days in 20 experiments with no true effect.
fig, ax = plt.subplots(figsize=(8, 3.4))
day = np.arange(1, days + 1)
for path in z_paths[:20]:
    hit = (np.abs(path) > 1.96).any()
    ax.plot(day, path, color=ORANGE if hit else BLUE, lw=1.1,
            alpha=0.9 if hit else 0.35)
for sign in (1, -1):
    ax.axhline(sign * 1.96, color=INK, lw=0.8, ls=":")
    ax.plot(day, sign * obf, color=INK, lw=1.5)
ax.text(1.15, 2.08, "1.96", va="bottom", fontsize=8, color=INK)
ax.text(3.1, obf[2] + 0.15, "O'Brien-Fleming boundary", fontsize=8.5, color=INK)
ax.set_ylim(-5, 5)
ax.set_xlim(1, 14.8)
ax.set_xlabel("day")
ax.set_ylabel("z statistic")
fig.tight_layout()
plt.show()

# %%
stream = ab.sample(frac=1, random_state=7).reset_index(drop=True)
stream["day"] = np.repeat(np.arange(1, 15), len(stream) // 14 + 1)[:len(stream)]
stream["minutes_cuped"] = (stream["minutes"] - theta
                           * (stream["minutes_before"] - stream["minutes_before"].mean()))

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    seq = sp.msprt(stream, "minutes_cuped", "new_ranking", tau=1.0, time="day")
print(seq.summary())

# %% [markdown]
# ## Where this returns in observational data: off-policy evaluation and geo-level designs

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: two sample-ratio checks
#
# Critical values of the chi-square distribution with one degree of freedom
# are 3.84 at the 5 per cent level, 6.63 at 1 per cent and 10.83 at 0.1 per
# cent.
#
# \(a\) A 50/50 experiment logs 50,400 users in control and 49,600 in
# treatment. Compute the chi-square statistic. Is it a mismatch at the 0.001
# level? (b) A 90/10 experiment logs 9,090 users in control and 910 in
# treatment. Compute the statistic against the designed split. Which arm
# contributes most to it, and why? (c) An agent runs `sp.srm_test` on the
# counts of (b) with no further argument. What does it test, and what is the
# correct call? (d) The experiment in (a) passes at the 0.001 level. Is its
# estimate safe?

# %%
half = sp.srm_test({"control": 50_400, "treated": 49_600})
ninety = sp.srm_test({"control": 9_090, "treated": 910}, expected=[0.9, 0.1])
default = sp.srm_test({"control": 9_090, "treated": 910})
print(f"(a) chi2(1) = {half.statistic:.2f}, p = {half.p_value:.4f}, mismatch: {half.mismatch}")
print(f"(b) chi2(1) = {ninety.statistic:.2f}, p = {ninety.p_value:.4f}, mismatch: {ninety.mismatch}")
print(f"(c) against an equal split: chi2(1) = {default.statistic:,.0f}")
print(f"(d) with 100,000 users the test rejects at 0.001 when an arm is "
      f"{np.sqrt(stats.chi2.isf(0.001, 1)) * np.sqrt(100_000) / 2:.0f} users from 50,000")

# %% [markdown]
# ### By hand: CUPED with four users and two arms
#
# Take the four users of the chapter, who watched 20, 40, 60 and 80 minutes
# last week and 35, 45, 75 and 85 this week, with $\theta = 0.9$ and adjusted
# outcomes 62, 54, 66 and 58. Suppose the first and third users had the new
# ranking and the second and fourth the old one.
#
# \(a\) Compute the difference in means of the raw outcomes and of the
# adjusted outcomes. (b) Compute the difference between the arms in last
# week's minutes. Show that the adjusted difference equals the raw difference
# minus $\theta$ times that gap. (c) State in words what CUPED did to the
# estimate. (d) Now suppose "last week" was mislabelled and the four numbers
# 20, 40, 60 and 80 were measured during the experiment. What is wrong with
# the calculation in (b)?

# %% [markdown]
# ### Allowed or not?
#
# An analyst proposes each of the following for a two-week test of the new
# ranking. For each, say whether it keeps the comparison of arms unbiased,
# and whether it helps.
#
# \(a\) CUPED with minutes watched in the four weeks before the test.
#
# \(b\) CUPED with the number of sessions on the first day of the test.
#
# \(c\) Analysing only users who scrolled past the first row of the home
# page during the test, "because the others never saw the change".
#
# \(d\) Analysing only users whose accounts were at least 30 days old when
# the test began.
#
# \(e\) CUPED with the user's country.
#
# \(f\) CUPED with last week's minutes, when last week the same users were in
# a different experiment, on autoplay, assigned by a hash of a different
# experiment name.

# %% [markdown]
# ### Compute: users with no pre-period
#
# The chapter says that new users should get a covariate value of zero and an
# indicator for being new. Mark a random 30 per cent of the users of `ab` as
# new, with `np.random.default_rng(901)`, and treat their `minutes_before` as
# unknown. Estimate the effect with `sp.cuped` in three ways: dropping the
# new users; filling in zero with no indicator; filling in zero and adjusting
# for the indicator as well.
#
# \(a\) Compare the three standard errors with each other, with the
# unadjusted 0.58 and with the 0.28 the chapter obtained when every user had
# a pre-period. (b) Why does zero without an indicator do so much worse than
# zero with one? (c) Dropping the new users gives the smallest standard
# error. Is it the best analysis?

# %%
rng_new = np.random.default_rng(901)
newcomers = ab.assign(is_new=rng_new.binomial(1, 0.3, n))
newcomers["before_filled"] = np.where(newcomers["is_new"] == 1, 0.0,
                                      newcomers["minutes_before"])
established = newcomers[newcomers["is_new"] == 0]

fits = {
    "no adjustment": (newcomers, raw),
    "drop the new users": (
        established, sp.cuped(established, "minutes", "new_ranking", ["minutes_before"])),
    "zero for new users, no indicator": (
        newcomers, sp.cuped(newcomers, "minutes", "new_ranking", ["before_filled"])),
    "zero for new users, with indicator": (
        newcomers, sp.cuped(newcomers, "minutes", "new_ranking",
                            ["before_filled", "is_new"])),
    "every user has a pre-period (the chapter)": (ab, cuped),
}
print(pd.DataFrame({name: {"users": len(frame), "estimate": fit.estimate, "se": fit.se}
                    for name, (frame, fit) in fits.items()}).T
      .astype({"users": int}).round(3).to_string())
print(f"\nvariance left when 70% of users have a covariate: {1 - 0.7 * rho**2:.3f}, "
      f"se {np.sqrt(1 - 0.7 * rho**2) * raw.se:.3f}")

# %% [markdown]
# ### Compute: five looks at our experiment
#
# Suppose the ranking test had been planned with five equally spaced looks
# and the O'Brien-Fleming boundaries in `gs`. Use `stream`, in which the
# users arrive in a random order, and its column `minutes_cuped`. At each
# look compute the estimate, its standard error and the z statistic from the
# users who have arrived, and compare z with 1.96, with the Pocock boundary
# of 2.41 and with the O'Brien-Fleming boundary.
#
# \(a\) At which look does each rule stop, and with what estimate? (b) What
# would a team have concluded that looked only once, at look 4? (c) The true
# effect is 1.00. Compare the estimates at which the three rules stop.

# %%
rows = []
for k_look, share in enumerate(gs.boundaries["info_frac"], start=1):
    arrived = stream.iloc[:int(round(share * len(stream)))]
    fit = sp.difference_in_means(arrived, "minutes_cuped", "new_ranking")
    rows.append({"look": k_look, "users": len(arrived), "estimate": fit.estimate,
                 "se": fit.se, "z": fit.estimate / fit.se,
                 "Pocock": pocock.boundaries["efficacy_upper"].iloc[k_look - 1],
                 "O'Brien-Fleming": gs.boundaries["efficacy_upper"].iloc[k_look - 1]})
five_looks = pd.DataFrame(rows).set_index("look")
for rule in ("Pocock", "O'Brien-Fleming"):
    five_looks[f"crosses {rule}"] = five_looks["z"].abs() > five_looks[rule]
print(five_looks.round(3).to_string())

# %% [markdown]
# ### Simulation: what the estimate is when a test stops early
#
# A test is planned with five equally spaced looks and 80 per cent power at
# the last look, so that the z statistic at the end has mean 2.8. Simulate
# 20,000 such tests with a real effect: draw five independent increments from
# $N(2.8/\sqrt{5},\, 1)$, and let the z statistic at look $k$ be their
# running sum divided by $\sqrt{k}$. The estimate at look $k$, in units of
# the true effect, is the mean of the first $k$ increments divided by
# $2.8/\sqrt{5}$. Apply three rules: stop the first time z exceeds 1.96; stop
# the first time z exceeds the O'Brien-Fleming boundary; test once, at the
# end. Each test reports the estimate at the look where it stops, or at the
# last look if it never stops.
#
# \(a\) How often does each rule declare the effect significant? (b) What is
# the average reported estimate under each rule, over all tests and over the
# tests that stopped at look 1 or 2? (c) The O'Brien-Fleming design controls
# the false-positive rate. Why does it still overstate, and what follows for
# a team that ships on an early stop?

# %%
rng_stop = np.random.default_rng(902)
n_tests, n_looks = 20_000, 5
drift = 2.8 / np.sqrt(n_looks)                       # mean of one increment
running = rng_stop.normal(drift, 1, (n_tests, n_looks)).cumsum(1)
z_stop = running / np.sqrt(np.arange(1, n_looks + 1))
est_stop = running / np.arange(1, n_looks + 1) / drift     # 1.0 is the truth

rules = {"first z above 1.96": np.full(n_looks, 1.96),
         "O'Brien-Fleming": gs.boundaries["efficacy_upper"].to_numpy(),
         "one test at the end": np.array([np.inf] * (n_looks - 1) + [1.96])}
table = {}
for name, bound in rules.items():
    over = z_stop > bound
    crossed_ = over.any(1)
    stop_at = np.where(crossed_, over.argmax(1), n_looks - 1)   # index of the look
    reported = est_stop[np.arange(n_tests), stop_at]
    early = crossed_ & (stop_at <= 1)
    table[name] = {"declared significant": crossed_.mean(),
                   "mean estimate, all tests": reported.mean(),
                   "mean estimate, significant tests": reported[crossed_].mean(),
                   "share stopped at look 1 or 2": early.mean(),
                   "mean estimate, stopped at look 1 or 2":
                       reported[early].mean() if early.any() else np.nan}
pd.DataFrame(table).round(3)

# %% [markdown]
# ### Agent: review a report
#
# A product manager asks a coding agent on the third morning of a test
# planned for 14 days whether the new ranking is working. The agent replies:
#
# > Good news: the new ranking is already significant, and I recommend
# > stopping the test and shipping.
# >
# > - Sample: 10,087 control users and 9,517 treated users who opened the
# >   home page during the test, so that everyone analysed was exposed to
# >   their version.
# > - Data: 61,300 sessions. I regressed session minutes on treatment with
# >   robust standard errors.
# > - CUPED covariate: each user's minutes over the seven days ending
# >   yesterday. Variance reduction is 85 per cent, better than our usual 75.
# > - Minutes watched are up 1.2 (p = 0.03). I looked at eleven other metrics
# >   as well; minutes watched shows the clearest gain, so I lead with it.
#
# Find six problems. One of them can be checked with a pencil from the
# numbers in the report. Then write the instruction that should have been in
# place before the test began.

# %%
report_srm = sp.srm_test({"control": 10_087, "treated": 9_517})
print(f"sample-ratio check: chi2(1) = {report_srm.statistic:.2f}, p = {report_srm.p_value:.1e}")
print(f"sessions per user: {61_300 / (10_087 + 9_517):.1f}")
print(f"z for p = 0.03: {stats.norm.isf(0.03 / 2):.2f};  "
      f"O'Brien-Fleming boundary on day 3 of 14: {obf[2]:.2f}")
print(f"chance of at least one p < 0.05 among 12 independent metrics: {1 - 0.95**12:.2f}")
