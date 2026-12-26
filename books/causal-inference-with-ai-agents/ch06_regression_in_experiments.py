# %% [markdown]
# # Chapter 6. Regression in Experiments
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Regression in Experiments](https://brycewang-stanford.github.io/statspai-book/chapters/06-regression-in-experiments.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/06-regression-in-experiments.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# df = sp.datasets.thornton_hiv(complete_case=True)
# ru = df[df["rumphi"] == 1]
# covariates = ["age", "male", "distvct", "hiv2004"]
# plain = sp.difference_in_means(ru, "got", "any")
# lin = sp.lm_lin(ru, "got", "any", covariates)
# for name, fit in [("difference in means", plain), ("adjusted (Lin)", lin)]:
#     print(f"{name:21s}{fit.estimate:.4f}  (standard error {fit.se:.4f})")
# ```

# %%
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN = "#2a9d6f"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## The question: does adjusting for covariates change the answer, or only the precision?

# %%
rng = np.random.default_rng(2026)


def make_population(n, slope_treated):
    """Potential earnings; slope_treated = 0.9 gives a constant effect."""
    prior = rng.gamma(4, 3.5, n)
    y0 = 6 + 0.9 * prior + rng.normal(0, 3, n)
    y1 = y0 + 2 + (slope_treated - 0.9) * (prior - 14) + rng.normal(0, 1, n)
    return prior, y0, y1


constant = make_population(1000, slope_treated=0.9)
varying = make_population(1000, slope_treated=-0.6)

for name, (prior, y0, y1) in {"constant effect": constant,
                              "varying effect": varying}.items():
    low = prior < np.median(prior)
    print(f"{name}: average effect {np.mean(y1 - y0):.2f}, "
          f"low earners {np.mean((y1 - y0)[low]):.2f}, "
          f"high earners {np.mean((y1 - y0)[~low]):.2f}")

# %% [markdown]
# ### A small case: eight workers

# %%
w8 = pd.DataFrame({"prior": [4, 6, 8, 10, 12, 14, 16, 18]},
                  index=pd.Index(range(1, 9), name="worker"))
w8["without course"] = w8["prior"] + 6 + np.array([1, -1, -1, 1, 1, -1, -1, 1])
w8["with course"] = w8["without course"] + 2
w8.T

# %%
from itertools import combinations

w8_x = w8["prior"].to_numpy(float)
w8_y0 = w8["without course"].to_numpy(float)
w8_y1 = w8["with course"].to_numpy(float)

w8_rows = []
for treated in combinations(range(8), 4):
    w8_a = np.zeros(8)
    w8_a[list(treated)] = 1
    w8_y = np.where(w8_a == 1, w8_y1, w8_y0)
    diff = w8_y[w8_a == 1].mean() - w8_y[w8_a == 0].mean()
    imbalance = w8_x[w8_a == 1].mean() - w8_x[w8_a == 0].mean()
    coef = np.linalg.lstsq(np.column_stack([np.ones(8), w8_a, w8_x]), w8_y,
                           rcond=None)[0]
    w8_rows.append({"treated": "".join(str(i + 1) for i in treated),
                    "imbalance": imbalance, "difference in means": diff,
                    "slope": coef[2], "adjusted": coef[1]})
w8_all = pd.DataFrame(w8_rows).set_index("treated")

print(w8_all.loc[["5678", "1368", "1234"]].round(2))
print()
print(w8_all[["difference in means", "adjusted"]].agg(["mean", "std", "min", "max"])
      .round(2))

# %%
# Figure: All 70 ways of treating four of eight workers.
fig, ax = plt.subplots(figsize=(7, 3.6))
ax.axhline(2, color=INK, lw=0.8, ls="--")
ax.scatter(w8_all["imbalance"], w8_all["difference in means"], s=34,
           color=MUTED, alpha=0.45, linewidth=0)
ax.scatter(w8_all["imbalance"], w8_all["adjusted"], s=34, color=ORANGE,
           alpha=0.55, linewidth=0)
ax.text(8.3, 10, "difference\nin means", color=MUTED, va="center", fontsize=9)
ax.text(8.3, 3.2, "adjusted", color=ORANGE, va="center", fontsize=9)
ax.text(8.3, 1.4, "true effect, 2", color=INK, va="center", fontsize=9)
ax.set_xlim(-9, 11.5)
ax.set_xticks(range(-8, 9, 4))
ax.set_xlabel("imbalance: mean prior earnings, treated minus control")
ax.set_ylabel("estimate")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The design: randomization justifies the regression, not the reverse

# %% [markdown]
# ### Why the coefficient on treatment does not move

# %% [markdown]
# ### Where the precision comes from

# %%
# Figure: One randomization of the constant-effect population, 500 workers in each arm.
rng_spread = np.random.default_rng(61)
c_prior, c_y0, c_y1 = constant
c_a = np.zeros(len(c_prior), int)
c_a[rng_spread.choice(len(c_prior), 500, replace=False)] = 1
c_y = np.where(c_a == 1, c_y1, c_y0)
c_x = c_prior - c_prior.mean()
c_beta = np.linalg.lstsq(np.column_stack([np.ones(len(c_x)), c_a, c_x]), c_y,
                         rcond=None)[0]
c_resid = c_y - c_beta[2] * c_x

fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.8), sharey=True)
jitter = rng_spread.uniform(-0.28, 0.28, len(c_y))
spread_rows = {}
for ax, values, title in zip(
        axes, [c_y, c_resid],
        ["Earnings after", "Earnings after, minus the part\npredicted by prior earnings"]):
    for arm, colour in ((0, BLUE), (1, ORANGE)):
        v = values[c_a == arm]
        ax.scatter(arm + jitter[c_a == arm], v, s=5, color=colour, alpha=0.3,
                   linewidth=0)
        ax.plot([arm - 0.36, arm + 0.36], [v.mean()] * 2, color=INK, lw=1.6)
        ax.text(arm, 62, f"SD {v.std(ddof=1):.1f}", ha="center", color=colour,
                fontsize=9)
    spread_rows["adjusted" if values is c_resid else "earnings after"] = [
        values[c_a == 1].mean() - values[c_a == 0].mean(),
        values[c_a == 0].std(ddof=1), values[c_a == 1].std(ddof=1)]
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["no course", "course"])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 66)
    ax.set_title(title, loc="left", color=INK, fontsize=10)
axes[0].set_ylabel("$000")
fig.tight_layout()
plt.show()

pd.DataFrame(spread_rows, index=["difference in arm means", "SD, no course",
                                 "SD, course"]).T.round(2)

# %% [markdown]
# ### The form of the adjustment

# %% [markdown]
# ## Doing it by hand: OLS as a difference in means, and the interacted (Lin) adjustment

# %% [markdown]
# ### OLS on a treatment dummy

# %%
# Figure: Eight workers, four treated.
d8_a = np.isin(np.arange(1, 9), [2, 5, 7, 8]).astype(int)
d8_y = np.where(d8_a == 1, w8_y1, w8_y0)
d8_slope, d8_intercept = np.polyfit(d8_a, d8_y, 1)
d8_m0, d8_m1 = d8_y[d8_a == 0].mean(), d8_y[d8_a == 1].mean()

fig, ax = plt.subplots(figsize=(7, 3.4))
for arm, colour in ((0, BLUE), (1, ORANGE)):
    ax.scatter(np.full(4, arm), d8_y[d8_a == arm], s=28, color=colour, alpha=0.7)
ax.plot([-0.15, 1.15], [d8_intercept - 0.15 * d8_slope,
                        d8_intercept + 1.15 * d8_slope], color=INK, lw=1.4)
ax.scatter([0, 1], [d8_m0, d8_m1], s=150, facecolor="none", edgecolor=INK,
           linewidth=1.3, zorder=3)
ax.plot([0, 1, 1], [d8_m0, d8_m0, d8_m1], color=MUTED, lw=0.9, ls=":")
ax.text(-0.06, d8_m0 + 0.2, f"mean {d8_m0:.0f}", ha="right", color=BLUE, fontsize=9)
ax.text(1.06, d8_m1 - 1.0, f"mean {d8_m1:.0f}", ha="left", color=ORANGE, fontsize=9)
ax.text(1.03, (d8_m0 + d8_m1) / 2 - 0.6, f"slope {d8_slope:.0f}", color=INK,
        fontsize=9)
ax.set_xticks([0, 1])
ax.set_xticklabels(["0: no course", "1: course"])
ax.set_xlim(-0.5, 1.5)
ax.set_xlabel("treatment indicator $A$")
ax.set_ylabel("earnings after")
fig.tight_layout()
plt.show()
print(f"intercept {d8_intercept:.2f}, slope {d8_slope:.2f}; "
      f"group means {d8_m0:.2f} and {d8_m1:.2f}")

# %% [markdown]
# ### One draw

# %%
prior, y0, y1 = varying
n, n1 = len(prior), 200
a = np.zeros(n, int)
a[rng.choice(n, n1, replace=False)] = 1
exp = pd.DataFrame({"earnings": np.where(a == 1, y1, y0),
                    "course": a, "prior": prior})
exp["prior_c"] = exp["prior"] - exp["prior"].mean()

unadjusted = sp.regress("earnings ~ course", exp, robust="hc2")
additive = sp.regress("earnings ~ course + prior", exp, robust="hc2")
interacted = sp.regress("earnings ~ course + prior_c + course:prior_c", exp,
                        robust="hc2")

one_draw = pd.DataFrame(
    {"estimate": [m.params["course"] for m in (unadjusted, additive, interacted)],
     "HC2 se": [m.std_errors["course"] for m in (unadjusted, additive, interacted)]},
    index=["difference in means", "additive adjustment", "interacted (Lin)"])
print(f"true average effect: {np.mean(y1 - y0):.3f}")
one_draw.round(3)

# %%
od_t = exp[exp.course == 1]
od_c = exp[exp.course == 0]
od_diff = od_t["earnings"].mean() - od_c["earnings"].mean()
od_neyman = np.sqrt(od_t["earnings"].var() / len(od_t)
                    + od_c["earnings"].var() / len(od_c))
od_imbalance = od_t["prior"].mean() - od_c["prior"].mean()
od_slope = additive.params["prior"]

print(f"difference in means        {od_diff:.6f}   "
      f"regression on course {unadjusted.params['course']:.6f}")
print(f"Neyman standard error      {od_neyman:.6f}   "
      f"HC2                  {unadjusted.std_errors['course']:.6f}")
print(f"imbalance in prior earnings {od_imbalance:.3f}, "
      f"common slope {od_slope:.3f}")
print(f"difference - slope x imbalance = {od_diff - od_slope * od_imbalance:.6f}   "
      f"additive coefficient {additive.params['course']:.6f}")

# %% [markdown]
# ### What HC2 measures

# %% [markdown]
# ### A line for each arm

# %%
fit1 = np.polyfit(exp.loc[exp.course == 1, "prior"],
                  exp.loc[exp.course == 1, "earnings"], 1)
fit0 = np.polyfit(exp.loc[exp.course == 0, "prior"],
                  exp.loc[exp.course == 0, "earnings"], 1)
imputed = np.polyval(fit1, exp["prior"]) - np.polyval(fit0, exp["prior"])
print(f"average of predicted differences: {imputed.mean():.6f}")
print(f"coefficient on course, interacted: {interacted.params['course']:.6f}")

# %%
# Figure: One experiment on the varying-effect population.
fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
grid = np.linspace(exp["prior"].min(), exp["prior"].max(), 50)
b = additive.params

for ax, title in zip(axes, ["Additive: parallel lines",
                            "Interacted: a line for each arm"]):
    ax.scatter(exp.loc[exp.course == 0, "prior"],
               exp.loc[exp.course == 0, "earnings"], s=6, color=BLUE, alpha=0.25)
    ax.scatter(exp.loc[exp.course == 1, "prior"],
               exp.loc[exp.course == 1, "earnings"], s=6, color=ORANGE, alpha=0.45)
    ax.set_title(title, loc="left", color=INK, fontsize=10)
    ax.set_xlabel("prior earnings, $000")

axes[0].plot(grid, b["Intercept"] + b["prior"] * grid, color=BLUE, lw=2)
axes[0].plot(grid, b["Intercept"] + b["course"] + b["prior"] * grid,
             color=ORANGE, lw=2)
axes[1].plot(grid, np.polyval(fit0, grid), color=BLUE, lw=2)
axes[1].plot(grid, np.polyval(fit1, grid), color=ORANGE, lw=2)
axes[1].text(grid[-1], np.polyval(fit0, grid[-1]) + 1.5, "no course",
             color=BLUE, ha="right", fontsize=9)
axes[1].text(grid[-1], np.polyval(fit1, grid[-1]) + 2.5, "course",
             color=ORANGE, ha="right", fontsize=9)
axes[0].set_ylabel("earnings after, $000")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Why the covariate is centred

# %%
# Figure: The two fitted lines of Figure, extended to zero.
cen_grid = np.linspace(0, exp["prior"].max(), 50)
cen_mean = exp["prior"].mean()


def cen_gap(x):
    return np.polyval(fit1, x) - np.polyval(fit0, x)


fig, ax = plt.subplots(figsize=(7, 3.6))
ax.plot(cen_grid, np.polyval(fit0, cen_grid), color=BLUE, lw=2)
ax.plot(cen_grid, np.polyval(fit1, cen_grid), color=ORANGE, lw=2)
ax.plot(exp["prior"], np.full(len(exp), 1.0), "|", color=MUTED, ms=5, alpha=0.3)
for x, label, dx, ha in ((0.0, "gap at prior = 0", 0.7, "left"),
                         (cen_mean, "gap at the mean", 0.7, "left")):
    ax.plot([x, x], [np.polyval(fit0, x), np.polyval(fit1, x)], color=INK, lw=1.6,
            marker="_", ms=8)
    ax.text(x + dx, 18.5 if x == 0 else 28.5,
            f"{label}\n{cen_gap(x):.2f}", color=INK, fontsize=9, ha=ha, va="center")
ax.text(cen_grid[-1], np.polyval(fit0, cen_grid[-1]) + 1.5, "no course",
        color=BLUE, ha="right", fontsize=9)
ax.text(cen_grid[-1], np.polyval(fit1, cen_grid[-1]) + 2.5, "course",
        color=ORANGE, ha="right", fontsize=9)
ax.set_xlim(-1.5, cen_grid[-1] + 1)
ax.set_ylim(0, None)
ax.set_xlabel("prior earnings, $000")
ax.set_ylabel("earnings after, $000")
fig.tight_layout()
plt.show()

uncentred = sp.regress("earnings ~ course + prior + course:prior", exp,
                       robust="hc2")
print(f"coefficient on course, prior not centred: {uncentred.params['course']:.3f}"
      f"   gap at prior = 0: {cen_gap(0.0):.3f}")
print(f"coefficient on course, prior centred    : {interacted.params['course']:.3f}"
      f"   gap at the mean : {cen_gap(cen_mean):.3f}")
print(f"average of the 1,000 gaps               : {cen_gap(exp['prior']).mean():.3f}")


# %% [markdown]
# ### Many draws

# %%
def ols(X, y):
    """Coefficients, HC2 and classical standard errors."""
    XtX_inv = np.linalg.inv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    resid = y - X @ beta
    leverage = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    hc2 = XtX_inv @ (X.T * (resid**2 / (1 - leverage))) @ X @ XtX_inv
    classical = resid @ resid / (len(y) - X.shape[1]) * XtX_inv
    return beta, np.sqrt(np.diag(hc2)), np.sqrt(np.diag(classical))


def repeat(population, n1, reps=3000):
    prior, y0, y1 = population
    n, truth = len(prior), np.mean(y1 - y0)
    xc, one = prior - prior.mean(), np.ones(len(prior))
    est, se, se_classical = np.empty((reps, 3)), np.empty((reps, 3)), np.empty(reps)
    for r in range(reps):
        a = np.zeros(n)
        a[rng.choice(n, n1, replace=False)] = 1
        y = np.where(a == 1, y1, y0)
        designs = [np.column_stack([one, a]),
                   np.column_stack([one, a, xc]),
                   np.column_stack([one, a, xc, a * xc])]
        for j, X in enumerate(designs):
            beta, hc2, classical = ols(X, y)
            est[r, j], se[r, j] = beta[1], hc2[1]
            if j == 1:
                se_classical[r] = classical[1]
    out = pd.DataFrame(
        {"bias": est.mean(0) - truth,
         "true SE": est.std(0),
         "HC2 SE, average": se.mean(0),
         "coverage, HC2": (np.abs(est - truth) <= 1.96 * se).mean(0)},
        index=["difference in means", "additive", "interacted (Lin)"])
    cover_classical = np.mean(np.abs(est[:, 1] - truth) <= 1.96 * se_classical)
    return out, se_classical.mean(), cover_classical


results = {}
for pop_name, population in {"constant": constant, "varying": varying}.items():
    for n1 in (500, 200):
        results[(pop_name, n1)] = repeat(population, n1)

# %%
# Table: Constant effect, 500 of 1,000 treated: 3,000 repetitions.
results[("constant", 500)][0].round(3)

# %%
r2_y0 = np.corrcoef(constant[0], constant[1])[0, 1] ** 2
r2_y1 = np.corrcoef(constant[0], constant[2])[0, 1] ** 2
tab = results[("constant", 500)][0]
ratio = tab.loc["interacted (Lin)", "true SE"] / tab.loc["difference in means", "true SE"]
print(f"R-squared of prior earnings: {r2_y0:.3f} without the course, "
      f"{r2_y1:.3f} with it")
print(f"predicted ratio of standard errors, sqrt(1 - R2): "
      f"{np.sqrt(1 - (r2_y0 + r2_y1) / 2):.3f}")
print(f"ratio in the simulation: {ratio:.3f}")

# %%
rng_imb = np.random.default_rng(62)
ib_x = constant[0] - constant[0].mean()
ib_truth = np.mean(constant[2] - constant[1])
ib = {"imb": [], "raw": [], "adj": []}
for _ in range(300):
    ib_a = np.zeros(len(ib_x))
    ib_a[rng_imb.choice(len(ib_x), 500, replace=False)] = 1
    ib_y = np.where(ib_a == 1, constant[2], constant[1])
    ib_coef = np.linalg.lstsq(np.column_stack([np.ones(len(ib_x)), ib_a, ib_x]),
                              ib_y, rcond=None)[0]
    ib["imb"].append(ib_x[ib_a == 1].mean() - ib_x[ib_a == 0].mean())
    ib["raw"].append(ib_y[ib_a == 1].mean() - ib_y[ib_a == 0].mean() - ib_truth)
    ib["adj"].append(ib_coef[1] - ib_truth)
ib = {k: np.round(v, 3).tolist() for k, v in ib.items()}

print(f"correlation of the imbalance with the error of the difference in means: "
      f"{np.corrcoef(ib['imb'], ib['raw'])[0, 1]:.2f}")
print(f"correlation of the imbalance with the error of the adjusted estimate : "
      f"{np.corrcoef(ib['imb'], ib['adj'])[0, 1]:.2f}")
print(f"standard deviation of the errors: {np.std(ib['raw']):.3f} and "
      f"{np.std(ib['adj']):.3f}")

# %%
# Table: Varying effect, 200 of 1,000 treated: 3,000 repetitions.
out, classical_se, classical_cover = results[("varying", 200)]
print(f"additive adjustment, classical SE: average {classical_se:.3f}, "
      f"coverage {classical_cover:.3f}")
out.round(3)


# %%
def slope_draws(population, n_treated, reps, seed):
    """Per draw: difference in means, imbalance, the pooled slope, Lin's estimate."""
    gen = np.random.default_rng(seed)
    x_all, y0_all, y1_all = population
    xc_all = x_all - x_all.mean()
    rows = np.empty((reps, 4))
    for r in range(reps):
        t = np.zeros(len(xc_all), bool)
        t[gen.choice(len(xc_all), n_treated, replace=False)] = True
        x1, x0, ya, yb = xc_all[t], xc_all[~t], y1_all[t], y0_all[~t]
        s1xy = ((x1 - x1.mean()) * (ya - ya.mean())).sum()
        s0xy = ((x0 - x0.mean()) * (yb - yb.mean())).sum()
        s1xx, s0xx = ((x1 - x1.mean())**2).sum(), ((x0 - x0.mean())**2).sum()
        diff = ya.mean() - yb.mean()
        lin_est = diff - s1xy / s1xx * x1.mean() + s0xy / s0xx * x0.mean()
        rows[r] = diff, x1.mean() - x0.mean(), (s1xy + s0xy) / (s1xx + s0xx), lin_est
    out = pd.DataFrame(rows, columns=["diff", "imbalance", "pooled slope", "lin"])
    out["additive"] = out["diff"] - out["pooled slope"] * out["imbalance"]
    return out


sd200 = slope_draws(varying, 200, 3000, seed=63)
sd500 = slope_draws(varying, 500, 3000, seed=64)
vary_truth = np.mean(varying[2] - varying[1])

# %%
# Figure: Varying effect, 200 of 1,000 treated: the three estimates over 3,000 randomizations.
fig, axes = plt.subplots(3, 1, figsize=(7, 4.4), sharex=True, sharey=True)
bins = np.linspace(0, 3.6, 73)
for ax, column, label, colour in zip(
        axes, ["diff", "additive", "lin"],
        ["difference in means", "additive adjustment", "interacted (Lin)"],
        [MUTED, ORANGE, BLUE]):
    ax.hist(sd200[column], bins=bins, color=colour, alpha=0.85)
    ax.axvline(vary_truth, color=INK, lw=0.9, ls="--")
    ax.text(0.01, 0.78, f"{label}\nSD {sd200[column].std():.2f}",
            transform=ax.transAxes, color=colour, fontsize=9, va="center")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
axes[0].text(vary_truth + 0.04, axes[0].get_ylim()[1] * 0.9, "true effect",
             color=INK, fontsize=9)
axes[2].set_xlabel("estimate, $000")
fig.tight_layout()
plt.show()

# %%
# Figure: Standard error of the estimate 'difference in means minus b times the imbalance', as a function of the common slope b.
slopes = np.linspace(-1.2, 1.2, 121)
beta1 = np.polyfit(varying[0], varying[2], 1)[0]
beta0 = np.polyfit(varying[0], varying[1], 1)[0]

fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.6), sharey=True)
slope_rows = {}
for ax, draws, n_treated in zip(axes, [sd200, sd500], [200, 500]):
    curve = [np.std(draws["diff"] - b_ * draws["imbalance"]) for b_ in slopes]
    pooled = draws["pooled slope"].mean()
    best = (1 - n_treated / 1000) * beta1 + n_treated / 1000 * beta0
    ax.plot(slopes, curve, color=INK, lw=1.5)
    ax.axhline(draws["lin"].std(), color=BLUE, lw=1, ls="--")
    ax.scatter([0], [draws["diff"].std()], color=MUTED, s=45, zorder=3)
    ax.scatter([pooled], [draws["additive"].std()], color=ORANGE, s=45, zorder=3)
    ax.annotate("difference\nin means", (0, draws["diff"].std()), (0.0, 0.62),
                color=MUTED, fontsize=9, ha="center",
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7))
    ax.annotate("additive", (pooled, draws["additive"].std()), (pooled, 0.9),
                color=ORANGE, fontsize=9, ha="center",
                arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.7))
    ax.text(-1.15, draws["lin"].std() - 0.045, "interacted (Lin)", color=BLUE,
            fontsize=9)
    ax.set_title(f"{n_treated} of 1,000 treated", loc="left", color=INK, fontsize=10)
    ax.set_xlabel("common slope $b$")
    ax.set_ylim(0, 1.0)
    slope_rows[f"{n_treated} treated"] = [pooled, best,
                                         slopes[int(np.argmin(curve))]]
axes[0].set_ylabel("standard error, $000")
fig.tight_layout()
plt.show()

print(f"slope of earnings on prior earnings: {beta1:.2f} with the course, "
      f"{beta0:.2f} without")
pd.DataFrame(slope_rows, index=["slope the additive regression uses",
                                "best common slope, formula",
                                "best common slope, simulation"]).round(2)

# %%
# Figure: True standard error of three estimators over 3,000 repetitions of each experiment.
settings = [("constant", 500), ("constant", 200), ("varying", 500), ("varying", 200)]
names = ["constant effect\n500 treated", "constant effect\n200 treated",
         "varying effect\n500 treated", "varying effect\n200 treated"]
series = ["difference in means", "additive", "interacted (Lin)"]
colours = [MUTED, ORANGE, BLUE]

fig, ax = plt.subplots(figsize=(8.5, 3.4))
width = 0.25
for j, (label, colour) in enumerate(zip(series, colours)):
    heights = [results[s][0].loc[label, "true SE"] for s in settings]
    bars = ax.bar(np.arange(4) + (j - 1) * width, heights, width - 0.03,
                  color=colour, label=label)
    for rect, h in zip(bars, heights):
        ax.text(rect.get_x() + rect.get_width() / 2, h + 0.01, f"{h:.2f}",
                ha="center", fontsize=8, color=INK)
ax.set_xticks(np.arange(4))
ax.set_xticklabels(names)
ax.set_ylabel("true standard error, $000")
ax.legend(frameon=False, ncol=3, loc="upper left", fontsize=9)
ax.set_ylim(0, ax.get_ylim()[1] * 1.15)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.regress and sp.ancova; regress with vce(robust); feols and lm_lin

# %%
df = sp.datasets.thornton_hiv(complete_case=True)
df["district"] = np.where(df["rumphi"] == 1, "Rumphi",
                          np.where(df["balaka"] == 1, "Balaka", "Mchinji"))
ru = df[df["district"] == "Rumphi"].copy()
covs = ["age", "male", "distvct", "hiv2004"]

m1 = sp.regress("got ~ any", ru, robust="hc2")
m2 = sp.regress("got ~ any + age + male + distvct + hiv2004", ru, robust="hc2")
print(sp.regtable(m1, m2, stats=["N", "R2"]))

# %%
lin = sp.lm_lin(ru, "got", "any", covs)
print(f"interacted (Lin): {lin.estimate:.7f}   se {lin.se:.7f}   "
      f"95% CI {lin.ci[0]:.4f} to {lin.ci[1]:.4f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use thornton, clear
# keep if district == "Rumphi"
#
# * additive
# regress got any age male distvct hiv2004, vce(hc2)
#
# * interacted (Lin): centre the covariates on the estimation sample, then interact
# foreach v in age male distvct hiv2004 {
#     summarize `v' if e(sample), meanonly
#     generate `v'_c = `v' - r(mean)
# }
# regress got i.any##c.(age_c male_c distvct_c hiv2004_c), vce(hc2)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(estimatr)
# library(fixest)
#
# df <- read_dta("thornton.dta")
# ru <- subset(df, district == "Rumphi")
#
# # additive
# feols(got ~ any + age + male + distvct + hiv2004, data = ru, vcov = "HC2")
#
# # interacted (Lin): lm_lin centres the covariates and interacts them
# lin <- lm_lin(got ~ any, covariates = ~ age + male + distvct + hiv2004,
#               data = ru, se_type = "HC2")
# unlist(tidy(lin)[2, c("estimate", "std.error", "conf.low", "conf.high")])
# ```

# %%
th_imbalance = ru.loc[ru["any"] == 1, covs].mean() - ru.loc[ru["any"] == 0, covs].mean()
th = pd.DataFrame({"imbalance": th_imbalance,
                   "slope": [m2.params[c] for c in covs]})
th["slope x imbalance"] = th["slope"] * th["imbalance"]
print(th.round(4))
print(f"\nsum of the corrections        : {th['slope x imbalance'].sum():.4f}")
print(f"unadjusted minus adjusted     : {m1.params['any'] - m2.params['any']:.4f}")

th_X1 = np.column_stack([np.ones(len(ru)), ru["any"]])
th_X2 = np.column_stack([th_X1, ru[covs]])
th_y = ru["got"].to_numpy(float)
th_rss = [np.sum((th_y - X @ np.linalg.lstsq(X, th_y, rcond=None)[0])**2)
          for X in (th_X1, th_X2)]
th_partial = 1 - th_rss[1] / th_rss[0]
print(f"share of the within-arm variance the covariates explain: {th_partial:.3f}")
print(f"predicted ratio of standard errors, sqrt(1 - share)    : "
      f"{np.sqrt(1 - th_partial):.3f}")

# %%
anc = sp.ancova(ru, "got", "any", covs, robust="hc2")
anc_default = sp.ancova(ru, "got", "any", covs)
print(f"sp.ancova, robust='hc2': {anc.estimate:.7f}   se {anc.se:.7f}")
print(f"sp.ancova, default     : {anc_default.estimate:.7f}   se {anc_default.se:.7f}")

# %%
all_lin = sp.lm_lin(df.dropna(subset=covs), "got", "any", covs, blocks="district")
print(f"three districts, interacted within district: {all_lin.estimate:.4f}   "
      f"se {all_lin.se:.4f}")

# %% [markdown]
# ## Asking the agent, and where agents go wrong: controlling for post-treatment variables

# %%
# Figure: The simulated experiment.
fig, ax = plt.subplots(figsize=(7, 2.6))
nodes = {"course": (0.0, 0.0), "employed\nat 6 months": (1.5, 0.0),
         "earnings\nat 12 months": (3.0, 0.0), "drive\n(unobserved)": (2.25, 1.0)}
for name, (x, y) in nodes.items():
    hidden = name.startswith("drive")
    ax.text(x, y, name, ha="center", va="center", fontsize=9.5,
            color=MUTED if hidden else INK,
            bbox=dict(boxstyle="round,pad=0.45", facecolor="white",
                      edgecolor=MUTED if hidden else INK,
                      linestyle="--" if hidden else "-", linewidth=1))
arrow = dict(arrowstyle="-|>", color=INK, lw=1.1, mutation_scale=12)
for start, end, style in (((0.25, 0.0), (1.08, 0.0), "arc3"),
                          ((1.92, 0.0), (2.56, 0.0), "arc3"),
                          ((0.1, -0.2), (2.9, -0.27), "arc3,rad=0.28"),
                          ((2.08, 0.76), (1.65, 0.27), "arc3"),
                          ((2.42, 0.76), (2.85, 0.27), "arc3")):
    ax.annotate("", xy=end, xytext=start,
                arrowprops=dict(arrow, connectionstyle=style))
ax.set_xlim(-0.4, 3.5)
ax.set_ylim(-0.85, 1.3)
ax.axis("off")
plt.show()

# %%
n = 200_000
drive = rng.normal(0, 1, n)
course = rng.binomial(1, 0.5, n)


def employed_at_6(course):
    return (0.2 + 1.0 * course + drive + noise_m > 0).astype(int)


def earnings_at_12(course, employed):
    return 10 + 1.0 * course + 3.0 * employed + 2.0 * drive + noise_y


noise_m, noise_y = rng.normal(0, 1, n), rng.normal(0, 2, n)
m1_, m0_ = employed_at_6(1), employed_at_6(0)
truth = np.mean(earnings_at_12(1, m1_) - earnings_at_12(0, m0_))

employed = np.where(course == 1, m1_, m0_)
post = pd.DataFrame({"earnings": earnings_at_12(course, employed),
                     "course": course, "employed": employed})

right = sp.regress("earnings ~ course", post, robust="hc2")
control = sp.regress("earnings ~ course + employed", post, robust="hc2")
subset = sp.regress("earnings ~ course", post[post.employed == 1], robust="hc2")

print(f"true effect of the course on earnings      : {truth:.3f}")
print(f"earnings ~ course                          : {right.params['course']:.3f}")
print(f"earnings ~ course + employed               : {control.params['course']:.3f}")
print(f"earnings ~ course, among the employed only : {subset.params['course']:.3f}")

# %% [markdown]
# ### Who is being compared

# %%
ps = pd.DataFrame({
    "drive": drive, "course": course, "employed": employed,
    "kind": np.select([m0_ == 1, m1_ == 1],
                      ["employed either way", "employed only with the course"],
                      "not employed either way")})
arm_names = {0: "no course", 1: "course"}

kinds = ps.groupby("kind")["drive"].agg(share="size", mean_drive="mean")
kinds["share"] = kinds["share"] / len(ps)
print(kinds.round(3))

emp = ps[ps.employed == 1]
print()
print(pd.crosstab(emp["course"].map(arm_names), emp["kind"], normalize="index")
      .round(3))

drive_all = ps.groupby("course")["drive"].mean()
drive_emp = emp.groupby("course")["drive"].mean()
gap = drive_emp[1] - drive_emp[0]
print(f"\nmean drive, all workers: course {drive_all[1]:.3f}, "
      f"no course {drive_all[0]:.3f}")
print(f"mean drive, employed   : course {drive_emp[1]:.3f}, "
      f"no course {drive_emp[0]:.3f}, gap {gap:.3f}")
print(f"direct effect 1.0 + 2.0 x gap = {1 + 2 * gap:.3f}")

# %%
# Figure: Drive by arm.
fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.4), sharex=True, sharey=True)
bins = np.linspace(-3.5, 3.5, 57)
for ax, frame, means, title in ((axes[0], ps, drive_all, "All workers"),
                                (axes[1], emp, drive_emp, "Employed at six months")):
    for arm, colour in ((0, BLUE), (1, ORANGE)):
        ax.hist(frame.loc[frame.course == arm, "drive"], bins=bins, density=True,
                histtype="step", color=colour, lw=1.6)
        ax.axvline(means[arm], color=colour, lw=1, ls="--")
    ax.set_title(title, loc="left", color=INK, fontsize=10)
    ax.set_xlabel("drive")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
axes[1].text(1.9, 0.44, "no course", color=BLUE, fontsize=9)
axes[1].text(-3.4, 0.44, "course", color=ORANGE, fontsize=9)
axes[0].text(-3.4, 0.44, "both arms", color=INK, fontsize=9)
axes[0].set_ylim(0, 0.5)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Where this returns in observational data: outcome regression and omitted-variable bias

# %%
prior, y0, y1 = constant
n = len(prior)

assigned = np.zeros(n, int)
assigned[rng.choice(n, 500, replace=False)] = 1
chose = rng.binomial(1, 0.1 + 0.8 / (1 + np.exp((prior - 12) / 3)))

rows = {}
for label, a in {"randomized": assigned, "self-selected": chose}.items():
    d = pd.DataFrame({"y": np.where(a == 1, y1, y0), "a": a, "prior": prior})
    short = sp.regress("y ~ a", d).params["a"]
    long = sp.regress("y ~ a + prior", d)
    delta = sp.regress("prior ~ a", d).params["a"]
    rows[label] = [short, long.params["a"], long.params["prior"], delta,
                   long.params["prior"] * delta]
print(f"true average effect: {np.mean(y1 - y0):.2f}")
pd.DataFrame(rows, index=["short: y on a", "long: y on a, prior",
                          "coefficient on prior", "prior on a",
                          "product"]).round(2)

# %%
# Figure: Prior earnings of the treated and the untreated under the two assignment rules, in the same 1,000 workers.
fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.4), sharex=True, sharey=True)
bins = np.linspace(0, 45, 31)
for ax, (label, arm_of) in zip(axes, {"Randomized": assigned,
                                      "Self-selected": chose}.items()):
    for arm, colour in ((0, BLUE), (1, ORANGE)):
        ax.hist(prior[arm_of == arm], bins=bins, density=True, histtype="step",
                color=colour, lw=1.6)
        ax.axvline(prior[arm_of == arm].mean(), color=colour, lw=1, ls="--")
    gap_x = prior[arm_of == 1].mean() - prior[arm_of == 0].mean()
    ax.set_title(f"{label}: treated minus untreated = {gap_x:.1f}", loc="left",
                 color=INK, fontsize=10)
    ax.set_xlabel("prior earnings, $000")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
axes[1].text(27, 0.05, "no course", color=BLUE, fontsize=9)
axes[1].text(27, 0.06, "course", color=ORANGE, fontsize=9)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: subtract the imbalance
#
# Take the eight workers of this chapter and treat workers 3, 4, 7 and 8.
# (a) Compute the difference in means, the imbalance in prior earnings, and
# the adjusted estimate using a slope of 1. (b) Write the same three numbers
# as the omitted-variable bias formula, short equals long plus a product.
# (c) A colleague says the adjustment only works if the slope is right.
# Suppose we had used a slope of 0.5, or of 2, in every one of the 70 draws.
# Would the adjusted estimate still be unbiased? Would it still be better
# than the difference in means? Reason it out, then check with `w8_all`.

# %%
print(w8_all.loc[["3478"]].round(2))
fixed = pd.DataFrame(
    {f"b = {b_}": (w8_all["difference in means"] - b_ * w8_all["imbalance"])
     .agg(["mean", "std", "min", "max"]) for b_ in (0, 0.5, 1, 2)})
fixed["slope from the regression"] = w8_all["adjusted"].agg(["mean", "std", "min", "max"])
fixed.round(2)

# %% [markdown]
# ### By hand: what a covariate is worth
#
# \(a\) An experiment with a constant effect needs 800 workers to reach the
# standard error its funder wants. A baseline covariate has an $R^2$ of 0.5
# with the outcome. How many workers does the adjusted analysis need? What
# if the covariate is the outcome measured a year earlier, with a correlation
# of 0.6?
#
# \(b\) In the varying-effect population the slope of earnings on prior
# earnings is $-0.61$ with the course and $0.89$ without. Only 100 of the
# 1,000 workers are to be treated. Compute the best common slope and the
# slope the additive regression will use. Which is further from the best
# slope: the additive regression's, or zero? Predict the ranking of the three
# estimators, then check it with `slope_draws`.

# %%
sd100 = slope_draws(varying, 100, 3000, seed=608)
print(f"slope the additive regression uses, average: {sd100['pooled slope'].mean():.2f}")
print(sd100[["diff", "additive", "lin"]].std().round(3).to_string())
print(f"with the fixed slope -0.46: "
      f"{np.std(sd100['diff'] + 0.46 * sd100['imbalance']):.3f}")

# %% [markdown]
# ### May it go in the regression?
#
# A training experiment assigns 500 of 1,000 workers to a course by lot and
# measures earnings twelve months later. For each variable say whether you
# would adjust for it, and why.
#
# (a) Earnings in the year before assignment, from tax records.
#
# (b) The number of course sessions the worker attended.
#
# (c) Region. The lot was drawn separately in each of four regions, with the
# same share treated in each.
#
# (d) Earnings in the year before assignment, as the worker recalled them at
# the twelve-month interview.
#
# (e) Age. It differs between the arms with a p-value of 0.03 and has almost
# no relation to earnings.
#
# (f) An indicator that the worker answered the twelve-month interview, used
# to keep only those who did.

# %% [markdown]
# ### Compute: districts as covariates
#
# [Section](https://brycewang-stanford.github.io/statspai-book/chapters/05-randomized-experiments.html#sec-randomized-experiments) analysed the three districts of Thornton's
# experiment as three experiments and averaged them: 0.441. Ignoring the
# districts gave 0.451. Using the full sample `df`, estimate the effect of
# `any` on `got` by regression in three ways: with no covariates, with the
# district indicators `rumphi` and `balaka` added, and with `sp.lm_lin` using
# the same two indicators. Compare with
# `sp.difference_in_means(..., blocks="district")`. (a) Which regression
# reproduces the blocked estimate? (b) The additive regression gives a third
# number. Which average of the three district effects is it?

# %%
dummies = ["rumphi", "balaka"]
cols = df[["got", "any"] + dummies]
r_none = sp.regress("got ~ any", cols, robust="hc2")
r_add = sp.regress("got ~ any + rumphi + balaka", cols, robust="hc2")
r_lin = sp.lm_lin(df, "got", "any", dummies)
r_blocked = sp.difference_in_means(df, "got", "any", blocks="district")

pd.DataFrame(
    {"estimate": [r_none.params["any"], r_add.params["any"], r_lin.estimate,
                  r_blocked.estimate],
     "standard error": [r_none.std_errors["any"], r_add.std_errors["any"],
                        r_lin.se, r_blocked.se]},
    index=["no covariates", "district indicators, additive",
           "district indicators, interacted (Lin)", "blocked difference in means"]
).round(4)

# %%
by_d = r_blocked.detail.set_index("block")
share = df.groupby("district")["any"].mean()
w_ols = by_d["n"] * share * (1 - share)
w_ols = w_ols / w_ols.sum()
print(pd.DataFrame({"effect": by_d["estimate"], "share treated": share,
                    "weight, blocked": by_d["weight"], "weight, additive": w_ols}).round(3))
print(f"\neffects averaged with the additive weights: "
      f"{(w_ols * by_d['estimate']).sum():.4f}")

# %% [markdown]
# ### Compute: one bad control, two problems
#
# The chapter said that controlling for employment at six months does two
# things: it removes the part of the effect that runs through employment,
# and it unbalances drive. Separate them. Drive is unobserved in a real
# study, but the simulation has it, in the array `drive`. Add it to `post`
# and fit four regressions of earnings: on the course; on the course and
# drive; on the course and employment; and on the course, employment and
# drive. (a) What does drive do in the second regression? (b) What does the
# fourth regression estimate, and is it the effect of the course?

# %%
post_d = post.assign(drive=drive)
formulas = ["earnings ~ course", "earnings ~ course + drive",
            "earnings ~ course + employed", "earnings ~ course + employed + drive"]
fits = [sp.regress(f, post_d, robust="hc2") for f in formulas]
print(f"true effect of the course: {truth:.3f}")
pd.DataFrame({"coefficient on course": [m.params["course"] for m in fits],
              "standard error": [m.std_errors["course"] for m in fits]},
             index=formulas).round(3)

# %% [markdown]
# ### Simulation: choosing the covariates afterwards
#
# An experiment has 100 workers, 50 of them treated, and six baseline
# covariates, each of which predicts the outcome a little. The treatment
# does nothing. An analyst fits the regression of the outcome on the
# treatment with every subset of the six covariates, 64 regressions in all,
# each with centred covariates and HC2 standard errors, and reports the one
# with the smallest p-value. A second analyst decided in advance to adjust
# for all six. Simulate 1,000 such experiments with the chapter's `ols`
# function. (a) How often does each analyst report $p < 0.05$? (b) Every one
# of the 64 regressions is a valid analysis of a randomized experiment. What
# went wrong?

# %%
# Figure: The p-value reported in 1,000 experiments in which the treatment does nothing.
from scipy import stats

rng_search = np.random.default_rng(607)
s_n, s_k = 100, 6
subsets = [c for size in range(s_k + 1) for c in combinations(range(s_k), size)]

p_fixed, p_best = np.empty(1000), np.empty(1000)
for r in range(len(p_fixed)):
    Xs = rng_search.normal(size=(s_n, s_k))
    ys = Xs @ np.full(s_k, 0.4) + rng_search.normal(size=s_n)   # no treatment in here
    arm = np.zeros(s_n)
    arm[rng_search.choice(s_n, s_n // 2, replace=False)] = 1
    Xc = Xs - Xs.mean(0)
    p_all = []
    for sub in subsets:
        beta, hc2, _ = ols(np.column_stack([np.ones(s_n), arm, Xc[:, sub]]), ys)
        p_all.append(2 * stats.norm.sf(abs(beta[1] / hc2[1])))
    p_fixed[r], p_best[r] = p_all[-1], min(p_all)

fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.0), sharey=True)
for ax, values, title in zip(axes, [p_fixed, p_best],
                             ["All six covariates, chosen in advance",
                              "Smallest of 64 p-values"]):
    _, _, patches = ax.hist(values, bins=np.linspace(0, 1, 21), color=BLUE)
    patches[0].set_facecolor(ORANGE)
    ax.set_title(title, loc="left", color=INK, fontsize=10)
    ax.set_xlabel("reported p-value")
axes[0].set_ylabel("experiments")
fig.tight_layout()
plt.show()

print(f"regressions tried per experiment: {len(subsets)}")
print(f"p < 0.05, covariates chosen in advance: {(p_fixed < 0.05).mean():.3f}")
print(f"p < 0.05, smallest of the 64          : {(p_best < 0.05).mean():.3f}")

# %% [markdown]
# ### Agent: review a report
#
# A training experiment assigned 300 of 1,500 workers to a course by lot. You
# ask a coding agent to "estimate the effect of the course on earnings at
# twelve months, controlling for relevant variables". It returns this.
#
# > I regressed earnings at 12 months on the course and the available
# > covariates: prior earnings, age, sex, hours worked at 6 months and
# > employment at 6 months, after dropping 212 workers with missing hours.
# > The effect of the course is 0.52 (SE 0.21, p = 0.013). Without controls
# > the estimate was 1.90 (SE 0.60), so the controls removed substantial
# > confounding and made the estimate more precise. Allowing the effect to
# > vary with prior earnings, the coefficient on the course rises to 21.4, so
# > the effect is very large once heterogeneity is modelled. Each year of age
# > lowers earnings by 0.08, so the programme should target younger workers.
#
# Find six problems. Then write the instruction you would have given at the
# start to prevent them.
