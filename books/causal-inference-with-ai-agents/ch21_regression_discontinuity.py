# %% [markdown]
# # Chapter 21. Regression Discontinuity
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Regression Discontinuity](https://brycewang-stanford.github.io/statspai-book/chapters/21-regression-discontinuity.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/21-regression-discontinuity.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# senate = sp.load_dataset("lee_2008_senate").dropna()
# won = senate.x >= 0      # x: Democratic margin now, y: vote share next time
# raw = senate.y[won].mean() - senate.y[~won].mean()
# rd = sp.rdrobust(senate, y="y", x="x", c=0)
# info = rd.model_info
# print(f"all winners minus all losers  {raw:.1f}")
# print(f"gap at the cutoff             {info['conventional']['estimate']:.1f}")
# print(f"robust 95% interval           {rd.ci[0]:.1f} to {rd.ci[1]:.1f}")
# print(f"bandwidth chosen              {info['bandwidth_h']:.1f}")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp
from scipy import stats

BLUE, ORANGE, INK, MUTED, GREEN = "#257de0", "#f47230", "#1c2333", "#666666", "#2a9d6f"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## The question: does incumbency help win the next election?

# %%
senate = sp.load_dataset("lee_2008_senate")
print("simulated:", senate.attrs["simulated"])
print(senate.attrs["source_origin"])
print(f"{len(senate):,} elections, {int(senate.y.isna().sum())} with no outcome")

sen = senate.dropna().reset_index(drop=True)
sen["won"] = (sen.x >= 0).astype(int)
sen.groupby("won").agg(elections=("y", "size"), mean_margin=("x", "mean"),
                       mean_vote_next=("y", "mean")).round(2)

# %%
# Figure: Senate elections: the Democratic margin of victory, and the Democratic vote share in the next election for the same seat.
fig, ax = plt.subplots(figsize=(7, 3.4))
for won, colour in [(0, ORANGE), (1, BLUE)]:
    g = sen[sen.won == won]
    ax.scatter(g.x, g.y, s=7, color=colour, alpha=0.35, linewidths=0)
    ax.hlines(g.y.mean(), g.x.min(), g.x.max(), color=colour, lw=1.6)
ax.axvline(0, color=INK, lw=0.9)
ax.text(-98, 97, "Democrat lost", color=ORANGE, fontsize=9, va="top")
ax.text(98, 4, "Democrat won", color=BLUE, fontsize=9, ha="right")
ax.set_xlabel("Democratic margin of victory, percentage points")
ax.set_ylabel("Democratic vote share\nat the next election")
ax.set_ylim(0, 100)
fig.tight_layout()
plt.show()


# %% [markdown]
# ## The target trial: randomize treatment among units at the cutoff

# %% [markdown]
# ### A world where both curves are known

# %%
def world(n, seed, share=0.0, reach=4.0):
    """Students, an exam with a pass mark at 0, and a scholarship for those who pass."""
    r = np.random.default_rng(seed)
    score = np.clip(r.normal(0, 20, n), -50, 50)          # exam score, points from the pass mark
    u = r.normal(0, 1, n)                                 # persistence: unmeasured
    grit = u + r.normal(0, 1, n)                          # a questionnaire taken before the exam
    y0 = 50 + 12 * np.tanh(score / 8) + 5 * u + r.normal(0, 6, n)   # mark without the scholarship
    y1 = y0 + 5 - 0.1 * score                                       # mark with it
    # used later: the most persistent of those who just failed get their score moved up
    keen = pd.Series(u + r.normal(0, 0.5, n)).rank(pct=True).to_numpy()
    bump = r.uniform(0, reach, n)
    moved = (score < 0) & (score >= -reach) & (keen > 1 - share)
    x = np.where(moved, bump, score)                      # the score on record
    d = (x >= 0).astype(int)
    return pd.DataFrame({"x": x, "d": d, "y": np.where(d == 1, y1, y0), "y0": y0, "y1": y1,
                         "grit": grit, "moved": moved.astype(int), "score": score, "keen": keen, "bump": bump})

sch = world(4000, seed=2021)
effect = sch.y1 - sch.y0
pd.Series({
    "difference in means, holders minus the rest": sch.y[sch.d == 1].mean() - sch.y[sch.d == 0].mean(),
    "true effect at the pass mark": 5.0,
    "true average effect among holders": effect[sch.d == 1].mean(),
    "true average effect among the rest": effect[sch.d == 0].mean(),
}).round(2).to_frame("points")

# %%
# Figure: The two potential-outcome curves in the simulated scholarship.
grid = np.linspace(-50, 50, 401)
m0 = 50 + 12 * np.tanh(grid / 8)
m1 = m0 + 5 - 0.1 * grid
some = sch.sample(500, random_state=1)

fig, ax = plt.subplots(figsize=(7, 3.6))
ax.scatter(some.x, some.y, s=6, color=np.where(some.d == 1, BLUE, ORANGE), alpha=0.25, linewidths=0)
ax.plot(grid[grid < 0], m0[grid < 0], color=ORANGE, lw=2.4)
ax.plot(grid[grid >= 0], m0[grid >= 0], color=ORANGE, lw=1.6, ls="--")
ax.plot(grid[grid >= 0], m1[grid >= 0], color=BLUE, lw=2.4)
ax.plot(grid[grid < 0], m1[grid < 0], color=BLUE, lw=1.6, ls="--")
ax.axvline(0, color=INK, lw=0.8)
ax.annotate("", xy=(0, 55), xytext=(0, 50), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.2))
ax.annotate("effect at the\npass mark, 5", xy=(0.3, 52.5), xytext=(6, 43.5), fontsize=8.5, color=INK,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7))
ax.text(-49, 50, "with the scholarship,\nnot observed", color=BLUE, fontsize=8.5)
ax.text(-49, 32.5, "without, observed", color=ORANGE, fontsize=8.5)
ax.text(49, 68.5, "with, observed", color=BLUE, fontsize=8.5, ha="right")
ax.text(49, 55.5, "without, not observed", color=ORANGE, fontsize=8.5, ha="right")
ax.set_xlabel("exam score, points from the pass mark")
ax.set_ylabel("first-year mark")
ax.set_ylim(25, 75)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What the estimate is local to

# %% [markdown]
# ## What replaces randomization: continuity at the cutoff, or local randomization near it

# %% [markdown]
# ### Narrow windows by hand

# %%
rows = []
for w in [50, 20, 10, 5, 2, 1]:
    g = sch[sch.x.abs() < w]
    a, b = g[g.d == 1], g[g.d == 0]
    rows.append({"window": f"within {w} point{'s' * (w > 1)}", "students": len(g),
                 "difference in means": a.y.mean() - b.y.mean(),
                 "gap in Y(0)": a.y0.mean() - b.y0.mean(),
                 "gap in grit": a.grit.mean() - b.grit.mean(),
                 "standard error": np.sqrt(a.y.var() / len(a) + b.y.var() / len(b))})
pd.DataFrame(rows).set_index("window").round(2)

# %% [markdown]
# ### Continuity

# %% [markdown]
# ### What breaks it: sorting across the cutoff

# %%
sorted_world = world(4000, seed=2021, share=0.3)
print(f"students whose recorded score was moved: {sorted_world.moved.sum()} of {len(sorted_world):,}")

def just(g, lo, hi):
    return g[(g.x >= lo) & (g.x < hi)]

pd.DataFrame({
    name: {"students, 2 points below": len(just(g, -2, 0)), "students, 2 points above": len(just(g, 0, 2)),
           "mean Y(0), 2 points below": just(g, -2, 0).y0.mean(), "mean Y(0), 2 points above": just(g, 0, 2).y0.mean(),
           "mean grit, 2 points below": just(g, -2, 0).grit.mean(), "mean grit, 2 points above": just(g, 0, 2).grit.mean()}
    for name, g in [("no sorting", sch), ("30 per cent sort", sorted_world)]}).round(2)

# %%
# Figure: What sorting does.
edges = np.arange(-12, 13, 1)
mids = edges[:-1] + 0.5
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))

ax = axes[0]
base, _ = np.histogram(sch.x, bins=edges)
now, _ = np.histogram(sorted_world.x, bins=edges)
ax.bar(mids, now, width=0.92, color=np.where(mids > 0, BLUE, ORANGE), alpha=0.75)
ax.step(edges, np.r_[base, base[-1]], where="post", color=INK, lw=0.9)
ax.axvline(0, color=INK, lw=0.8)
ax.text(-11.8, 118, "failed", color=ORANGE, fontsize=9)
ax.text(11.8, 118, "passed", color=BLUE, fontsize=9, ha="right")
ax.set_ylim(0, 128)
ax.set_xlabel("recorded score")
ax.set_ylabel("students per point")

ax = axes[1]
for g, filled in [(sch, False), (sorted_world, True)]:
    means = g.groupby(pd.cut(g.x, edges, right=False), observed=True).y0.mean().to_numpy()
    ax.scatter(mids, means, s=26, zorder=3 if filled else 2,
               facecolors=np.where(mids > 0, BLUE, ORANGE) if filled else "none",
               edgecolors=np.where(mids > 0, BLUE, ORANGE) if filled else MUTED, linewidths=0.9)
ax.axvline(0, color=INK, lw=0.8)
ax.text(-11.8, 63, "hollow: no sorting\nfilled: with sorting", fontsize=8.5, color=INK, va="top")
ax.set_ylim(37, 63.5)
ax.set_xlabel("recorded score")
ax.set_ylabel("mean mark without the scholarship")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### Local randomization

# %% [markdown]
# ## Doing it by hand: local linear regression at the cutoff

# %% [markdown]
# ### Six students

# %% [markdown]
# ### The formula

# %% [markdown]
# ### The Senate, in NumPy

# %%
def side_fit(x, y, h, p=1, kernel="triangular"):
    """Weighted polynomial of order p on one side: coefficients and the variance of the intercept."""
    w = 1 - np.abs(x) / h if kernel == "triangular" else np.ones(len(x))
    scale = np.abs(x).max()                        # rescaling x leaves the intercept unchanged
    X = np.vander(x / scale, p + 1, increasing=True)
    A = X.T @ (w[:, None] * X)
    beta = np.linalg.solve(A, X.T @ (w * y))
    resid = y - X @ beta
    meat = X.T @ ((w * resid)[:, None] ** 2 * X) * len(y) / (len(y) - p - 1)      # HC1
    V = np.linalg.solve(A, np.linalg.solve(A, meat).T)
    return beta / scale ** np.arange(p + 1), V[0, 0]

def rd_by_hand(x, y, h=np.inf, p=1, kernel="triangular"):
    """Gap at zero between two polynomial fits, and its standard error."""
    below, above = (x < 0) & (x > -h), (x >= 0) & (x < h)
    (b0, v0), (b1, v1) = side_fit(x[below], y[below], h, p, kernel), side_fit(x[above], y[above], h, p, kernel)
    return b1[0] - b0[0], np.sqrt(v0 + v1)

xs, ys = sen.x.to_numpy(), sen.y.to_numpy()
h_mse = float(sp.rdbwselect(sen, y="y", x="x")["h_left"].iloc[0])

left, _ = side_fit(xs[(xs < 0) & (xs > -h_mse)], ys[(xs < 0) & (xs > -h_mse)], h_mse)
right, _ = side_fit(xs[(xs >= 0) & (xs < h_mse)], ys[(xs >= 0) & (xs < h_mse)], h_mse)
tau_hand, se_hand = rd_by_hand(xs, ys, h_mse)
print(f"bandwidth {h_mse:.3f}: {((xs < 0) & (xs > -h_mse)).sum()} elections below, "
      f"{((xs >= 0) & (xs < h_mse)).sum()} above")
print(f"line below: {left[0]:.3f} + {left[1]:.3f} x      line above: {right[0]:.3f} + {right[1]:.3f} x")
print(f"gap at zero: {tau_hand:.4f}   standard error: {se_hand:.4f}")

fit = sp.rdrobust(sen, y="y", x="x", h=h_mse, vce="hc1")
print(f"sp.rdrobust, conventional row: {fit.model_info['conventional']['estimate']:.4f}   "
      f"standard error: {fit.model_info['conventional']['se']:.4f}")

# %%
# Figure: The estimate by hand.
edges = np.arange(-40, 41, 2)
binned = sen.groupby(pd.cut(sen.x, edges, right=False), observed=True).agg(x=("x", "mean"), y=("y", "mean"))

fig, ax = plt.subplots(figsize=(7, 3.6))
ax.axvspan(-h_mse, h_mse, color="#eef1f5", zorder=0)
ax.scatter(binned.x, binned.y, s=22, color=np.where(binned.x >= 0, BLUE, ORANGE), zorder=3)
ax.plot([-h_mse, 0], [left[0] - left[1] * h_mse, left[0]], color=ORANGE, lw=2.2)
ax.plot([0, h_mse], [right[0], right[0] + right[1] * h_mse], color=BLUE, lw=2.2)
ax.fill([-h_mse, 0, h_mse], [30, 35, 30], color="#b9bec7", zorder=1, lw=0)
ax.text(0, 35.6, "kernel weight", fontsize=8, color=MUTED, ha="center")
ax.annotate("", xy=(0, right[0]), xytext=(0, left[0]), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.2))
ax.text(-1.2, (left[0] + right[0]) / 2 + 1.6, f"{tau_hand:.2f}", fontsize=9.5, color=INK, ha="right")
ax.text(-h_mse, 67.5, f" bandwidth: {h_mse:.2f} points either side", fontsize=8.5, color=MUTED, va="top")
ax.set_xlim(-40, 40)
ax.set_ylim(30, 68)
ax.set_xlabel("Democratic margin of victory, percentage points")
ax.set_ylabel("Democratic vote share\nat the next election")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The bandwidth trades bias for variance

# %%
table = pd.DataFrame([{"bandwidth": h, "elections used": int((np.abs(xs) < h).sum()),
                       **dict(zip(["estimate", "standard error"], rd_by_hand(xs, ys, h)))}
                      for h in [5, 10, h_mse, 40, 100]])
table["lower"] = table.estimate - 1.96 * table["standard error"]
table["upper"] = table.estimate + 1.96 * table["standard error"]
table.round(2)

# %%
wide = np.arange(-100, 101, 4)
bw_binned = sen.groupby(pd.cut(sen.x, wide, right=False), observed=True).agg(x=("x", "mean"), y=("y", "mean"))

# %%
null_worlds = [world(1000, seed=s) for s in range(500)]
hs = np.array([3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30])
jumps = np.array([[rd_by_hand(g.x.to_numpy(), g.y0.to_numpy(), h)[0] for h in hs] for g in null_worlds])
bv = pd.DataFrame({"bias": jumps.mean(0), "sd": jumps.std(0)}, index=pd.Index(hs, name="bandwidth"))
bv["rmse"] = np.sqrt(bv.bias ** 2 + bv.sd ** 2)
bv.loc[[3, 5, 8, 10, 12, 20, 25]].round(2).T

# %%
# Figure: Bias against variance in 500 simulated cohorts in which the true jump is zero.
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
ax = axes[0]
for h, colour in [(4, MUTED), (8, GREEN), (25, ORANGE)]:
    col = jumps[:, list(hs).index(h)]
    ax.hist(col, bins=np.arange(-10, 12.01, 0.5), color=colour, alpha=0.55)
    ax.text({4: -7.5, 8: -2.6, 25: 5.6}[h], {4: 22, 8: 60, 25: 96}[h], f"h = {h}", color=colour, fontsize=9, ha="center")
ax.axvline(0, color=INK, lw=1)
ax.text(-0.3, 104, "truth", fontsize=8.5, color=INK, ha="right")
ax.set_ylim(0, 110)
ax.set_xlabel("estimated jump")
ax.set_ylabel("cohorts")

ax = axes[1]
ax.plot(hs, bv.sd ** 2, color=BLUE, lw=2)
ax.plot(hs, bv.bias ** 2, color=ORANGE, lw=2)
ax.plot(hs, bv.rmse ** 2, color=INK, lw=2.4)
ax.text(23, 2.1, "variance", color=BLUE, fontsize=9)
ax.text(20.5, 10, "bias²", color=ORANGE, fontsize=9)
ax.text(10, 10, "mean squared\nerror", color=INK, fontsize=9, ha="center")
ax.set_ylim(0, 16)
ax.set_xlabel("bandwidth")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Why the interval needs a correction

# %%
rows = []
warnings.simplefilter("ignore")          # sp.rdrobust warns when its density test rejects; see the last section
for g in null_worlds:
    r = sp.rdrobust(g, y="y0", x="x")
    conv = r.model_info["conventional"]
    rows.append({"h": r.model_info["bandwidth_h"], "conventional": conv["estimate"],
                 "conventional covers 0": conv["ci"][0] < 0 < conv["ci"][1], "conventional width": conv["ci"][1] - conv["ci"][0],
                 "robust": r.estimate, "robust covers 0": r.ci[0] < 0 < r.ci[1], "robust width": r.ci[1] - r.ci[0],
                 "density warning": r.model_info["mccrary"]["pvalue"] < 0.05})
cover = pd.DataFrame(rows)
print(f"bandwidth chosen: mean {cover.h.mean():.1f}, from {cover.h.min():.1f} to {cover.h.max():.1f}")
cover.drop(columns="h").mean().round(3).to_frame("mean over 500 cohorts").T

# %% [markdown]
# ### Why not one polynomial through everything

# %%
# Figure: Global polynomials of order one to six fitted to all 1,000 students of one simulated cohort in which the true jump is zero.
one = null_worlds[3]
x1, y1 = one.x.to_numpy(), one.y0.to_numpy()
edges = np.arange(-50, 51, 4)
b1 = one.groupby(pd.cut(one.x, edges, right=False), observed=True).agg(x=("x", "mean"), y=("y0", "mean"))

fig, axes = plt.subplots(2, 3, figsize=(7.4, 4.6), sharex=True, sharey=True)
poly_one = {}
for p, ax in zip(range(1, 7), axes.ravel()):
    ax.scatter(b1.x, b1.y, s=10, color=MUTED, alpha=0.7)
    for mask, colour in [(x1 < 0, ORANGE), (x1 >= 0, BLUE)]:
        beta, _ = side_fit(x1[mask], y1[mask], np.inf, p, "uniform")
        gx = np.linspace(x1[mask].min(), x1[mask].max(), 200)
        ax.plot(gx, np.vander(gx, p + 1, increasing=True) @ beta, color=colour, lw=1.8)
    poly_one[p] = rd_by_hand(x1, y1, np.inf, p, "uniform")
    ax.axvline(0, color=INK, lw=0.6)
    ax.set_title(f"order {p}: jump {poly_one[p][0]:+.1f} ({poly_one[p][1]:.1f})", fontsize=9, color=INK, loc="left")
    ax.set_ylim(30, 70)
for ax in axes[1]:
    ax.set_xlabel("exam score")
for ax in axes[:, 0]:
    ax.set_ylabel("mark without scholarship")
fig.tight_layout()
plt.show()

# %%
poly = np.array([[rd_by_hand(g.x.to_numpy(), g.y0.to_numpy(), np.inf, p, "uniform") for p in range(1, 7)]
                 for g in null_worlds])
summary = pd.DataFrame({"mean jump": poly[:, :, 0].mean(0), "sd of jump": poly[:, :, 0].std(0),
                        "share significant at 5%": (np.abs(poly[:, :, 0] / poly[:, :, 1]) > 1.96).mean(0)},
                       index=[f"global, order {p}" for p in range(1, 7)])
summary.loc["local linear, sp.rdrobust, robust"] = [cover.robust.mean(), cover.robust.std(), 1 - cover["robust covers 0"].mean()]
summary.round(3)

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.rdrobust; rdrobust

# %%
rd = sp.rdrobust(sen, y="y", x="x", c=0)
print(rd.summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# use senate21, clear
# rdrobust y x, c(0) all
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(rdrobust)
#
# sen <- as.data.frame(read_dta("senate21.dta"))
# rd <- rdrobust(y = sen$y, x = sen$x, c = 0)
# summary(rd)
# ```

# %% [markdown]
# ### The picture: sp.rdplot

# %%
# Figure: sp.rdplot on the Senate data: means of the outcome in evenly spaced bins, and a fourth-order polynomial fitted to all the data on each side.
fig, ax = plt.subplots(figsize=(7, 3.6))
sp.rdplot(sen, y="y", x="x", c=0, ax=ax, hide_ci=True, title="",
          x_label="Democratic margin of victory, percentage points",
          y_label="Democratic vote share\nat the next election")
for line in ax.lines:                            # the book's colours: treated blue, untreated orange
    if len(line.get_xdata()) > 2:
        line.set_color(BLUE if np.mean(line.get_xdata()) > 0 else ORANGE)
ax.set_title("")
ax.set_ylim(0, 100)
fig.tight_layout()
plt.show()

info = fig.rdplot_data
print(f"bins: {info['J'][0]} below, {info['J'][1]} above; order of the polynomial: {info['p']}")
print(f"gap between the two polynomials at zero: {info['coef'][0, 1] - info['coef'][0, 0]:.2f}")


# %% [markdown]
# *Stata:*
#
# ```stata
# rdplot y x, c(0) hide
# ```

# %% [markdown]
# *R:*
#
# ```r
# plot_data <- rdplot(y = sen$y, x = sen$x, c = 0, hide = TRUE)
# summary(plot_data)
# ```

# %% [markdown]
# ### A score with few values

# %%
def clinic(seed, n=4_000):
    """Costs by age in whole years. The benefit at 65 has no effect."""
    r = np.random.default_rng(seed)
    age = r.integers(50, 81, n)
    cost = 20 + np.where(age < 65, 0.03, 0.006) * (age - 65) ** 2 + r.normal(0, 10, n)
    return pd.DataFrame({"cost": cost, "d": age - 65, "over": (age >= 65).astype(int)})

def three_intervals(g):
    near, line, out = g[g.d.abs() <= 4], "cost ~ over + d + over:d", {}
    for name, how in [("robust", {"robust": "hc1"}), ("clustered by age", {"cluster": "d"})]:
        out[name] = sp.regress(line, near, **how).conf_int().loc["over"].tolist()
    out["honest"] = list(sp.rd_discrete(g, y="cost", x="d", c=0, M=0.06).ci)
    return out

clinic_runs = [three_intervals(clinic(seed)) for seed in range(400)]
pd.DataFrame({name: {"covers the true zero": np.mean([lo <= 0 <= hi for lo, hi in v]),
                     "mean width": np.mean([hi - lo for lo, hi in v])}
              for name in clinic_runs[0] for v in [[run[name] for run in clinic_runs]]}).T.round(2)

# %% [markdown]
# ### Fuzzy designs: an instrument at the cutoff

# %%
r = np.random.default_rng(7)
fz = sch[["x", "y0"]].copy()
fz["took"] = np.where(fz.x >= 0, r.random(len(fz)) < 0.8, r.random(len(fz)) < 0.1).astype(int)
fz["y"] = fz.y0 + 5 * fz.took                                   # the scholarship adds 5 for everyone

fuzzy = sp.rdrobust(fz, y="y", x="x", fuzzy="took")
h_f = fuzzy.model_info["bandwidth_h"]
jump_y, _ = rd_by_hand(fz.x.to_numpy(), fz.y.to_numpy(), h_f)
jump_d, _ = rd_by_hand(fz.x.to_numpy(), fz.took.to_numpy(float), h_f)
print(f"by hand: jump in the mark {jump_y:.3f} / jump in take-up {jump_d:.3f} = {jump_y / jump_d:.3f}")
print(f"sp.rdrobust(fuzzy=): conventional {fuzzy.model_info['conventional']['estimate']:.3f}, "
      f"robust interval {fuzzy.ci[0]:.2f} to {fuzzy.ci[1]:.2f}")

# %% [markdown]
# ## Asking the agent, and where agents go wrong: bandwidth shopping and high-order polynomials

# %%
specs = ([("local", h, kernel, p) for h in (6, 8, 10, 12, 15, 20, 25, 30, 40, 50)
          for kernel in ("triangular", "uniform") for p in (1, 2)]
         + [("global", np.inf, "uniform", p) for p in range(1, 7)])

z = np.array([[np.divide(*rd_by_hand(g.x.to_numpy(), g.y0.to_numpy(), h, p, kernel))
               for _, h, kernel, p in specs] for g in null_worlds])
sig = np.abs(z) > 1.96
narrow = np.array([kind == "local" and h <= 8 for kind, h, _, _ in specs])
print(f"specifications: {len(specs)}, of which local with a bandwidth of 8 or less: {narrow.sum()}")
print(f"  rejection rates of those {narrow.sum()}: {sig[:, narrow].mean(0).min():.3f} to {sig[:, narrow].mean(0).max():.3f}")
print(f"share of all cohort-specification pairs that are significant: {sig.mean():.3f}")
print(f"mean number of significant specifications per cohort: {sig.sum(1).mean():.1f}")
print(f"cohorts with at least one significant specification: {sig.any(1).mean():.3f}")
print(f"  the same, searching only the {narrow.sum()} narrow local specifications: {sig[:, narrow].any(1).mean():.3f}")
print(f"sp.rdrobust, default call, robust interval excludes zero: {1 - cover['robust covers 0'].mean():.3f}")

# %%
# Figure: Share of 500 cohorts with no true jump in which each specification reports a jump significant at the 5 per cent level.
rate = pd.DataFrame(specs, columns=["kind", "h", "kernel", "p"]).assign(share=sig.mean(0))
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.4), sharey=True, gridspec_kw={"width_ratios": [3, 1.3]})
for (kernel, p), colour, style in [(("uniform", 1), ORANGE, "-"), (("triangular", 1), ORANGE, "--"),
                                   (("uniform", 2), BLUE, "-"), (("triangular", 2), BLUE, "--")]:
    g = rate[(rate.kind == "local") & (rate.kernel == kernel) & (rate.p == p)]
    ax.plot(g.h, g.share, color=colour, ls=style, lw=2, marker="o", ms=3.5)
ax.text(6, 0.95, "local linear", color=ORANGE, fontsize=9)
ax.text(29, 0.58, "local\nquadratic", color=BLUE, fontsize=9, ha="right")
ax.text(50.5, 0.2, "solid: uniform kernel\ndashed: triangular", color=MUTED, fontsize=8.5, ha="right")
g = rate[rate.kind == "global"]
ax2.scatter(g.p, g.share, color=INK, s=28, zorder=3)
for a in (ax, ax2):
    a.axhline(0.05, color=MUTED, lw=1, ls=":")
ax.set_xlabel("bandwidth of the local fit")
ax.set_ylabel("share of cohorts with a\n'significant' jump")
ax2.set_xlabel("order of the global polynomial")
ax2.set_xticks(range(1, 7))
ax.set_ylim(0, 1.04)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The honest display: sp.rdbwsensitivity

# %%
# Figure: sp.rdbwsensitivity on the Senate data: the bias-corrected estimate and robust 95 per cent interval at fifteen bandwidths from half to twice the MSE-optimal b...
fig, ax = plt.subplots(figsize=(7, 3.3))
sens = sp.rdbwsensitivity(sen, y="y", x="x", ax=ax)
ax.set_title("")
ax.set_xlabel("bandwidth, points")
ax.set_ylabel("estimated jump in vote share")
ax.set_ylim(-1, 20)
fig.tight_layout()
plt.show()

check = sp.rdrobust(sen, y="y", x="x", h=sens.bandwidth[0], p=2).model_info["conventional"]["estimate"]
print(f"first row: bandwidth {sens.bandwidth[0]:.2f}, estimate {sens.estimate[0]:.3f}; "
      f"local quadratic at that bandwidth: {check:.3f}")
print(f"estimates from {sens.estimate.min():.2f} to {sens.estimate.max():.2f}; "
      f"intervals excluding zero: {(sens.ci_lower > 0).sum()} of {len(sens)}")


# %% [markdown]
# ### What to ask for

# %% [markdown]
# ## Against the experimental benchmark: randomization inference in a window, and density and covariate checks as balance tests

# %% [markdown]
# ### The window as an experiment

# %%
def window_test(w, draws=10_000, seed=21):
    g = sen[sen.x.abs() <= w]
    yw, won = g.y.to_numpy(), (g.x >= 0).to_numpy()
    n1, n0 = int(won.sum()), int((~won).sum())
    observed = yw[won].mean() - yw[~won].mean()
    # each row deals n1 "won" labels at random among the elections in the window
    deal = np.argsort(np.random.default_rng(seed).random((draws, len(yw))), axis=1) < n1
    dealt = (deal * yw).sum(1) / n1 - (~deal * yw).sum(1) / n0
    extreme = int((np.abs(dealt) >= abs(observed) - 1e-12).sum())
    return {"w": w, "lost": n0, "won": n1, "mean_lost": yw[~won].mean(), "mean_won": yw[won].mean(),
            "diff": observed, "extreme": extreme, "p": extreme / draws,
            "p_count": stats.binomtest(n0, n0 + n1, 0.5).pvalue}, dealt

res, dealt = window_test(0.75)
print(f"{res['lost']} elections just lost, {res['won']} just won")
print(f"mean vote share next time: {res['mean_lost']:.2f} and {res['mean_won']:.2f}; difference {res['diff']:.2f}")
print(f"deals at least as extreme: {res['extreme']} of {len(dealt):,}; largest |difference| dealt: {np.abs(dealt).max():.2f}")
print(f"binomial test of {res['lost']} losses in {res['lost'] + res['won']}: p = {res['p_count']:.3f}")

# %%
# Figure: Fisher's randomization test in the window of elections decided by less than 0.75 points.
fig, ax = plt.subplots(figsize=(7, 2.9))
ax.hist(dealt, bins=50, color=BLUE, alpha=0.8)
ax.axvline(res["diff"], color=ORANGE, lw=2.2)
ax.text(res["diff"] - 0.25, ax.get_ylim()[1] * 0.9, f"observed, {res['diff']:.2f}", ha="right", color=INK, fontsize=9)
ax.set_xlabel("difference in means under the sharp null, percentage points")
ax.set_ylabel("deals")
fig.tight_layout()
plt.show()

# %%
ri = sp.rdrandinf(sen, y="y", x="x", c=0, wl=-0.75, wr=0.75, n_perms=10_000, seed=21)
print(ri.summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# rdrandinf y x, cutoff(0) wl(-0.75) wr(0.75) reps(10000) seed(21)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(rdlocrand)
#
# ri <- rdrandinf(sen$y, sen$x, cutoff = 0, wl = -0.75, wr = 0.75, reps = 10000, seed = 21)
# ```

# %%
wn_rows = [window_test(w)[0] for w in np.arange(0.25, 5.01, 0.25)]
near = sen[sen.x.abs() <= 6]

# %% [markdown]
# ### The density test is a balance test on the count

# %%
dens = sp.rddensity(sen, x="x", c=0)
m = dens.model_info
print(f"T = {dens.estimate:.4f}, p = {dens.pvalue:.4f}")
print(f"density just below {m['density_left']:.4f}, just above {m['density_right']:.4f}; "
      f"bandwidths {m['bandwidth_left']:.3f} and {m['bandwidth_right']:.3f}")
print(m["binomial_tests"].round(4).to_string(index=False))


# %% [markdown]
# *Stata:*
#
# ```stata
# rddensity x, c(0)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(rddensity)
#
# dens <- rddensity(X = sen$x, c = 0)
# summary(dens)
# ```

# %% [markdown]
# ### Covariates and placebo cutoffs are the balance table

# %%
def sorting_report(share):
    g = world(4000, seed=2021, share=share)
    gx = g.x.to_numpy()
    below, above = int(((gx < 0) & (gx >= -2)).sum()), int(((gx >= 0) & (gx < 2)).sum())
    est, se = rd_by_hand(gx, g.y.to_numpy(), 8)
    return {"share sorting": share, "moved": int(g.moved.sum()), "2 points below": below, "2 points above": above,
            "binomial p": stats.binomtest(below, below + above, 0.5).pvalue,
            "jump in grit": rd_by_hand(gx, g.grit.to_numpy(), 8)[0], "estimated effect": est, "se": se}

pd.DataFrame([sorting_report(s) for s in [0, 0.1, 0.2, 0.3, 0.5]]).set_index("share sorting").round(3)

# %%
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    rd_sorted = sp.rdrobust(sorted_world, y="y", x="x")
print("sp.rdrobust warns:", caught[0].message if caught else "nothing")
print(f"\nsp.rdrobust, 30 per cent sorting: {rd_sorted.model_info['conventional']['estimate']:.2f}, "
      f"robust interval {rd_sorted.ci[0]:.2f} to {rd_sorted.ci[1]:.2f}   (truth 5)")
for name, g in [("no sorting", sch), ("30 per cent sort", sorted_world)]:
    d_test = sp.rddensity(g, x="x")
    print(f"{name:>17}: sp.rddensity T = {d_test.estimate:5.2f}, p = {d_test.pvalue:.4f}")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    balance = sp.rdbalance(sorted_world, x="x", covs=["grit"])
balance.round(4)

# %%
so_near = sch[sch.score.abs() <= 12]

# %%
rows = []
for c in [-30, -20, -10, -5, 0, 5, 10, 20, 30]:
    side = sen if c == 0 else sen[sen.x < 0] if c < 0 else sen[sen.x >= 0]
    r = sp.rdrobust(side, y="y", x="x", c=c)
    rows.append({"cutoff": c, "estimate": r.estimate, "lower": r.ci[0], "upper": r.ci[1], "p": r.pvalue,
                 "bandwidth": r.model_info["bandwidth_h"],
                 "elections used": r.model_info["n_effective_left"] + r.model_info["n_effective_right"]})
placebo = pd.DataFrame(rows).set_index("cutoff")
auto = sp.rdplacebo(sen, y="y", x="x", placebo_cutoffs=[-10], ax=plt.figure().gca())
plt.close("all")
print(f"sp.rdplacebo at -10: {auto.estimate[0]:.3f}")
placebo.round(3)


# %% [markdown]
# ## Two relatives: a kink and a border

# %% [markdown]
# ### A rule that bends

# %%
def claimants(effect, curve, seed=2101, n=200_000):
    g = np.random.default_rng(seed)
    pay = g.uniform(-2, 2, n)                                  # past pay, thousands from the kink
    benefit = 22.8 + 0.35 * pay + 0.50 * np.clip(pay, 0, None)  # the slope rises by 0.50 at zero
    spell = 4.55 - 0.10 * pay + curve * pay**2 + effect * (benefit - 22.8) + g.normal(0, 1, n)
    return pd.DataFrame({"pay": pay, "benefit": benefit, "spell": spell})

rows = []
for story_k, (effect, curve) in {"effect 0.10, no curve": (0.10, 0.0), "no effect, gentle curve": (0.0, 0.02)}.items():
    people = claimants(effect, curve)
    for h in (0.5, 1.0, 2.0):
        info = sp.rkd(people, y="spell", x="pay", c=0, treatment="benefit", h=h).model_info
        rows.append({"world": story_k, "bandwidth": h, "estimate": info["conventional"]["estimate"],
                     "SE": info["conventional"]["se"], "bias-corrected": info["robust"]["estimate"],
                     "robust SE": info["robust"]["se"]})
kinks = pd.DataFrame(rows).set_index(["world", "bandwidth"]).round(3)
kinks

# %% [markdown]
# ### A line on a map

# %%
g_map = np.random.default_rng(2105)
km = g_map.uniform(-15, 15, 20_000)                       # signed distance to the border
east = (km >= 0).astype(float)
noise = g_map.normal(0, 10, len(km))
for story, schools in {"only the ads differ": 0.0, "schools change there too": -3.0}.items():
    turnout = 55 + 0.10 * km + 2.0 * east + schools * east + noise     # the ads are worth +2
    fit_map = sp.rdrobust(pd.DataFrame({"km": km, "turnout": turnout}), y="turnout", x="km", c=0)
    print(f"{story:26s} {fit_map.estimate:5.2f}  ({fit_map.ci[0]:.2f} to {fit_map.ci[1]:.2f})")

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: three estimates from six students
#
# Six students sit the exam. The pass mark is zero and those who pass get the
# scholarship.
#
# | Exam score | −3 | −2 | −1 | 1 | 2 | 3 |
# |---|---|---|---|---|---|---|
# | First-year mark | 41 | 44 | 47 | 54 | 55 | 56 |
#
# \(a\) Compute the difference in means between those who passed and those
# who failed. (b) Compute the difference between the two students nearest the
# pass mark. (c) Compute the gap at zero between the line through the three
# who failed and the line through the three who passed. (d) Account for the
# differences between the three answers. (e) A seventh student scores −0.5
# and gets a mark of 47.5. Draw the line through the two students nearest
# the pass mark on the left. What is the gap now, and what has happened?

# %% [markdown]
# ### By hand: a fuzzy pass mark
#
# In another year the scholarship is offered to everyone who passes, but
# some decline, and some who fail get one from a hardship fund. The local
# lines give these values at the pass mark.
#
# | | Arriving from below | Starting above |
# |---|---|---|
# | Share holding a scholarship | 0.10 | 0.80 |
# | Mean first-year mark | 50.0 | 53.5 |
#
# \(a\) Compute the fuzzy RD estimate. (b) Whose effect is it? (c) Students
# who pass are also given a place in a hall of residence, which is worth 0.7
# points to every student who passes. What is the effect of the scholarship
# now? (d) What would the same hall of residence do to a sharp design?

# %% [markdown]
# ### Which story breaks the design?
#
# A scholarship goes to students who score 70 or more. For each story say
# whether continuity at the cutoff fails, whether something else about the
# design changes, or whether nothing is wrong.
#
# \(a\) Students know the pass mark months in advance and many work hard to
# reach it. Abler and more diligent students score higher.
#
# \(b\) Examiners know the pass mark, and when a script adds up to 68 or 69
# they look again for marks to give to students whose work they think shows
# promise.
#
# \(c\) A student may sit the exam twice, and the better score counts. Most
# of those who resit scored just under 70 the first time.
#
# \(d\) The exam is marked by machine. Scores are whole numbers from 0 to
# 100.
#
# \(e\) A fifth of the students who pass decline the scholarship because it
# ties them to a job in the public service.
#
# \(f\) The effect of the scholarship is twice as large for students from
# poor families, and they are a third of the students at every score.

# %% [markdown]
# ### Compute: change the kernel and the order
#
# The main estimate used `sp.rdrobust` with its defaults. Keep the rule that
# the bandwidth is chosen by the selector, and change one thing at a time:
# `kernel="uniform"`, `kernel="epanechnikov"`, `p=2` (local quadratic) and
# `p=0` (local constant, a weighted mean on each side). (a) What moves, and
# by how much compared with the standard error? (b) Why does the bandwidth
# change each time? (c) A colleague says the uniform kernel "wastes less
# data" and the quadratic "is more flexible, so less biased". What do the
# numbers say?

# %%
choices = {"default: line, triangular kernel": {}, "line, uniform kernel": dict(kernel="uniform"),
           "line, Epanechnikov kernel": dict(kernel="epanechnikov"),
           "quadratic, triangular kernel": dict(p=2), "constant, triangular kernel": dict(p=0)}
by_choice = {}
for name, kw in choices.items():
    r_k = sp.rdrobust(sen, y="y", x="x", **kw)
    info_k = r_k.model_info
    by_choice[name] = {"bandwidth": info_k["bandwidth_h"],
                       "elections": info_k["n_effective_left"] + info_k["n_effective_right"],
                       "conventional": info_k["conventional"]["estimate"], "bias-corrected": r_k.estimate,
                       "robust se": r_k.se, "lower": r_k.ci[0], "upper": r_k.ci[1]}
pd.DataFrame(by_choice).T.round(2)

# %% [markdown]
# ### Compute: seventy-two placebo cutoffs
#
# The chapter ran eight placebo cutoffs and one of them rejected. Run one at
# every whole margin from −40 to −5 and from 5 to 40, each with
# `sp.rdrobust` defaults on the elections on its own side of zero. (a) In
# what share does the robust interval exclude zero, and what share would you
# expect? (b) How many placebo estimates are at least as large in absolute
# value as the 7.51 at the true cutoff? Does that undermine the real
# estimate? (c) What should a report show?

# %%
# Figure: Placebo estimates at 72 cutoffs where nothing happens, with robust 95 per cent intervals, and the estimate at the true cutoff in orange.
many = []
for c in [*range(-40, -4), *range(5, 41)]:
    side = sen[sen.x < 0] if c < 0 else sen[sen.x >= 0]
    r_c = sp.rdrobust(side, y="y", x="x", c=c)
    many.append({"cutoff": c, "estimate": r_c.estimate, "lower": r_c.ci[0], "upper": r_c.ci[1],
                 "z": r_c.estimate / r_c.se, "bandwidth": r_c.model_info["bandwidth_h"],
                 "elections": r_c.model_info["n_effective_left"] + r_c.model_info["n_effective_right"]})
many = pd.DataFrame(many)
rejects = (many.lower > 0) | (many.upper < 0)
print(f"placebo cutoffs: {len(many)}; robust interval excludes zero at {rejects.sum()} ({rejects.mean():.1%})")
print(f"placebo estimates at least as large as {rd.estimate:.2f} in absolute value: "
      f"{(many.estimate.abs() >= rd.estimate).sum()}")
print(f"largest placebo |z|: {many.z.abs().max():.2f} (cutoff {many.cutoff[many.z.abs().idxmax()]}); "
      f"at the true cutoff: {rd.estimate / rd.se:.2f}")
print(f"median bandwidth {many.bandwidth.median():.1f} and elections used {many.elections.median():.0f}; "
      f"at the true cutoff {rd.model_info['bandwidth_h']:.1f} and "
      f"{rd.model_info['n_effective_left'] + rd.model_info['n_effective_right']}")
print(f"median length of a placebo interval: {(many.upper - many.lower).median():.1f}; "
      f"of the real one: {rd.ci[1] - rd.ci[0]:.1f}")

fig, ax = plt.subplots(figsize=(7, 3.2))
ax.vlines(many.cutoff, many.lower, many.upper, color=np.where(rejects, INK, MUTED), lw=1, alpha=0.8)
ax.scatter(many.cutoff, many.estimate, s=12, color=np.where(rejects, INK, MUTED), zorder=3)
ax.vlines(0, rd.ci[0], rd.ci[1], color=ORANGE, lw=2.4)
ax.scatter([0], [rd.estimate], s=34, color=ORANGE, zorder=4)
ax.axhline(0, color=INK, lw=0.8)
ax.text(1.5, rd.ci[1] + 1, "true cutoff", color=ORANGE, fontsize=9)
ax.set_xlabel("cutoff, percentage points of margin")
ax.set_ylabel("estimated jump in vote share")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Compute: can a covariate repair sorting?
#
# The chapter says that covariates cannot repair an RD design. Test it in the
# world where 30 per cent of near-misses sort and the truth is 5. With a
# fixed bandwidth of 8, estimate the effect in `sch` and in `sorted_world`
# three ways: without covariates, with `covs=["grit"]`, and with a noisier
# questionnaire, `grit` plus normal noise with a standard deviation of 2.
# (a) What does adding `grit` do in each world? (b) Has it repaired the
# sorted design? (c) What should an analyst conclude when a covariate moves
# an RD estimate?

# %%
rng_c = np.random.default_rng(2106)
repair = {}
for name, g in [("no sorting", sch), ("30 per cent sort", sorted_world)]:
    g = g.assign(grit_noisy=g.grit + rng_c.normal(0, 2, len(g)))       # a worse questionnaire
    repair[name] = {label: sp.rdrobust(g, y="y", x="x", h=8, covs=cv).model_info["conventional"]["estimate"]
                    for label, cv in [("no covariate", None), ("grit", ["grit"]), ("noisy grit", ["grit_noisy"])]}
    repair[name]["standard error"] = sp.rdrobust(g, y="y", x="x", h=8).model_info["conventional"]["se"]
pd.DataFrame(repair).T.round(2)

# %% [markdown]
# ### Simulation: when the checks pass
#
# The chapter ends its discussion of sorting with "the tests can find
# sorting and cannot rule it out". Measure that. Draw 300 cohorts of 4,000
# students with `world(4000, seed=s, share=0.1)` for seeds 2100 to 2399, so
# that a tenth of the near-misses sort in every cohort. In each, run the two
# checks of the chapter, the binomial test on the counts within two points
# of the pass mark and the jump in `grit` at a bandwidth of 8, and estimate
# the effect at the same bandwidth. Compute also what the estimate would
# have been in the same cohort with nobody moved. (a) How often does each
# check reject at the 5 per cent level? (b) In the cohorts where both checks
# pass, what is the mean estimate, and how often does the conventional
# interval cover the true 5? (c) What does "the manipulation tests pass"
# license an analyst to say?

# %%
checks = []
for seed in range(2100, 2400):
    g = world(4000, seed=seed, share=0.1)
    gx = g.x.to_numpy()
    below, above = int(((gx < 0) & (gx >= -2)).sum()), int(((gx >= 0) & (gx < 2)).sum())
    est, se = rd_by_hand(gx, g.y.to_numpy(), 8)
    clean, _ = rd_by_hand(g.score.to_numpy(), np.where(g.score >= 0, g.y1, g.y0), 8)   # nobody moved
    j_grit, se_grit = rd_by_hand(gx, g.grit.to_numpy(), 8)
    checks.append({"estimate": est, "se": se, "estimate, nobody moved": clean, "moved": g.moved.sum(),
                   "count test rejects": stats.binomtest(below, below + above, 0.5).pvalue < 0.05,
                   "grit test rejects": abs(j_grit / se_grit) > 1.96})
checks = pd.DataFrame(checks)
checks["covers 5"] = (checks.estimate - 5).abs() < 1.96 * checks.se
passed = ~checks["count test rejects"] & ~checks["grit test rejects"]
print(f"students moved per cohort: {checks.moved.mean():.0f} of 4,000")
print(f"count test rejects in {checks['count test rejects'].mean():.0%} of cohorts, "
      f"grit test in {checks['grit test rejects'].mean():.0%}, both pass in {passed.mean():.0%}")
pd.DataFrame({"all cohorts": checks.mean(numeric_only=True),
              "both checks pass": checks[passed].mean(numeric_only=True),
              "a check rejects": checks[~passed].mean(numeric_only=True)}).loc[
                  ["estimate", "estimate, nobody moved", "se", "covers 5"]].round(2)


# %% [markdown]
# ### Simulation: babies of exactly 1,500 grams
#
# A newborn under 1,500 grams is classed as *very low birth weight* and tends
# to get more care. almond2010estimating compared babies on the two sides of that
# line to ask what the extra care is worth. Weights, though, do not arrive evenly.
# Some are read off a precise scale and some are rounded, and the rounded ones pile up on
# round numbers. Such a pile is called a **heap**, and here one sits on the cutoff itself.
#
# Simulate it. Three births in ten are in hospitals that round to the
# nearest 100 grams, and the babies there are worse off for reasons unrelated
# to their weight. `health` is a score at age one. The true effect of the
# care is +3 for everybody, and babies of 1,500 grams and more do not get it, so the
# jump at the cutoff, above minus below, should be $-3$.

# %%
def births(n=24_000, seed=1500):
    """Birth weights around 1,500 grams, rounded to 100 g in three births out of ten."""
    r = np.random.default_rng(seed)
    true = r.uniform(1000, 2000, n)
    rounds = r.random(n) < 0.3
    grams = np.where(rounds, 100 * np.round(true / 100), np.floor(true)).astype(int)   # the weight on record
    care = (grams < 1500).astype(int)
    health = 50 + 0.02 * (true - 1500) - 6 * rounds + 3 * care + r.normal(0, 8, n)
    return pd.DataFrame({"grams": grams, "rounds": rounds.astype(int), "care": care, "health": health})

babies = births()


# %% [markdown]
# \(a\) Estimate the jump with a bandwidth of 150 grams. Is the care over- or
# underrated, and why? (b) Run `sp.rddensity`. Then count the births within
# 10 grams on each side and test the split with a binomial test. Why do the two disagree? (c)
# Drop the births recorded at exactly 1,500 grams and estimate again: a *donut*. Repeat all of it on 100
# samples. (d) The solution to [Exercise](https://brycewang-stanford.github.io/statspai-book/chapters/21-regression-discontinuity.html#exr-rd-covariate-repair) says a donut needs its own argument. What
# is the argument here, and which babies is the new estimate about?

# %%
def heap_report(g):
    x, y = g.grams.to_numpy() - 1500, g.health.to_numpy()
    off = x != 0
    below, above = int(((x < 0) & (x >= -10)).sum()), int(((x >= 0) & (x < 10)).sum())
    return {"jump, all births": rd_by_hand(x, y, 150)[0],
            "jump, 1,500 g dropped": rd_by_hand(x[off], y[off], 150)[0],
            "density test p": sp.rddensity(g, x="grams", c=1500).pvalue,
            "10 g below": below, "10 g above": above,
            "binomial p": stats.binomtest(below, below + above, 0.5).pvalue}

one = heap_report(babies)
many = pd.DataFrame([heap_report(births(seed=s)) for s in range(1501, 1601)])
print(pd.Series(one).round(3).to_string())
print(f"\n100 samples: mean jump {many['jump, all births'].mean():.2f} with all births, "
      f"{many['jump, 1,500 g dropped'].mean():.2f} without those at 1,500 g")
print(f"rejects at 5 per cent: density test {(many['density test p'] < 0.05).mean():.0%}, "
      f"binomial test {(many['binomial p'] < 0.05).mean():.0%} of samples")

# %%
# Figure: Heaps in a running variable.
near15 = babies[babies.grams.between(1300, 1700)]
heap = near15.grams % 100 == 0
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.2))
per_gram = near15.grams.value_counts().sort_index()
axes[0].vlines(per_gram.index, 0, per_gram, color=np.where(per_gram.index % 100 == 0, ORANGE, BLUE), lw=1.4)
axes[0].set_ylabel("births per gram")
bins = near15[~heap].groupby(near15.grams[~heap] // 10 * 10 + 5).health.mean()
axes[1].scatter(bins.index, bins, s=13, color=BLUE)
heaps = near15[heap].groupby("grams").health.mean()
axes[1].scatter(heaps.index, heaps, s=60, color=ORANGE, zorder=3)
axes[1].text(1512, heaps[1500] - 0.2, "recorded at\nexactly 1,500 g", fontsize=8.5, color=ORANGE, va="center")
axes[1].set_ylabel("mean health at age one")
for ax in axes:
    ax.axvline(1500, color=INK, lw=0.8, ls=":")
    ax.set_xlabel("recorded weight, grams")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Compute: Maimonides' rule
#
# Angrist keeps the class-level data of angrist1999using on his archive at
# MIT. The cell loads the fifth grades of 1991 and drops the same classes as
# the authors' program. `classize` is the size of the class, `c_size` the
# enrollment of the grade, `tipuach` the percentage of disadvantaged pupils
# and `schlcode` the school; `read` is the class's mean reading score.

# %%
from pathlib import Path
from urllib.request import urlretrieve

GRADE5 = Path("final5.dta")
if not GRADE5.exists():                        # download once, then work offline
    urlretrieve("https://economics.mit.edu/sites/default/files/inline-files/final5.dta", GRADE5)
g5 = pd.read_stata(GRADE5, convert_categoricals=False)
g5["read"] = np.where(g5.avgverb > 100, g5.avgverb - 100, g5.avgverb)     # typing errors, corrected as in the program
g5 = g5[g5.classize.between(2, 44) & (g5.c_size > 5) & (g5.c_leom == 1) & (g5.c_pik < 3)
        & (g5.verbsize != 0)].dropna(subset=["read"])
print(f"{len(g5):,} classes in {g5.schlcode.nunique():,} schools")

# %% [markdown]
# \(a\) Write the rule as a function of enrollment: the class size if a grade is
# split into as few equal classes as a maximum of 40 allows. (b) Regress the
# reading score on class size, alone and then with `tipuach`. What does the
# first regression seem to say about small classes, and why? (c) Use the rule
# as an instrument for class size, with `tipuach` and with `tipuach` and
# `c_size`, and cluster on schools. Do it again with only the grades within
# five pupils of a multiple of 40. (d) Count the schools with 36 to 40 pupils in
# the grade and those with 41 to 45. What worries you?

# %%
g5["rule"] = g5.c_size / ((g5.c_size - 1) // 40 + 1)
near = g5[g5.c_size.between(36, 45) | g5.c_size.between(76, 85) | g5.c_size.between(116, 125)]
fits = {"OLS": sp.regress("read ~ classize", g5, cluster="schlcode"),
        "OLS, + tipuach": sp.regress("read ~ classize + tipuach", g5, cluster="schlcode"),
        "2SLS, + tipuach": sp.ivreg("read ~ (classize ~ rule) + tipuach", g5, cluster="schlcode"),
        "2SLS, + enrollment": sp.ivreg("read ~ (classize ~ rule) + tipuach + c_size", g5, cluster="schlcode"),
        "2SLS, within 5 pupils": sp.ivreg("read ~ (classize ~ rule) + tipuach", near, cluster="schlcode")}
first5 = sp.regress("classize ~ rule + tipuach + c_size", g5, cluster="schlcode")
print(f"first stage: {first5.params['rule']:.2f} pupils per pupil of the rule (se {first5.std_errors['rule']:.2f})")
grades = g5.drop_duplicates("schlcode").c_size
below, above = grades.between(36, 40).sum(), grades.between(41, 45).sum()
print(f"schools with 36 to 40 pupils: {below}; with 41 to 45: {above}; "
      f"p if both were equally likely: {stats.binomtest(int(below), int(below + above)).pvalue:.3f}")
pd.DataFrame({k: {"effect of one more pupil": f.params["classize"], "se": f.std_errors["classize"]}
              for k, f in fits.items()}).T.round(3)

# %% [markdown]
# ### Agent: review a report
#
# You hand a coding agent the Senate file with the request "estimate the
# incumbency effect with an RD and make sure it is robust". It returns this.
#
# > I regressed the next-election vote share on an indicator for a
# > Democratic win and the margin, using all 1,297 elections for maximum
# > power. Winning a Senate seat raises a party's vote share at the next
# > election by 4.8 points (SE 0.86, p < 0.001). The result is robust: local
# > linear fits with bandwidths of 20, 25 and 30 give 7.0, 7.4 and 7.2, all
# > significant. The McCrary density test does not reject (p = 0.45), so
# > there is no manipulation and the design is valid. Covariate balance: not
# > applicable.
#
# \(a\) Reproduce the agent's numbers. (b) Find seven problems. (c) Write the
# instruction that would have prevented them.

# %%
ols_all = sp.regress("y ~ won + x", sen, robust="hc1")
print(f"regression on all elections: {ols_all.params['won']:.2f} (se {ols_all.std_errors['won']:.2f})")
for h in (20, 25, 30):
    est, se = rd_by_hand(xs, ys, h, kernel="uniform")
    print(f"local linear, bandwidth {h}, uniform kernel: {est:.2f} (se {se:.2f})")
print(f"sp.rdrobust defaults: conventional {rd.model_info['conventional']['estimate']:.2f}, "
      f"robust interval {rd.ci[0]:.2f} to {rd.ci[1]:.2f}, bandwidth {rd.model_info['bandwidth_h']:.2f}")
print(f"sp.rddensity: p = {dens.pvalue:.2f}")
