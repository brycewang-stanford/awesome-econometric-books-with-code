# %% [markdown]
# # Chapter 31. The Garden of Forking Paths at Machine Speed
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [The Garden of Forking Paths at Machine Speed](https://brycewang-stanford.github.io/statspai-book/chapters/31-forking-paths.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/31-forking-paths.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# from itertools import combinations
# import pandas as pd
# import statspai as sp
#
# url = "https://raw.githubusercontent.com/brycewang-stanford/p-hacking-lab/main/eval/data/null_panel.csv"
# panel = pd.read_csv(url)
# plan = sp.feols("y ~ treat + x1 + x2 | unit + year", panel, vcov={"CRV1": "unit"})
# found = sp.spec_curve(
#     panel, y="y_rate", x="treat", se_types=["hc1", "cluster"], cluster_var="unit",
#     controls=[list(c) for k in range(5) for c in combinations(["x1", "x2", "x3", "x4"], k)],
#     fe=[[], ["unit"], ["unit", "year"], ["region", "year"]],
#     subsets={"all": None, "early": panel.year < 2010, "late": panel.year >= 2010}).results_df
# print(f"planned: estimate {plan.params['treat']:.3f}, p = {plan.pvalues['treat']:.3f}")
# print(f"search:  {found.significant.sum()} of {len(found)} have p < 0.05, smallest {found.pvalue.min():.3f}")
# ```

# %%
import itertools
import os
import tempfile
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp
from scipy import stats

warnings.filterwarnings("ignore")
BLUE, ORANGE, INK, MUTED, GREEN = "#257de0", "#f47230", "#1c2333", "#666666", "#2a9d6f"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## Why this chapter p-hacks on purpose: teaching use only

# %%
URL = "https://raw.githubusercontent.com/brycewang-stanford/p-hacking-lab/main/eval/data/null_panel.csv"
panel = pd.read_csv(URL)
print(f"{len(panel):,} rows: {panel.unit.nunique()} units, {panel.year.min()} to {panel.year.max()}, "
      f"treated in {panel.treat.mean():.0%} of unit-years")
panel.head(3).round(2)

# %% [markdown]
# ## A trial has a protocol; an observational study has forking paths

# %%
# Figure: What is fixed before anyone sees an outcome, in three ways of working.
lanes = [
    ("a registered trial", [(1.0, "protocol,\ndated", INK), (3.4, "the one\nanalysis", BLUE), (6.6, "report", BLUE)]),
    ("an observational study,\nas usually done", [(3.4, "choices", ORANGE), (5.0, "analysis", ORANGE), (6.6, "report", ORANGE)]),
    ("an observational study\nwith a plan", [(1.0, "plan or design\ncard, dated", INK), (3.4, "the planned\nanalysis", BLUE), (5.0, "the others,\nall shown", MUTED), (6.6, "report", BLUE)]),
]
fig, ax = plt.subplots(figsize=(7.8, 3.3))
for y, (name, steps) in zip((2, 1, 0), lanes):
    ax.text(-0.15, y, name, ha="right", va="center", fontsize=9, color=INK)
    for (x0, _, _), (x1, _, _) in zip(steps, steps[1:]):
        ax.annotate("", xy=(x1 - 0.62, y), xytext=(x0 + 0.62, y), arrowprops=dict(arrowstyle="->", color=MUTED, lw=1.1))
    for x, label, colour in steps:
        ax.text(x, y, label, ha="center", va="center", fontsize=8.5, color=colour,
                bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=colour, lw=1.1))
ax.annotate("", xy=(3.4, 0.76), xytext=(5.0, 0.76),
            arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.3, connectionstyle="arc3,rad=-0.35"))
ax.text(4.2, 0.40, "look, then choose again", ha="center", va="center", fontsize=8, color=ORANGE)
ax.plot([2.2, 2.2], [-0.45, 2.5], color=INK, ls="--", lw=1)
ax.text(2.2, 2.6, "outcomes seen", ha="center", fontsize=9, color=INK)
ax.set_xlim(-2.1, 7.3); ax.set_ylim(-0.45, 2.8)
ax.axis("off")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### How fast the error rate grows

# %%
def unit_changes(g, first=0, last=9, winsor=False):
    """Each unit's mean outcome after period 5 minus its mean before."""
    y = g.pivot(index="unit", columns="time", values="y").to_numpy()
    if winsor:
        y = y.clip(*np.quantile(y, [0.05, 0.95]))
    return y[:, 5:last + 1].mean(1) - y[:, first:5].mean(1)

def did_p(change, treated, keep):
    """p-value of the difference in mean changes: the DiD estimate, tested across units."""
    return stats.ttest_ind(change[keep & treated], change[keep & ~treated]).pvalue

def all_paths(g):
    treated = g.groupby("unit").group.first().to_numpy() == 1
    n = len(treated)
    everyone = np.ones(n, bool)
    out = {}
    for window, (first, last) in {"all": (0, 9), "drop first two": (2, 9), "drop last two": (0, 7)}.items():
        for winsor in (False, True):
            ch = unit_changes(g, first, last, winsor)
            for trim in (False, True):
                ok = np.abs(ch - ch.mean()) <= 2.5 * ch.std() if trim else everyone
                for group, mask in {"all": everyone, "even": np.arange(n) % 2 == 0, "odd": np.arange(n) % 2 == 1}.items():
                    out[(window, winsor, trim, group)] = did_p(ch, treated, ok & mask)
    return out

sims = pd.DataFrame([all_paths(sp.dgp_did(n_units=60, n_periods=10, effect=0.0, seed=s)) for s in range(2000)])
sims.columns = pd.MultiIndex.from_tuples(sims.columns, names=["window", "winsor", "trim", "group"])

stages = {
    "the planned analysis": sims.xs(("all", False, False, "all"), axis=1, level=[0, 1, 2, 3], drop_level=False),
    "+ choice of window": sims.loc[:, (slice(None), False, False, "all")],
    "+ winsorizing or not": sims.loc[:, (slice(None), slice(None), False, "all")],
    "+ dropping outlying units": sims.loc[:, (slice(None), slice(None), slice(None), "all")],
    "+ a subgroup": sims,
}
ladder = pd.DataFrame({"paths": {k: v.shape[1] for k, v in stages.items()},
                       "some path has p < 0.05": {k: (v.min(axis=1) < 0.05).mean() for k, v in stages.items()}})
ladder

# %%
# Figure: Share of 2,000 simulated datasets with no treatment effect in which at least one of the available analyses gives p below 0.05.
fig, ax = plt.subplots(figsize=(6.6, 2.9))
labels = [f"{k}  ({v} path{'s' if v > 1 else ''})" for k, v in ladder.paths.items()]
ax.barh(labels[::-1], ladder.iloc[::-1, 1] * 100, color=[ORANGE] * 4 + [BLUE], height=0.62)
for i, v in enumerate(ladder.iloc[::-1, 1]):
    ax.text(v * 100 + 0.6, i, f"{v:.0%}", va="center", fontsize=9, color=INK)
ax.axvline(5, color=INK, ls="--", lw=1)
ax.set_xlabel("datasets with a 'significant' result, per cent")
ax.set_xlim(0, ladder.iloc[:, 1].max() * 100 + 6)
fig.tight_layout()
plt.show()

# %%
# Figure: The p-value reported in 2,000 simulated datasets with no treatment effect, in bins of width 0.05.
minp_planned = sims[("all", False, False, "all")].to_numpy()
minp_best = sims.min(axis=1).to_numpy()
minp_edges = np.linspace(0, 1, 21)
fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.0), sharey=True)
for ax, pv, title in zip(axes, (minp_planned, minp_best), ("the planned analysis", "the smallest of the 36 paths")):
    share = np.histogram(pv, bins=minp_edges)[0] / len(pv) * 100
    ax.bar(minp_edges[:-1], share, width=0.05, align="edge", color=[ORANGE] + [MUTED] * 19, alpha=0.85, edgecolor="white", lw=0.5)
    ax.axhline(5, color=INK, ls="--", lw=1)
    ax.text(0.03, share[0] + 0.8, f"{share[0]:.0f}%", fontsize=9, color=ORANGE)
    ax.set_title(title, fontsize=9.5, color=INK, loc="left")
    ax.set_xlabel("p-value reported")
axes[0].set_ylabel("simulated datasets, per cent")
axes[1].text(0.98, 6, "a p-value that means what it says", fontsize=8.5, color=INK, ha="right")
fig.tight_layout()
plt.show()

print(f"smallest of 36: median {np.median(minp_best):.2f}; below 0.5 in {(minp_best < 0.5).mean():.0%} of datasets; "
      f"largest {minp_best.max():.2f}")

# %% [markdown]
# ## Watching an agent p-hack data with a true effect of zero

# %%
CONTROLS = ["x1", "x2", "x3", "x4"]
CONTROL_SETS = [list(c) for k in range(5) for c in itertools.combinations(range(4), k)]
FIXED = {"none": [], "unit": ["unit"], "unit + year": ["unit", "year"], "region + year": ["region", "year"]}
SAMPLES = {"all years": lambda d: d.year > 0, "before 2010": lambda d: d.year < 2010, "2010 on": lambda d: d.year >= 2010}

def build_frames(d):
    """Everything about a specification that does not involve the treatment column."""
    frames = []
    for outcome in ("y", "y_alt", "y_rate"):
        for sample, rule in SAMPLES.items():
            in_sample = rule(d).to_numpy()
            for outliers in ("keep", "drop beyond 3 sd"):
                keep = in_sample.copy()
                if outliers != "keep":
                    v = d[outcome].to_numpy()
                    keep &= np.abs(v - v[in_sample].mean()) <= 3 * v[in_sample].std()
                s = d[keep]
                for weights in ("none", "population"):
                    w = np.sqrt(s["pop"].to_numpy() / s["pop"].mean()) if weights != "none" else np.ones(len(s))
                    for fe_name, fe in FIXED.items():
                        dummies = [np.ones((len(s), 1))] + [pd.get_dummies(s[f], drop_first=True).to_numpy(float) for f in fe]
                        Q, R = np.linalg.qr(np.hstack(dummies) * w[:, None])
                        Q = Q[:, np.abs(np.diag(R)) > 1e-9]
                        sweep = lambda v, Q=Q: v - Q @ (Q.T @ v)            # remove the fixed effects
                        frames.append({
                            "outcome": outcome, "sample": sample, "outliers": outliers, "weights": weights, "fe": fe_name,
                            "keep": keep, "w": w, "Q": Q,
                            "y": sweep(s[outcome].to_numpy() * w), "X": sweep(s[CONTROLS].to_numpy() * w[:, None]),
                            "g": pd.factorize(s.unit)[0], "G": s.unit.nunique(),
                            # unit effects are nested in the clusters and are not counted against them
                            "k_fe": Q.shape[1], "k_nested": s.unit.nunique() - 1 if "unit" in fe else 0,
                        })
    return frames

def run_search(frames, treat):
    """Coefficient, standard error and p-value on `treat` for every specification."""
    rows = []
    for f in frames:
        t = treat[f["keep"]] * f["w"]
        t = t - f["Q"] @ (f["Q"].T @ t)
        n = len(t)
        for c, cols in enumerate(CONTROL_SETS):
            Z = np.column_stack([t, f["X"][:, cols]]) if cols else t[:, None]
            ZZ = np.linalg.inv(Z.T @ Z)
            b = ZZ @ (Z.T @ f["y"])
            S = Z * (f["y"] - Z @ b)[:, None]                           # scores
            k = Z.shape[1] + f["k_fe"]
            V_robust = ZZ @ (S.T @ S) @ ZZ * n / (n - k)
            Sg = np.zeros((f["G"], Z.shape[1]))
            np.add.at(Sg, f["g"], S)
            V_cluster = ZZ @ (Sg.T @ Sg) @ ZZ * f["G"] / (f["G"] - 1) * (n - 1) / (n - k + f["k_nested"])
            for se_name, V, df in (("robust", V_robust, n - k), ("cluster", V_cluster, f["G"] - 1)):
                se = np.sqrt(V[0, 0])
                rows.append((b[0], se, 2 * stats.t.sf(abs(b[0] / se), df), c, se_name))
    return rows

frames = build_frames(panel)
META = pd.DataFrame([{k: f[k] for k in ("outcome", "sample", "outliers", "weights", "fe")}
                     for f in frames for _ in range(2 * len(CONTROL_SETS))])

def search_table(treat):
    res = pd.DataFrame(run_search(frames, treat), columns=["estimate", "se", "p", "controls", "se_type"])
    res["controls"] = res.controls.map(lambda c: " ".join(CONTROLS[i] for i in CONTROL_SETS[c]) or "none")
    return pd.concat([META, res], axis=1)


# %%
import time
start = time.time()
grid = search_table(panel.treat.to_numpy())
print(f"{len(grid):,} specifications in {time.time() - start:.1f} seconds")
print(f"p < 0.05 in {(grid.p < 0.05).sum()} of them ({(grid.p < 0.05).mean():.1%}); smallest p = {grid.p.min():.4f}")

# %%
best = grid.sort_values("p").head(6)
best[["outcome", "sample", "outliers", "weights", "fe", "controls", "se_type", "estimate", "se", "p"]].round(4)

# %%
PLAN = dict(outcome="y", sample="all years", outliers="keep", weights="none", fe="unit + year",
            controls="x1 x2", se_type="cluster")
planned = grid.loc[(grid[list(PLAN)] == pd.Series(PLAN)).all(axis=1)].iloc[0]
print(f"planned specification: estimate {planned.estimate:.4f}, standard error {planned.se:.4f}, p = {planned.p:.3f}")
check = sp.feols("y ~ treat + x1 + x2 | unit + year", data=panel, vcov={"CRV1": "unit"})
print(f"sp.feols:              estimate {check.params['treat']:.4f}, standard error {check.std_errors['treat']:.4f}, "
      f"p = {check.pvalues['treat']:.3f}")

# %%
# Figure: The garden of this chapter as a tree.
from matplotlib.collections import LineCollection

tree_options = {
    "outcome": ["y", "y_alt", "y_rate"],
    "controls": [" ".join(CONTROLS[i] for i in c) or "none" for c in CONTROL_SETS],
    "fe": list(FIXED), "sample": list(SAMPLES),
    "outliers": ["keep", "drop beyond 3 sd"], "weights": ["none", "population"], "se_type": ["robust", "cluster"],
}
tree_counts = np.cumprod([1] + [len(v) for v in tree_options.values()])          # 1, 3, 48, ..., 4,608

def tree_path(spec):
    """Height of one specification's node after each decision."""
    node, heights = 0, [0.5]
    for (choice, options), total in zip(tree_options.items(), tree_counts[1:]):
        node = node * len(options) + options.index(spec[choice])
        heights.append((node + 0.5) / total)
    return heights

fig, ax = plt.subplots(figsize=(7.8, 3.9))
for step, options in enumerate(tree_options.values()):
    parents, children = tree_counts[step], tree_counts[step + 1]
    left = np.repeat((np.arange(parents) + 0.5) / parents, len(options))
    right = (np.arange(children) + 0.5) / children
    segments = np.stack([np.column_stack([np.full(children, step), left]),
                         np.column_stack([np.full(children, step + 1), right])], axis=1)
    ax.add_collection(LineCollection(segments, colors=MUTED, linewidths=0.6 if children < 100 else 0.2,
                                     alpha=0.6 if children < 100 else 0.25))
for spec, color, label in ((best.iloc[0], ORANGE, "smallest p"), (planned, INK, "planned")):
    heights = tree_path(spec)
    ax.plot(range(8), heights, color=color, lw=2)
    ax.text(7.08, heights[-1], label, color=color, fontsize=9, va="center")
for step, total in enumerate(tree_counts):
    ax.text(step, 1.04, f"{total:,}", ha="center", fontsize=9, color=INK)
ax.text(-0.3, 1.04, "paths", ha="right", fontsize=9, color=MUTED)
tree_names = {"fe": "fixed effects", "se_type": "standard errors"}
ax.set_xticks(np.arange(7) + 0.5)
ax.set_xticklabels([f"{tree_names.get(c, c)}\n× {len(o)}" for c, o in tree_options.items()], fontsize=8.5)
ax.tick_params(axis="x", length=0)
ax.set_yticks([])
ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False)
ax.set_xlim(-0.75, 7.9); ax.set_ylim(-0.02, 1.1)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Which choices did the work

# %%
# Figure: Share of specifications with p below 0.05 on the null panel, by each analytic choice.
dims = [("se_type", "standard errors"), ("fe", "fixed effects"), ("outcome", "outcome"),
        ("sample", "sample"), ("weights", "weights"), ("outliers", "outliers")]
fig, axes = plt.subplots(2, 3, figsize=(7.8, 4.2), sharex=True)
for ax, (col, title) in zip(axes.ravel(), dims):
    share = (grid.p < 0.05).groupby(grid[col]).mean() * 100
    ax.barh(share.index, share.values, color=ORANGE, height=0.6)
    ax.axvline(5, color=INK, ls="--", lw=0.9)
    ax.set_title(title, fontsize=9.5, color=INK, loc="left")
    ax.tick_params(axis="y", labelsize=8.5)
for ax in axes[1]:
    ax.set_xlabel("significant, per cent")
fig.tight_layout()
plt.show()

# %%
(pd.crosstab(grid.fe, grid.se_type, values=grid.p < 0.05, aggfunc="mean") * 100).round(1)

# %%
# Figure: Share of specifications with p below 0.05 on the null panel, in per cent, by fixed effects, standard errors and outcome.
from matplotlib.colors import LinearSegmentedColormap

corner = (grid.assign(significant=grid.p < 0.05)
          .pivot_table(index="fe", columns=["se_type", "outcome"], values="significant", aggfunc="mean") * 100)
corner = corner.loc[["unit + year", "unit", "region + year", "none"],
                    [(s, o) for s in ("cluster", "robust") for o in ("y", "y_alt", "y_rate")]]
fig, ax = plt.subplots(figsize=(6.8, 3.0))
ax.imshow(corner.to_numpy(), cmap=LinearSegmentedColormap.from_list("share", ["#f4f4f4", ORANGE]),
          vmin=0, vmax=corner.to_numpy().max(), aspect="auto")
for i in range(corner.shape[0]):
    for j in range(corner.shape[1]):
        ax.text(j, i, f"{corner.iat[i, j]:.0f}", ha="center", va="center", fontsize=9.5, color=INK,
                weight="bold" if corner.iat[i, j] > 5 else None)
ax.axvline(2.5, color="white", lw=4)
ax.text(1, -0.75, "clustered by unit", ha="center", fontsize=9.5, color=INK)
ax.text(4, -0.75, "robust", ha="center", fontsize=9.5, color=INK)
ax.set_xticks(range(6)); ax.set_xticklabels([outcome for _, outcome in corner.columns])
ax.set_yticks(range(4)); ax.set_yticklabels([f"FE: {fe}" for fe in corner.index])
ax.tick_params(length=0)
ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Specification curves

# %%
# Figure: Specification curve for the null panel: all 4,608 estimates of the policy effect, sorted.
curve = grid.sort_values("estimate").reset_index(drop=True)
sig = curve.p < 0.05
fig, (top, bottom) = plt.subplots(2, 1, figsize=(7.6, 5.6), sharex=True, gridspec_kw={"height_ratios": [1.5, 1]})
top.scatter(curve.index[~sig], curve.estimate[~sig], s=3, color=MUTED, alpha=0.5, label="p ≥ 0.05")
top.scatter(curve.index[sig], curve.estimate[sig], s=6, color=ORANGE, label="p < 0.05")
where = curve.index[(curve[list(PLAN)] == pd.Series(PLAN)).all(axis=1)][0]
top.scatter([where], [curve.estimate[where]], marker="D", s=46, color=INK, zorder=5, label="planned")
top.axhline(0, color=INK, lw=0.8)
top.set_ylabel("estimated effect of the policy")
top.legend(frameon=False, fontsize=8.5, loc="lower right", markerscale=1.6)

rows = [("outcome", v) for v in ("y", "y_alt", "y_rate")] + [("fe", v) for v in FIXED] + \
       [("se_type", v) for v in ("robust", "cluster")]
for i, (col, value) in enumerate(rows):
    on = curve.index[curve[col] == value]
    bottom.scatter(on, np.full(len(on), i), marker="|", s=14, lw=0.3,
                   color=[ORANGE if s else MUTED for s in sig[on]], alpha=0.7)
bottom.set_yticks(range(len(rows)))
bottom.set_yticklabels([v if c != "fe" else f"FE: {v}" for c, v in rows], fontsize=8.5)
bottom.invert_yaxis()
bottom.set_xlabel("specification, sorted by estimate")
fig.tight_layout()
plt.show()

print(f"median estimate {curve.estimate.median():.3f}; {(curve.estimate < 0).mean():.0%} negative; "
      f"{sig.mean():.1%} significant")

# %%
sc = sp.spec_curve(
    panel, y="y_rate", x="treat",
    controls=[[CONTROLS[i] for i in c] for c in CONTROL_SETS],
    fe=[[], ["unit"], ["unit", "year"], ["region", "year"]],
    subsets={"all years": None, "before 2010": panel.year < 2010, "2010 on": panel.year >= 2010},
    se_types=["hc1", "cluster"], cluster_var="unit",
)
print(f"{sc.n_specs} specifications of y_rate: median estimate {sc.median_estimate:.3f}, "
      f"{sc.share_significant:.1%} significant, {sc.share_positive:.0%} positive")
print(sc.results_df.groupby("se_type").significant.agg(["sum", "size"]).rename(columns={"sum": "significant", "size": "specifications"}))

# %% [markdown]
# *Stata:*
#
# ```stata
# * the same file, written from Python with panel.to_stata("null_panel.dta", write_index=False)
# use null_panel.dta, clear
# reghdfe y treat x1 x2, absorb(unit year) vce(cluster unit)
#
# tempname memhold
# tempfile results
# postfile `memhold' str8 outcome str14 fe str12 vce str5 sample b p using `results'
# foreach y in y y_alt y_rate {
#     foreach fe in "unit year" "region year" "unit" {
#         foreach v in "robust" "cluster unit" {
#             foreach s in "all" "late" {
#                 local cond = cond("`s'" == "late", "if year >= 2010", "")
#                 quietly reghdfe `y' treat x1 x2 `cond', absorb(`fe') vce(`v')
#                 post `memhold' ("`y'") ("`fe'") ("`v'") ("`s'") (_b[treat]) ///
#                     (2 * ttail(e(df_r), abs(_b[treat] / _se[treat])))
#             }
#         }
#     }
# }
# postclose `memhold'
# use `results', clear
# count if p < .05
# gsort p
# list in 1/6, noobs sep(0)
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# use null_panel.dta, clear
# estimates clear
# local i = 0
# foreach y in y y_alt y_rate {
#     foreach fe in "unit year" "region year" "unit" {
#         foreach v in "robust" "cluster unit" {
#             foreach s in "all" "late" {
#                 local cond = cond("`s'" == "late", "if year >= 2010", "")
#                 quietly reghdfe `y' treat x1 x2 `cond', absorb(`fe') vce(`v')
#                 estadd scalar clustered = ("`v'" == "cluster unit")
#                 estadd scalar unit_fe = strpos("`fe'", "unit") > 0
#                 estadd scalar late = ("`s'" == "late")
#                 local ++i
#                 estimates store spec`i'
#             }
#         }
#     }
# }
# speccurve, param(treat) panel(clustered unit_fe late)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
#
# panel <- as.data.frame(read_dta("null_panel.dta"))
# feols(y ~ treat + x1 + x2 | unit + year, data = panel, cluster = ~unit)
#
# specs <- expand.grid(outcome = c("y", "y_alt", "y_rate"),
#                      fe = c("unit + year", "region + year", "unit"),
#                      vcov = c("hetero", "cluster"), sample = c("all", "late"),
#                      stringsAsFactors = FALSE)
# fits <- lapply(seq_len(nrow(specs)), function(i) with(specs[i, ], feols(
#   as.formula(paste(outcome, "~ treat + x1 + x2 |", fe)),
#   data = if (sample == "late") subset(panel, year >= 2010) else panel,
#   vcov = if (vcov == "cluster") ~unit else "hetero")))
# specs$b <- sapply(fits, function(m) coef(m)[["treat"]])
# specs$p <- sapply(fits, function(m) pvalue(m)[["treat"]])
# sum(specs$p < 0.05)
# head(specs[order(specs$p), ], 6)
# ```

# %% [markdown]
# ## Honest p-values after a search

# %%
histories = panel.pivot(index="unit", columns="year", values="treat").to_numpy()    # 60 units by 20 years
row_unit, row_year = panel.unit.to_numpy(), panel.year.to_numpy() - panel.year.min()

def reshuffled(r):
    """Treatment column after dealing whole histories out to units at random."""
    return histories[r.permutation(len(histories))][row_unit, row_year]

def summarize(rows):
    est, p = np.array([x[0] for x in rows]), np.array([x[2] for x in rows])
    return {"smallest p": p.min(), "share significant": (p < 0.05).mean(), "median estimate": np.median(est)}

r = np.random.default_rng(31)
null = pd.DataFrame([summarize(run_search(frames, reshuffled(r))) for _ in range(200)])
observed = summarize(run_search(frames, panel.treat.to_numpy()))

print(f"reshuffled datasets in which the search finds p < 0.05: {(null['smallest p'] < 0.05).mean():.1%}")
print(f"typical smallest p in a reshuffled dataset: {null['smallest p'].median():.4f}")
print(f"smallest p in the real data: {observed['smallest p']:.4f}")
print(f"honest p-value of the search: {(null['smallest p'] <= observed['smallest p']).mean():.2f}")

# %%
# Figure: What the search reports when there is nothing to find.
fig, ax = plt.subplots(figsize=(6.6, 3.2))
logs = np.log10(null["smallest p"].clip(lower=1e-8))
ax.hist(logs, bins=np.log10(0.05) + np.arange(-27, 2) * 0.25, color=MUTED, alpha=0.55)    # a bin edge at 0.05
ax.axvline(np.log10(observed["smallest p"]), color=ORANGE, lw=2.2)
ax.axvline(np.log10(0.05), color=INK, ls="--", lw=1)
ax.text(np.log10(observed["smallest p"]) - 0.1, ax.get_ylim()[1] * 0.92, "real data", color=ORANGE, ha="right", fontsize=9)
ax.text(np.log10(0.05) - 0.1, ax.get_ylim()[1] * 0.78, "0.05", color=INK, ha="right", fontsize=9)
ax.set_xticks(range(-8, 0, 1))
ax.set_xticklabels([f"$10^{{{k}}}$" for k in range(-8, 0, 1)])
ax.set_xlabel("smallest p-value found by the search")
ax.set_ylabel("reshuffled datasets")
fig.tight_layout()
plt.show()

# %%
tests = pd.DataFrame({
    "real data": observed,
    "reshuffled, median": null.median(),
    "honest p": {
        "smallest p": (null["smallest p"] <= observed["smallest p"]).mean(),
        "share significant": (null["share significant"] >= observed["share significant"]).mean(),
        "median estimate": (null["median estimate"].abs() >= abs(observed["median estimate"])).mean(),
    },
}).round(4)
tests

# %% [markdown]
# ### Does the honest procedure still find real effects?

# %%
with_effect = panel.copy()
for col in ("y", "y_alt", "y_rate"):
    with_effect[col] = with_effect[col] + 0.3 * with_effect.treat
frames_fx = build_frames(with_effect)

fx = pd.DataFrame(run_search(frames_fx, with_effect.treat.to_numpy()), columns=["estimate", "se", "p", "c", "se_type"])
null_fx = np.array([min(x[2] for x in run_search(frames_fx, reshuffled(r))) for _ in range(200)])
plan_fx = sp.feols("y ~ treat + x1 + x2 | unit + year", data=with_effect, vcov={"CRV1": "unit"})

print(f"planned specification: estimate {plan_fx.params['treat']:.3f}, p = {plan_fx.pvalues['treat']:.5f}")
print(f"search: {(fx.p < 0.05).mean():.0%} of specifications significant, median estimate {fx.estimate.median():.3f}, "
      f"smallest p = {fx.p.min():.1e}")
beaten = int((null_fx <= fx.p.min()).sum())
print(f"reshuffled datasets in which the search does as well: {beaten} of {len(null_fx)}")

# %%
# Figure: The same search against its own null distribution, without an effect and with one.
fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.0), sharex=True, sharey=True)
for ax, title, shuffled, seen in ((axes[0], "true effect 0", null["smallest p"].to_numpy(), observed["smallest p"]),
                                  (axes[1], "true effect 0.3", null_fx, fx.p.min())):
    ax.hist(np.log10(shuffled), bins=np.arange(-13, 0.01, 0.5), color=MUTED, alpha=0.55)
    ax.axvline(np.log10(seen), color=ORANGE, lw=2.2)
    ax.set_title(title, fontsize=9.5, color=INK, loc="left")
    ax.set_xlabel("smallest p-value found by the search")
    ax.text(-10.8, 43, f"reshuffled datasets that\ndo as well: {(shuffled <= seen).sum()} of {len(shuffled)}", fontsize=8.5, color=INK, va="top")
    ax.text(np.log10(seen) + 0.2, 45.5, "the data", fontsize=8.5, color=ORANGE, va="center")
axes[0].set_ylim(0, 47)
axes[0].set_xticks(range(-12, 1, 3)); axes[0].set_xticklabels([f"$10^{{{k}}}$" for k in range(-12, 1, 3)])
axes[0].set_ylabel("reshuffled datasets")
fig.tight_layout()
plt.show()

for name, shuffled, seen in (("no effect", null["smallest p"], observed["smallest p"]), ("effect 0.3", null_fx, fx.p.min())):
    print(f"{name:>10}: the data {seen:.1e}; reshuffled, median {np.median(shuffled):.1e}, smallest {np.min(shuffled):.1e}")

# %% [markdown]
# ### Cheaper corrections, and what they assume

# %%
p_all = grid.p.to_numpy()
adj = pd.DataFrame({
    "smallest p after adjustment": {m: sp.adjust_pvalues(p_all, method=m).min() for m in ("bonferroni", "holm", "bh")},
    "specifications below 0.05": {m: int((sp.adjust_pvalues(p_all, method=m) < 0.05).sum()) for m in ("bonferroni", "holm", "bh")},
})
adj.round(3)


# %%
def cluster_t(frame, outcome, ids):
    """Coefficient on treat and its unit-clustered standard error."""
    X = np.column_stack([np.ones(len(frame)), frame[["treat", "x1", "x2"]].to_numpy()])
    y = frame[outcome].to_numpy()
    bread = np.linalg.inv(X.T @ X)
    beta = bread @ X.T @ y
    scores = pd.DataFrame(X * (y - X @ beta)[:, None]).groupby(ids).sum().to_numpy()
    G, (n, k) = len(scores), X.shape
    V = bread @ scores.T @ scores @ bread * G / (G - 1) * (n - 1) / (n - k)
    return beta[1], np.sqrt(V[1, 1])

def romano_wolf(frame, outcomes, n_boot=1000, seed=31):
    r = np.random.default_rng(seed)
    unit = frame.unit.to_numpy()
    b, se = np.array([cluster_t(frame, o, unit) for o in outcomes]).T
    rows = {u: np.flatnonzero(unit == u) for u in np.unique(unit)}
    units = np.array(list(rows))
    tstar = np.empty((n_boot, len(outcomes)))
    for i in range(n_boot):
        draw = r.choice(units, size=len(units))                 # resample whole units
        boot = frame.iloc[np.concatenate([rows[u] for u in draw])]
        new_id = np.repeat(np.arange(len(draw)), [len(rows[u]) for u in draw])   # a unit drawn twice is two clusters
        bs, ses = np.array([cluster_t(boot, o, new_id) for o in outcomes]).T
        tstar[i] = np.abs((bs - b) / ses)                       # centred at the estimate: the null holds in the bootstrap
    t = np.abs(b / se)
    order = np.argsort(-t)                                      # step down from the largest statistic
    adjusted, running = np.empty(len(outcomes)), 0.0
    for step, j in enumerate(order):
        p = (1 + (tstar[:, order[step:]].max(axis=1) >= t[j]).sum()) / (n_boot + 1)
        running = max(running, p)
        adjusted[j] = running
    p_raw = 2 * stats.t.sf(t, len(units) - 1)
    return pd.DataFrame({"estimate": b, "s.e.": se, "p": p_raw, "Bonferroni": np.minimum(1, p_raw * len(outcomes)),
                         "Romano–Wolf": adjusted}, index=outcomes)

romano_wolf(panel, ["y", "y_alt", "y_rate"]).round(3)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# print(romano_wolf(panel, ["y", "y_alt", "y_rate"]).round(3).to_string())
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# use null_panel.dta, clear
# rwolf y y_alt y_rate, indepvar(treat) controls(x1 x2) vce(cluster unit) cluster(unit) reps(1000) seed(31)
# ```

# %% [markdown]
# *R:*
#
# ```r
# outcomes <- c("y", "y_alt", "y_rate")
# fit <- function(d, id) lapply(outcomes, function(o)
#   feols(as.formula(paste(o, "~ treat + x1 + x2")), data = d, cluster = id))
# b <- function(fits) sapply(fits, function(m) coef(m)[["treat"]])
# s <- function(fits) sapply(fits, function(m) se(m)[["treat"]])
#
# panel$id <- panel$unit
# real <- fit(panel, ~id)
# t_real <- abs(b(real) / s(real))
#
# # 1,000 resamples of whole units; a unit drawn twice becomes two clusters
# rows <- split(seq_len(nrow(panel)), panel$unit)
# set.seed(31)
# t_boot <- replicate(1000, {
#   draw <- rows[sample(length(rows), replace = TRUE)]
#   d <- panel[unlist(draw), ]
#   d$id <- rep(seq_along(draw), lengths(draw))
#   boot <- fit(d, ~id)
#   abs((b(boot) - b(real)) / s(boot))
# })
#
# # step down from the largest statistic
# adjusted <- numeric(3); running <- 0; left <- order(-t_real)
# while (length(left)) {
#   j <- left[1]
#   top <- apply(t_boot[left, , drop = FALSE], 2, max)
#   running <- max(running, (1 + sum(top >= t_real[j])) / 1001)
#   adjusted[j] <- running
#   left <- left[-1]
# }
# data.frame(outcome = outcomes, p = sapply(real, function(m) pvalue(m)[["treat"]]),
#            romano_wolf = adjusted)
# ```

# %% [markdown]
# ## Pre-registration and design cards as guardrails

# %% [markdown]
# ### One specification, written down first

# %%
question = sp.causal_question(
    treatment="treat", outcome="y", estimand="ATT", design="did",
    time_structure="panel", time="year", id="unit", covariates=["x1", "x2"],
    population="all 60 units, 2000 to 2019",
    notes="Two-way fixed effects (unit, year); standard errors clustered by unit; no weights; no trimming.",
)
plan_file = os.path.join(tempfile.mkdtemp(), "plan.yaml")
sp.preregister(question, plan_file, note="Written before any outcome regression was run.")
print(open(plan_file).read())

# %%
plan = sp.load_preregister(plan_file)
formula = f"{plan.outcome} ~ {plan.treatment} + {' + '.join(plan.covariates)} | {plan.id} + {plan.time}"
fit = sp.feols(formula, data=panel, vcov={"CRV1": plan.id})
print(formula)
print(f"estimate {fit.params['treat']:.3f}, standard error {fit.std_errors['treat']:.3f}, p = {fit.pvalues['treat']:.2f}")

# %% [markdown]
# ### A design card: the garden, drawn in advance

# %%
card = {
    "outcomes": ["y", "y_alt", "y_rate"],
    "controls": "any subset of x1, x2, x3, x4",
    "fixed_effects": [[], ["unit"], ["unit", "year"], ["region", "year"]],
    "samples": ["all years", "before 2010", "2010 on"],
    "outliers": ["keep", "drop beyond 3 sd"],
    "weights": [None, "pop"],
    "standard_errors": ["robust", "cluster by unit"],
    "planned": PLAN,
    "null_scheme": "reshuffle treatment histories across units",
}
sizes = {"outcomes": 3, "controls": 2 ** 4, "fixed_effects": 4, "samples": 3, "outliers": 2, "weights": 2, "standard_errors": 2}
print("specifications on the card:", int(np.prod(list(sizes.values()))))

# %% [markdown]
# ### The software can count for you

# %%
sp.reset_spec_counter()
for controls in (["x1"], ["x1", "x2"], ["x1", "x2", "x3"], ["x1", "x3"], ["x2", "x4"], ["x1", "x2", "x3", "x4"]):
    last = sp.feols(f"y_rate ~ treat + {' + '.join(controls)} | region + year", data=panel)
for v in last.violations():
    if v["test"] == "specification_search":
        print(v["message"])
        print("\nsuggested:", v["recovery_hint"])

# %% [markdown]
# ## Prompts that invite p-hacking, and prompts that prevent it

# %% [markdown]
# ### What to check in a report

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: count the garden
#
# A study of a training programme leaves these choices open: two outcomes
# (earnings, employment), three sets of controls, two samples (everyone, or
# those under 40) and two kinds of standard error.
#
# \(a\) How many specifications are there? (b) If their tests were
# independent and the programme did nothing, what would be the chance that at
# least one has $p < 0.05$? (c) In [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/31-forking-paths.html#fig-fork-ladder), 36 paths gave a chance
# of 32 per cent. How many independent tests give the same chance? Why is the
# number so much smaller than 36, and why is it no comfort?

# %% [markdown]
# ### By hand: three corrections
#
# A protocol names five outcomes, and all five are reported. Their p-values
# are 0.004, 0.012, 0.020, 0.030 and 0.25.
#
# \(a\) Compute the Bonferroni, Holm and Benjamini–Hochberg adjusted
# p-values. How many outcomes are below 0.05 under each? (b) The three
# procedures disagree. What does each one promise? (c) A colleague says that
# the first outcome's 0.004 was the best of 20 specifications. Which of the
# three corrections deals with that?

# %% [markdown]
# ### Concept: only one regression was run
#
# In each case the analyst reports a single regression with a single p-value.
# Say whether that p-value means what it claims, and why.
#
# (a) Before estimating, the analyst plots the outcome by year, sees that the
# years before 2010 are noisy, drops them, and runs one regression.
#
# (b) The data dictionary says that the outcome was redefined in 2010. The
# analyst reads this before opening the outcome data, keeps 2010 onward, and
# runs one regression.
#
# (c) The analyst registers one specification, runs it and reports it as the
# headline. Twenty further specifications follow in an appendix marked
# exploratory.
#
# (d) The analyst runs all 4,608 specifications of this chapter and reports
# the specification curve with its median, and no headline specification.
#
# (e) A second team reads a paper whose headline came from a search like the
# one in this chapter. It collects the same variables for 60 new units and
# runs the paper's headline specification once.

# %% [markdown]
# ### Compute: audit the headline's neighbourhood
#
# The paragraph written from the first row of the search said that the result
# "is robust to the choice of control variables". Using `grid`, take the
# specification with the smallest p-value and find every specification that
# differs from it in exactly one of the seven choices. For each choice, report
# how many alternatives there are, how many have $p < 0.05$, and their
# smallest and largest p-values.
#
# \(a\) Is the sentence about controls true? (b) Which single changes remove
# the result? (c) What should a robustness table contain before the word
# "robust" is allowed?

# %%
CHOICES = ["outcome", "sample", "outliers", "weights", "fe", "controls", "se_type"]
headline = grid.sort_values("p").iloc[0]

def one_step_away(choice):
    """Specifications that differ from the headline in this one choice and in nothing else."""
    others = [c for c in CHOICES if c != choice]
    return grid[(grid[others] == headline[others]).all(axis=1) & (grid[choice] != headline[choice])]

audit = pd.DataFrame({c: {"alternatives": len(n), "with p < 0.05": int((n.p < 0.05).sum()),
                          "smallest p": n.p.min(), "largest p": n.p.max()}
                      for c in CHOICES for n in [one_step_away(c)]}).T
audit.astype({"alternatives": int, "with p < 0.05": int}).round(4)

# %%
for choice in ("outcome", "sample", "fe", "se_type"):
    print(one_step_away(choice)[[choice, "estimate", "se", "p"]].round(3).to_string(index=False), "\n")

# %% [markdown]
# ### Compute: strike the weak options, then price the search again
#
# The chapter said that a reader of the design card would have struck out
# robust standard errors. Draw 100 reshuffled treatment histories with your
# own generator and keep all 4,608 p-values from each. Then price three
# searches from the same draws: the card as written; the card with clustered
# standard errors only; and the card with clustered standard errors and unit
# and year fixed effects only. For each, report the number of specifications,
# the smallest p-value in the real data, the share of all reshuffled tests
# with $p < 0.05$, the share of reshuffled datasets in which the search finds
# some $p < 0.05$, and the honest p-value.
#
# \(a\) Does striking the weak options make each test valid? (b) Does it make
# the search safe?

# %%
rng_card = np.random.default_rng(3105)
p_real = grid.p.to_numpy()
p_null = np.array([[x[2] for x in run_search(frames, reshuffled(rng_card))] for _ in range(100)])   # 100 by 4,608

cards = {
    "the card as written": np.ones(len(grid), bool),
    "clustered errors only": (grid.se_type == "cluster").to_numpy(),
    "clustered, unit and year effects": ((grid.se_type == "cluster") & (grid.fe == "unit + year")).to_numpy(),
}
priced = pd.DataFrame({name: {
    "specifications": on.sum(),
    "smallest p, real data": p_real[on].min(),
    "single tests with p < 0.05": (p_null[:, on] < 0.05).mean(),
    "searches that find p < 0.05": (p_null[:, on].min(axis=1) < 0.05).mean(),
    "honest p": (p_null[:, on].min(axis=1) <= p_real[on].min()).mean(),
} for name, on in cards.items()}).T
priced.astype({"specifications": int}).round(4)

# %% [markdown]
# ### Compute: reshuffle the wrong thing
#
# The chapter warned that shuffling the 1,200 rows of the treatment column,
# in place of dealing out whole unit histories, would make the honest p-value
# too small. Check it. Run the full search on 60 datasets in which the
# treatment column is permuted row by row, and compare the smallest p-values
# with those from `p_null` in [Exercise](https://brycewang-stanford.github.io/statspai-book/chapters/31-forking-paths.html#exr-fork-card). Also compute, for the real
# treatment and for one draw of each scheme, the correlation between a unit's
# treatment this year and last year. Which feature of the data did the row
# shuffle destroy, and why does that make the real result look better than it
# is?

# %%
rng_rows = np.random.default_rng(3106)
treat_real = panel.treat.to_numpy()
by_row = np.array([min(x[2] for x in run_search(frames, rng_rows.permutation(treat_real))) for _ in range(60)])
by_history = p_null.min(axis=1)

def lag1(t):
    """Correlation between a unit's treatment this year and last year."""
    h = pd.DataFrame({"unit": panel.unit, "t": t})
    return h.t.corr(h.groupby("unit").t.shift())

print(f"treatment this year and last year, correlation: real {lag1(treat_real):.2f}, "
      f"histories reshuffled {lag1(reshuffled(rng_rows)):.2f}, rows shuffled {lag1(rng_rows.permutation(treat_real)):.2f}")
for name, v in {"histories reshuffled": by_history, "rows shuffled": by_row}.items():
    print(f"{name:>21}: typical smallest p {np.median(v):.4f}, search finds p < 0.05 in {(v < 0.05).mean():.0%}, "
          f"honest p of the real search {(v <= p_real.min()).mean():.2f}")

# %% [markdown]
# ### Simulation: one test, chosen after a look
#
# An experiment has 50 people in each arm and two measures of the outcome,
# each with variance 1 and with correlation $\rho$ between them. The
# treatment affects neither. The analyst computes the raw difference in means
# for both, sees that one gap is larger, decides that this measure is "the
# cleaner one", and runs a single t-test on it. Simulate 20,000 such
# experiments for $\rho = 0$, 0.5 and 0.9. Report how often the planned test
# on the first measure gives $p < 0.05$, how often the chosen test does, and
# how often the chosen test gives $p < 0.01$. Only one test is ever run. Where
# did the second one come from?

# %%
rng_look = np.random.default_rng(3107)
n_arm, n_sim = 50, 20000

def one_look(rho):
    """Two measures with correlation rho, no effect on either; test the one whose raw gap is larger."""
    L = np.linalg.cholesky([[1, rho], [rho, 1]])
    y = rng_look.normal(size=(n_sim, 2 * n_arm, 2)) @ L.T
    p = stats.ttest_ind(y[:, :n_arm], y[:, n_arm:], axis=1).pvalue          # n_sim by 2
    gap = np.abs(y[:, :n_arm].mean(axis=1) - y[:, n_arm:].mean(axis=1))
    chosen = p[np.arange(n_sim), gap.argmax(axis=1)]
    return {"planned measure, p < 0.05": (p[:, 0] < 0.05).mean(),
            "chosen measure, p < 0.05": (chosen < 0.05).mean(), "chosen measure, p < 0.01": (chosen < 0.01).mean()}

pd.DataFrame({rho: one_look(rho) for rho in (0.0, 0.5, 0.9)}).T.rename_axis("correlation of the measures").round(3)

# %% [markdown]
# ### Agent: review a robustness report
#
# You ask a coding agent to "estimate the effect of the policy on the outcome
# and check robustness" on the panel of this chapter. It returns this.
#
# > The policy reduces the outcome rate by 0.30 (standard error 0.09,
# > p < 0.001). I use the rate because the level is skewed, and the years
# > from 2010 because earlier measurement is noisier. The model has region
# > and year fixed effects and population weights. The result is robust: it
# > is significant in all 16 combinations of the control variables, and it
# > remains significant after a Bonferroni correction for those 16 tests
# > (p = 0.013). Results for the other two outcome measures were not
# > significant and are omitted for brevity.
#
# Find six problems, using what you know about this dataset. Then write the
# instruction you would have given at the start.
