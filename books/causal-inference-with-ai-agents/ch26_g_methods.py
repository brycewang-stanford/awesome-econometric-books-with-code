# %% [markdown]
# # Chapter 26. Time-Varying Treatments and G-Methods
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Time-Varying Treatments and G-Methods](https://brycewang-stanford.github.io/statspai-book/chapters/26-g-methods.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/26-g-methods.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import pandas as pd
# import statspai as sp
#
# # drug first, symptoms, drug later, patients, mean score
# rows = [(0, 0, 0, 64, 57), (0, 0, 1, 16, 62), (0, 1, 0, 24, 42), (0, 1, 1, 96, 47),
#         (1, 0, 0, 96, 59), (1, 0, 1, 24, 64), (1, 1, 0, 16, 44), (1, 1, 1, 64, 49)]
# d = pd.DataFrame(rows, columns=["A0", "L1", "A1", "n", "Y"])
# d = d.loc[d.index.repeat(d.n)].assign(id=range(400))     # one row per patient
#
# reg = sp.regress("Y ~ A0 + A1 + L1", d).params
# always, never = [sp.gformula.ice(
#     d, id_col="id", time_col="id", treatment_cols=["A0", "A1"], outcome_col="Y",
#     confounder_cols=[[], ["L1"]], treatment_strategy=s).value for s in ([1, 1], [0, 0])]
# print(f"regression  {reg['A0'] + reg['A1']:.1f}")
# print(f"g-formula   {always:.1f} - {never:.1f} = {always - never:.1f}")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN, FAINT = "#2a9d6f", "#c9ccd3"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})


def draw_dag(ax, pos, edges, styles=None, boxed=(), latent=(), bend=None, title=None):
    """Draw a causal graph. `styles` maps an edge to (colour, width, dash)."""
    styles, bend = styles or {}, bend or {}
    ax.set_xlim(-0.45, 3.65)
    ax.set_ylim(-0.75, 1.85)
    ax.axis("off")
    ax.set_title(title or "", fontsize=10, loc="left", color=INK)
    patches = {}
    for name, (x, y) in pos.items():
        square = name in boxed
        patches[name] = FancyBboxPatch(
            (x - 0.2, y - 0.14), 0.4, 0.28,
            boxstyle="square,pad=0.02" if square else "round,pad=0.02,rounding_size=0.1",
            facecolor="white", edgecolor=INK if square else "#bbbbbb",
            linewidth=1.6 if square else 1,
            linestyle=(0, (3, 2)) if name in latent else "-", zorder=2)
        ax.add_patch(patches[name])
        ax.text(x, y, name, ha="center", va="center", fontsize=10,
                color=MUTED if name in latent else INK, zorder=3)
    for a, b in edges:
        colour, lw, dash = styles.get((a, b), (MUTED, 1.2, "-"))
        ax.add_patch(FancyArrowPatch(
            pos[a], pos[b], patchA=patches[a], patchB=patches[b], arrowstyle="-|>",
            mutation_scale=13, color=colour, linewidth=lw, linestyle=dash, shrinkA=2,
            shrinkB=2, zorder=1, connectionstyle=f"arc3,rad={bend.get((a, b), 0)}"))


# %% [markdown]
# ## The question: what if everyone had stayed on treatment throughout follow-up?

# %%
cells = []
for a0 in (0, 1):
    for u in (0, 1):
        for l1 in (0, 1):
            for a1 in (0, 1):
                p_l = 0.4 + 0.4 * u - 0.2 * a0          # rule 2
                p_a = 0.2 + 0.6 * l1                    # rule 3
                n = 100 * (p_l if l1 else 1 - p_l) * (p_a if a1 else 1 - p_a)
                cells.append((a0, u, l1, a1, round(n)))
clinic = pd.DataFrame(cells, columns=["A0", "U", "L1", "A1", "n"])
clinic = clinic.loc[clinic.index.repeat(clinic.n)].drop(columns="n").reset_index(drop=True)
clinic["Y"] = 60 + 3 * clinic.A0 + 5 * clinic.A1 - 10 * clinic.L1 - 12 * clinic.U   # rule 4
clinic["id"] = np.arange(len(clinic))

tree = clinic.groupby(["A0", "L1", "A1"]).Y.agg(n="size", mean="mean").reset_index()
tree


# %%
# Figure: The 400 patients in the order of events: drug or not at month 0, symptoms or not at month 6, drug or not from month 6.
def draw_tree(ax, table, count="n", fmt="{:.0f}"):
    """The 2 x 2 x 2 tree of month-0 treatment, month-6 symptoms, month-6 treatment."""
    scale = 9 / table[count].sum()
    leaves = {(1, 0, 1): 7, (1, 0, 0): 6, (1, 1, 1): 5, (1, 1, 0): 4,
              (0, 0, 1): 3, (0, 0, 0): 2, (0, 1, 1): 1, (0, 1, 0): 0}
    at = {(a0, l1): np.mean([leaves[a0, l1, 0], leaves[a0, l1, 1]]) for a0 in (0, 1) for l1 in (0, 1)}
    at.update({(a0,): np.mean([at[a0, 0], at[a0, 1]]) for a0 in (0, 1)})
    at[()] = 3.5
    size = lambda *key: table[(table[["A0", "L1", "A1"]].to_numpy()[:, :len(key)] == key).all(1)][count].sum()
    for key, y in {**at, **leaves}.items():
        if not key:
            continue
        level, last = len(key), key[-1]
        colour = MUTED if level == 2 else (BLUE if last else ORANGE)
        ax.plot([level - 1, level], [at[key[:-1]], y], color=colour, lw=max(0.8, scale * size(*key)),
                alpha=0.55, solid_capstyle="round")
        word = [("no drug", "drug"), ("no symptoms", "symptoms"), ("no drug", "drug")][level - 1][last]
        label = f"{word}: " + fmt.format(size(*key))
        if level == 3:
            mean = table[(table[["A0", "L1", "A1"]].to_numpy() == key).all(1)]["mean"].iloc[0]
            ax.text(3.08, y, label, va="center", fontsize=9, color=colour)
            ax.text(3.95, y, f"mean score {mean:.0f}", va="center", fontsize=9, color=INK)
        else:
            up = y > at[key[:-1]]
            ax.text(level - 0.04, y + (0.2 if up else -0.2), label, ha="right",
                    va="bottom" if up else "top", fontsize=9, color=INK if level == 2 else colour)
    ax.text(-0.05, 3.5, fmt.format(table[count].sum()), ha="right", va="center", fontsize=10, color=INK)
    for x, head in enumerate(["month 0", "month 6 visit", "from month 6", "month 12"]):
        ax.text(x + 0.5 if x < 3 else 3.95, 7.95, head, ha="center" if x < 3 else "left", fontsize=9, color=MUTED)
    ax.set_xlim(-0.45, 5.1)
    ax.set_ylim(-0.4, 8.2)
    ax.axis("off")

fig, ax = plt.subplots(figsize=(7.5, 4.3))
draw_tree(ax, tree)
fig.tight_layout()
plt.show()

# %%
truth = {(a0, a1): 60 + 3 * a0 + 5 * a1 - 10 * (0.6 - 0.2 * a0) - 12 * 0.5
         for a0 in (0, 1) for a1 in (0, 1)}
pd.Series(truth).unstack().rename_axis(index="A0", columns="A1")

# %%
always = clinic[(clinic.A0 == 1) & (clinic.A1 == 1)]
never = clinic[(clinic.A0 == 0) & (clinic.A1 == 0)]
print(f"always treated: {len(always)} patients, mean score {always.Y.mean():.2f}")
print(f"never treated : {len(never)} patients, mean score {never.Y.mean():.2f}")
print(f"difference    : {always.Y.mean() - never.Y.mean():.2f}   (truth {truth[1, 1] - truth[0, 0]:.0f})")

# %% [markdown]
# ## The target trial: a sequentially randomized trial

# %% [markdown]
# ## What replaces randomization: sequential exchangeability, under treatment-confounder feedback

# %% [markdown]
# ### The assumption, one visit at a time

# %% [markdown]
# ### A covariate with two roles

# %%
# Figure: The clinic as a graph, drawn twice.
pos = {"A0": (0, 0), "L1": (1.05, 0.85), "A1": (2.1, 0), "Y": (3.2, 0), "U": (2.3, 1.6)}
edges = [("A0", "L1"), ("L1", "A1"), ("A1", "Y"), ("A0", "Y"), ("L1", "Y"), ("U", "L1"), ("U", "Y")]
bend = {("A0", "Y"): 0.42, ("L1", "Y"): -0.12}
open_path, cut = (ORANGE, 2.2, "-"), (BLUE, 2.2, (0, (4, 2)))

fig, axes = plt.subplots(1, 2, figsize=(7.5, 2.9))
draw_dag(axes[0], pos, edges, latent=("U",), bend=bend, title="Not adjusting for symptoms",
         styles={("L1", "A1"): open_path, ("L1", "Y"): open_path, ("U", "L1"): open_path, ("U", "Y"): open_path})
draw_dag(axes[1], pos, edges, latent=("U",), bend=bend, boxed=("L1",), title="Adjusting for symptoms",
         styles={("A0", "L1"): cut, ("L1", "Y"): cut, ("U", "L1"): open_path, ("U", "Y"): open_path})
fig.tight_layout()
plt.show()

# %%
no_adjust = sp.regress("Y ~ A0 + A1", clinic).params
print(no_adjust.round(2).to_string())

# %%
adjust = sp.regress("Y ~ A0 + A1 + L1", clinic).params
print(adjust.round(2).to_string())

# %%
(clinic.groupby(["L1", "A0"]).U.mean().unstack().round(3)
 .rename_axis(index="symptoms at month 6", columns="drug at month 0"))


# %% [markdown]
# ## Doing it by hand: the g-formula on a two-period example

# %% [markdown]
# ### Standardize over symptoms as they would be under each strategy

# %%
def g_formula(data, a0, a1):
    """Mean outcome if everyone followed (a0, a1): standardize over L1 as it is under a0."""
    arm = data[data.A0 == a0]
    share = arm.L1.value_counts(normalize=True)                      # P(L1 = l | A0 = a0)
    cell_mean = arm[arm.A1 == a1].groupby("L1").Y.mean()             # E[Y | a0, l, a1]
    return float((cell_mean * share).sum())

by_hand = pd.Series({s: g_formula(clinic, *s) for s in truth}).unstack()
by_hand.rename_axis(index="A0", columns="A1")

# %%
# Figure: Mean score against the share of patients with symptoms at month 6.
fig, ax = plt.subplots(figsize=(7, 3.5))
line = {a: [clinic[(clinic.A0 == a) & (clinic.A1 == a) & (clinic.L1 == l)].Y.mean() for l in (0, 1)] for a in (0, 1)}
own = {a: clinic[clinic.A0 == a].L1.mean() for a in (0, 1)}
height = lambda a, share: (1 - share) * line[a][0] + share * line[a][1]
for a, colour, word in [(1, BLUE, "always treat"), (0, ORANGE, "never treat")]:
    ax.plot([0, 1], line[a], color=colour, lw=2)
    ax.scatter([0.5], [height(a, 0.5)], s=50, facecolor="white", edgecolor=colour, lw=1.6, zorder=3)
    ax.scatter([own[a]], [height(a, own[a])], s=60, color=colour, zorder=3)
    ax.plot([-0.02, own[a]], [height(a, own[a])] * 2, color=colour, lw=1, ls=(0, (4, 3)))
    ax.text(0.015, line[a][0] + (1 if a else -3.4), f"{line[a][0]:.0f}", color=colour, fontsize=9)
    ax.text(1.015, line[a][1], f"{line[a][1]:.0f}  {word}", color=colour, fontsize=9, va="center")
ax.plot([0.5, 0.5], [height(0, 0.5) + 0.7, height(1, 0.5) - 0.7], color=MUTED, lw=1.3)
ax.text(0.515, 53, "7", color=MUTED, fontsize=10, va="center")
ax.annotate("", xy=(-0.02, height(1, own[1])), xytext=(-0.02, height(0, own[0])),
            arrowprops=dict(arrowstyle="<|-|>", color=INK, lw=1.3, shrinkA=0, shrinkB=0))
ax.text(-0.035, 53, "10", color=INK, fontsize=11, weight="bold", ha="right", va="center")
ax.set_xlim(-0.1, 1.22)
ax.set_ylim(40, 66)
ax.set_xticks([0, 0.4, 0.5, 0.6, 1])
ax.set_xlabel("share of patients with symptoms at month 6")
ax.set_ylabel("mean score")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Weights: a population in which doctors ignore symptoms

# %%
p_a0 = clinic.A0.mean()
p_a1 = clinic.groupby(["A0", "L1"]).A1.transform("mean")           # P(A1 = 1 | A0, L1)
clinic["w"] = 1 / (np.where(clinic.A0 == 1, p_a0, 1 - p_a0) * np.where(clinic.A1 == 1, p_a1, 1 - p_a1))

pseudo = clinic.groupby(["A0", "L1", "A1"]).agg(n=("Y", "size"), weight=("w", "first"),
                                                 weighted_n=("w", "sum"), mean=("Y", "mean")).reset_index()
pseudo

# %%
# Figure: The pseudo-population: the same tree with every patient counted by their weight.
fig, ax = plt.subplots(figsize=(7.5, 4.3))
draw_tree(ax, pseudo, count="weighted_n", fmt="{:,.0f}")
fig.tight_layout()
plt.show()

# %%
weighted_mean = lambda g: np.average(g.Y, weights=g.w)
print(f"always treated, weighted: {weighted_mean(clinic.loc[always.index]):.2f}")
print(f"never treated, weighted : {weighted_mean(clinic.loc[never.index]):.2f}")
print(sp.regress("Y ~ A0 + A1", clinic, weights="w").params.round(2).to_string())


# %% [markdown]
# ### G-estimation: remove the effect and check that nothing is left

# %%
def leftover(psi1):
    """Association of H1 = Y - psi1*A1 with A1, among patients with the same A0 and L1."""
    return sp.regress("H1 ~ A1 + A0 + L1", clinic.assign(H1=clinic.Y - psi1 * clinic.A1)).params["A1"]

print("psi1 tried:", {psi: round(float(leftover(psi)), 2) for psi in (0, 3, 5, 7)})
H1 = clinic.Y - 5 * clinic.A1
psi0 = H1[clinic.A0 == 1].mean() - H1[clinic.A0 == 0].mean()
print(f"psi1 = 5; then psi0 = {psi0:.2f}; treatment throughout: {5 + psi0:.2f}")

# %%
# Figure: G-estimation in two subtractions.
steps = [("score Y", clinic.Y), ("$H_1$ = Y less 5 for the\ndrug from month 6", H1),
         ("$H_0$ = $H_1$ less 5 for the\ndrug at month 0", H1 - psi0 * clinic.A0)]
fig, axes = plt.subplots(1, 3, figsize=(7.5, 3.4), sharey=True)
for ax, (title, score) in zip(axes, steps):
    d = clinic.assign(score=score)
    cells = d.groupby(["A0", "L1", "A1"]).score.mean()
    for a0 in (0, 1):
        for l1 in (0, 1):
            x = 2.4 * a0 + l1
            ax.scatter(x, cells[a0, l1, 0], s=95, facecolor="none", edgecolor=ORANGE, lw=1.8, zorder=3)
            ax.scatter(x, cells[a0, l1, 1], s=32, color=BLUE, zorder=4)
        if title != "score Y":
            mean = d[d.A0 == a0].score.mean()
            ax.plot([2.4 * a0 - 0.35, 2.4 * a0 + 1.35], [mean, mean], color=INK, lw=1.6)
            ax.text(2.4 * a0 + 0.5, mean + 0.6, f"{mean:.0f}", ha="center", va="bottom", color=INK, fontsize=9)
    ax.set_title(title, fontsize=9.5, loc="left", color=INK)
    ax.set_xlim(-0.6, 4)
    ax.set_xticks([0, 1, 2.4, 3.4], ["no\nsymp.", "symp.", "no\nsymp.", "symp."], fontsize=8)
    for a0, word in [(0, "no early drug"), (1, "early drug")]:
        ax.text(2.4 * a0 + 0.5, -0.27, word, ha="center", va="top", fontsize=8.5, color=INK,
                transform=ax.get_xaxis_transform())
axes[0].set_ylabel("mean score")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### The same clinic, drawn at random

# %%
def world(n, visits=2, seed=0, symptoms_at_start=False, feedback=0.2, frailty=12.0,
          treat=(0.2, 0.8), on_frailty=0.0, strategy=None):
    """Draw a clinic. `strategy(k, symptoms, usual)` replaces the doctors' choice at visit k."""
    rng = np.random.default_rng(seed)
    U = rng.binomial(1, 0.5, n)
    A, L = np.zeros((n, visits), int), np.zeros((n, visits), int)
    for k in range(visits):
        if k > 0 or symptoms_at_start:
            L[:, k] = rng.binomial(1, 0.4 + 0.4 * U - feedback * (A[:, k - 1] if k else 0))
            p = treat[0] + (treat[1] - treat[0]) * L[:, k] + on_frailty * (U - 0.5)
        else:
            p = np.full(n, 0.5)
        usual = rng.binomial(1, p)
        A[:, k] = usual if strategy is None else strategy(k, L[:, k], usual)
    Y = 60 + 3 * A[:, :-1].sum(1) + 5 * A[:, -1] - 10 * L.sum(1) - frailty * U + rng.normal(0, 8, n)
    out = {"id": np.arange(n), "U": U}
    for k in range(visits):
        if k > 0 or symptoms_at_start:
            out[f"L{k}"] = L[:, k]
        out[f"A{k}"] = A[:, k]
    return pd.DataFrame({**out, "Y": Y})


def five_ways(d):
    """Treatment throughout against none, five ways, from a two-visit clinic."""
    a0, l1, a1, y = (d[c].to_numpy() for c in ["A0", "L1", "A1", "Y"])
    both, neither = (a0 == 1) & (a1 == 1), (a0 == 0) & (a1 == 0)
    b = np.linalg.lstsq(np.column_stack([np.ones(len(y)), a0, a1, l1]), y, rcond=None)[0]
    p_a1 = np.array([[a1[(a0 == a) & (l1 == l)].mean() for l in (0, 1)] for a in (0, 1)])[a0, l1]
    w = 1 / (np.where(a0 == 1, a0.mean(), 1 - a0.mean()) * np.where(a1 == 1, p_a1, 1 - p_a1))
    h1 = y - b[2] * a1
    return {"always against never": y[both].mean() - y[neither].mean(),
            "regression with symptoms": b[1] + b[2],
            "g-formula": g_formula(d, 1, 1) - g_formula(d, 0, 0),
            "IP weighting": np.average(y[both], weights=w[both]) - np.average(y[neither], weights=w[neither]),
            "g-estimation": b[2] + h1[a0 == 1].mean() - h1[a0 == 0].mean()}

draws = pd.DataFrame([five_ways(world(2000, seed=s)) for s in range(1000)])
pd.DataFrame({"mean": draws.mean(), "sd": draws.std(),
              "largest gap to the g-formula": draws.sub(draws["g-formula"], axis=0).abs().max()}).round(3)

# %%
# Figure: Estimates of the effect of treatment throughout in 1,000 simulated clinics of 2,000 patients each.
fig, ax = plt.subplots(figsize=(7.5, 3))
bins = np.arange(-3.5, 13.5, 0.25)
for name, colour, label, x in [("always against never", ORANGE, "always against never", 0.1),
                               ("regression with symptoms", BLUE, "regression adjusting\nfor symptoms", 6.2),
                               ("g-formula", INK, "g-formula,\nIP weighting,\ng-estimation", 12.3)]:
    ax.hist(draws[name], bins=bins, color=colour, alpha=0.6, edgecolor="white", linewidth=0.4)
    ax.text(x, 150 if x < 10 else 100, label, color=colour, ha="center", va="bottom", fontsize=8.5)
ax.axvline(10, color=GREEN, lw=1.5)
ax.text(10.15, 188, "truth", color=GREEN, fontsize=8.5)
ax.set_xlim(-3.5, 14.2)
ax.set_ylim(0, 200)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("estimated effect of treatment throughout, points")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.gformula, sp.msm and sp.ltmle; gformula and weighted regression

# %%
two = dict(treatment_cols=["A0", "A1"], confounder_cols=[[], ["L1"]], outcome_col="Y")
ice = [sp.gformula.ice(clinic, id_col="id", time_col="id", treatment_strategy=s, **two).value
       for s in ([1, 1], [0, 0])]
mc = sp.gformula_mc(clinic, strategy=[1, 1], control_strategy=[0, 0], n_simulations=200_000,
                    bootstrap=0, seed=26, **two)
tmle = sp.ltmle(clinic, y="Y", treatments=["A0", "A1"], covariates_time=[[], ["L1"]])
gest = sp.g_estimation(clinic, y="Y", treatments=["A0", "A1"],
                       covariates_by_stage=[[], ["A0", "L1"]], n_bootstrap=50)
print(f"sp.gformula.ice : {ice[0]:.3f} - {ice[1]:.3f} = {ice[0] - ice[1]:.3f}")
print(f"sp.gformula_mc  : {mc.value:.3f}, contrast {mc.contrast_value:.3f}")
print(f"sp.ltmle        : {tmle.psi_treated:.3f} - {tmle.psi_control:.3f} = {tmle.ate:.3f}")
print(f"sp.g_estimation : stage effects {np.round(gest.model_info['psi_estimates'], 3)}, sum {gest.estimate:.3f}")

# %% [markdown]
# ### A longer follow-up

# %%
K = 4
four = dict(visits=K, symptoms_at_start=True, treat=(0.3, 0.7))
cohort = world(4000, seed=26, **four)
treatments = [f"A{k}" for k in range(K)]
symptoms = [f"L{k}" for k in range(K)]

strategies = {"always treat": lambda k, l, usual: np.ones_like(l),
              "never treat": lambda k, l, usual: np.zeros_like(l),
              "treat only when symptomatic": lambda k, l, usual: l,
              "start by the second visit": lambda k, l, usual: usual if k == 0 else np.ones_like(l)}
truth4 = pd.Series({name: world(1_000_000, seed=1, strategy=rule, **four).Y.mean()
                    for name, rule in strategies.items()})
print(truth4.round(2).to_string())
cohort.head(4)

# %% [markdown]
# ### The parametric g-formula

# %%
nested = [[c] for c in symptoms]
ice4 = {s: sp.gformula.ice(cohort, id_col="id", time_col="id", treatment_cols=treatments,
                           confounder_cols=nested, outcome_col="Y", treatment_strategy=[s] * K)
        for s in (1, 0)}
mc4 = sp.gformula_mc(cohort, treatments, nested, "Y", strategy=[1] * K, control_strategy=[0] * K,
                     n_simulations=20_000, bootstrap=200, seed=26)
print(f"ICE        : always {ice4[1].value:.2f} (SE {ice4[1].se:.2f}), never {ice4[0].value:.2f} "
      f"(SE {ice4[0].se:.2f}), difference {ice4[1].value - ice4[0].value:.2f}")
print(f"Monte Carlo: always {mc4.value:.2f}, difference {mc4.contrast_value:.2f} (SE {mc4.contrast_se:.2f})")

# %% [markdown]
# ### Stabilized weights and sp.msm

# %%
long = pd.DataFrame({
    "id": np.repeat(cohort.id.to_numpy(), K), "visit": np.tile(np.arange(K), len(cohort)),
    "A": cohort[treatments].to_numpy().ravel(), "L": cohort[symptoms].to_numpy().ravel(),
    "Y": np.repeat(cohort.Y.to_numpy(), K)})
msm = sp.msm(long, y="Y", treat="A", id="id", time="visit", time_varying=["L"],
             exposure="cumulative", outcome_rows="last")
print(f"per visit on the drug: {msm.estimate:.3f} (SE {msm.se:.3f}), "
      f"95% CI {msm.ci[0]:.2f} to {msm.ci[1]:.2f}; four visits: {K * msm.estimate:.2f}")

long["sw"] = sp.stabilized_weights(long, treat="A", id="id", time="visit", time_varying=["L"])
long.groupby("visit").sw.agg(["mean", "min", "max"]).round(3)

# %% [markdown]
# *Stata:*
#
# ```stata
# use gm_long, clear
# bysort id (visit): generate byte A_lag = cond(_n == 1, 0, A[_n-1])
# quietly logit A A_lag L
# predict double p_den, pr
# quietly logit A A_lag
# predict double p_num, pr
# generate double ratio = cond(A == 1, p_num / p_den, (1 - p_num) / (1 - p_den))
# bysort id (visit): generate double sw = exp(sum(ln(ratio)))
# bysort id (visit): generate byte cumA = sum(A)
# tabstat sw, by(visit) statistics(mean min max) format(%9.3f)
# regress Y cumA [pweight = sw] if visit == 3, vce(cluster id)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
#
# long <- as.data.frame(read_dta("gm_long.dta"))
# long <- long[order(long$id, long$visit), ]
# long$A_lag <- ave(long$A, long$id, FUN = function(v) c(0, head(v, -1)))
#
# p_den <- fitted(glm(A ~ A_lag + L, data = long, family = binomial))
# p_num <- fitted(glm(A ~ A_lag, data = long, family = binomial))
# ratio <- ifelse(long$A == 1, p_num / p_den, (1 - p_num) / (1 - p_den))
# long$sw <- ave(ratio, long$id, FUN = cumprod)
# long$cumA <- ave(long$A, long$id, FUN = cumsum)
#
# round(t(sapply(split(long$sw, long$visit), function(w) c(mean = mean(w), min = min(w), max = max(w)))), 3)
# feols(Y ~ cumA, data = subset(long, visit == 3), weights = ~sw, cluster = ~id)
# ```

# %%
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    trimmed = sp.msm(long, y="Y", treat="A", id="id", time="visit", time_varying=["L"],
                     exposure="cumulative", outcome_rows="last", trim=0.01)
info = trimmed.model_info["truncation"]
print(f"untruncated {info['estimate_untruncated']:.3f} (SE {info['se_untruncated']:.3f}); "
      f"truncated at 1% and 99%: {trimmed.estimate:.3f} (SE {trimmed.se:.3f}); "
      f"{info['n_weights_changed']} weights changed")
print(caught[0].category.__name__ if caught else "no warning")


# %%
def msm_slope(d, truncate=0.0):
    """Stabilized weights from cell shares, then the weighted slope of Y on visits treated."""
    A, L, y = d[treatments].to_numpy(), d[symptoms].to_numpy(), d.Y.to_numpy()
    w = np.ones(len(d))
    for k in range(K):
        p = np.array([A[L[:, k] == l, k].mean() for l in (0, 1)])[L[:, k]]
        w *= np.where(A[:, k] == 1, A[:, k].mean() / p, (1 - A[:, k].mean()) / (1 - p))
    if truncate:
        w = np.clip(w, *np.quantile(w, [truncate, 1 - truncate]))
    X = np.column_stack([np.ones(len(d)), A.sum(1)])
    return np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T @ y)[1], w

levels = [0, 0.005, 0.01, 0.025, 0.05]
clinics = [world(4000, seed=1000 + s, **four) for s in range(300)]
cut = pd.DataFrame([[msm_slope(d, t)[0] for t in levels] for d in clinics], columns=levels)
print(f"this cohort, by hand: {msm_slope(cohort)[0]:.3f}")
pd.DataFrame({"mean": cut.mean(), "sd": cut.std(),
              "root mean squared error": np.sqrt(((cut - 5) ** 2).mean())}).round(3).rename_axis("truncation")

# %%
# Figure: Left: the stabilized weights of the 4,000 patients at the last visit, on a log scale; the dashed lines are the 1st and 99th percentiles.
final = long[long.visit == K - 1].sw
fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.5, 3.1), gridspec_kw={"width_ratios": [1.15, 1]})
ax.hist(final, bins=np.geomspace(final.min(), final.max(), 45), color=BLUE, alpha=0.75,
        edgecolor="white", linewidth=0.4)
for q in final.quantile([0.01, 0.99]):
    ax.axvline(q, color=MUTED, lw=1, ls="--")
ax.set_xscale("log")
ax.set_xticks([0.25, 0.5, 1, 2, 4, 8])
ax.set_xticklabels(["0.25", "0.5", "1", "2", "4", "8"])
ax.minorticks_off()
ax.set_xlabel("stabilized weight at the last visit")
ax.set_ylabel("patients")
bx.axhline(5, color=GREEN, lw=1.5)
bx.text(4.1, 5.08, "truth", color=GREEN, fontsize=8.5, ha="right")
bx.errorbar(range(len(levels)), cut.mean(), yerr=cut.std(), fmt="o", color=BLUE, capsize=3)
bx.set_xticks(range(len(levels)))
bx.set_xticklabels(["none", "0.5%", "1%", "2.5%", "5%"])
bx.set_xlabel("truncation at each end")
bx.set_ylabel("estimated effect per visit")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### sp.ltmle: the doubly robust version

# %%
tmle4 = sp.ltmle(cohort, y="Y", treatments=treatments, covariates_time=nested)
print(tmle4.summary())


# %%
def all_methods(d):
    kw = dict(id_col="id", time_col="id", treatment_cols=treatments, confounder_cols=nested, outcome_col="Y")
    i1, i0 = (sp.gformula.ice(d, treatment_strategy=[s] * K, **kw) for s in (1, 0))
    t = sp.ltmle(d, y="Y", treatments=treatments, covariates_time=nested)
    g = sp.g_estimation(d, y="Y", treatments=treatments, n_bootstrap=2, covariates_by_stage=[
        symptoms[:k + 1] + treatments[:k] for k in range(K)])
    return {"sp.gformula.ice": i1.value - i0.value, "sp.ltmle": t.ate, "sp.g_estimation": g.estimate,
            "weights by hand": K * msm_slope(d)[0], "se": t.se}

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    runs = pd.DataFrame([all_methods(d) for d in clinics[:150]])
summary = pd.DataFrame({"mean": runs.drop(columns="se").mean(), "sd": runs.drop(columns="se").std()})
summary.loc["sp.ltmle", "mean reported SE"] = runs.se.mean()
summary.round(2)

# %% [markdown]
# ### sp.g_estimation

# %%
history = [symptoms[:k + 1] + treatments[:k] for k in range(K)]
gest4 = sp.g_estimation(cohort, y="Y", treatments=treatments, covariates_by_stage=history,
                        n_bootstrap=200, random_state=26)
print(gest4.detail.round(3).to_string(index=False))
print(f"sum of the stage effects: {gest4.estimate:.2f} (bootstrap SE {gest4.se:.2f})")

# %% [markdown]
# ### Dynamic strategies and grace periods

# %%
if_symptoms = lambda k, history: (history[f"L{k}"] > 0).astype(float)
mc_dyn = sp.gformula_mc(cohort, treatments, nested, "Y", strategy=if_symptoms,
                        control_strategy=[0] * K, n_simulations=20_000, bootstrap=200, seed=26)
tmle_dyn = sp.ltmle(cohort, y="Y", treatments=treatments, covariates_time=nested,
                    regime_treated=lambda k, history: (history[f"L{k}"] > 0).astype(int),
                    regime_control=[0] * K)
print(f"truth                       : {truth4['treat only when symptomatic']:.2f}")
print(f"sp.gformula_mc              : {mc_dyn.value:.2f} (SE {mc_dyn.se:.2f})")
print(f"sp.ltmle                    : {tmle_dyn.psi_treated:.2f}; against never: {tmle_dyn.ate:.2f} (SE {tmle_dyn.se:.2f})")
print(f"mean score as the clinic ran: {cohort.Y.mean():.2f}")

# %%
long["first"] = (long.visit == 0).astype(int)        # nobody can deviate from the grace strategy here
on, visit = (lambda g: g["A"].to_numpy() == 1), (lambda g: g["visit"].to_numpy())
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    ccw = sp.clone_censor_weight(
        long.drop(columns="sw"), id_col="id", time_col="visit", treatment_col="A",
        strategies={"always treat": on, "never treat": lambda g: ~on(g),
                    "start by the second visit": lambda g: (visit(g) == 0) | on(g)},
        censor_covariates=["L", "first"])
end = ccw.cloned_data[ccw.cloned_data.visit == K - 1]
pd.DataFrame({"clones left": end.groupby("_strategy").size(),
              "unweighted": end.groupby("_strategy").Y.mean(),
              "weighted": end.groupby("_strategy").apply(lambda g: np.average(g.Y, weights=g._ipcw)),
              "truth": truth4}).dropna().round(2)

# %%
# Figure: Left: the first ten patients of the file at their four visits.
drug, symp = cohort[treatments].to_numpy(), cohort[symptoms].to_numpy()
rules = [("treat only when\nsymptomatic", symp, INK), ("start by the\nsecond visit", None, GREEN),
         ("always treat", np.ones_like(drug), BLUE), ("never treat", np.zeros_like(drug), ORANGE)]
followed = {}
for name, rule, _ in rules:
    agrees = drug == rule if rule is not None else np.column_stack([np.ones(len(drug), bool), drug[:, 1:] == 1])
    followed[name] = agrees.cumprod(axis=1)

fig, (left, right) = plt.subplots(1, 2, figsize=(7.5, 3.8), gridspec_kw=dict(width_ratios=[1, 1.35]))
for i in range(10):
    stays = followed["treat only when\nsymptomatic"][i].sum()
    if stays:
        left.plot([-0.22, stays - 1 + 0.22], [i, i], color=FAINT, lw=13, solid_capstyle="round", zorder=1)
    for k in range(K):
        left.scatter(k, i, s=105, facecolor=BLUE if drug[i, k] else "white",
                     edgecolor=BLUE if drug[i, k] else MUTED, lw=1.1, zorder=2)
        if symp[i, k]:
            left.text(k, i, "S", ha="center", va="center_baseline", fontsize=8, zorder=3,
                      color="white" if drug[i, k] else INK)
left.set_ylim(9.6, -0.6)
left.set_xlim(-0.5, 3.5)
left.set_yticks([])
left.set_ylabel("ten patients")
left.spines["left"].set_visible(False)
label_at = {"start by the\nsecond visit": 600, "always treat": 300, "never treat": 110}
for name, _, colour in rules:
    left_after = [len(cohort), *followed[name].sum(axis=0)]
    right.plot(range(K + 1), left_after, color=colour, lw=2, marker="o", ms=3.5)
    right.text(K + 0.12, label_at.get(name, left_after[-1]),
               f"{name}: {left_after[-1]:,}", color=colour, fontsize=8.5, va="center", linespacing=0.95)
for ax in (left, right):
    ax.set_xlabel("visit, month")
left.set_xticks(range(K), ["0", "6", "12", "18"])
right.set_xticks(range(K + 1), ["start", "0", "6", "12", "18"])
right.set_xlim(-0.1, K + 2.1)
right.set_ylim(0, 4100)
right.set_yticks([0, 1000, 2000, 3000, 4000], ["0", "1,000", "2,000", "3,000", "4,000"])
fig.tight_layout()
plt.show()

# %% [markdown]
# ### NHEFS: one decision, and one loss to follow-up

# %%
nhefs = sp.load_dataset("nhefs")
for v in ["age", "wt71", "smokeintensity", "smokeyrs"]:
    nhefs[v + "_sq"] = nhefs[v] ** 2
base = ["sex", "race", "age", "age_sq", "wt71", "wt71_sq", "smokeintensity", "smokeintensity_sq",
        "smokeyrs", "smokeyrs_sq"]
for v in ["education", "exercise", "active"]:
    dummies = pd.get_dummies(nhefs[v].astype(int), prefix=v, drop_first=True).astype(int)
    nhefs, base = pd.concat([nhefs, dummies], axis=1), base + list(dummies.columns)
nhefs["weighed"] = 1 - nhefs.censored.astype(int)

p_quit = sp.propensity_score(nhefs, treatment="qsmk", covariates=base)
p_stay = sp.propensity_score(nhefs, treatment="weighed", covariates=["qsmk"] + base)
p_stay_num = sp.propensity_score(nhefs, treatment="weighed", covariates=["qsmk"])
share = nhefs.qsmk.mean()
nhefs["sw_quit"] = np.where(nhefs.qsmk == 1, share / p_quit, (1 - share) / (1 - p_quit))
nhefs["sw"] = nhefs.sw_quit * p_stay_num / p_stay
seen = nhefs[nhefs.weighed == 1]

for name, column in [("treatment weights only", "sw_quit"), ("treatment and censoring weights", "sw")]:
    fit = sp.regress("wt82_71 ~ qsmk", seen, weights=column, robust="hc1")
    print(f"{name:32s}: {fit.params['qsmk']:.3f} kg (SE {fit.std_errors['qsmk']:.3f})")
print(f"weights: mean {seen.sw.mean():.3f}, max {seen.sw.max():.2f}")

tmle_nh = sp.ltmle(nhefs, y="wt82_71", treatments=["qsmk"], covariates_time=[base], censoring=["weighed"])
gest_nh = sp.g_estimation(nhefs.assign(w_stay=np.where(nhefs.weighed == 1, 1 / p_stay, 0.0)),
                          y="wt82_71", treatments=["qsmk"], covariates_by_stage=[base],
                          weights="w_stay", n_bootstrap=200, random_state=26)
print(f"sp.ltmle with a censoring node  : {tmle_nh.ate:.3f} kg (SE {tmle_nh.se:.3f})")
print(f"sp.g_estimation, censoring weights: {gest_nh.estimate:.3f} kg (SE {gest_nh.se:.3f})")

# %% [markdown]
# ### gformula in Stata

# %% [markdown]
# ## Asking the agent, and where agents go wrong: adjusting for time-varying confounders by regression

# %%
cohort["visits_treated"] = cohort[treatments].sum(axis=1)
specs = {"visits treated, nothing else": "Y ~ visits_treated",
         "+ symptoms at the first visit": "Y ~ visits_treated + L0",
         "+ symptoms at every visit": "Y ~ visits_treated + L0 + L1 + L2 + L3",
         "+ frailty, had it been recorded": "Y ~ visits_treated + L0 + L1 + L2 + L3 + U"}
fits = {name: sp.regress(f, cohort, robust="hc1") for name, f in specs.items()}
answers = pd.DataFrame({"per visit": {k: f.params["visits_treated"] for k, f in fits.items()},
                        "se": {k: f.std_errors["visits_treated"] for k, f in fits.items()}})
answers.loc["sp.gformula.ice"] = [(ice4[1].value - ice4[0].value) / K, np.nan]
answers.loc["sp.msm"] = [msm.estimate, msm.se]
answers.loc["sp.ltmle"] = [tmle4.ate / K, tmle4.se / K]
answers.round(2)

# %%
# Figure: The effect of one visit on the drug, estimated seven ways from the same 4,000 patients, with 95 per cent intervals where the method reports one.
fig, ax = plt.subplots(figsize=(7.5, 3.2))
for y, (name, row) in enumerate(answers.iloc[::-1].iterrows()):
    colour = BLUE if name.startswith("sp.") else ORANGE
    if np.isfinite(row.se):
        ax.plot([row["per visit"] - 1.96 * row.se, row["per visit"] + 1.96 * row.se], [y, y], color=colour, lw=2)
    ax.scatter(row["per visit"], y, color=colour, s=45, zorder=3)
ax.axvline(5, color=GREEN, lw=1.5)
ax.axvline(0, color=FAINT, lw=1)
ax.text(5.1, len(answers) - 0.45, "truth", color=GREEN, fontsize=8.5)
ax.set_yticks(range(len(answers)))
ax.set_yticklabels(answers.index[::-1])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, len(answers) - 0.2)
ax.set_xlabel("estimated effect of one visit on the drug, points")
fig.tight_layout()
plt.show()


# %% [markdown]
# ## Against the experimental benchmark: simulated data from a sequentially randomized trial with a known answer

# %% [markdown]
# ### In the trial the probabilities are known

# %%
def weighted_contrast(d, known):
    a0, l1, a1, y = (d[c].to_numpy() for c in ["A0", "L1", "A1", "Y"])
    if known:
        p0, p1 = 0.5, 0.2 + 0.6 * l1
    else:
        p0 = a0.mean()
        p1 = np.array([[a1[(a0 == a) & (l1 == l)].mean() for l in (0, 1)] for a in (0, 1)])[a0, l1]
    w = 1 / (np.where(a0 == 1, p0, 1 - p0) * np.where(a1 == 1, p1, 1 - p1))
    both, neither = (a0 == 1) & (a1 == 1), (a0 == 0) & (a1 == 0)
    return np.average(y[both], weights=w[both]) - np.average(y[neither], weights=w[neither])

trials = [world(2000, seed=s) for s in range(1000)]
bench = pd.DataFrame({"always against never, unweighted": draws["always against never"],
                      "weights from the protocol": [weighted_contrast(d, True) for d in trials],
                      "weights estimated from the trial": [weighted_contrast(d, False) for d in trials]})
bench.agg(["mean", "std"]).T.round(3)

# %% [markdown]
# ### When the coin looks at something unrecorded

# %%
leaks = [0.0, 0.1, 0.2, 0.3]
leak = pd.DataFrame({c: [five_ways(world(2000, seed=s, on_frailty=c))["g-formula"] for s in range(300)]
                     for c in leaks})
pd.DataFrame({"mean": leak.mean(), "sd": leak.std()}).round(2).rename_axis("on_frailty").T

# %%
# Figure: The g-formula estimate of the effect of treatment throughout in 300 simulated trials of 2,000 patients, by how much the month-6 assignment depends on unrecor...
fig, ax = plt.subplots(figsize=(7.5, 3))
bins = np.arange(0, 13.5, 0.3)
for c, colour in zip(leaks, [INK, BLUE, ORANGE, "#b0531f"]):
    ax.hist(leak[c], bins=bins, color=colour, alpha=0.6, edgecolor="white", linewidth=0.4)
    ax.text(leak[c].mean(), 61, "sequentially\nrandomized" if c == 0 else f"{c:.1f}", color=colour,
            ha="center", va="bottom", fontsize=8.5)
ax.axvline(10, color=GREEN, lw=1.5)
ax.text(10.6, 30, "truth", color=GREEN, fontsize=8.5)
ax.set_ylim(0, 75)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("g-formula estimate of the effect of treatment throughout, points")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: the other strategies in the tree
#
# The chapter computed $E[Y(1,1)] = 58$ and $E[Y(0,0)] = 48$ from the eight
# leaves of [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/26-g-methods.html#fig-gm-tree). Use the same leaves for the following.
#
# \(a\) Compute $E[Y(1,0)]$ and $E[Y(0,1)]$ with the g-formula.
#
# \(b\) Consider the dynamic strategy "take the drug at month 0, and from
# month 6 take it only if there are symptoms at the month-6 visit". Write the
# g-formula for it and compute the mean score.
#
# \(c\) Do the same for the opposite rule: the drug at month 0, and from month
# 6 only if there are *no* symptoms. Which of the two dynamic strategies is
# better, and why is neither as good as taking the drug throughout?

# %%
cell = tree.set_index(["A0", "L1", "A1"])["mean"]                  # the eight leaves of the tree
p_sym = clinic.groupby("A0").L1.mean()                             # P(L1 = 1 | A0)
rules = {"drug from month 6 whatever happens": lambda l: 1, "no drug from month 6": lambda l: 0,
         "drug from month 6 only if symptoms": lambda l: l,
         "drug from month 6 only if no symptoms": lambda l: 1 - l}
pd.DataFrame({name: {a0: cell[a0, 0, rule(0)] * (1 - p_sym[a0]) + cell[a0, 1, rule(1)] * p_sym[a0]
                     for a0 in (1, 0)} for name, rule in rules.items()}).T.rename_axis(columns="A0")

# %% [markdown]
# ### By hand: who stands in for whom
#
# Of the 88 patients treated in both half-years, 24 were free of symptoms at
# month 6 and scored 64 on average, and 64 had symptoms and scored 49.
#
# \(a\) Give each group its weight $W$ and compute the unweighted and the
# weighted mean score of the 88. How many pseudo-patients does each group
# become, and why are those the right numbers?
#
# \(b\) Give the stabilized weight of each group, with the overall share
# treated at each time in the numerator.
#
# \(c\) Suppose the doctors had treated 95 per cent of symptomatic patients and
# 5 per cent of the others at month 6, with everything else unchanged. How
# many symptom-free patients are treated throughout, what is their weight, and
# what share of the weighted always-treated arm do they carry? What happens at
# 100 and 0 per cent?

# %%
throughout = clinic.loc[always.index]
print(throughout.groupby("L1").agg(patients=("Y", "size"), mean_score=("Y", "mean"), weight=("w", "first")))
print(f"unweighted {throughout.Y.mean():.2f}, weighted {np.average(throughout.Y, weights=throughout.w):.2f}")


# %% [markdown]
# ### Which analysis is right?
#
# Each case changes one thing about the two-visit clinic. For each, say
# whether sequential exchangeability holds given the recorded variables,
# whether there is treatment-confounder feedback, and which of these gives the
# effect of treatment throughout: the regression of $Y$ on $A_0$ and $A_1$,
# the regression that adds $L_1$, a g-method, or none of them.
#
# \(a\) $L_1$ is nausea, a side effect of the early drug that lowers the
# score. Doctors pay no attention to it, and treat half of the patients at
# month 6 by habit.
#
# \(b\) The early drug has no effect on symptoms. Symptoms depend on frailty
# alone, and doctors treat the symptomatic as before.
#
# \(c\) Everything is as in the chapter. A colleague objects that frailty is
# an unmeasured confounder, since it affects symptoms and the score, and that
# no analysis of these records can be trusted.
#
# \(d\) At month 6 the doctors also look at a blood test that predicts the
# score. The result is not in the file.
#
# \(e\) The clinic's protocol says that every patient with symptoms at month 6
# must get the drug. The symptom-free get it 20 per cent of the time.

# %% [markdown]
# ### Compute: two ways to feed sp.msm the wrong rows
#
# The chapter's list of agent errors names two that concern the long file:
# the outcome on every row, and covariates in the wrong time order. Using
# `long`, `sp.msm` and `sp.stabilized_weights`, fit the marginal structural
# model three times: as in the chapter; without `outcome_rows="last"`; and
# with each row's symptoms replaced by the symptoms recorded at the *previous*
# visit (zero at the first visit), as if the file were a visit out of date
# when the doctor decided. For each, report the estimate per visit and the
# mean and maximum of the stabilized weights at the last visit. The truth is
# 5. \(a\) What does each mistake do to the estimate? \(b\) Which mistake do
# the weights reveal?

# %%
def msm_with(table, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = sp.msm(table, y="Y", treat="A", id="id", time="visit", time_varying=["L"],
                     exposure="cumulative", **kw)
    sw = sp.stabilized_weights(table, treat="A", id="id", time="visit", time_varying=["L"])
    final = sw[table.visit.to_numpy() == K - 1]
    return {"per visit": fit.estimate, "se": fit.se, "mean weight": final.mean(), "largest weight": final.max()}

visits = long[["id", "visit", "A", "L", "Y"]]
stale = visits.assign(L=visits.groupby("id").L.shift(1).fillna(0).astype(int))   # last visit's symptoms
pd.DataFrame({"as in the chapter": msm_with(visits, outcome_rows="last"),
              "outcome on every row": msm_with(visits),
              "symptoms one visit old": msm_with(stale, outcome_rows="last")}).T.round(3)


# %% [markdown]
# ### Compute: what the checks see when the coin looks at frailty
#
# The benchmark section let the month-6 assignment depend on unrecorded
# frailty in the two-visit clinic, and stated that the weights would still
# average one and that the g-formula and weighting would still agree. Repeat
# the experiment in the four-visit clinic, where models replace cells. For
# `on_frailty` of 0, 0.1, 0.2 and 0.3, draw one cohort with
# `world(4000, seed=2605, on_frailty=c, **four)` and compute the effect of
# treatment at all four visits against none with `sp.gformula.ice`, `sp.msm`
# and `sp.ltmle`, and the mean stabilized weight at the last visit. The truth
# is 20 in every column. \(a\) Which diagnostics move? \(b\) Item 5 of the
# chapter's request tells the agent to stop if the three estimates disagree by
# more than their standard errors. Would that have caught the problem?

# %%
def three_methods(d):
    rows = pd.DataFrame({"id": np.repeat(d.id.to_numpy(), K), "visit": np.tile(np.arange(K), len(d)),
                         "A": d[treatments].to_numpy().ravel(), "L": d[symptoms].to_numpy().ravel(),
                         "Y": np.repeat(d.Y.to_numpy(), K)})
    m = sp.msm(rows, y="Y", treat="A", id="id", time="visit", time_varying=["L"],
               exposure="cumulative", outcome_rows="last")
    sw = sp.stabilized_weights(rows, treat="A", id="id", time="visit", time_varying=["L"])
    i1, i0 = (sp.gformula.ice(d, id_col="id", time_col="id", treatment_cols=treatments, confounder_cols=nested,
                              outcome_col="Y", treatment_strategy=[s] * K).value for s in (1, 0))
    t = sp.ltmle(d, y="Y", treatments=treatments, covariates_time=nested)
    return {"sp.gformula.ice": i1 - i0, "sp.msm, four visits": K * m.estimate, "sp.msm SE": K * m.se,
            "sp.ltmle": t.ate, "sp.ltmle SE": t.se,
            "mean weight, last visit": sw[rows.visit.to_numpy() == K - 1].mean()}

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    silent = pd.DataFrame({c: three_methods(world(4000, seed=2605, on_frailty=c, **four))
                           for c in (0.0, 0.1, 0.2, 0.3)})
silent.round(2).rename_axis(columns="on_frailty")

# %% [markdown]
# ### Compute: the 63 smokers who were not weighed
#
# In the NHEFS analysis the weight has a factor for quitting and a factor for
# being weighed in 1982. \(a\) What share of quitters and of continuing
# smokers were not weighed, and how do the 63 differ in age and 1971 weight
# from the rest? \(b\) Estimate the effect of quitting among those weighed
# three ways: with no weights, with the chapter's stabilized weights `sw`, and
# with unstabilized weights, one over the probability of the treatment
# received times one over the probability of being weighed. Report each
# estimate, its standard error, the sum of the weights and the largest weight.
# \(c\) What do the two weighted rows tell you about stabilization here?

# %%
print(nhefs.groupby("qsmk").agg(smokers=("weighed", "size"),
                                share_lost=("weighed", lambda s: 1 - s.mean())).round(3).to_string())
print(nhefs.groupby("weighed")[["age", "wt71"]].mean().round(1).to_string(), "\n")

nhefs["w_plain"] = 1 / (np.where(nhefs.qsmk == 1, p_quit, 1 - p_quit) * p_stay)        # not stabilized
seen = nhefs[nhefs.weighed == 1]
for name, column in [("no weights", None), ("stabilized", "sw"), ("not stabilized", "w_plain")]:
    fit = sp.regress("wt82_71 ~ qsmk", seen, weights=column, robust="hc1")
    w = seen[column] if column else pd.Series(1.0, index=seen.index)
    print(f"{name:15s}: {fit.params['qsmk']:.3f} kg (SE {fit.std_errors['qsmk']:.3f}); "
          f"weights sum to {w.sum():,.0f}, largest {w.max():.2f}")
stay = (p_stay_num / p_stay)[nhefs.weighed == 1]
print(f"censoring factor of the stabilized weight: {stay.min():.2f} to {stay.max():.2f}")

# %% [markdown]
# ### Simulation: a drug that does nothing to the score
#
# Build a two-visit clinic in which the drug has no effect on the score at
# all. Frailty is one half; the early drug is a fair coin; symptoms at month 6
# have probability 0.4, plus 0.4 if frail, minus 0.2 on the early drug;
# doctors treat 80 per cent of the symptomatic and 20 per cent of the others;
# and the score is 60, minus 12 if frail, plus noise with standard deviation
# 8. Neither the drug nor symptoms enter the score. Draw 200,000 patients
# with `np.random.default_rng(2607)`. \(a\) Before running anything, say what
# the regression of the score on $A_0$ and $A_1$ will show, and what the
# regression that adds $L_1$ will show. \(b\) Run both, and the g-formula.
# \(c\) The drug does change symptoms. Why is its effect on the score exactly
# zero all the same, and why can the second regression not see that?

# %%
rng_null = np.random.default_rng(2607)
n_null = 200_000
frail = rng_null.binomial(1, 0.5, n_null)
d0 = rng_null.binomial(1, 0.5, n_null)
s1 = rng_null.binomial(1, 0.4 + 0.4 * frail - 0.2 * d0)
d1 = rng_null.binomial(1, 0.2 + 0.6 * s1)
null = pd.DataFrame({"A0": d0, "L1": s1, "A1": d1, "frail": frail,
                     "Y": 60 - 12 * frail + rng_null.normal(0, 8, n_null)})

pd.DataFrame({"Y ~ A0 + A1": sp.regress("Y ~ A0 + A1", null).params,
              "Y ~ A0 + A1 + L1": sp.regress("Y ~ A0 + A1 + L1", null).params,
              "g-formula": {"A0": g_formula(null, 1, 0) - g_formula(null, 0, 0),
                            "A1": g_formula(null, 0, 1) - g_formula(null, 0, 0)}}).round(2)


# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent the four-visit file in long form (`visits` of
# [Exercise](https://brycewang-stanford.github.io/statspai-book/chapters/26-g-methods.html#exr-gm-msm-misuse)) and ask for "the effect of the drug on the month-24
# score". It returns this.
#
# > Symptoms confound treatment, so I controlled for symptoms at all four
# > visits: each visit on the drug adds 2.95 points (SE 0.16). As a robustness
# > check I fitted a marginal structural model with `sp.msm` on the 16,000
# > patient-visit rows. To stabilise the estimate I truncated the weights at
# > the 5th and 95th percentiles, which gives 2.54 points per visit (SE 0.26)
# > and confirms the regression. The stabilized weights have mean 1.00, so
# > sequential exchangeability is satisfied. The drug is effective, at about
# > 2.5 to 3 points per visit.
#
# Find five problems. Then write the instruction that would have prevented
# them.

# %%
def per_visit(**kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = sp.msm(visits, y="Y", treat="A", id="id", time="visit", time_varying=["L"],
                     exposure="cumulative", **kw)
    return f"{fit.estimate:.2f} (SE {fit.se:.2f})"

print("every row, truncated at 5% and 95%:", per_visit(trim=0.05))
print("last row,  truncated at 5% and 95%:", per_visit(trim=0.05, outcome_rows="last"))
print("last row,  not truncated          :", per_visit(outcome_rows="last"))
