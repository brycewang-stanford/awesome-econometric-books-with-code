# %% [markdown]
# # Chapter 11. Causal Graphs and Structural Causal Models
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Causal Graphs and Structural Causal Models](https://brycewang-stanford.github.io/statspai-book/chapters/11-causal-graphs.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/11-causal-graphs.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import numpy as np, pandas as pd, statspai as sp
#
# r, n = np.random.default_rng(11), 20_000           # simulated; true effect 3 kg
# age, advice, diet = r.normal(size=n), r.binomial(1, 0.3, n), r.normal(size=n)
# quit = r.binomial(1, 1 / (1 + np.exp(-(-1.0 + 0.9 * age + 1.2 * advice))))
# appetite = quit + r.normal(size=n)
# gain = 2 * quit + appetite - 1.5 * age + diet + r.normal(size=n)
# clinic = quit + 0.3 * gain + r.normal(size=n)      # visits to a weight clinic
# df = pd.DataFrame({"age": age, "quit": quit, "appetite": appetite,
#                    "gain": gain, "clinic": clinic})
#
# G = sp.dag("age -> quit; advice -> quit; quit -> appetite; quit -> clinic; "
#            "age -> gain; diet -> gain; quit -> gain; appetite -> gain; "
#            "gain -> clinic")
# print("adjust for:", G.adjustment_sets("quit", "gain"))
# for controls in ["", " + age", " + age + appetite + clinic"]:
#     fit = sp.regress("gain ~ quit" + controls, df, robust="hc1")
#     print(f"{fit.params['quit']:.2f}  gain ~ quit{controls}")
# ```

# %%
import warnings
from itertools import combinations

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


def draw_dag(ax, pos, edges, styles=None, boxed=(), latent=(), bend=None,
             title=None, note=None, labels=None, width=0.30, height=0.17,
             fontsize=9, pad=0.2):
    """Draw a causal graph. `styles` maps an edge to (colour, width, dash)."""
    styles, bend, labels = styles or {}, bend or {}, labels or {}
    xs, ys = zip(*pos.values())
    ax.set_xlim(min(xs) - pad - width / 2, max(xs) + pad + width / 2)
    ax.set_ylim(min(ys) - pad - height / 2 - (0.12 if note else 0), max(ys) + pad + height / 2)
    ax.axis("off")
    if title:
        ax.set_title(title, fontsize=10, loc="left", color=INK)
    patches = {}
    for name, (x, y) in pos.items():
        w = max(width, 0.035 * len(labels.get(name, name)) + 0.08)
        square = name in boxed
        patches[name] = FancyBboxPatch(
            (x - w / 2, y - height / 2), w, height,
            boxstyle="square,pad=0.01" if square else "round,pad=0.01,rounding_size=0.07",
            facecolor="white", edgecolor=INK if square else "#bbbbbb",
            linewidth=1.6 if square else 1,
            linestyle=(0, (3, 2)) if name in latent else "-", zorder=2)
        ax.add_patch(patches[name])
        ax.text(x, y, labels.get(name, name), ha="center", va="center",
                fontsize=fontsize, color=MUTED if name in latent else INK, zorder=3)
    for a, b in edges:
        colour, lw, dash = styles.get((a, b), (MUTED, 1.2, "-"))
        ax.add_patch(FancyArrowPatch(
            pos[a], pos[b], patchA=patches[a], patchB=patches[b],
            arrowstyle="-|>", mutation_scale=13, color=colour, linewidth=lw,
            linestyle=dash, shrinkA=2, shrinkB=2, zorder=1,
            connectionstyle=f"arc3,rad={bend.get((a, b), 0)}"))
    if note:
        ax.text(0.5, 0.0, note, transform=ax.transAxes, ha="center", va="bottom",
                fontsize=9, color=MUTED)


# %% [markdown]
# ## Drawing assumptions as a graph

# %% [markdown]
# ### A cohort in which the truth is known

# %%
def world(n, seed, randomize=False, advice_on_gain=0.0):
    """A simulated cohort of smokers. Each line is one arrow-receiving variable."""
    r = np.random.default_rng(seed)
    age = r.normal(size=n)                            # standardized
    advice = r.binomial(1, 0.3, size=n)               # a doctor advised quitting
    diet = r.normal(size=n)                           # eating habits, standardized
    p_quit = 1 / (1 + np.exp(-(-1.0 + 0.9 * age + 1.2 * advice)))
    quit = r.binomial(1, 0.5, size=n) if randomize else r.binomial(1, p_quit)
    appetite = 1.0 * quit + r.normal(size=n)
    gain = (2.0 * quit + 1.0 * appetite - 1.5 * age + 1.0 * diet
            + advice_on_gain * advice + r.normal(size=n))
    clinic = 1.0 * quit + 0.3 * gain + r.normal(size=n)   # visits to a weight clinic
    return pd.DataFrame({"age": age, "advice": advice, "diet": diet, "quit": quit,
                         "appetite": appetite, "gain": gain, "clinic": clinic})

cohort = world(20_000, seed=11)
print(f"share who quit: {cohort.quit.mean():.3f}")
cohort.groupby("quit").gain.mean().round(2)

# %%
G = sp.dag("age -> quit; advice -> quit; "
           "quit -> appetite; "
           "age -> gain; diet -> gain; quit -> gain; appetite -> gain; "
           "quit -> clinic; gain -> clinic")
print(G.to_ascii())

# %%
# Figure: The graph of the simulated cohort.
POS = {"advice": (-0.1, 1.15), "age": (0.5, 1.15), "diet": (1.1, 1.15),
       "quit": (0.0, 0.5), "appetite": (0.5, 0.75), "gain": (1.0, 0.5),
       "clinic": (0.5, 0.05)}
EDGES = sorted(G.edges)

fig, ax = plt.subplots(figsize=(6.2, 3.6))
draw_dag(ax, POS, EDGES, styles={("quit", "gain"): (BLUE, 2.4, "-"),
                                 ("quit", "appetite"): (BLUE, 2.4, "-"),
                                 ("appetite", "gain"): (BLUE, 2.4, "-")})
fig.tight_layout()
plt.show()


# %% [markdown]
# ### Three ways to join three variables

# %%
def partial_corr(data, x, y, given=()):
    """Correlation of x and y after regressing each on the variables in `given`."""
    Z = np.column_stack([np.ones(len(data))] + [data[g] for g in given])
    rx = data[x] - Z @ np.linalg.lstsq(Z, data[x], rcond=None)[0]
    ry = data[y] - Z @ np.linalg.lstsq(Z, data[y], rcond=None)[0]
    return float(np.corrcoef(rx, ry)[0, 1])

def triple(shape, n=5000, seed=3):
    r = np.random.default_rng(seed)
    e1, e2, e3 = r.normal(size=(3, n))
    if shape == "chain":
        x = e1; m = 0.8 * x + e2; y = 0.8 * m + e3
    elif shape == "fork":
        m = e2; x = 0.8 * m + e1; y = 0.8 * m + e3
    else:                                   # collider
        x = e1; y = e3; m = 0.8 * x + 0.8 * y + e2
    return pd.DataFrame({"x": x, "m": m, "y": y})

triples = {s: triple(s) for s in ["chain", "fork", "collider"]}
pd.DataFrame({s: {"correlation of x and y": d.x.corr(d.y),
                  "given m": partial_corr(d, "x", "y", ["m"])}
              for s, d in triples.items()}).round(3)

# %%
# Figure: Chain, fork and collider.
fig = plt.figure(figsize=(7.6, 6.0))
grid = fig.add_gridspec(3, 3, height_ratios=[0.55, 1, 1])
tri_pos = {"x": (0, 0), "m": (0.5, 0.25), "y": (1, 0)}
tri_edges = {"chain": [("x", "m"), ("m", "y")], "fork": [("m", "x"), ("m", "y")],
             "collider": [("x", "m"), ("y", "m")]}
for j, (shape, d) in enumerate(triples.items()):
    ax = fig.add_subplot(grid[0, j])
    draw_dag(ax, tri_pos, tri_edges[shape], title=shape.capitalize(), width=0.22,
             height=0.14, pad=0.12)
    near = d[d.m.abs() < 0.15]
    for i, (sub, colour, text) in enumerate([(d, MUTED, "everyone"),
                                             (near, BLUE, "m near zero")]):
        ax = fig.add_subplot(grid[i + 1, j])
        ax.scatter(sub.x, sub.y, s=4 if i == 0 else 9, color=colour,
                   alpha=0.25 if i == 0 else 0.7, linewidths=0)
        slope, intercept = np.polyfit(sub.x, sub.y, 1)
        ax.plot([-3, 3], [intercept - 3 * slope, intercept + 3 * slope], color=INK, lw=1.3)
        ax.set_xlim(-4, 4); ax.set_ylim(-5, 5)
        ax.text(-3.7, 4.1, f"{text}: r = {sub.x.corr(sub.y):.2f}", fontsize=8.5, color=INK)
        ax.set_xlabel("x" if i == 1 else ""); ax.set_ylabel("y" if j == 0 else "")
fig.tight_layout()
plt.show()

# %%
stars = sp.dag_simulate("movie_star", n=10_000, seed=42)
pd.Series({
    "everyone": stars.beauty.corr(stars.talent),
    "stars": stars[stars.star == 1].beauty.corr(stars[stars.star == 1].talent),
    "everyone else": stars[stars.star == 0].beauty.corr(stars[stars.star == 0].talent),
}).round(3).to_frame("correlation of beauty and talent")

# %% [markdown]
# ## Structural causal models and the do-operator

# %% [markdown]
# ### Seeing and doing, by hand

# %%
hand = pd.DataFrame({
    "older": [0, 0, 1, 1], "quit": [1, 0, 1, 0],
    "people": [100, 400, 300, 200], "gained": [50, 120, 90, 20],
})
hand["risk"] = hand.gained / hand.people
hand

# %%
seen = hand.groupby("quit")[["gained", "people"]].sum()
seeing = seen.gained / seen.people

share_older = hand.groupby("older").people.sum() / hand.people.sum()
risk = hand.set_index(["quit", "older"]).risk.unstack("older")
doing = (risk * share_older).sum(axis=1)

pd.DataFrame({"seeing: P(gain5 | quit)": seeing,
              "doing: P(gain5 | do(quit))": doing}).round(3)

# %%
# Figure: Seeing and doing in the thousand smokers.
older_share = pd.Series({
    "quit": 300 / 400, "continued": 200 / 600, "everyone": 0.5})

fig, axes = plt.subplots(1, 2, figsize=(7.6, 2.9), gridspec_kw={"width_ratios": [1, 1.25]})
ax = axes[0]
ax.bar(older_share.index, older_share.values, color=[BLUE, ORANGE, MUTED], width=0.6)
for i, v in enumerate(older_share.values):
    ax.text(i, v + 0.02, f"{v:.0%}", ha="center", fontsize=9, color=INK)
ax.set_ylim(0, 0.95); ax.set_ylabel("share who are older")

ax = axes[1]
for i, (name, col) in enumerate([("seeing", seeing), ("doing", doing)]):
    ax.bar(i - 0.18, col[1], width=0.34, color=BLUE)
    ax.bar(i + 0.18, col[0], width=0.34, color=ORANGE)
    ax.text(i - 0.18, col[1] + 0.012, f"{col[1]:.3f}", ha="center", fontsize=9, color=INK)
    ax.text(i + 0.18, col[0] + 0.012, f"{col[0]:.3f}", ha="center", fontsize=9, color=INK)
    ax.text(i, 0.47, f"difference {col[1] - col[0]:.3f}", ha="center", fontsize=9, color=INK)
ax.text(-0.18, 0.03, "quit", ha="center", color="white", fontsize=8.5)
ax.text(0.18, 0.03, "cont.", ha="center", color="white", fontsize=8.5)
ax.set_xticks([0, 1]); ax.set_xticklabels(["seeing", "doing"])
ax.set_ylim(0, 0.53); ax.set_ylabel("risk of gaining over 5 kg")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### The intervention as a change to the model

# %%
def smokers(n, seed, do_quit=None):
    r = np.random.default_rng(seed)
    u_older, u_quit, u_gain = r.uniform(size=(3, n))      # one noise term per equation
    older = (u_older < 0.5).astype(int)
    if do_quit is None:
        quit = (u_quit < np.where(older == 1, 0.6, 0.2)).astype(int)   # people choose
    else:
        quit = np.full(n, do_quit)                                     # we set it
    gain5 = (u_gain < 0.3 - 0.2 * older + 0.2 * quit).astype(int)
    return pd.DataFrame({"older": older, "quit": quit, "gain5": gain5})

observed = smokers(200_000, seed=5)
all_quit = smokers(200_000, seed=5, do_quit=1)
none_quit = smokers(200_000, seed=5, do_quit=0)

pd.DataFrame({
    "seeing": observed.groupby("quit").gain5.mean(),
    "doing": pd.Series({0: none_quit.gain5.mean(), 1: all_quit.gain5.mean()}),
}).round(3)

# %%
people = pd.DataFrame({
    "older": observed.older, "quit": observed.quit, "gain5": observed.gain5,
    "gain5 if made to quit": all_quit.gain5,
    "gain5 if made to continue": none_quit.gain5,
})
factual = np.where(people.quit == 1, people["gain5 if made to quit"],
                   people["gain5 if made to continue"])
print("observed outcome equals the outcome under the treatment actually taken:",
      bool((factual == people.gain5).all()))
people.head(6)

# %% [markdown]
# ### Why the weights change: the graph loses an arrow

# %%
# Figure: Seeing and doing as two graphs.
tri = {"older": (0.5, 0.6), "quit": (0, 0), "gain5": (1, 0)}
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.5))
draw_dag(axes[0], tri, [("older", "quit"), ("older", "gain5"), ("quit", "gain5")],
         styles={("older", "quit"): (ORANGE, 2.2, "-"), ("older", "gain5"): (ORANGE, 2.2, "-"),
                 ("quit", "gain5"): (BLUE, 2.2, "-")},
         title="Seeing: people choose", note="$P(z)\\,P(x \\mid z)\\,P(y \\mid x, z)$")
draw_dag(axes[1], tri, [("older", "gain5"), ("quit", "gain5")], boxed=["quit"],
         labels={"quit": "do(quit = x)"},
         styles={("older", "gain5"): (MUTED, 1.2, "-"), ("quit", "gain5"): (BLUE, 2.2, "-")},
         title="Doing: quitting is set", note="$P(z)\\,P(y \\mid x, z)$")
fig.tight_layout()
plt.show()


# %% [markdown]
# ## Paths, d-separation and the backdoor criterion

# %%
def show_paths(graph, x, y, given=()):
    rows = graph.path_status(x, y, conditioned=set(given))
    return pd.DataFrame({"path": [r["arrows"] for r in rows],
                         "type": [r["type"] for r in rows],
                         "open": [r["open"] for r in rows]})

show_paths(G, "quit", "gain")

# %% [markdown]
# ### When a path is open

# %%
show_paths(G, "quit", "gain", given=["clinic"])

# %%
print("advice and gain, given nothing:     ", G.d_separated("advice", "gain"))
print("advice and gain, given quit:        ", G.d_separated("advice", "gain", {"quit"}))
print("advice and gain, given quit and age:", G.d_separated("advice", "gain", {"quit", "age"}))

# %% [markdown]
# ### Checking the graph against data

# %%
implied = G.implied_independencies()
print(len(implied), "implied independences; the first four:")
for x, y, given in implied[:4]:
    print(f"   {x} is independent of {y}" + (f" given {sorted(given)}" if given else ""))

tests = G.test_implications(cohort)
tests.sort_values("partial_corr", key=abs, ascending=False).head(4).round(4)

# %%
# Figure: Every statement the graph makes about the simulated cohort, for conditioning sets of up to two variables.
names = list(cohort.columns)
rows = []
for x, y in combinations(names, 2):
    rest = [v for v in names if v not in (x, y)]
    for k in range(3):
        for given in combinations(rest, k):
            rows.append({"x": x, "y": y, "given": ", ".join(given),
                         "separated": G.d_separated(x, y, set(given)),
                         "r": partial_corr(cohort, x, y, given)})
statements = pd.DataFrame(rows)

jitter = np.random.default_rng(1).uniform(-0.28, 0.28, len(statements))
fig, ax = plt.subplots(figsize=(7.2, 2.6))
for row, (flag, colour) in enumerate([(False, ORANGE), (True, BLUE)]):
    s = statements[statements.separated == flag]
    ax.scatter(s.r, row + jitter[s.index], s=11, color=colour, alpha=0.6, linewidths=0)
ax.axvline(0, color=INK, lw=0.8, ls=":")
ax.set_yticks([0, 1])
ax.set_yticklabels(["d-connected", "d-separated"])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, 1.6)
ax.set_xlabel("partial correlation in the cohort")
fig.tight_layout()
plt.show()

print(statements.groupby("separated").r.agg(["size", lambda r: r.abs().max(), lambda r: r.abs().min()])
      .set_axis(["statements", "largest |r|", "smallest |r|"], axis=1).round(3))

# %%
(statements[~statements.separated].assign(abs_r=lambda s: s.r.abs())
 .sort_values("abs_r").head(4)[["x", "y", "given", "r"]].round(3))

# %%
other_world = world(20_000, seed=11, advice_on_gain=-0.8)
failed = G.test_implications(other_world)
failed[failed.p_holm < 0.05].round(4)


# %% [markdown]
# ### The backdoor criterion

# %%
def as_lists(sets):
    return [sorted(s) for s in sets]

print("minimal:", as_lists(G.adjustment_sets("quit", "gain")))
print("all:    ", as_lists(G.adjustment_sets("quit", "gain", minimal=False)))


# %% [markdown]
# ### The right set recovers the effect; the wrong ones do not

# %%
def adjusted(data, controls):
    formula = "gain ~ quit" + "".join(f" + {c}" for c in controls)
    with sp.silence("specification_search"):          # many sets, on purpose
        fit = sp.regress(formula, data, robust="hc1")
    return fit.params["quit"], fit.std_errors["quit"]

valid_sets = [frozenset(s) for s in G.adjustment_sets("quit", "gain", minimal=False)]
sets = [(), ("age",), ("age", "advice"), ("age", "diet"), ("age", "appetite"),
        ("age", "clinic"), ("age", "appetite", "clinic"), ("appetite", "clinic")]
table = pd.DataFrame([{
    "adjusting for": ", ".join(s) or "nothing",
    "backdoor criterion": frozenset(s) in valid_sets,
    "estimate": adjusted(cohort, s)[0], "se": adjusted(cohort, s)[1],
} for s in sets])
table.round(3)

# %%
# Figure: The coefficient on quitting under eight adjustment sets, with 95 per cent intervals.
fig, ax = plt.subplots(figsize=(7.2, 3.3))
for y, row in enumerate(table.iloc[::-1].itertuples()):
    colour = BLUE if row._2 else ORANGE
    ax.plot([row.estimate - 1.96 * row.se, row.estimate + 1.96 * row.se], [y, y], color=colour, lw=2)
    ax.scatter(row.estimate, y, color=colour, s=40, zorder=3)
    ax.text(row.estimate + 0.09, y, f"{row.estimate:.2f}", va="center", fontsize=8.5, color=INK)
ax.axvline(3, color=INK, lw=0.9, ls=":")
ax.text(3.03, len(table) - 0.45, "true effect", fontsize=8.5, color=INK)
ax.axvline(2, color=MUTED, lw=0.7, ls=":")
ax.text(1.97, len(table) - 0.45, "direct effect", fontsize=8.5, color=MUTED, ha="right")
ax.set_yticks(range(len(table)))
ax.set_yticklabels(table["adjusting for"].iloc[::-1])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, len(table) - 0.1)
ax.set_xlim(-0.6, 3.6)
ax.set_xlabel("estimated effect of quitting on weight gain, kg")
fig.tight_layout()
plt.show()

# %%
pick_vars = ["age", "advice", "diet", "appetite", "clinic"]
picker = {}
for k in range(len(pick_vars) + 1):
    for s in combinations(pick_vars, k):
        est, se = adjusted(cohort, s)
        picker[",".join(s)] = {
            "est": float(est), "se": float(se), "valid": frozenset(s) in valid_sets,
            "paths": [{"arrows": p["arrows"], "type": p["type"], "open": bool(p["open"])}
                      for p in G.path_status("quit", "gain", conditioned=set(s))]}

# %% [markdown]
# ## What randomization does to a graph: it deletes the arrows into treatment

# %%
G_rct = G.do("quit")
print("arrows removed:", sorted(set(G.edges) - set(G_rct.edges)))
print("adjustment sets after randomization:", as_lists(G_rct.adjustment_sets("quit", "gain")))
show_paths(G_rct, "quit", "gain")

# %%
# Figure: The cohort graph before and after randomization.
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.5))
effect = {e: (BLUE, 2.2, "-") for e in [("quit", "gain"), ("quit", "appetite"), ("appetite", "gain")]}
draw_dag(axes[0], POS, EDGES, title="Smokers choose", fontsize=8.5,
         styles={**effect, ("age", "quit"): (ORANGE, 2.2, "-"), ("age", "gain"): (ORANGE, 2.2, "-")})
pos_rct = {**POS, "coin": (-0.1, 0.05)}
draw_dag(axes[1], pos_rct, sorted(G_rct.edges) + [("coin", "quit")], title="A coin decides",
         fontsize=8.5, styles=effect)
fig.tight_layout()
plt.show()

# %%
trial = world(20_000, seed=12, randomize=True)
pd.Series({
    "difference in means": adjusted(trial, ())[0],
    "adjusting for age": adjusted(trial, ("age",))[0],
    "adjusting for clinic": adjusted(trial, ("clinic",))[0],
}).round(2).to_frame("estimate in the randomized cohort")

# %% [markdown]
# ### Weighting does the same surgery on data

# %%
ps = sp.propensity_score(cohort, treatment="quit", covariates=["age", "advice"])
w = sp.ps_weights(ps, cohort.quit, estimand="ATE", stabilize=True)

def wmean(x, weights):
    return float(np.average(x, weights=weights))

q, c = cohort.quit == 1, cohort.quit == 0
pd.DataFrame({
    "unweighted": {"mean age, quitters": cohort.age[q].mean(),
                   "mean age, continuing": cohort.age[c].mean(),
                   "share advised, quitters": cohort.advice[q].mean(),
                   "share advised, continuing": cohort.advice[c].mean(),
                   "difference in mean gain": cohort.gain[q].mean() - cohort.gain[c].mean()},
    "weighted": {"mean age, quitters": wmean(cohort.age[q], w[q]),
                 "mean age, continuing": wmean(cohort.age[c], w[c]),
                 "share advised, quitters": wmean(cohort.advice[q], w[q]),
                 "share advised, continuing": wmean(cohort.advice[c], w[c]),
                 "difference in mean gain": wmean(cohort.gain[q], w[q]) - wmean(cohort.gain[c], w[c])},
}).round(3)

# %%
# Figure: The age of quitters and continuing smokers in the cohort, before and after weighting by the inverse probability of the treatment received.
bins = np.linspace(-3.5, 3.5, 36)
fig, axes = plt.subplots(1, 2, figsize=(7.6, 2.8), sharey=True)
for ax, weights, title in [(axes[0], pd.Series(1.0, index=cohort.index), "Unweighted"),
                           (axes[1], w, "Weighted")]:
    for mask, colour, name in [(q, BLUE, "quit"), (c, ORANGE, "continued")]:
        ax.hist(cohort.age[mask], bins=bins, weights=weights[mask] / weights[mask].sum(),
                histtype="stepfilled", color=colour, alpha=0.35, edgecolor=colour, linewidth=1.4)
    ax.set_title(title, fontsize=10, loc="left", color=INK)
    ax.set_xlabel("age (standardized)")
axes[0].set_ylabel("share of group")
axes[0].text(1.25, 0.075, "quit", color=BLUE, fontsize=9)
axes[0].text(-3.3, 0.075, "continued", color=ORANGE, fontsize=9)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Finding adjustment sets with sp.dag

# %%
nhefs = sp.load_dataset("nhefs")
nh = nhefs[nhefs.wt82_71.notna()].copy()

covs = ["sex", "age", "smokeyrs", "smokeintensity", "wt71"]
among_covariates = ["age -> smokeyrs", "smokeyrs -> smokeintensity",
                    "sex -> smokeintensity", "sex -> wt71", "age -> wt71"]
spec = "; ".join(among_covariates
                 + [f"{v} -> qsmk" for v in covs] + [f"{v} -> wt82_71" for v in covs]
                 + ["qsmk -> wt82_71"])
N = sp.dag(spec)
print("adjustment sets:", as_lists(N.adjustment_sets("qsmk", "wt82_71")))

# %%
# Figure: A proposed graph for the NHEFS question.
pos_n = {"sex": (0.0, 1.0), "age": (0.55, 1.0), "smokeyrs": (1.1, 1.0),
         "smokeintensity": (1.75, 1.0), "wt71": (2.4, 1.0),
         "qsmk": (0.55, 0.0), "wt82_71": (1.85, 0.0)}
styles_n = {tuple(e.split(" -> ")): (ORANGE, 1.6, "-") for e in among_covariates}
styles_n[("qsmk", "wt82_71")] = (BLUE, 2.4, "-")
fig, ax = plt.subplots(figsize=(7.6, 4.0))
draw_dag(ax, pos_n, sorted(N.edges), styles=styles_n, height=0.13, pad=0.3,
         bend={("sex", "smokeintensity"): -0.22, ("sex", "wt71"): -0.27, ("age", "wt71"): -0.2})
ax.set_ylim(top=1.75)                      # room for the curved arrows
fig.tight_layout()
plt.show()

# %%
fit = sp.regress("wt82_71 ~ qsmk + " + " + ".join(covs), nh, robust="hc1")
lo, hi = fit.conf_int().loc["qsmk"]
print(f"effect of quitting: {fit.params['qsmk']:.2f} kg, 95% interval {lo:.2f} to {hi:.2f}")

# %% [markdown]
# ### Reading the summary

# %%
text = N.summary("qsmk", "wt82_71").splitlines()
print(text[3])
print("\n".join(text[text.index("Backdoor adjustment sets: 1 found"):]))

# %%
print(sorted(N.classify_variable("wt71", "qsmk", "wt82_71")))

# %% [markdown]
# ### Does the graph survive the data?

# %%
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    nh_tests = N.test_implications(nh)
nh_tests[["x", "y", "given", "partial_corr", "p_holm"]].round(4)

# %%
N2 = sp.dag(spec + "; sex -> smokeyrs; age -> smokeintensity; smokeyrs -> wt71")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    revised = N2.test_implications(nh)
print(revised[["x", "y", "given", "partial_corr", "p_holm"]].round(4).to_string(index=False))
print("adjustment sets:", as_lists(N2.adjustment_sets("qsmk", "wt82_71")))

# %% [markdown]
# ### A cause nobody measured

# %%
N3 = sp.dag(spec + "; scare -> qsmk; scare -> wt82_71", latent=["scare"])
print("adjustment sets:", as_lists(N3.adjustment_sets("qsmk", "wt82_71")))

result = sp.identify(N3, treatment="qsmk", outcome="wt82_71")
print("identifiable:", result.identifiable)
print(result.explanation)

# %%
print(sp.dag_examples())
F = sp.dag_example("frontdoor")
print(sorted(F.edges), "| latent:", sorted(F.latent_nodes))
print("backdoor sets:", as_lists(F.adjustment_sets("X", "Y")),
      "| frontdoor sets:", as_lists(F.frontdoor_sets("X", "Y")))
print("estimand:", sp.identify(F, "X", "Y").estimand)

# %%
r = np.random.default_rng(21)
u = r.normal(size=50_000)                          # never observed
fd = pd.DataFrame({"X": u + r.normal(size=50_000)})
fd["M"] = 0.8 * fd.X + r.normal(size=50_000)
fd["Y"] = 0.5 * fd.M + 1.5 * u + r.normal(size=50_000)

x_to_m = sp.regress("M ~ X", fd).params["X"]
m_to_y = sp.regress("Y ~ M + X", fd).params["M"]
print(f"regression of Y on X:      {sp.regress('Y ~ X', fd).params['X']:.3f}")
print(f"frontdoor: {x_to_m:.3f} x {m_to_y:.3f} = {x_to_m * m_to_y:.3f}")

# %% [markdown]
# ## Single-world intervention graphs: graphs and potential outcomes together

# %%
S = sp.swig(G, {"quit": "q"})
print(S.ascii())

# %%
# Figure: The single-world intervention graph of the cohort under an intervention that sets quitting to q.
pos_s = {"advice": (-0.3, 1.3), "age": (0.62, 1.3), "diet": (1.3, 1.3),
         "quit": (-0.14, 0.5), "q": (0.16, 0.5), "appetite": (0.62, 0.82),
         "gain": (1.25, 0.5), "clinic": (0.62, 0.05)}
swig_edges = [("advice", "quit"), ("age", "quit"), ("age", "gain"), ("diet", "gain"),
              ("q", "appetite"), ("q", "gain"), ("q", "clinic"),
              ("appetite", "gain"), ("gain", "clinic")]
fig, ax = plt.subplots(figsize=(6.6, 3.6))
draw_dag(ax, pos_s, swig_edges, boxed=["q"], width=0.24,
         labels={"appetite": "appetite(q)", "gain": "gain(q)", "clinic": "clinic(q)"},
         styles={e: (BLUE, 2.2, "-") for e in [("q", "appetite"), ("q", "gain"), ("appetite", "gain")]})
fig.tight_layout()
plt.show()

# %%
swig_graph = sp.dag("")
for parent, children in S.edges.items():
    for child in children:
        swig_graph.add_edge(parent, child)

y_q, age_q, clinic_q = "gain(quit=q)", "age(quit=q)", "clinic(quit=q)"
print("gain(q) independent of quit:                     ", swig_graph.d_separated(y_q, "quit"))
print("gain(q) independent of quit given age:           ", swig_graph.d_separated(y_q, "quit", {age_q}))
print("gain(q) independent of quit given age, clinic(q):", swig_graph.d_separated(y_q, "quit", {age_q, clinic_q}))

# %% [markdown]
# ## Can a graph be learned from data? Causal discovery

# %% [markdown]
# ### Graphs the data cannot tell apart

# %%
for spec3 in ["x -> m -> y", "x <- m <- y", "x <- m -> y", "x -> m <- y"]:
    g3 = sp.dag(spec3)
    cls = g3.equivalence_class()
    implied3 = [(a, b, sorted(z)) for a, b, z in g3.implied_independencies()]
    print(f"{spec3:13}  implies {implied3}  graphs with the same implications: {cls['n_dags']}")

# %%
# Figure: Two Markov equivalence classes.
fig, axes = plt.subplots(1, 4, figsize=(8.2, 1.9))
members = [[("x", "m"), ("m", "y")], [("y", "m"), ("m", "x")], [("m", "x"), ("m", "y")],
           [("x", "m"), ("y", "m")]]
for ax, edges, colour, title in zip(axes, members, [ORANGE] * 3 + [BLUE],
                                    ["One class", "", "", "Another class"]):
    draw_dag(ax, tri_pos, edges, styles={e: (colour, 2, "-") for e in edges}, title=title,
             width=0.22, height=0.14, pad=0.12)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The PC algorithm

# %%
for shape, d in triples.items():
    pc = sp.pc_algorithm(d, alpha=0.01)
    print(f"{shape:9} directed: {pc['edges']}   undirected: {pc['undirected_edges']}")

# %%
for shape, d in triples.items():
    nt = sp.notears(d.iloc[:2000])           # the first 2,000 rows, for speed
    print(f"{shape:9} {[(a, b) for a, b, weight in nt['edges']]}")

# %% [markdown]
# ### Discovery on the cohort

# %%
print("graphs equivalent to the cohort graph:", G.equivalence_class()["n_dags"])

pc = sp.pc_algorithm(cohort, alpha=0.01)
found, truth = set(pc["edges"]), set(G.edges)
verdict = pd.Series({
    "arrows found with the right direction": len(found & truth),
    "arrows found reversed": len({(b, a) for a, b in found} & truth),
    "true arrows missing": len({e for e in truth if e not in found and e[::-1] not in found}),
    "arrows found between unjoined nodes": len({e for e in found if e not in truth and e[::-1] not in truth}),
})
pc_small = sp.pc_algorithm(cohort.iloc[:5000], alpha=0.01)
print("same arrows from the first 5,000 rows:", set(pc_small["edges"]) == found)
verdict.to_frame("PC on the cohort")

# %%
# Figure: The true graph of the cohort and what the PC algorithm returns from 20,000 observations of it.
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.5))
draw_dag(axes[0], POS, EDGES, title="The truth", fontsize=8.5)
missing = [e for e in EDGES if e not in found and e[::-1] not in found]
styles_pc = {e: ((BLUE, 2.0, "-") if e in truth else (ORANGE, 2.0, "-")) for e in found}
styles_pc.update({e: (FAINT, 1.2, (0, (1, 2))) for e in missing})
draw_dag(axes[1], POS, sorted(found) + missing, styles=styles_pc,
         title="PC algorithm", fontsize=8.5)
fig.tight_layout()
plt.show()

# %%
for pair in [("quit", "appetite"), ("quit", "gain")]:
    given = sorted(pc["separating_sets"][pair])
    print(f"{pair[0]} and {pair[1]}: correlation {partial_corr(cohort, *pair):.3f}, "
          f"given {given}: {partial_corr(cohort, *pair, given):.3f}")
print("conflicting colliders:", pc["orientation_conflicts"])


# %% [markdown]
# ### Asking a language model for the graph

# %%
def typed_oracle(variables, descriptions):
    """Stands in for a language model. No model is called."""
    return sorted(G.edges) + [("advice", "gain")]

merged = sp.llm_dag(list(cohort.columns), oracle=typed_oracle, data=cohort,
                    alpha=0.01, merge_strategy="intersection")
print("proposed:", len(merged.oracle_edges), "arrows; kept:", len(merged.edges))
for a, b, why in sorted(merged.disagreements):
    print(f"   dropped {a} -> {b}: {why}")

# %% [markdown]
# ## Asking the agent, and where agents go wrong: a graph nobody checked

# %%
A = sp.dag("age -> quit; advice -> quit; appetite -> quit; clinic -> quit; "
           "age -> gain; diet -> gain; appetite -> gain; clinic -> gain; quit -> gain")
agent_set = sorted(A.adjustment_sets("quit", "gain")[0])
est, se = adjusted(cohort, agent_set)
print("adjustment set from the agent's graph:", agent_set)
print(f"estimate: {est:.2f} (se {se:.3f}); the truth is 3")

# %%
# Figure: The graph that generated the data and a graph written from the column names.
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.5))
draw_dag(axes[0], POS, EDGES, title="How the data were made", fontsize=8.5)
draw_dag(axes[1], POS, sorted(A.edges), title="The agent's graph", fontsize=8.5,
         styles={e: (ORANGE, 2.0, "-") for e in A.edges if e[::-1] in truth})
fig.tight_layout()
plt.show()

# %%
agent_tests = A.test_implications(cohort)
print(f"{(agent_tests.p_holm < 0.05).sum()} of {len(agent_tests)} implied independences rejected")
agent_tests.sort_values("partial_corr", key=abs, ascending=False).head(3)[
    ["x", "y", "given", "partial_corr"]].round(3)

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: one table, two graphs
#
# A hospital records 1,000 patients with the same illness. $Z$ is a yes-or-no
# characteristic, $X$ is whether the patient got a drug, and the outcome is
# recovery.
#
# | $Z$ | Drug | Patients | Recovered |
# |---|---|---:|---:|
# | yes | yes | 400 | 200 |
# | yes | no | 100 | 30 |
# | no | yes | 100 | 90 |
# | no | no | 400 | 280 |
#
# \(a\) Compute the share who recovered among patients who got the drug and
# among those who did not. (b) Compute the two shares that the adjustment
# formula gives, with $Z$ as the adjustment variable. (c) Suppose $Z$ is
# "severely ill on admission", and doctors gave the drug mostly to the
# severely ill. Draw the graph. Which of (a) and (b) is the effect of the
# drug? (d) Suppose instead that the drug was assigned by a coin, and $Z$ is
# "low blood pressure the day after", a known consequence of the drug. Draw
# the graph. Which of (a) and (b) is the effect now?

# %% [markdown]
# ### By hand: list the paths
#
# The graph in [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/11-causal-graphs.html#fig-dag-exr-paths) has a treatment $x$, an outcome $y$ and
# five other variables. $a$, $b$, $c$ and $m$ are measured before the
# treatment and $d$ after it.

# %%
# Figure: The graph for this exercise.
M = sp.dag("a -> x; a -> m; b -> m; b -> y; c -> x; c -> y; x -> d; d -> y; x -> y")
fig, ax = plt.subplots(figsize=(5.2, 3.2))
draw_dag(ax, {"a": (0, 1.0), "m": (0.5, 1.0), "b": (1, 1.0), "c": (0.5, 0.55),
              "x": (0, 0.1), "y": (1, 0.1), "d": (0.5, -0.3)},
         sorted(M.edges), width=0.2,
         styles={e: (BLUE, 2.2, "-") for e in [("x", "y"), ("x", "d"), ("d", "y")]})
fig.tight_layout()
plt.show()

# %% [markdown]
# \(a\) List every path between $x$ and $y$. Say which are causal and which
# are backdoor paths, and which are open when nothing is conditioned on. (b)
# Is $\{c\}$ a valid adjustment set? (c) A colleague says: "$m$ was measured
# before treatment, so adding it can do no harm." Is $\{c, m\}$ valid? (d)
# Name two ways to repair $\{c, m\}$ without removing $m$. (e) Is
# $\{c, d\}$ valid?

# %%
for given in [[], ["c"], ["c", "m"]]:
    print("given", given or "nothing")
    print(show_paths(M, "x", "y", given=given).to_string(index=False), "\n")
print("valid sets:", as_lists(M.adjustment_sets("x", "y", minimal=False)))

# %% [markdown]
# ### Chain, fork or collider?
#
# For each finding, name the three variables and the shape that joins them,
# and say what conditioning (or failing to condition) has done.
#
# \(a\) Towns that send more fire engines to a fire suffer more damage from
# it.
#
# \(b\) Among patients in a hospital, those admitted with a broken leg are
# less likely to have influenza than the other patients are. In the town as
# a whole, the two are unrelated.
#
# \(c\) A grant lets students give up paid work, and that raises their marks.
# An analyst compares students with and without the grant who work the same
# number of paid hours, and finds no difference in marks.
#
# \(d\) Among published trials of a treatment, the small trials report larger
# effects than the large ones.

# %% [markdown]
# ### Compute: a noisy copy of a collider
#
# The chapter says that conditioning on a descendant of a collider "does the
# same thing more weakly". Show it. Take the collider data in
# `triples["collider"]`, where `x` and `y` are independent and both affect
# `m`. Create a child of the collider, `child = m + noise * e`, with `e`
# standard normal, for noise levels 0, 0.5, 1, 2, 4 and 8. For each, report
# the correlation of `child` with `m` and the partial correlation of `x` and
# `y` given `child`. What does the result say about a study whose sample was
# selected on something only loosely related to a common effect of treatment
# and outcome?

# %%
col = triples["collider"].copy()
e_child = np.random.default_rng(1103).normal(size=len(col))

rows = {}
for noise in [0, 0.5, 1, 2, 4, 8]:
    col["child"] = col.m + noise * e_child
    rows[noise] = {"correlation of child and m": col.child.corr(col.m),
                   "x and y given child": partial_corr(col, "x", "y", ["child"])}
pd.DataFrame(rows).T.round(3).rename_axis("noise")


# %% [markdown]
# ### Compute: which arrows should the weights delete?
#
# The weighting analysis of this chapter put both parents of `quit` in the
# propensity model, and the text said that a model with `age` alone would
# also recover the effect. Fit four propensity models on `cohort`: `age`;
# `advice`; `age` and `advice`; `age` and `clinic`. For each, compute
# stabilized weights and report the weighted mean age and share advised in
# each group, the weighted difference in mean gain, the largest weight, and
# the effective sample size $(\sum w)^2 / \sum w^2$, which is the number of
# equally weighted observations that would give the same precision. (a) Which
# models recover 3, and why? (b) What does adding `advice` to the model with
# `age` buy, and what does it cost? (c) What happened with `clinic`?

# %%
def weighted_cohort(model):
    p = sp.propensity_score(cohort, treatment="quit", covariates=model)
    wt = sp.ps_weights(p, cohort.quit, estimand="ATE", stabilize=True)
    return {"mean age, quitters": wmean(cohort.age[q], wt[q]),
            "mean age, continuing": wmean(cohort.age[c], wt[c]),
            "share advised, quitters": wmean(cohort.advice[q], wt[q]),
            "share advised, continuing": wmean(cohort.advice[c], wt[c]),
            "difference in mean gain": wmean(cohort.gain[q], wt[q]) - wmean(cohort.gain[c], wt[c]),
            "largest weight": wt.max(),
            "effective sample size": wt.sum() ** 2 / (wt ** 2).sum()}

models = [["age"], ["advice"], ["age", "advice"], ["age", "clinic"]]
pd.DataFrame({", ".join(m): weighted_cohort(m) for m in models}).round(2)

# %% [markdown]
# ### Simulation: a variable measured before treatment that does harm
#
# Simulate the graph of [Exercise](https://brycewang-stanford.github.io/statspai-book/chapters/11-causal-graphs.html#exr-dag-paths-by-hand) with 50,000 observations: $a$,
# $b$ and $c$ standard normal, $m = a + b + 0.5\,e_m$, $x = a + c + e_x$,
# $d = x + e_d$ and $y = x + 0.5\,d + b + c + e_y$, all noise terms standard
# normal. (a) What is the total effect of $x$ on $y$? (b) Regress $y$ on $x$
# with these control sets: none; $c$; $c$ and $m$; $c$, $m$ and $a$; $c$ and
# $d$. Match each estimate to your answers in [Exercise](https://brycewang-stanford.github.io/statspai-book/chapters/11-causal-graphs.html#exr-dag-paths-by-hand). (c) A
# referee asks you to add $m$ "for robustness", and the estimate moves. Whose
# estimate should the reader believe?

# %%
rng_m = np.random.default_rng(1102)
n_m = 50_000
mb = pd.DataFrame(rng_m.normal(size=(n_m, 3)), columns=["a", "b", "c"])
mb["m"] = mb.a + mb.b + 0.5 * rng_m.normal(size=n_m)
mb["x"] = mb.a + mb.c + rng_m.normal(size=n_m)
mb["d"] = mb.x + rng_m.normal(size=n_m)
mb["y"] = mb.x + 0.5 * mb.d + mb.b + mb.c + rng_m.normal(size=n_m)

def slope_on_x(controls):
    with sp.silence("specification_search"):
        return sp.regress("y ~ x" + "".join(f" + {v}" for v in controls), mb).params["x"]

pd.Series({", ".join(s) or "nothing": slope_on_x(s)
           for s in [(), ("c",), ("c", "m"), ("c", "m", "a"), ("c", "d")]}).round(2).to_frame("coefficient on x")

# %% [markdown]
# ### Simulation: when can the data see a hidden cause?
#
# Rebuild the cohort of this chapter with one more variable, a health scare
# that makes smokers more likely to quit (add `1.0 * scare` inside the
# logistic function for `quit`) and lowers weight gain by one kilogram per
# unit (`- 1.0 * scare` in `gain`). `scare` is standard normal and is not
# recorded. The true effect of quitting is still 3. (a) Before running
# anything, use the graph: which of the independences implied by `G` should
# fail in data from this world? (b) Simulate 20,000 smokers, estimate the
# effect adjusting for `age`, and run `G.test_implications` on the recorded
# variables. (c) The chapter says that adding an unmeasured common cause of
# quitting and weight change to the NHEFS graph changes none of its testable
# implications. Confirm this by comparing the implied independences of `N`
# and `N3`. Why can the cohort's data see the hidden cause when the NHEFS
# data cannot?

# %%
rng_u = np.random.default_rng(1105)
n_u = 20_000
hid = pd.DataFrame({"age": rng_u.normal(size=n_u), "advice": rng_u.binomial(1, 0.3, n_u),
                    "diet": rng_u.normal(size=n_u), "scare": rng_u.normal(size=n_u)})
p_quit = 1 / (1 + np.exp(-(-1.0 + 0.9 * hid.age + 1.2 * hid.advice + 1.0 * hid.scare)))
hid["quit"] = rng_u.binomial(1, p_quit)
hid["appetite"] = hid.quit + rng_u.normal(size=n_u)
hid["gain"] = (2 * hid.quit + hid.appetite - 1.5 * hid.age + hid.diet
               - 1.0 * hid.scare + rng_u.normal(size=n_u))
hid["clinic"] = hid.quit + 0.3 * hid.gain + rng_u.normal(size=n_u)
recorded = hid.drop(columns="scare")

print(f"adjusting for age: {adjusted(recorded, ('age',))[0]:.2f}; the truth is 3")
hid_tests = G.test_implications(recorded)
print(f"{(hid_tests.p_holm < 0.05).sum()} of {len(hid_tests)} implied independences rejected:")
print(hid_tests[hid_tests.p_holm < 0.05][["x", "y", "given", "partial_corr", "p_holm"]]
      .round(4).to_string(index=False))

as_set = lambda graph: {(x, y, frozenset(z)) for x, y, z in graph.implied_independencies()}
print(f"\nNHEFS: {len(as_set(N))} implications without the scare, {len(as_set(N3))} with it; "
      f"the same list: {as_set(N) == as_set(N3)}")

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent for the effect of quitting on weight change in
# NHEFS, "using a DAG". It returns this.
#
# > I built the graph from the data file: each of the other variables has an
# > arrow into `qsmk` and into `wt82_71`. `adjustment_sets` returns one valid
# > set, containing all of them, so the effect is identified by the backdoor
# > criterion. I confirmed the direction of the arrows with
# > `sp.pc_algorithm`. Adjusting for the full set, the effect of quitting on
# > weight change is 0.00 kg (SE 0.00). The crude difference of 2.5 kg is
# > entirely explained by confounding: quitting does not cause weight gain.
#
# \(a\) The adjustment set includes `wt82`, the weight in 1982. Reproduce the
# agent's estimate by adding `wt82` to the five-covariate regression of the
# chapter, and explain the number. Then add `smkintensity82_71`, the change
# in cigarettes smoked per day between the two examinations, in place of
# `wt82`. Why is that one wrong too, although the estimate hardly moves? (b)
# Find four more problems in the report. (c) Write the instruction that
# would have prevented them.

# %%
for extra in [[], ["wt82"], ["smkintensity82_71"]]:
    with sp.silence("specification_search"):
        f = sp.regress("wt82_71 ~ qsmk + " + " + ".join(covs + extra), nh, robust="hc1")
    print(f"five covariates{' and ' + extra[0] if extra else '':24} "
          f"{f.params['qsmk']:6.2f} (SE {f.std_errors['qsmk']:.2f})")
