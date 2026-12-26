# %% [markdown]
# # Chapter 28. Mediation and Mechanisms
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Mediation and Mechanisms](https://brycewang-stanford.github.io/statspai-book/chapters/28-mediation.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/28-mediation.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import numpy as np, pandas as pd
# import statspai as sp
#
# r, n = np.random.default_rng(28), 5000                   # a simulated trial
# age, taste, quit = r.normal(size=n), r.normal(size=n), r.binomial(1, 0.5, n)
# appetite = quit + 0.5 * age + taste + r.normal(size=n)
# gain = 2 * quit + appetite - 1.5 * age + taste + r.normal(size=n)
# d = pd.DataFrame(dict(quit=quit, age=age, appetite=appetite, gain=gain))    # no taste
#
# fit = sp.mediate(d, y="gain", treat="quit", mediator="appetite", covariates=["age"],
#                  inference="robust", interaction=True).detail.set_index("effect")
# for label, k in [("total", "TE"), ("direct", "NDE"), ("indirect", "NIE")]:
#     low, high = fit.loc[k, ["ci_lower", "ci_upper"]]
#     print(f"{label:9s}{fit.estimate[k]:.2f}  ({low:.2f} to {high:.2f})")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN, FAINT = "#2a9d6f", "#c9ccd3"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})


def draw_dag(ax, pos, edges, styles=None, latent=(), bend=None, title=None,
             width=0.34, height=0.2, pad=0.16):
    """Draw a causal graph. `styles` maps an edge to (colour, width)."""
    styles, bend = styles or {}, bend or {}
    xs, ys = zip(*pos.values())
    ax.set_xlim(min(xs) - pad - width / 2, max(xs) + pad + width / 2)
    ax.set_ylim(min(ys) - pad - height / 2, max(ys) + pad + height / 2)
    ax.axis("off")
    if title:
        ax.set_title(title, fontsize=9.5, loc="left", color=INK)
    patches = {}
    for name, (x, y) in pos.items():
        w = max(width, 0.045 * len(name) + 0.1)
        patches[name] = FancyBboxPatch(
            (x - w / 2, y - height / 2), w, height, boxstyle="round,pad=0.01,rounding_size=0.07",
            facecolor="white", edgecolor="#bbbbbb", linewidth=1,
            linestyle=(0, (3, 2)) if name in latent else "-", zorder=2)
        ax.add_patch(patches[name])
        ax.text(x, y, name, ha="center", va="center", fontsize=9,
                color=MUTED if name in latent else INK, zorder=3)
    for a, b in edges:
        colour, lw = styles.get((a, b), (MUTED, 1.2))
        ax.add_patch(FancyArrowPatch(
            pos[a], pos[b], patchA=patches[a], patchB=patches[b], arrowstyle="-|>",
            mutation_scale=13, color=colour, linewidth=lw, shrinkA=2, shrinkB=2, zorder=1,
            connectionstyle=f"arc3,rad={bend.get((a, b), 0)}"))


# %% [markdown]
# ## The question: how much of the effect runs through the mediator?

# %%
def trial(n, seed, taste=1.0, interact=0.0):
    """A randomized trial of quitting. Returns the data, and what no analyst sees."""
    r = np.random.default_rng(seed)
    age, u, quit = r.normal(size=n), r.normal(size=n), r.binomial(1, 0.5, n)
    e_m, e_y = r.normal(size=n), r.normal(size=n)

    def M(a):                       # appetite a person would have under quit = a
        return 1.0 * a + 0.5 * age + taste * u + e_m
    def Y(a, m):                    # weight gain under quit = a with appetite set to m
        return 2.0 * a + 1.0 * m + interact * a * m - 1.5 * age + taste * u + e_y
    data = pd.DataFrame({"quit": quit, "age": age})
    data["appetite"] = M(quit)
    data["gain"] = Y(quit, data.appetite)
    po = pd.DataFrame({"Y(1,M(1))": Y(1, M(1)), "Y(1,M(0))": Y(1, M(0)),
                       "Y(0,M(1))": Y(0, M(1)), "Y(0,M(0))": Y(0, M(0)), "taste": u})
    return data, po

N = 5000
cohort, cohort_po = trial(N, seed=28, taste=1.0)      # taste acts, and is not recorded
arm = cohort.groupby("quit")[["appetite", "gain"]].mean()
print(arm.round(2).to_string())
print(f"\neffect of quitting on appetite: {arm.appetite[1] - arm.appetite[0]:.2f}")
print(f"effect of quitting on gain:     {arm.gain[1] - arm.gain[0]:.2f}")

# %%
# Figure: The trial as a graph.
pos = {"quit": (0, 0), "appetite": (1, 0.75), "gain": (2, 0), "taste": (2, 1.25)}
routes = {("quit", "appetite"): (BLUE, 2.4), ("appetite", "gain"): (BLUE, 2.4),
          ("quit", "gain"): (ORANGE, 2.4)}
base = [("quit", "appetite"), ("appetite", "gain"), ("quit", "gain")]

fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.5))
draw_dag(axes[0], {k: v for k, v in pos.items() if k != "taste"}, base, styles=routes,
         title="What we want to split")
draw_dag(axes[1], pos, base + [("taste", "appetite"), ("taste", "gain")], styles=routes,
         latent=("taste",), title="What the trial delivers")
axes[0].set_ylim(axes[1].get_ylim())
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Why randomizing treatment does not randomize the mediator

# %% [markdown]
# ### The regression everybody runs

# %%
total = sp.regress("gain ~ quit + age", cohort).params
both = sp.regress("gain ~ quit + appetite + age", cohort).params
print(f"gain ~ quit + age:             quit {total['quit']:.2f}")
print(f"gain ~ quit + appetite + age:  quit {both['quit']:.2f}, appetite {both['appetite']:.2f}")
print(f"'indirect effect', by subtraction: {total['quit'] - both['quit']:.2f}")

# %% [markdown]
# ### What conditioning on appetite does to the two arms

# %%
check = cohort.assign(taste=cohort_po.taste)      # the column no analyst has
print("taste, quitters minus others:", f"{sp.regress('taste ~ quit', check).params['quit']:.2f}")
print("the same, among people with equal appetite and age:",
      f"{sp.regress('taste ~ quit + appetite + age', check).params['quit']:.2f}")

# %%
for variable, reasons in sp.dag_example("discrimination").bad_controls("D", "Y").items():
    for reason in reasons:
        print(f"{variable}: {reason}")

# %% [markdown]
# ### How the error grows

# %%
# Figure: What the regression of gain on quit, appetite and age reports as the strength of the unrecorded cause changes.
grid = np.arange(0, 2.01, 0.25)
sims = []
for s in grid:
    d, _ = trial(N, seed=280 + int(100 * s), taste=s)
    t = sp.regress("gain ~ quit + age", d).params["quit"]
    c = sp.regress("gain ~ quit + appetite + age", d).params["quit"]
    sims.append((c, t - c))
sims = np.array(sims)

fine = np.linspace(0, 2, 101)
share = fine**2 / (1 + fine**2)
fig, ax = plt.subplots(figsize=(7, 3.2))
for k, (word, colour, truth, curve) in enumerate([("direct", ORANGE, 2, 2 - share),
                                                  ("indirect", BLUE, 1, 1 + share)]):
    ax.axhline(truth, color=colour, lw=1, ls=":")
    ax.plot(fine, curve, color=colour, lw=2.2)
    ax.scatter(grid, sims[:, k], color=colour, s=26, zorder=3)
    ax.text(2.04, curve[-1], f"reported {word} effect", color=colour, fontsize=8.5, va="center")
    ax.text(2.04, truth + (0.07 if k == 0 else -0.07), f"true {word}", color=colour, fontsize=8.5,
            va="center")
ax.set_xlim(0, 2.75)
ax.set_xticks(np.arange(0, 2.01, 0.5))
ax.set_ylim(0.6, 2.4)
ax.set_xlabel("strength of taste on appetite and on gain")
ax.set_ylabel("kg")
fig.tight_layout()
plt.show()


# %% [markdown]
# ## Controlled, natural and interventional effects

# %% [markdown]
# ### Eight smokers

# %%
def eight(theta=1.0, baseline=(1, 3, 0, 2, 2, 4, 1, 3)):
    t = pd.DataFrame({"person": range(1, 9), "M(0)": [1, 1, 0, 0, 0, 0, 0, 0],
                      "M(1)": [1, 1, 1, 1, 1, 1, 0, 0]}).set_index("person")
    b = np.array(baseline, dtype=float)
    for a in (0, 1):
        for m in (0, 1):
            t[f"Y({a},{m})"] = b + 2 * a + m + theta * a * m
    return t

def cross(t, a, a_m):
    """Y(a, M(a_m)): gain under treatment a with the appetite of treatment a_m."""
    return np.where(t[f"M({a_m})"] == 1, t[f"Y({a},1)"], t[f"Y({a},0)"])

people = eight()
for a, a_m in [(0, 0), (1, 1), (1, 0), (0, 1)]:
    people[f"Y({a},M({a_m}))"] = cross(people, a, a_m)
people.astype(int)


# %%
def effects(t):
    y = lambda a, a_m: cross(t, a, a_m).mean()       # mean of Y(a, M(a_m))
    return pd.Series({
        "total effect": y(1, 1) - y(0, 0),
        "controlled direct, appetite set to normal": (t["Y(1,0)"] - t["Y(0,0)"]).mean(),
        "controlled direct, appetite set to high": (t["Y(1,1)"] - t["Y(0,1)"]).mean(),
        "natural direct (pure)": y(1, 0) - y(0, 0),
        "natural indirect (total)": y(1, 1) - y(1, 0),
        "natural direct (total)": y(1, 1) - y(0, 1),
        "natural indirect (pure)": y(0, 1) - y(0, 0),
    })

pd.DataFrame({"theta = 1": effects(eight(1.0)), "theta = 0": effects(eight(0.0))})

# %% [markdown]
# ### Controlled direct effects

# %% [markdown]
# ### Natural direct and indirect effects

# %%
# Figure: The natural effects person by person.
fig, ax = plt.subplots(figsize=(7, 3.5))
kinds = {1: "high appetite\neither way", 3: "high appetite\nonly if they quit", 7: "normal appetite\neither way"}
for i, r in people.iterrows():
    start, middle, end = r["Y(0,M(0))"], r["Y(1,M(0))"], r["Y(1,M(1))"]
    for a, b, colour in [(start, middle, ORANGE), (middle, end, BLUE)]:
        if b > a:
            ax.annotate("", xy=(b, i), xytext=(a, i), zorder=2,
                        arrowprops=dict(arrowstyle="-|>", color=colour, lw=2.4, shrinkA=0, shrinkB=0))
    ax.scatter(start, i, s=34, color=INK, zorder=3)
    if end > middle:
        ax.scatter(middle, i, s=38, facecolor="white", edgecolor=INK, lw=1.2, zorder=3)
for i, word in kinds.items():
    ax.text(10.1, i + {1: 0.5, 3: 1.5, 7: 0.5}[i], word, ha="right", va="center", fontsize=8.5, color=MUTED)
for y in (2.5, 6.5):
    ax.axhline(y, color="#dddddd", lw=0.8)
for style, word in [(dict(marker="o", color=INK), "as a smoker"),
                    (dict(marker="o", markerfacecolor="white", markeredgecolor=INK), "as a quitter, appetite of a smoker"),
                    (dict(marker=">", color=MUTED), "as a quitter")]:
    ax.plot([], [], ls="", ms=6, label=word, **style)
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=8.5, handletextpad=0.1)
ax.set_ylim(8.6, 0.4)
ax.set_xlim(-0.4, 10.2)
ax.set_yticks(range(1, 9))
ax.set_xticks(range(0, 9))
ax.set_ylabel("person")
ax.set_xlabel("weight gain, kg")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Two decompositions, and the proportion mediated

# %%
# Figure: The total effect among the eight smokers, 3.25 kg, split in the two possible orders, with the indirect part in blue and the direct part in orange.
e = effects(eight(1.0))
fig, ax = plt.subplots(figsize=(7, 2.1))
rows = [("treatment first,\nthen mediator", e["natural direct (pure)"], e["natural indirect (total)"], True),
        ("mediator first,\nthen treatment", e["natural direct (total)"], e["natural indirect (pure)"], False)]
for y, (name, direct, indirect, direct_first) in enumerate(rows[::-1]):
    parts = [(direct, ORANGE, "direct"), (indirect, BLUE, "indirect")]
    left = 0
    for size, colour, word in (parts if direct_first else parts[::-1]):
        ax.barh(y, size, left=left, color=colour, alpha=0.8, height=0.55, edgecolor="white")
        ax.text(left + size / 2, y, f"{word} {size:.2f}" if size > 0.9 else f"{size:.2f}",
                ha="center", va="center", color="white", fontsize=9)
        left += size
    ax.text(3.32, y, f"{100 * indirect / e['total effect']:.0f}% mediated", va="center",
            fontsize=8.5, color=INK)
ax.set_yticks([0, 1])
ax.set_yticklabels([r[0] for r in rows[::-1]])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 4.3)
ax.set_xlabel("kg")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### Interventional effects

# %%
def drawn(t, a, share_high):      # mean gain under a when appetite is high with this probability
    return (share_high * t[f"Y({a},1)"] + (1 - share_high) * t[f"Y({a},0)"]).mean()

p0, p1 = people["M(0)"].mean(), people["M(1)"].mean()
print(f"share with high appetite: {p0:.2f} as smokers, {p1:.2f} as quitters")
print(f"interventional direct:   {drawn(people, 1, p0) - drawn(people, 0, p0):.2f}")
print(f"interventional indirect: {drawn(people, 1, p1) - drawn(people, 1, p0):.2f}")


# %% [markdown]
# ## What replaces randomization: sequential ignorability

# %% [markdown]
# ### Two assumptions, one of them free in a trial

# %% [markdown]
# ### The mediation formula, by hand

# %%
def recorded(t):
    """What a large trial of people like these would record."""
    share_high = {a: t[f"M({a})"].mean() for a in (0, 1)}
    cell = {(a, m): t.loc[t[f"M({a})"] == m, f"Y({a},{m})"].mean() for a in (0, 1) for m in (0, 1)}
    return share_high, cell

def mediation_formula(t):
    share_high, cell = recorded(t)
    ey = lambda a, a_m: cell[a, 1] * share_high[a_m] + cell[a, 0] * (1 - share_high[a_m])
    return pd.Series({"natural direct": ey(1, 0) - ey(0, 0), "natural indirect": ey(1, 1) - ey(1, 0),
                      "total": ey(1, 1) - ey(0, 0)})

def compare(t):
    truth = effects(t)[["natural direct (pure)", "natural indirect (total)", "total effect"]]
    return pd.DataFrame({"mediation formula": mediation_formula(t), "from the table": truth.to_numpy()})

share_high, cell = recorded(people)
print("mean gain by cell:", {k: float(v) for k, v in cell.items()})
print("share with high appetite:", {a: float(v) for a, v in share_high.items()})
compare(people)

# %%
# Figure: The mediation formula as a path.
fig, ax = plt.subplots(figsize=(7, 3.5))
mix = lambda a, share: (1 - share) * cell[a, 0] + share * cell[a, 1]
lo, hi = share_high[0], share_high[1]
for a, word in [(0, "kept smoking"), (1, "quit")]:
    ax.plot([0, 1], [cell[a, 0], cell[a, 1]], color=MUTED, lw=1.4, zorder=1)
    ax.scatter([0, 1], [cell[a, 0], cell[a, 1]], s=26, color=MUTED, zorder=2)
    ax.text(1.03, cell[a, 1], word, color=INK, va="center", fontsize=9)
    for m in (0, 1):
        ax.text(m, cell[a, m] + 0.22, f"{cell[a, m]:.0f}", color=MUTED, fontsize=8.5, ha="center", va="bottom")
for p0_, p1_, colour in [((lo, mix(0, lo)), (lo, mix(1, lo)), ORANGE), ((lo, mix(1, lo)), (hi, mix(1, hi)), BLUE)]:
    ax.annotate("", xy=p1_, xytext=p0_, zorder=3,
                arrowprops=dict(arrowstyle="-|>", color=colour, lw=2.6, shrinkA=4, shrinkB=4))
ax.scatter([lo, hi], [mix(0, lo), mix(1, hi)], s=48, color=INK, zorder=4)
ax.scatter([lo], [mix(1, lo)], s=48, facecolor="white", edgecolor=INK, lw=1.4, zorder=4)
ax.text(lo + 0.02, 3.4, f"direct: {mix(1, lo) - mix(0, lo):.2f}", color=ORANGE, va="center")
ax.text(0.53, 4.62, f"indirect: {mix(1, hi) - mix(1, lo):.2f}", color=BLUE, va="center")
ax.text(lo, mix(0, lo) - 0.2, f"smokers: {mix(0, lo):.2f}", color=INK, fontsize=8.5, ha="center", va="top")
ax.text(lo - 0.015, mix(1, lo) + 0.22, f"{mix(1, lo):.2f}", color=INK, fontsize=8.5, ha="right", va="bottom")
ax.text(hi, mix(1, hi) + 0.22, f"quitters: {mix(1, hi):.2f}", color=INK, fontsize=8.5, ha="center", va="bottom")
ax.set_xlim(-0.05, 1.25)
ax.set_ylim(1.3, 6.7)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
ax.set_xlabel("share of people with a high appetite")
ax.set_ylabel("mean gain, kg")
fig.tight_layout()
plt.show()

# %%
compare(eight(baseline=(3, 5, 0, 2, 2, 4, 1, 3))).round(2)

# %% [markdown]
# ### The ways it fails

# %%
# Figure: Sequential ignorability as a graph, and its two failures.
core = [("A", "M"), ("M", "Y"), ("A", "Y")]
bend = {("A", "Y"): 0.35}
fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.4))
p = {"A": (0, 0), "M": (1, 0), "Y": (2, 0)}
draw_dag(axes[0], {**p, "X": (1.5, 0.9)}, core + [("X", "M"), ("X", "Y")], bend=bend,
         title="Holds given X", width=0.3)
draw_dag(axes[1], {**p, "U": (1.5, 0.9)}, core + [("U", "M"), ("U", "Y")], bend=bend, latent=("U",),
         styles={("U", "M"): (ORANGE, 2.2), ("U", "Y"): (ORANGE, 2.2)},
         title="Unmeasured common cause", width=0.3)
draw_dag(axes[2], {**p, "L": (0.5, 0.9)}, core + [("A", "L"), ("L", "M"), ("L", "Y")],
         bend={**bend, ("L", "Y"): -0.25},
         styles={("A", "L"): (ORANGE, 2.2), ("L", "M"): (ORANGE, 2.2), ("L", "Y"): (ORANGE, 2.2)},
         title="Common cause affected by treatment", width=0.3)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Mediation analysis: sp.mediate, and mediate in Stata

# %%
clean, clean_po = trial(N, seed=28, taste=0.0)
mean_po = clean_po.drop(columns="taste").mean()
print(f"in these 5,000: natural indirect {mean_po['Y(1,M(1))'] - mean_po['Y(1,M(0))']:.3f}, "
      f"natural direct {mean_po['Y(1,M(0))'] - mean_po['Y(0,M(0))']:.3f}")

# %% [markdown]
# ### Difference and product, by hand

# %%
without = sp.regress("gain ~ quit + age", clean).params
with_m = sp.regress("gain ~ quit + appetite + age", clean).params
on_m = sp.regress("appetite ~ quit + age", clean).params

difference = without["quit"] - with_m["quit"]
product = on_m["quit"] * with_m["appetite"]
print(f"difference method: {without['quit']:.4f} - {with_m['quit']:.4f} = {difference:.4f}")
print(f"product method:    {on_m['quit']:.4f} x {with_m['appetite']:.4f} = {product:.4f}")
print(f"they differ by {abs(difference - product):.1e}")

# %% [markdown]
# ### sp.mediate, and three Stata commands

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# clean.assign(big=(clean.gain > 3).astype(int)).to_stata("med28.dta", write_index=False)
# trial(N, seed=28, taste=0.0, interact=0.5)[0].to_stata("med28i.dta", write_index=False)
# cohort.to_stata("med28u.dta", write_index=False)
# ```

# %%
fit = sp.mediate(clean, y="gain", treat="quit", mediator="appetite", covariates=["age"],
                 inference="robust")
print(fit.detail[["effect", "estimate", "se", "ci_lower", "ci_upper"]].round(4).to_string(index=False))

for how in ("delta", "bootstrap"):
    alt = sp.mediate(clean, y="gain", treat="quit", mediator="appetite", covariates=["age"],
                     inference=how, n_boot=500, seed=28)
    print(f"{how:>9}: indirect {alt.estimate:.4f}, standard error {alt.se:.4f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use med28, clear
# mediate (gain age) (appetite age) (quit), nointeraction
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# paramed gain, avar(quit) mvar(appetite) cvars(age) a0(0) a1(1) m(0) ///
#     yreg(linear) mreg(linear) nointeraction
# medeff (regress appetite quit age) (regress gain quit appetite age), ///
#     mediate(appetite) treat(quit) sims(1000) seed(28)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(mediation)
#
# clean <- as.data.frame(read_dta("med28.dta"))
# med_fit <- lm(appetite ~ quit + age, data = clean)
# out_fit <- lm(gain ~ quit + appetite + age, data = clean)
# set.seed(28)
# summary(mediate(med_fit, out_fit, treat = "quit", mediator = "appetite",
#                 robustSE = TRUE, sims = 1000))
# ```

# %% [markdown]
# ### A binary outcome

# %%
clean["big"] = (clean.gain > 3).astype(int)
risk = (clean_po.drop(columns="taste") > 3).mean()
truth_bin = pd.Series({"indirect": risk["Y(1,M(1))"] - risk["Y(1,M(0))"],
                       "direct": risk["Y(1,M(0))"] - risk["Y(0,M(0))"],
                       "total": risk["Y(1,M(1))"] - risk["Y(0,M(0))"]})

short = smf.logit("big ~ quit + age", clean).fit(disp=0)
long = smf.logit("big ~ quit + appetite + age", clean).fit(disp=0)
print(f"coefficient on quit: {short.params['quit']:.2f} without appetite, "
      f"{long.params['quit']:.2f} with it")
print(f"difference method: {short.params['quit'] - long.params['quit']:.2f} log-odds")
print(f"product method:    {on_m['quit']:.2f} x {long.params['appetite']:.2f} = "
      f"{on_m['quit'] * long.params['appetite']:.2f} log-odds")

# %%
med = smf.ols("appetite ~ quit + age", clean).fit()
sigma = np.sqrt(med.scale)

def po_mean(a, a_m, draws=100, seed=28):
    """Mean of Y(a, M(a_m)) from the two fitted models."""
    r = np.random.default_rng(seed)
    centre = med.predict(clean.assign(quit=a_m)).to_numpy()
    sims = [long.predict(clean.assign(quit=a, appetite=centre + r.normal(0, sigma, N))).mean()
            for _ in range(draws)]
    return float(np.mean(sims))

hand = pd.Series({"indirect": po_mean(1, 1) - po_mean(1, 0), "direct": po_mean(1, 0) - po_mean(0, 0),
                  "total": po_mean(1, 1) - po_mean(0, 0)})

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    fit_bin = sp.mediate(clean, y="big", treat="quit", mediator="appetite", covariates=["age"],
                         inference="robust", outcome_model="logit")
by_sp = fit_bin.detail.set_index("effect").estimate
pd.DataFrame({"by hand": hand, "sp.mediate": by_sp[["NIE", "NDE", "TE"]].to_numpy(),
              "truth in these 5,000": truth_bin}).round(3)

# %% [markdown]
# ### An interaction

# %%
inter, inter_po = trial(N, seed=28, taste=0.0, interact=0.5)
m = inter_po.mean()
truth_int = pd.Series({"NIE": m["Y(1,M(1))"] - m["Y(1,M(0))"], "NDE": m["Y(1,M(0))"] - m["Y(0,M(0))"],
                       "PNIE": m["Y(0,M(1))"] - m["Y(0,M(0))"], "TNDE": m["Y(1,M(1))"] - m["Y(0,M(1))"],
                       "TE": m["Y(1,M(1))"] - m["Y(0,M(0))"]})

short_i = sp.regress("gain ~ quit + age", inter).params["quit"]
long_i = sp.regress("gain ~ quit + appetite + age", inter).params
print(f"difference = product = {short_i - long_i['quit']:.3f}")

fit_int = sp.mediate(inter, y="gain", treat="quit", mediator="appetite", covariates=["age"],
                     inference="robust", interaction=True)
est = fit_int.detail.set_index("effect")
pd.DataFrame({"sp.mediate": est.estimate, "se": est.se, "truth": truth_int}).loc[truth_int.index].round(3)


# %% [markdown]
# ### A confounder that treatment moves: sp.mediate_interventional

# %%
def stressed(n, seed):
    r = np.random.default_rng(seed)
    quit = r.binomial(1, 0.5, n)
    stress = 1.0 * quit + r.normal(size=n)
    appetite = 1.0 * quit + 0.8 * stress + r.normal(size=n)
    gain = 1.0 * quit + 1.0 * appetite + 1.0 * stress + r.normal(size=n)
    return pd.DataFrame({"quit": quit, "stress": stress, "appetite": appetite, "gain": gain})

fb = stressed(20_000, seed=5)
print(f"total effect, difference in means: {fb.gain[fb.quit == 1].mean() - fb.gain[fb.quit == 0].mean():.2f}")


# %%
def split(result, direct, indirect):
    d = result.detail.set_index("effect").estimate
    return {"through appetite": d[indirect], "not through appetite": d[direct],
            "sum": d[indirect] + d[direct]}

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    ignore = sp.mediate(fb, y="gain", treat="quit", mediator="appetite", inference="delta")
    adjust = sp.mediate(fb, y="gain", treat="quit", mediator="appetite", covariates=["stress"],
                        inference="delta")
    interv = sp.mediate_interventional(fb, y="gain", treat="quit", mediator="appetite",
                                       tv_confounders=["stress"], n_mc=200, n_boot=200, seed=28)

names = ("ADE (direct)", "ACME (indirect)")
pd.DataFrame({
    "sp.mediate, stress ignored": split(ignore, *names),
    "sp.mediate, stress as a covariate": split(adjust, *names),
    "sp.mediate_interventional": split(interv, "IDE (interventional direct)",
                                       "IIE (interventional indirect)"),
    "truth": {"through appetite": 1.8, "not through appetite": 2.0, "sum": 3.8},
}).T.round(2)

# %%
# Figure: Three analyses of a mediator whose confounder, stress, is moved by the treatment.
rows = [("stress ignored", *split(ignore, *names).values()), ("stress as a covariate", *split(adjust, *names).values()),
        ("interventional", *split(interv, "IDE (interventional direct)", "IIE (interventional indirect)").values()),
        ("truth", 1.8, 2.0, 3.8)]
fig, ax = plt.subplots(figsize=(7, 2.5))
for i, (word, through, other, both) in enumerate(rows):
    solid = 1 if word == "truth" else 0.8
    ax.barh(i, through, color=BLUE, alpha=solid, height=0.6, edgecolor="white")
    ax.barh(i, other, left=through, color=ORANGE, alpha=solid, height=0.6, edgecolor="white")
    ax.text(through / 2, i, f"{through:.2f}", color="white", ha="center", va="center", fontsize=9, weight="bold")
    ax.text(through + other / 2, i, f"{other:.2f}", color="white", ha="center", va="center", fontsize=9, weight="bold")
ax.axvline(3.8, color=INK, lw=1, ls=":")
ax.text(3.85, 1, "1.8 kg lost: the paths\nthrough stress", color=MUTED, fontsize=8.5, va="center")
ax.set_yticks(range(4), [r[0] for r in rows])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.invert_yaxis()
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 5.2)
ax.set_xticks(range(5))
ax.text(0.9, -0.5, "through appetite", color=BLUE, fontsize=8.5, ha="center", va="bottom")
ax.text(3.25, -0.5, "not through appetite", color=ORANGE, fontsize=8.5, ha="center", va="bottom")
ax.set_xlabel("effect of quitting on weight gain, kg")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### How wrong would the assumption have to be? sp.mediate_sensitivity

# %%
sens = sp.mediate_sensitivity(cohort, y="gain", treat="quit", mediator="appetite",
                              covariates=["age"], rho_range=(-0.9, 0.95), n_grid=75)
at_half = float(np.interp(0.5, sens.rho_grid, sens.acme_at_rho))
print(f"indirect effect at rho = 0:   {sens.acme_at_zero:.3f}")
print(f"indirect effect at rho = 0.5: {at_half:.3f}")
print(f"rho at which it is zero:      {sens.rho_at_zero:.3f}")
print(f"product of the two shares of residual variance a confounder needs: {sens.r2star_threshold:.3f}")

# %%
# Figure: The indirect effect in the trial with unrecorded taste, as a function of the assumed correlation between the errors of the mediator and outcome models.
fig, ax = plt.subplots(figsize=(7, 3.3))
ax.fill_between(sens.rho_grid, sens.ci_lower, sens.ci_upper, color=BLUE, alpha=0.18, lw=0)
ax.plot(sens.rho_grid, sens.acme_at_rho, color=BLUE, lw=2.2)
ax.axhline(0, color=INK, lw=0.8)
for x, y, text, colour, dx, ha in [
        (0, sens.acme_at_zero, "assumed: no\ncommon cause", INK, -0.04, "right"),
        (0.5, at_half, "true correlation\nin this simulation", GREEN, 0.04, "left"),
        (sens.rho_at_zero, 0, "indirect effect\nwould be zero", ORANGE, -0.04, "right")]:
    ax.scatter(x, y, color=colour, s=45, zorder=3)
    ax.text(x + dx, y + (0.32 if ha == "left" else -0.1), text, color=colour, fontsize=8.5,
            ha=ha, va="top" if ha == "right" else "bottom")
ax.set_xlim(-0.9, 0.95)
ax.set_ylim(-0.6, 3.4)
ax.set_xlabel("assumed correlation between the two errors, ρ")
ax.set_ylabel("indirect effect, kg")
fig.tight_layout()
plt.show()

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# near = sp.mediate_sensitivity(cohort, y="gain", treat="quit", mediator="appetite",
#                               covariates=["age"], rho_range=(0.8, 0.9), n_grid=51)
# print(f"{np.interp(0, -near.acme_at_rho, near.rho_grid):.4f}")
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# use med28u, clear
# medsens (regress appetite quit age) (regress gain quit appetite age), ///
#     mediate(appetite) treat(quit) sims(200)
# ```

# %% [markdown]
# *R:*
#
# ```r
# cohort <- as.data.frame(read_dta("med28u.dta"))
# med_u <- mediate(lm(appetite ~ quit + age, data = cohort),
#                  lm(gain ~ quit + appetite + age, data = cohort),
#                  treat = "quit", mediator = "appetite", sims = 200)
# sens <- medsens(med_u, rho.by = 0.01, effect.type = "indirect")
# c("rho at which the indirect effect is 0" = sens$err.cr.d)
# ```

# %% [markdown]
# ## The front-door criterion

# %%
# Figure: The front-door graph.
fig, ax = plt.subplots(figsize=(5.6, 2.1))
draw_dag(ax, {"quit": (0, 0), "appetite": (1, 0), "gain": (2, 0), "scare": (1, 0.85)},
         [("quit", "appetite"), ("appetite", "gain"), ("scare", "quit"), ("scare", "gain")],
         styles={("quit", "appetite"): (BLUE, 2.4), ("appetite", "gain"): (GREEN, 2.4)},
         latent=("scare",))
fig.tight_layout()
plt.show()

# %% [markdown]
# ### By hand

# %%
# Figure: The front-door calculation as a path.
cells = {"kept smoking": (2.7, 4.7), "quit": (1.5, 3.5)}
average = tuple(0.6 * a + 0.4 * b for a, b in zip(*cells.values()))
on = lambda ends, share: (1 - share) * ends[0] + share * ends[1]
fig, ax = plt.subplots(figsize=(7, 3.5))
for word, ends in cells.items():
    ax.plot([0, 1], ends, color=MUTED, lw=1.4, marker="o", ms=4, zorder=1)
    ax.text(1.03, ends[1], word, color=MUTED, va="center", fontsize=9)
ax.plot([0, 1], average, color=GREEN, lw=1.4, zorder=1)
ax.text(1.03, average[1], "averaged over the cohort", color=GREEN, va="center", fontsize=9)
for p0_, p1_, colour, dash in [((0.2, on(cells["kept smoking"], 0.2)), (0.7, on(cells["quit"], 0.7)), ORANGE, (0, (3, 2))),
                               ((0.2, on(average, 0.2)), (0.7, on(average, 0.7)), GREEN, "-")]:
    ax.annotate("", xy=p1_, xytext=p0_, zorder=3,
                arrowprops=dict(arrowstyle="-|>", color=colour, lw=2.4, ls=dash, shrinkA=4, shrinkB=4))
    ax.scatter(*zip(p0_, p1_), s=36, color=colour, zorder=4)
ax.text(0.2, 3.27, "3.1", color=ORANGE, ha="center", va="bottom", fontsize=9)
ax.text(0.71, 2.72, "2.9 (−0.2)", color=ORANGE, ha="left", va="top", fontsize=9)
ax.text(0.2, 2.45, "2.62", color=GREEN, ha="center", va="top", fontsize=9)
ax.text(0.72, 3.52, "3.62 (+1.0)", color=GREEN, ha="left", va="top", fontsize=9)
ax.set_xlim(-0.05, 1.42)
ax.set_ylim(1.2, 5)
ax.set_xticks([0, 0.2, 0.7, 1])
ax.set_xlabel("share of people with a high appetite")
ax.set_ylabel("mean gain, kg")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### sp.frontdoor

# %%
def scared(n, seed, bypass=0.0, leak=0.0):
    r = np.random.default_rng(seed)
    scare = r.binomial(1, 0.26, n)
    quit = r.binomial(1, 0.27 + 0.5 * scare)
    high = r.binomial(1, 0.2 + 0.5 * quit + leak * scare)
    gain = 3 + 2.0 * high - 3.0 * scare + bypass * quit + r.normal(size=n)
    return pd.DataFrame({"quit": quit, "high": high, "gain": gain})

def front_door_by_hand(d):
    share = d.quit.value_counts(normalize=True)                    # P(d')
    high = d.groupby("quit").high.mean()                           # P(M = 1 | d)
    cell = d.groupby(["high", "quit"]).gain.mean().unstack()       # E[Y | d', m]
    if_all = {m: (cell.loc[m] * share).sum() for m in (0, 1)}      # step two
    do = {q: high[q] * if_all[1] + (1 - high[q]) * if_all[0] for q in (0, 1)}
    return do[1] - do[0]

rows = {}
for name, kw, truth in [("criterion holds", {}, 1.0),
                        ("2 kg bypass appetite", {"bypass": 2.0}, 3.0),
                        ("scare also raises appetite", {"leak": 0.25}, 1.0)]:
    d = scared(20_000, seed=28, **kw)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fd = sp.frontdoor(d, y="gain", d="quit", m="high", n_boot=200, seed=28)
    rows[name] = {"difference in means": d.gain[d.quit == 1].mean() - d.gain[d.quit == 0].mean(),
                  "front door by hand": front_door_by_hand(d), "sp.frontdoor": fd.estimate,
                  "se": fd.se, "truth": truth}
pd.DataFrame(rows).T.round(3)


# %% [markdown]
# ## Principal stratification

# %% [markdown]
# ### Outcomes that exist only for some

# %%
def older(n, seed, hidden=0.0):
    r = np.random.default_rng(seed)
    health, frail, quit = r.normal(size=n), r.normal(size=n), r.binomial(1, 0.5, n)
    latent = 0.6 + 1.0 * health - hidden * frail + r.normal(size=n)
    s0, s1 = (latent > 0).astype(int), (latent + 0.7 > 0).astype(int)     # alive at ten years
    y0 = 2 + 1.5 * health - 1.5 * hidden * frail + r.normal(0, 1.2, n)    # gain as a smoker
    alive = np.where(quit == 1, s1, s0)
    gain = np.where(alive == 1, y0 + 3.0 * quit, np.nan)                  # quitting adds 3 kg
    return (pd.DataFrame({"quit": quit, "health": health, "alive": alive, "gain": gain}),
            pd.Series({"always-survivors": s0.mean(), "saved by quitting": (s1 - s0).mean(),
                       "die either way": 1 - s1.mean()}))

old, old_strata = older(20_000, seed=28)
living = old[old.alive == 1]
naive = living.gain[living.quit == 1].mean() - living.gain[living.quit == 0].mean()
print(old_strata.round(3).to_string())
print(f"\nalive at ten years: {old.alive[old.quit == 1].mean():.3f} of quitters, "
      f"{old.alive[old.quit == 0].mean():.3f} of smokers")
print(f"difference in mean gain among the living: {naive:.2f} kg  (the effect is 3 for everyone)")

# %%
# Figure: Who is alive in each arm at ten years.
fig, ax = plt.subplots(figsize=(7, 1.9))
a, s = old_strata["always-survivors"], old_strata["saved by quitting"]
ax.barh([0, 1], [1, 1], color=FAINT, alpha=0.5, height=0.55)
ax.barh([0, 1], [a, a], color=BLUE, alpha=0.85, height=0.55, edgecolor="white")
ax.barh(0, s, left=a, color=BLUE, alpha=0.4, height=0.55, edgecolor="white")
for x, y, word, colour in [(a / 2, 1, "always-survivors", "white"), (a / 2, 0, "always-survivors", "white"),
                           (a + s / 2, 0, "saved", INK)]:
    ax.text(x, y, word, ha="center", va="center", color=colour, fontsize=9)
ax.text(0.99, 1, "dead: no weight to compare", ha="right", va="center", color=MUTED, fontsize=8.5)
ax.set_yticks([0, 1])
ax.set_yticklabels(["quit", "kept smoking"])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 1)
ax.set_xlabel("share of each arm")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What sp.principal_strat estimates

# %%
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    mono = sp.principal_strat(old, y="gain", treat="quit", strata="alive",
                              method="monotonicity", n_boot=200, seed=28)
print({k: round(v, 3) for k, v in mono.strata_proportions.items()})
print(mono.bounds[["quantity", "estimate", "ci_lower", "ci_upper"]].round(2).to_string(index=False))


# %%
def score_by_hand(d):
    p1 = smf.logit("alive ~ health", d[d.quit == 1]).fit(disp=0).predict(d)
    p0 = smf.logit("alive ~ health", d[d.quit == 0]).fit(disp=0).predict(d)
    q, c = (d.quit == 1) & (d.alive == 1), (d.quit == 0) & (d.alive == 1)
    return np.average(d.gain[q], weights=(p0 / p1)[q]) - d.gain[c].mean()

def score_sp(d):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = sp.principal_strat(d, y="gain", treat="quit", strata="alive",
                                 method="principal_score", covariates=["health"], n_boot=100, seed=28)
    return fit.effects.set_index("stratum").loc["Always-taker PCE", ["estimate", "se"]]

old_hidden, _ = older(20_000, seed=28, hidden=1.0)
rows = {}
for name, d in [("health explains survival", old), ("an unrecorded frailty as well", old_hidden)]:
    alive = d[d.alive == 1]
    lo, hi = sp.principal_strat(d, y="gain", treat="quit", strata="alive", n_boot=0).bounds.estimate
    est = score_sp(d)
    rows[name] = {"survivors compared": alive.gain[alive.quit == 1].mean() - alive.gain[alive.quit == 0].mean(),
                  "principal score, by hand": score_by_hand(d), "sp.principal_strat": est["estimate"],
                  "se": est["se"], "lower bound": lo, "upper bound": hi}
pd.DataFrame(rows).T.round(2)

# %% [markdown]
# ## Asking the agent, and where agents go wrong: controlling for the mediator

# %%
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    rep = sp.mediate(cohort, y="gain", treat="quit", mediator="appetite", covariates=["age"],
                     inference="robust", interaction=True)
r = rep.detail.set_index("effect")
print(r.loc[["TE", "NIE", "PNIE", "NDE"], ["estimate", "ci_lower", "ci_upper"]].round(2).to_string())
for rho in (0.2, 0.4, 0.6):
    print(f"rho = {rho}: indirect effect {np.interp(rho, sens.rho_grid, sens.acme_at_rho):.2f} kg")

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: four cell means and two shares
#
# A large trial assigns a training course by coin. The mediator is whether the
# person holds a certificate a year later, and the outcome is monthly
# earnings, in hundreds of dollars. The trial records this:
#
# | | No course | Course |
# |---|---|---|
# | Share holding a certificate | 0.20 | 0.60 |
# | Mean earnings, no certificate | 10 | 12 |
# | Mean earnings, certificate | 14 | 20 |
#
# \(a\) Compute the total effect, and the controlled direct effect of the
# course at each level of the mediator.
#
# \(b\) Use the mediation formula to compute the mean of $Y(1, M(0))$ and of
# $Y(0, M(1))$, and from them the natural direct and indirect effects in both
# decompositions.
#
# \(c\) Give the proportion mediated in each decomposition. Why do they
# differ, and what would have to be true of the table for them to agree?
#
# \(d\) Which of your answers would survive if people who would get a
# certificate anyway were also more able?

# %%
share_cert = {0: 0.2, 1: 0.6}
earn = {(0, 0): 10, (0, 1): 14, (1, 0): 12, (1, 1): 20}                 # (course, certificate)
ey = lambda a, a_m: earn[a, 1] * share_cert[a_m] + earn[a, 0] * (1 - share_cert[a_m])
by_formula = pd.Series({"total": ey(1, 1) - ey(0, 0),
                        "NDE": ey(1, 0) - ey(0, 0), "NIE": ey(1, 1) - ey(1, 0),
                        "PNIE": ey(0, 1) - ey(0, 0), "TNDE": ey(1, 1) - ey(0, 1)}).round(2)
print(by_formula.to_string())
print(f"proportion mediated: {by_formula.NIE / by_formula.total:.0%} or {by_formula.PNIE / by_formula.total:.0%}")

# %% [markdown]
# ### By hand: bounds for the always-survivors
#
# A trial randomizes 200 patients in intensive care, 100 to a new treatment.
# At 90 days, 60 of the controls and 80 of the treated are alive, and the
# survivors rate their quality of life from 0 to 10. The 60 surviving controls
# average 4. Of the 80 surviving treated patients, 20 score 2, 40 score 5 and
# 20 score 8. Assume the treatment kills nobody.
#
# \(a\) Give the shares of the three principal strata. What fraction of the
# surviving treated patients are always-survivors?
#
# \(b\) Compute the comparison of survivors. For which group is it a causal
# effect?
#
# \(c\) Compute the bounds on the effect of treatment on quality of life
# among the always-survivors.
#
# \(d\) The investigators believe the patients saved by the treatment are the
# sickest of the survivors. What does that belief do to the answer?

# %%
ward = pd.DataFrame([(0, 1, 4.0)] * 60 + [(0, 0, np.nan)] * 40 + [(1, 1, 2.0)] * 20
                    + [(1, 1, 5.0)] * 40 + [(1, 1, 8.0)] * 20 + [(1, 0, np.nan)] * 20,
                    columns=["treated", "alive", "score"])
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    check = sp.principal_strat(ward, y="score", treat="treated", strata="alive", method="monotonicity", n_boot=0)
print({k: round(v, 2) for k, v in check.strata_proportions.items()})
print(check.bounds[["quantity", "estimate"]].to_string(index=False))

# %% [markdown]
# ### True or false?
#
# Say whether each statement is true, and why.
#
# \(a\) A trial that randomizes quitting identifies the effect of quitting on
# appetite and the effect of quitting on weight gain, and no other arrow of
# [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/28-mediation.html#fig-med-dag).
#
# \(b\) A trial that randomizes both quitting and an appetite suppressant, in
# a two-by-two design, identifies the natural direct effect of quitting.
#
# \(c\) The total effect minus the controlled direct effect is the part of the
# effect that runs through the mediator.
#
# \(d\) Withdrawal stress is caused by quitting, and it raises appetite and
# weight. Stress was measured, so adding it as a covariate in `sp.mediate`
# satisfies sequential ignorability.
#
# \(e\) An unmeasured cause of quitting and of weight gain makes the
# front-door estimate wrong.
#
# \(f\) Quitting was randomized, so among the participants who are alive at
# ten years the quitters and the continuing smokers are comparable.

# %% [markdown]
# ### Compute: "treatment was randomized, so no covariates are needed"
#
# In `clean`, taste does nothing and age is the only common cause of appetite
# and gain. Sequential ignorability holds given age. \(a\) Run `sp.mediate`
# on `clean` without `covariates`. What happens to the total, direct and
# indirect effects, compared with the chapter's fit, and why does the
# indirect effect move in the direction it does? \(b\) Run
# `sp.mediate_sensitivity` on the same three columns, with
# `rho_range=(-0.6, 0.6)`, `n_grid=25` and `eps=1e-8`. At what $\rho$ is the
# indirect effect zero? \(c\) In a simulation the $\rho$ that the omission
# of age produces can be computed: it is the correlation between
# `appetite - quit` and `gain - 2 * quit - appetite`, the errors of the two
# models at their true coefficients. Compute it and read the sensitivity
# curve there.

# %%
no_age = sp.mediate(clean, y="gain", treat="quit", mediator="appetite", inference="robust")
both_fits = pd.DataFrame({"age omitted": no_age.detail.set_index("effect").estimate,
                          "age included": fit.detail.set_index("effect").estimate})
print(both_fits.loc[["NIE", "NDE", "TE"]].round(3).to_string())

sens_age = sp.mediate_sensitivity(clean, y="gain", treat="quit", mediator="appetite",
                                  rho_range=(-0.6, 0.6), n_grid=25, eps=1e-8)
rho_age = np.corrcoef(clean.appetite - clean.quit, clean.gain - 2 * clean.quit - clean.appetite)[0, 1]
print(f"\nindirect effect is zero at rho = {sens_age.rho_at_zero:.2f}")
print(f"rho produced by omitting age: {rho_age:.2f}")
print(f"indirect effect at that rho: {np.interp(rho_age, sens_age.rho_grid, sens_age.acme_at_rho):.2f}")

# %% [markdown]
# ### Compute: age as a "mediator"
#
# The chapter says that a logit coefficient changes when another strong
# predictor of the outcome enters the model, whether or not that predictor is
# related to treatment. Check it with age in `clean`, where quitting was
# assigned by coin. \(a\) Fit the logit of `big` on `quit`, and on `quit` and
# `age`. Do the same by least squares for `gain` and for `big`. Apply the
# difference method to each pair. \(b\) Compute the effect of quitting on
# the share who gain more than 3 kg from the logit with age, by predicting
# for everyone under each treatment and averaging. \(c\) What does the
# difference method report for the logit, and what does that say about using
# it to measure mediation?

# %%
pairs = {}
for name, rhs in [("quit", "quit"), ("quit and age", "quit + age")]:
    pairs[name] = {"logit, more than 3 kg": smf.logit(f"big ~ {rhs}", clean).fit(disp=0).params["quit"],
                   "least squares, more than 3 kg": sp.regress(f"big ~ {rhs}", clean).params["quit"],
                   "least squares, gain in kg": sp.regress(f"gain ~ {rhs}", clean).params["quit"]}
pairs = pd.DataFrame(pairs)
pairs["difference method"] = pairs["quit"] - pairs["quit and age"]
print(pairs.round(3).to_string())

with_age = smf.logit("big ~ quit + age", clean).fit(disp=0)
standardized = (with_age.predict(clean.assign(quit=1)) - with_age.predict(clean.assign(quit=0))).mean()
print(f"\nmean age, quitters minus others: {clean.age[clean.quit == 1].mean() - clean.age[clean.quit == 0].mean():.3f}")
print(f"effect on the share gaining more than 3 kg, from the logit with age: {standardized:.3f}")

# %% [markdown]
# ### Simulation: a mediator measured at the final visit
#
# Simulate a trial of 5,000 smokers with `np.random.default_rng(2806)`.
# Quitting is a coin. Weight gain is $3 \times$ quit plus noise with standard
# deviation 2. At the final visit, when weight is recorded, the nurse also
# records belt size, which is half the weight gain plus noise with standard
# deviation 1. Nothing else happens: belt size does not affect weight. \(a\)
# Run `sp.mediate` with belt size as the mediator. What does it report? \(b\)
# Run `sp.mediate_sensitivity`. Does the sensitivity analysis warn you? \(c\)
# Which assumption failed, and what in the design of a study prevents it?

# %%
rng_rev = np.random.default_rng(2806)
n_rev = 5000
quit_rev = rng_rev.binomial(1, 0.5, n_rev)
gain_rev = 3.0 * quit_rev + rng_rev.normal(0, 2, n_rev)              # quitting and noise, nothing else
belt_rev = 0.5 * gain_rev + rng_rev.normal(0, 1, n_rev)              # a consequence of the gain
late = pd.DataFrame({"quit": quit_rev, "belt": belt_rev, "gain": gain_rev})

rev = sp.mediate(late, y="gain", treat="quit", mediator="belt", inference="robust")
print(rev.detail[["effect", "estimate", "ci_lower", "ci_upper"]].round(3).to_string(index=False))
rev_sens = sp.mediate_sensitivity(late, y="gain", treat="quit", mediator="belt", n_grid=37, eps=1e-8)
print(f"\nrho at which the indirect effect is zero: {rev_sens.rho_at_zero:.2f}")

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent the trial file `cohort` and ask how much of the
# effect of quitting on weight is due to appetite. It returns this.
#
# > Quitting was randomized, so no covariates are needed. `sp.mediate` gives
# > an indirect effect through appetite of 1.17 kg (95% bootstrap interval
# > 1.07 to 1.29, p = 0.002) and a direct effect of 1.80 kg. The interval
# > excludes zero, so mediation by appetite is established: appetite accounts
# > for 39 per cent of the effect of quitting. As a check on a binary outcome,
# > in a logit for gaining more than 3 kg the coefficient on quitting falls
# > from 1.94 to 1.57 when appetite is added, so about 19 per cent is mediated
# > on that scale. Because assignment was by coin, no sensitivity analysis is
# > required.
#
# Find five problems. Then write the instruction that would have prevented
# them.

# %%
agent = sp.mediate(cohort, y="gain", treat="quit", mediator="appetite", n_boot=500, seed=28)
with_age_fit = sp.mediate(cohort, y="gain", treat="quit", mediator="appetite", covariates=["age"],
                          n_boot=500, seed=28)
print(pd.DataFrame({"no covariates": agent.detail.set_index("effect").estimate,
                    "with age": with_age_fit.detail.set_index("effect").estimate}).round(2).to_string())
low, high = agent.detail.loc[0, ["ci_lower", "ci_upper"]]
print(f"no covariates, indirect effect: 95% bootstrap interval {low:.2f} to {high:.2f}")

cohort_big = cohort.assign(big=(cohort.gain > 3).astype(int))
b_short = smf.logit("big ~ quit", cohort_big).fit(disp=0).params["quit"]
b_long = smf.logit("big ~ quit + appetite", cohort_big).fit(disp=0).params["quit"]
print(f"\nlogit coefficient on quit: {b_short:.2f}, with appetite {b_long:.2f}, fall {1 - b_long / b_short:.0%}")
