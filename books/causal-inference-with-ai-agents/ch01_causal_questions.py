# %% [markdown]
# # Chapter 1. Causal Questions in Three Languages
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Causal Questions in Three Languages](https://brycewang-stanford.github.io/statspai-book/chapters/01-causal-questions.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/01-causal-questions.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import numpy as np, pandas as pd, statspai as sp
#
# rng, n = np.random.default_rng(2026), 10_000
# prior = rng.gamma(4, 3.5, n)                  # earnings last year
# y0 = 6 + 0.9 * prior + rng.normal(0, 3, n)    # earnings without the course
# y1 = y0 + 2 + rng.normal(0, 1, n)             # earnings with it
# chose = rng.binomial(1, 0.1 + 0.8 / (1 + np.exp((prior - 12) / 3)))
# coin = rng.binomial(1, 0.5, n)
# for rule, d, controls in [("workers choose", chose, ""),
#                           ("a coin decides", coin, ""),
#                           ("choose, adjusted", chose, " + prior")]:
#     df = pd.DataFrame({"earnings": np.where(d == 1, y1, y0),
#                        "training": d, "prior": prior})
#     fit = sp.regress("earnings ~ training" + controls, df, robust="hc2")
#     print(f"{rule:18s}{fit.params['training']:5.2f}")
# ```

# %%
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})
import logging
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

# %% [markdown]
# ## Association is not causation: one dataset, two answers

# %%
rng = np.random.default_rng(2026)
n = 10_000

prior = rng.gamma(shape=4, scale=3.5, size=n)      # earnings last year
y0 = 6 + 0.9 * prior + rng.normal(0, 3, n)         # earnings without the course
y1 = y0 + 2 + rng.normal(0, 1, n)                  # earnings with the course

print(f"Average effect of the course: {(y1 - y0).mean():.2f}")

# %%
# Low earners enrol more often: the probability falls from 0.9 to 0.1.
p_enrol = 0.1 + 0.8 / (1 + np.exp((prior - 12) / 3))
chose = rng.binomial(1, p_enrol)
coin = rng.binomial(1, 0.5, n)

# We observe only the earnings that go with the treatment received.
obs = pd.DataFrame({"prior": prior, "training": chose,
                    "earnings": np.where(chose == 1, y1, y0)})
rct = pd.DataFrame({"prior": prior, "training": coin,
                    "earnings": np.where(coin == 1, y1, y0)})

# %%
# Figure: Two rules for who takes the course.
GREEN = "#2a9d6f"
band_edges = np.arange(0, 39.1, 3)
band_mid = (band_edges[:-1] + band_edges[1:]) / 2
band = pd.cut(prior, band_edges)
curve_x = np.linspace(0, 39, 200)

fig, ax = plt.subplots(figsize=(7, 3))
ax.plot(curve_x, 0.1 + 0.8 / (1 + np.exp((curve_x - 12) / 3)),
        color=INK, linewidth=2)
ax.axhline(0.5, color=GREEN, linewidth=2)
for assignment, colour in [(chose, INK), (coin, GREEN)]:
    share = pd.Series(assignment).groupby(band, observed=False).mean()
    ax.plot(band_mid, share, "o", color=colour, markersize=6,
            markeredgecolor="white", markeredgewidth=1.5)
ax.annotate("workers choose", (15.5, 0.42), color=INK, va="center")
ax.annotate("a coin decides", (27, 0.64), color=GREEN, va="center")
ax.set_ylim(0, 1)
ax.set_xlim(0, 39)
ax.set_xlabel("Earnings last year (thousand dollars)")
ax.set_ylabel("Probability of being trained")
fig.tight_layout()
plt.show()

# %%
by_choice = sp.regress("earnings ~ training", obs, robust="hc2")
by_coin = sp.regress("earnings ~ training", rct, robust="hc2")

pd.DataFrame({
    "difference in means": [by_choice.params["training"],
                            by_coin.params["training"]],
    "std. error": [by_choice.std_errors["training"],
                   by_coin.std_errors["training"]],
}, index=["workers choose", "a coin decides"]).round(2)


# %% [markdown]
# *Stata:*
#
# ```stata
# * the same two regressions, with obs and rct saved as .dta files
# use obs, clear
# regress earnings training, vce(hc2)
#
# use rct, clear
# regress earnings training, vce(hc2)
# ```

# %% [markdown]
# *R:*
#
# ```r
# # the same two regressions, from the same two .dta files
# library(haven)
# library(fixest)
#
# obs <- read_dta("obs.dta")
# rct <- read_dta("rct.dta")
# feols(earnings ~ training, data = obs, vcov = "HC2")
# feols(earnings ~ training, data = rct, vcov = "HC2")
# ```

# %%
def describe(d):
    return d.groupby("training").agg(
        workers=("earnings", "size"),
        mean_earnings=("earnings", "mean"),
        mean_prior=("prior", "mean"))

pd.concat({"workers choose": describe(obs),
           "a coin decides": describe(rct)}).round(2)

# %%
# Figure: Earnings in the year before the course, by who took it.
fig, axes = plt.subplots(1, 2, figsize=(8, 3), sharex=True, sharey=True)
bins = np.linspace(0, 45, 46)
for ax, d, title in [(axes[0], obs, "Workers choose"),
                     (axes[1], rct, "A coin decides")]:
    for value, colour, label in [(1, ORANGE, "trained"), (0, BLUE, "not trained")]:
        ax.hist(d.loc[d.training == value, "prior"], bins=bins, density=True,
                histtype="step", linewidth=2, color=colour, label=label)
    means = d.groupby("training")["prior"].mean()
    ax.set_title(f"{title}\nmean: trained {means[1]:.1f}, "
                 f"not trained {means[0]:.1f}", fontsize=10, loc="left", color=INK)
    ax.set_xlabel("Earnings last year (thousand dollars)")
axes[0].set_ylabel("Density")
axes[0].legend(frameon=False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The words you will hear, explained with the coin

# %% [markdown]
# ### How much selection it takes

# %%
rng_s = np.random.default_rng(11)
u_s = rng_s.uniform(size=n)                        # one fixed draw per worker
tilt = 0.8 / (1 + np.exp((prior - 12) / 3)) - 0.4  # from +0.4 down to -0.4

def at_strength(s):
    d_s = (u_s < 0.5 + s * tilt).astype(int)
    return {"strength": s,
            "share": d_s.mean(),
            "prior_trained": prior[d_s == 1].mean(),
            "prior_untrained": prior[d_s == 0].mean(),
            "bias": y0[d_s == 1].mean() - y0[d_s == 0].mean(),
            "diff": y1[d_s == 1].mean() - y0[d_s == 0].mean()}

sel = pd.DataFrame([at_strength(s) for s in np.round(np.linspace(-1, 1, 41), 2)])
sel[sel["strength"].isin([-1, -0.5, 0, 0.5, 1])].round(2)

# %% [markdown]
# ## Potential outcomes: the language of economics and statistics

# %%
table = pd.DataFrame({"prior": prior, "y0": y0, "y1": y1,
                      "effect": y1 - y0, "training": chose})
table["observed earnings"] = np.where(chose == 1, y1, y0)
table.head(6).round(1)

# %%
six = table.head(6)
six_trained = six.loc[six["training"] == 1, "observed earnings"]
six_untrained = six.loc[six["training"] == 0, "observed earnings"]

print(f"Mean of the six individual effects:   {six['effect'].mean():.2f}")
print(f"Mean observed earnings, 2 trained:    {six_trained.mean():.2f}")
print(f"Mean observed earnings, 4 untrained:  {six_untrained.mean():.2f}")
print(f"Difference in means:                  "
      f"{six_trained.mean() - six_untrained.mean():.2f}")


# %%
# Figure: Six workers.
def draw_table(ax, title, columns, cells, colours, shaded):
    ax.set_xlim(0, len(columns))
    ax.set_ylim(len(cells) + 1.15, -0.9)
    ax.axis("off")
    ax.text(0, -0.55, title, fontsize=10.5, color=INK, fontweight="bold")
    for j, name in enumerate(columns):
        ax.text(j + 0.5, 0.5, name, ha="center", va="center", color=MUTED,
                fontsize=9.5)
    ax.plot([0, len(columns)], [1, 1], color="#bbbbbb", linewidth=1)
    for i, row in enumerate(cells):
        y = i + 1.5
        if i == len(cells) - 1:
            ax.plot([0, len(columns)], [i + 1, i + 1], color="#bbbbbb",
                    linewidth=1)
        for j, text in enumerate(row):
            if (i, j) in shaded:
                ax.add_patch(plt.Rectangle((j + 0.06, i + 1.08), 0.88, 0.84,
                                           color="#e9e9ee", linewidth=0))
            ax.text(j + 0.5, y, text, ha="center", va="center",
                    color=colours.get((i, j), INK), fontsize=10)

full, seen, seen_colour, seen_shaded = [], [], {}, set()
for i, row in six.reset_index(drop=True).iterrows():
    trained = row["training"] == 1
    full.append([str(i + 1), f"{row['y0']:.1f}", f"{row['y1']:.1f}",
                 f"{row['effect']:.1f}"])
    seen.append([str(i + 1), "yes" if trained else "no",
                 "?" if trained else f"{row['y0']:.1f}",
                 f"{row['y1']:.1f}" if trained else "?", "?"])
    seen_colour[(i, 3 if trained else 2)] = ORANGE if trained else BLUE
    seen_colour[(i, 1)] = ORANGE if trained else BLUE
    seen_shaded |= {(i, 2 if trained else 3), (i, 4)}
full.append(["mean", f"{six['y0'].mean():.1f}", f"{six['y1'].mean():.1f}",
             f"{six['effect'].mean():.1f}"])
seen.append(["mean", "", f"{six_untrained.mean():.1f}",
             f"{six_trained.mean():.1f}", "?"])
seen_colour[(6, 2)], seen_colour[(6, 3)] = BLUE, ORANGE
seen_shaded.add((6, 4))

fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.5),
                         gridspec_kw={"width_ratios": [4, 5]})
draw_table(axes[0], "What the simulation knows",
           ["worker", "$Y(0)$", "$Y(1)$", "effect"], full, {}, set())
draw_table(axes[1], "What a dataset contains",
           ["worker", "trained", "$Y(0)$", "$Y(1)$", "effect"],
           seen, seen_colour, seen_shaded)
fig.tight_layout()
plt.show()


# %%
def decompose(d):
    effect_on_treated = (y1 - y0)[d == 1].mean()
    selection_bias = y0[d == 1].mean() - y0[d == 0].mean()
    return [effect_on_treated, selection_bias, effect_on_treated + selection_bias]

pd.DataFrame(
    [decompose(chose), decompose(coin)],
    index=["workers choose", "a coin decides"],
    columns=["effect on the treated", "selection bias", "difference in means"],
).round(2)

# %%
# Figure: The difference in means as two steps.
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.6), sharey=True)
for ax, d, title in [(axes[0], chose, "Workers choose"),
                     (axes[1], coin, "A coin decides")]:
    a, b, c = y0[d == 0].mean(), y0[d == 1].mean(), y1[d == 1].mean()
    ax.plot([0, 0.8], [a, a], color=BLUE, linewidth=3)
    ax.plot([1.2, 2.0], [b, b], color=ORANGE, linewidth=3, linestyle=(0, (2, 1.2)))
    ax.plot([2.4, 3.2], [c, c], color=ORANGE, linewidth=3)
    ax.plot([0.8, 3.75], [a, a], color=BLUE, linewidth=0.8, linestyle=":")
    arrow = dict(arrowstyle="-|>", color=INK, linewidth=1.3,
                 shrinkA=0, shrinkB=0, mutation_scale=11)
    ax.annotate("", (1.0, b), (1.0, a), arrowprops=arrow)
    ax.annotate("", (2.2, c), (2.2, b), arrowprops=arrow)
    ax.annotate("", (3.6, c), (3.6, a), arrowprops={**arrow, "color": MUTED})
    for x, level, text in [(0.4, a, f"{a:.2f}"), (1.6, b, f"{b:.2f}"),
                           (2.8, c, f"{c:.2f}")]:
        ax.annotate(text, (x, level), xytext=(0, 5), textcoords="offset points",
                    ha="center", color=INK, fontsize=9)
    if d is chose:
        ax.annotate("selection\nbias", (1.07, (a + b) / 2 + 0.6), color=INK,
                    fontsize=8.5, va="center")
        ax.annotate("effect on\nthe treated", (2.27, (b + c) / 2 - 0.25),
                    color=INK, fontsize=8.5, va="center")
    ax.set_xticks([0.4, 1.6, 2.8, 3.6],
                  ["untrained\n$Y(0)$\nobserved", "trained\n$Y(0)$\nnot observed",
                   "trained\n$Y(1)$\nobserved", "difference\nin means"],
                  fontsize=8.5)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.2, 4.1)
    ax.set_title(f"{title}\nselection bias {b - a:+.2f}, effect on the treated "
                 f"{c - b:+.2f},\ndifference in means {c - a:+.2f}",
                 fontsize=9.5, loc="left", color=INK)
axes[0].set_ylim(14, 22.5)
axes[0].set_ylabel("Mean earnings (thousand dollars)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What the standard error is a standard deviation of

# %%
rng_r = np.random.default_rng(1)

def diff_in_means(d):
    return y1[d == 1].mean() - y0[d == 0].mean()

again_coin = np.array([diff_in_means(rng_r.binomial(1, 0.5, n))
                       for _ in range(400)])
again_choice = np.array([diff_in_means(rng_r.binomial(1, p_enrol))
                         for _ in range(400)])

pd.DataFrame({
    "mean": [again_choice.mean(), again_coin.mean()],
    "std. deviation": [again_choice.std(ddof=1), again_coin.std(ddof=1)],
    "smallest": [again_choice.min(), again_coin.min()],
    "largest": [again_choice.max(), again_coin.max()],
}, index=["workers choose, 400 times", "a coin decides, 400 times"]).round(2)


# %% [markdown]
# ### What adjusting does: compare like with like

# %%
def stratify(k):
    stratum = pd.qcut(obs["prior"], k, labels=False) + 1
    by = obs.groupby([stratum, "training"])
    earnings, prior_mean, count = (by["earnings"].mean().unstack(),
                                   by["prior"].mean().unstack(),
                                   by.size().unstack())
    out = pd.DataFrame({
        "mean prior": obs.groupby(stratum)["prior"].mean(),
        "n trained": count[1], "n untrained": count[0],
        "earnings, trained": earnings[1], "earnings, untrained": earnings[0],
        "gap": earnings[1] - earnings[0],
        "prior gap": prior_mean[1] - prior_mean[0],
    })
    out.index.name = "stratum"
    return out

five = stratify(5)
print(f"Average of the five gaps: {five['gap'].mean():.2f}")
five.round(2)

# %%
# Figure: Mean earnings after the course in five strata of prior earnings.
fig, ax = plt.subplots(figsize=(7, 3.9))
for _, s in five.iterrows():
    ax.plot([s["mean prior"]] * 2,
            [s["earnings, untrained"], s["earnings, trained"]],
            color=INK, linewidth=1.2, zorder=1)
    ax.annotate(f"+{s['gap']:.2f}", (s["mean prior"], s["earnings, trained"]),
                xytext=(0, 10), textcoords="offset points", ha="center",
                color=INK, fontsize=9)
for column, count, colour in [("earnings, untrained", "n untrained", BLUE),
                              ("earnings, trained", "n trained", ORANGE)]:
    ax.scatter(five["mean prior"], five[column], s=five[count] / 6,
               color=colour, edgecolor="white", linewidth=1.2, zorder=2)
for value, colour, text, dy in [
        (obs.loc[obs.training == 1, "earnings"].mean(), ORANGE,
         "all trained", -11),
        (obs.loc[obs.training == 0, "earnings"].mean(), BLUE,
         "all untrained", 6)]:
    ax.axhline(value, color=colour, linewidth=1.2, linestyle="--", zorder=0)
    ax.annotate(f"{text}: {value:.2f}", (29.6, value), xytext=(0, dy),
                textcoords="offset points", ha="right", color=colour,
                fontsize=9)
ax.set_xlim(3, 30)
ax.set_ylim(10, 32)
ax.set_xlabel("Mean prior earnings of the stratum (thousand dollars)")
ax.set_ylabel("Mean earnings after the course")
fig.tight_layout()
plt.show()

# %%
strata_counts = [1, 2, 3, 5, 10, 20, 50]
finer = {k: stratify(k) for k in strata_counts}

pd.DataFrame({
    "stratified estimate": [finer[k]["gap"].mean() for k in strata_counts],
    "smallest group": [int(finer[k][["n trained", "n untrained"]].min().min())
                       for k in strata_counts],
}, index=pd.Index(strata_counts, name="strata")).round(2)

# %% [markdown]
# ## Causal graphs: the language of computer science

# %%
g = sp.dag("prior -> training; prior -> earnings; training -> earnings")
print(g.summary("training", "earnings"))

# %%
# Figure: Two paths from training to earnings, and what adjustment does.
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

FAINT = "#c9ccd3"
nodes = {"prior": (0.5, 0.85), "training": (0.08, 0.1), "earnings": (0.92, 0.1)}

def draw_graph(ax, title, note, styles, boxed=False):
    ax.set_xlim(-0.16, 1.16)
    ax.set_ylim(-0.32, 1.08)
    ax.axis("off")
    ax.set_title(title, fontsize=10, loc="left", color=INK)
    for (a, b), (colour, width, dash) in styles.items():
        ax.add_patch(FancyArrowPatch(
            nodes[a], nodes[b], arrowstyle="-|>", mutation_scale=14,
            color=colour, linewidth=width, linestyle=dash,
            shrinkA=19, shrinkB=19))
    for name, (x, y) in nodes.items():
        square = boxed and name == "prior"
        ax.add_patch(FancyBboxPatch(
            (x - 0.16, y - 0.085), 0.32, 0.17,
            boxstyle="square,pad=0.01" if square else "round,pad=0.01,rounding_size=0.08",
            facecolor="white", edgecolor=INK if square else "#bbbbbb",
            linewidth=1.6 if square else 1))
        ax.text(x, y, name, ha="center", va="center", fontsize=9, color=INK)
    ax.text(0.5, -0.2, note, ha="center", va="center", fontsize=9, color=MUTED)

fig, axes = plt.subplots(1, 3, figsize=(7.8, 2.9))
draw_graph(axes[0], "The causal path", "carries the effect, 2", {
    ("prior", "training"): (FAINT, 1.2, "-"),
    ("prior", "earnings"): (FAINT, 1.2, "-"),
    ("training", "earnings"): (BLUE, 2.6, "-")})
draw_graph(axes[1], "The backdoor path, open", "carries selection bias, $-6$", {
    ("prior", "training"): (ORANGE, 2.6, "-"),
    ("prior", "earnings"): (ORANGE, 2.6, "-"),
    ("training", "earnings"): (FAINT, 1.2, "-")})
draw_graph(axes[2], "Adjusted for prior", "backdoor path blocked", {
    ("prior", "training"): (MUTED, 1.2, (0, (3, 2))),
    ("prior", "earnings"): (MUTED, 1.2, (0, (3, 2))),
    ("training", "earnings"): (BLUE, 2.6, "-")}, boxed=True)
fig.tight_layout()
plt.show()

# %%
g_rct = g.do("training")
print(g_rct.summary("training", "earnings"))

# %%
# Figure: The same question as two graphs.
positions = {"prior": (0.5, 0.9), "training": (0.0, 0.0), "earnings": (1.0, 0.0)}
fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8))
g.plot("training", "earnings", positions=positions, ax=axes[0],
       title="Workers choose", node_size=0.26, font_size=8)
g_rct.plot("training", "earnings", positions=positions, ax=axes[1],
           title="A coin decides", node_size=0.26, font_size=8)
plt.show()

# %%
g_u = sp.dag("prior -> training; prior -> earnings; training -> earnings; "
             "motivation -> training; motivation -> earnings",
             latent=["motivation"])
print("Adjustment sets:", g_u.adjustment_sets("training", "earnings"))

# %% [markdown]
# ### What an unmeasured common cause does to the estimates

# %%
rng_m = np.random.default_rng(5)
motivation = rng_m.normal(0, 1, n)
u_m = rng_m.uniform(size=n)                    # one fixed draw per worker

def coef_on_training(y, d, *controls):
    X = np.column_stack([np.ones(n), d, *controls])
    return np.linalg.lstsq(X, y, rcond=None)[0][1]

def with_motivation(gamma):
    extra = 3 * gamma * motivation             # added to both potential outcomes
    p = 0.1 + 0.8 / (1 + np.exp((prior - 12) / 3 - gamma * motivation))
    d = (u_m < p).astype(int)
    y = np.where(d == 1, y1, y0) + extra
    y_coin = np.where(coin == 1, y1, y0) + extra
    return {"gamma": gamma,
            "unadjusted": coef_on_training(y, d),
            "adjusted for prior": coef_on_training(y, d, prior),
            "adjusted for prior and motivation":
                coef_on_training(y, d, prior, motivation),
            "experiment": coef_on_training(y_coin, coin)}

hidden = pd.DataFrame([with_motivation(g) for g in np.linspace(0, 1, 11)])
hidden[hidden["gamma"].round(1).isin([0, 0.5, 1])].round(2)

# %%
# Figure: Four estimates of the effect of the course as an unmeasured common cause, motivation, grows stronger.
fig, ax = plt.subplots(figsize=(7, 3.6))
for column, colour, style, text, dy in [
        ("unadjusted", INK, "-", "unadjusted", -12),
        ("adjusted for prior", BLUE, "-", "adjusted for prior earnings", 26),
        ("adjusted for prior and motivation", MUTED, "--",
         "adjusted for prior earnings and motivation", -12),
        ("experiment", GREEN, "-", "experiment", 6)]:
    ax.plot(hidden["gamma"], hidden[column], color=colour, linewidth=2,
            linestyle=style)
    at = 5 if column != "experiment" else 1
    ax.annotate(text, (hidden["gamma"][at], hidden[column][at]),
                xytext=(0, dy), textcoords="offset points", color=colour,
                fontsize=9, ha="left" if column == "experiment" else "center")
ax.axhline(2, color=MUTED, linewidth=0.8, linestyle=":")
ax.set_xlabel(r"Strength of the unmeasured common cause, $\gamma$")
ax.set_ylabel("Estimated effect of the course")
ax.set_xlim(0, 1)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The target trial: the language of epidemiology

# %%
protocol = sp.target_trial_protocol(
    eligibility="unemployed adults aged 18 to 55, not in training last year",
    treatment_strategies=["enrol in the course", "do not enrol"],
    assignment="randomization",
    time_zero="the date of application",
    followup_end="12 months after application",
    outcome="earnings over the 12 months of follow-up",
    causal_contrast="ITT",
    analysis_plan="difference in mean earnings between the two arms",
)
print(protocol.summary())

# %%
# Figure: The target trial for the training course.
fig, ax = plt.subplots(figsize=(7.6, 3.5))
ax.axvspan(-7, 0, color="#eef0f4", linewidth=0)
ax.axvline(0, color=INK, linewidth=1.5)
ax.text(-3.5, 0.5, "Eligibility\nunemployed,\naged 18 to 55,\nnot in training\nlast year",
        ha="center", va="center", color=INK, fontsize=9)
ax.text(0.25, 1.58, "Time zero: the date of application", ha="left",
        va="bottom", color=INK, fontsize=9.5, fontweight="bold")
ax.text(0.25, 0.5, "Assignment:\na coin", ha="left", va="center", color=INK,
        fontsize=9)
for y, colour, text in [(1.05, ORANGE, "Strategy 1: enrol in the course"),
                        (-0.05, BLUE, "Strategy 2: do not enrol")]:
    ax.annotate("", (12, y), (0, y),
                arrowprops=dict(arrowstyle="-|>", color=colour, linewidth=3,
                                shrinkA=0, shrinkB=0, mutation_scale=16))
    ax.text(6.3, y + 0.1, text, ha="center", va="bottom", color=colour,
            fontsize=9.5)
ax.text(6.3, 0.5, "Follow-up: 12 months", ha="center", va="center",
        color=MUTED, fontsize=9)
ax.plot([12.4, 12.7, 12.7, 12.4], [1.05, 1.05, -0.05, -0.05], color=INK,
        linewidth=1.2)
ax.text(13.0, 0.5, "Outcome\nearnings over\nthe 12 months\n\nContrast\ndifference in\nmeans between\nthe arms (ITT)",
        ha="left", va="center", color=INK, fontsize=9)
ax.set_xlim(-7, 17.5)
ax.set_ylim(-0.6, 1.9)
ax.set_yticks([])
ax.set_xticks([-6, 0, 6, 12])
ax.set_xlabel("Months since application")
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## One question written three ways

# %%
question = sp.causal_question(
    "training", "earnings", data=obs,
    population="unemployed adults",
    estimand="ATE",
    design="selection_on_observables",
    covariates=["prior"],
)
plan = question.identify()
print("Estimator:  ", plan.estimator)
print("Assumptions:")
for a in plan.assumptions:
    print("  -", a)

# %% [markdown]
# ## The rule of this book: compare every estimate with an experiment

# %%
# Figure: Three estimates of the same effect, with 95% confidence intervals.
adjusted = sp.regress("earnings ~ training + prior", obs, robust="hc2")
rows = [("Observational, unadjusted", by_choice),
        ("Observational, adjusted for prior earnings", adjusted),
        ("Experiment", by_coin)]

fig, ax = plt.subplots(figsize=(8, 2.6))
for i, (label, res) in enumerate(rows):
    est = res.params["training"]
    lo, hi = res.conf_int().loc["training"]
    ax.plot([lo, hi], [i, i], color=BLUE, linewidth=2)
    ax.plot(est, i, "o", color=BLUE, markersize=8,
            markeredgecolor="white", markeredgewidth=2)
    ax.annotate(f"{est:.2f}", (lo, i), xytext=(-8, 0),
                textcoords="offset points", ha="right", va="center", color=INK)
truth = (y1 - y0).mean()
ax.axvline(truth, color=MUTED, linewidth=1, linestyle="--")
ax.annotate("true effect", (truth, -0.75), xytext=(6, 0),
            textcoords="offset points", ha="left", va="center", color=MUTED)
ax.set_xlim(-6.2, 3.6)
ax.set_yticks(range(len(rows)), [r[0] for r in rows], color=INK)
ax.set_ylim(len(rows) - 0.4, -1.0)
ax.set_xlabel("Estimated effect of the course on earnings (thousand dollars)")
ax.tick_params(axis="y", length=0)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Who this book is for, and how to read it

# %% [markdown]
# ## Summary

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: six workers, both columns
#
# Here is a table of the kind only a simulation has. Earnings are in thousand
# dollars.
#
# | worker | $Y(0)$ | $Y(1)$ | trained |
# |-------:|-------:|-------:|:-------:|
# | 1 | 10 | 14 | yes |
# | 2 | 12 | 15 | yes |
# | 3 | 14 | 17 | yes |
# | 4 | 20 | 21 | no |
# | 5 | 22 | 23 | no |
# | 6 | 24 | 26 | no |
#
# \(a\) Compute the average treatment effect, the average effect on the
# treated and the average effect on the untreated. (b) Write the table as a
# dataset would hold it and compute the difference in means. (c) Compute the
# selection bias and check the decomposition of this chapter. (d) Is the
# distance from the difference in means to the average treatment effect equal
# to the selection bias? If not, what is the remainder?

# %% [markdown]
# ### By hand: two strata
#
# A dataset of 200 workers is split at the median of prior earnings.
#
# | prior earnings | trained: workers | trained: mean earnings | untrained: workers | untrained: mean earnings |
# |---|---:|---:|---:|---:|
# | low  | 80 | 11 | 20 | 10 |
# | high | 20 | 28 | 80 | 24 |
#
# \(a\) Compute the difference in means over all 200 workers. (b) Compute the
# gap within each stratum and the stratified estimate with the weights of this
# chapter's formula. (c) Now average the two gaps with weights equal to each
# stratum's share of the *trained* workers. What does that number estimate,
# and under what assumption?

# %% [markdown]
# ### Five statements
#
# Say whether each statement is right or wrong, and why.
#
# (a) With a million workers in place of 10,000, the difference in means
# under choice would be closer to 2.
#
# (b) In the experiment of this chapter the selection bias is zero.
#
# (c) If the trained and the untrained have the same mean prior earnings, the
# difference in means estimates the effect of the course.
#
# (d) Adjusting for prior earnings removes the arrow from `prior` to
# `training`.
#
# (e) The experiment gave 2.20 and the regression adjusted for prior earnings
# gave 1.93. The true effect is 2, so in this chapter the observational study
# did better than the experiment.

# %% [markdown]
# ### By hand: paths in a larger graph
#
# Older workers enrol less often and earn more. Workers who finish the course
# get a certificate, and employers pay more to workers who hold one. The
# course also teaches skills that raise earnings directly. With prior earnings
# as before, the graph is
#
#
# \(a\) List every path from `training` to `earnings` and say which are causal
# and which are backdoor paths. (b) Which variables must be adjusted for to
# estimate the effect of the course? (c) An analyst adjusts for everything in
# the data, `certificate` included. What does the coefficient on `training`
# then measure? (d) Where does `certificate` sit on the time line of
# [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/01-causal-questions.html#fig-trial-timeline)?

# %%
g_cert = sp.dag("age -> training; age -> earnings; prior -> training; prior -> earnings; "
                "training -> certificate; certificate -> earnings; training -> earnings")
for path in g_cert.backdoor_paths("training", "earnings"):
    print("backdoor:", g_cert.format_path(path))
for path in g_cert.causal_paths("training", "earnings"):
    print("causal:  ", g_cert.format_path(path))
print("adjust for:  ", [sorted(s) for s in g_cert.adjustment_sets("training", "earnings")])
print("bad controls:", g_cert.bad_controls("training", "earnings"))

# %% [markdown]
# ### Compute: when the course helps low earners more
#
# In this chapter the course has the same average effect at every level of
# prior earnings. Change that. Keep `y0`, and let the gain from the course be
# $4.4 - 0.17 \times \text{prior}$ plus the same noise as before, so that it
# is about 3.5 for a worker who earned 5 thousand dollars and about zero for
# one who earned 25. Keep both assignments, `chose` and `coin`.
#
# \(a\) Compute the true average treatment effect, the effect on the treated
# and the effect on the untreated under choice. (b) Which of them does the
# experiment's difference in means estimate? (c) Compute the stratified
# estimate under choice with 20 strata, three times: with equal weights, with
# weights equal to the number of trained workers in each stratum, and with
# weights equal to the number of untrained workers. Match each to a truth from
# (a). (d) Check the decomposition of the difference in means under choice.

# %%
gain = 4.4 - 0.17 * prior + (y1 - y0 - 2)          # larger for low earners
y1_het = y0 + gain
obs_het = obs.assign(earnings=np.where(chose == 1, y1_het, y0))
rct_het = rct.assign(earnings=np.where(coin == 1, y1_het, y0))

print(f"truth: ATE {gain.mean():.2f}, on the treated {gain[chose == 1].mean():.2f}, "
      f"on the untreated {gain[chose == 0].mean():.2f}")

diff_coin = sp.regress("earnings ~ training", rct_het, robust="hc2")
diff_choice = sp.regress("earnings ~ training", obs_het, robust="hc2")
print(f"difference in means, coin:   {diff_coin.params['training']:.2f} "
      f"(standard error {diff_coin.std_errors['training']:.2f})")
print(f"difference in means, choice: {diff_choice.params['training']:.2f}")

stratum = pd.qcut(obs_het["prior"], 20, labels=False)
cell = obs_het.groupby([stratum, "training"])["earnings"]
gap_het, count = cell.mean().unstack(), cell.size().unstack()
gap_het = gap_het[1] - gap_het[0]
print(f"stratified, equal weights:     {gap_het.mean():.2f}")
print(f"stratified, trained weights:   {np.average(gap_het, weights=count[1]):.2f}")
print(f"stratified, untrained weights: {np.average(gap_het, weights=count[0]):.2f}")
print(f"selection bias: {y0[chose == 1].mean() - y0[chose == 0].mean():.2f}")

# %% [markdown]
# ### Compute: nobody above 30 enrols
#
# Suppose the course is closed to anyone who earned more than 30 thousand
# dollars last year. Rebuild the observational data with that rule: workers
# above 30 are untrained whatever they chose, and everyone else is as in
# `chose`.
#
# \(a\) How many workers does the rule concern? (b) Compute the stratified
# estimate with 50 strata and look at the highest strata. What is the estimate
# an average of? (c) Run the regression of earnings on training and prior
# earnings. Does anything in its output show the problem? Why is its answer
# close to 2, and when would it not be?

# %%
closed = np.where(prior > 30, 0, chose)            # nobody above 30 is trained
obs_closed = pd.DataFrame({"prior": prior, "training": closed,
                           "earnings": np.where(closed == 1, y1, y0)})
print(f"workers above 30: {(prior > 30).sum()}, of whom {chose[prior > 30].sum()} had enrolled")

stratum = pd.qcut(obs_closed["prior"], 50, labels=False) + 1
cell = obs_closed.groupby([stratum, "training"])["earnings"]
top = pd.DataFrame({"lowest prior": obs_closed.groupby(stratum)["prior"].min(),
                    "n trained": cell.size().unstack()[1],
                    "n untrained": cell.size().unstack()[0],
                    "gap": cell.mean().unstack()[1] - cell.mean().unstack()[0]})
print(top.tail(3).round(2))
print(f"mean of the gaps, as pandas reports it: {top['gap'].mean():.2f} "
      f"over {top['gap'].notna().sum()} strata")

fit_closed = sp.regress("earnings ~ training + prior", obs_closed, robust="hc2")
print(f"regression: {fit_closed.params['training']:.2f} "
      f"(standard error {fit_closed.std_errors['training']:.2f})")

# %% [markdown]
# ### Simulation: adjusting for something after time zero
#
# The chapter said that adjusting for earnings in month 3 of follow-up "would
# remove part of the effect". Simulate an experiment in which this can be
# seen. Draw 10,000 workers with an unmeasured ability, $a \sim N(0, 1)$, and
# a coin for training, $D$. Let earnings in month 3 be
# $1 + 0.5 D + 0.8 a + u$ with $u \sim N(0, 0.5^2)$, and earnings over the
# year be $16 + 2 D + 3 a + e$ with $e \sim N(0, 2^2)$. The effect of the
# course on the year's earnings is 2.
#
# Estimate the effect (a) by the difference in means, (b) by a regression that
# also holds month-3 earnings fixed, and (c) by the difference in means among
# workers whose month-3 earnings are above 1.5. Explain (b) and (c). This is
# an experiment. What went wrong?

# %%
rng_tz = np.random.default_rng(107)
n_tz = 10_000
ability = rng_tz.normal(0, 1, n_tz)                 # never measured
coin_tz = rng_tz.binomial(1, 0.5, n_tz)
month3 = 1 + 0.5 * coin_tz + 0.8 * ability + rng_tz.normal(0, 0.5, n_tz)
year = 16 + 2 * coin_tz + 3 * ability + rng_tz.normal(0, 2, n_tz)
trial = pd.DataFrame({"training": coin_tz, "month3": month3, "earnings": year,
                      "ability": ability})

doing_well = trial[trial["month3"] > 1.5]
for label, formula, d in [("difference in means", "earnings ~ training", trial),
                          ("adjusted for month 3", "earnings ~ training + month3", trial),
                          ("month 3 above 1.5 only", "earnings ~ training", doing_well)]:
    fit = sp.regress(formula, d, robust="hc2")
    print(f"{label:<24} {fit.params['training']:.2f} "
          f"(standard error {fit.std_errors['training']:.2f}, n = {len(d):,})")
print("mean ability, month 3 above 1.5:",
      doing_well.groupby("training")["ability"].mean().round(2).to_dict())

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent a file with the columns `earnings`, `training`,
# `completed`, `prior`, `age`, `female` and `earnings_month3`, and ask for
# "the effect of the training course on earnings". It returns this.
#
# > I compared workers who completed the course with all other workers.
# > Completers earn 4.1 thousand dollars less (95% CI $-4.4$ to $-3.8$,
# > p < 0.001). With 10,000 workers the estimate is precise, so the course
# > reduces earnings. The two groups are balanced on age and sex, so they are
# > comparable. As a robustness check I added `earnings_month3` as a control.
# > The estimate remains negative, which confirms the finding.
#
# Find five problems. Then write the instruction you would have given at the
# start to prevent them.
