# %% [markdown]
# # Chapter 4. Potential Outcomes and Causal Estimands
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Potential Outcomes and Causal Estimands](https://brycewang-stanford.github.io/statspai-book/chapters/04-potential-outcomes.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/04-potential-outcomes.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# df = sp.datasets.thornton_hiv(complete_case=True)
# offered, not_offered = df[df["any"] == 1]["got"], df[df["any"] == 0]["got"]
# print(f"collected: {offered.mean():.2f} if offered, "
#       f"{not_offered.mean():.2f} if not")
# counts = (offered.sum(), (1 - offered).sum(),
#           not_offered.sum(), (1 - not_offered).sum())
# for name, measure in [("risk difference", sp.risk_difference),
#                       ("risk ratio", sp.relative_risk),
#                       ("odds ratio", sp.odds_ratio)]:
#     print(f"{name:16s}{measure(*counts).estimate:.2f}")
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

# %% [markdown]
# ## Potential outcomes and the individual effect nobody observes

# %%
rng = np.random.default_rng(2026)
n = 200_000
x = rng.binomial(1, 0.5, n)                       # 1 = long-term unemployed

types = np.array(["always", "helped", "hurt", "never"])
shares = {0: [0.45, 0.15, 0.05, 0.35],            # short-term unemployed
          1: [0.18, 0.32, 0.02, 0.48]}            # long-term unemployed
kind = np.where(x == 1,
                rng.choice(types, n, p=shares[1]),
                rng.choice(types, n, p=shares[0]))

y0 = np.isin(kind, ["always", "hurt"]).astype(int)
y1 = np.isin(kind, ["always", "helped"]).astype(int)

pd.crosstab(pd.Series(kind, name="type"),
            pd.Series(x, name="long-term unemployed"),
            normalize="columns").round(3)

# %%
# Figure: Sixteen workers.
show = 16
d_show = np.random.default_rng(7).permutation(np.repeat([1, 0], show // 2))

fig, axes = plt.subplots(1, 2, figsize=(7, 4.6))
for ax, observed in zip(axes, (False, True)):
    for i in range(show):
        for j, value in enumerate((y0[i], y1[i])):
            hidden = observed and (j != d_show[i])
            ax.add_patch(plt.Rectangle(
                (j, show - 1 - i), 0.94, 0.9,
                facecolor="#eeeeee" if hidden else (BLUE if value else "#dbe9fb"),
                hatch="///" if hidden else None, edgecolor="white"))
            ax.text(j + 0.47, show - 1 - i + 0.45, "?" if hidden else str(value),
                    ha="center", va="center", fontsize=9,
                    color=MUTED if hidden else ("white" if value else INK))
        label = ("took the course" if d_show[i] else "did not") if observed else kind[i]
        ax.text(2.1, show - 1 - i + 0.45, label, va="center", fontsize=8.5,
                color=MUTED)
    ax.set_xlim(0, 3.6)
    ax.set_ylim(0, show)
    ax.set_xticks([0.47, 1.47], ["$Y(0)$", "$Y(1)$"])
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    ax.set_yticks([])
    for side in ax.spines.values():
        side.set_visible(False)
axes[0].set_title("What exists", loc="left", fontsize=10, color=INK, pad=22)
axes[1].set_title("What a study sees", loc="left", fontsize=10, color=INK, pad=22)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What an experiment cannot tell us: the shares of the four types

# %%
# Figure: Two populations with different mixes of the four types and the same two employment rates.
courses = {"Course A: helps 20%, hurts nobody":
               {"always": 0.40, "helped": 0.20, "hurt": 0.00, "never": 0.40},
           "Course B: helps 30%, hurts 10%":
               {"always": 0.30, "helped": 0.30, "hurt": 0.10, "never": 0.30}}
shade = {"always": INK, "helped": BLUE, "hurt": ORANGE}

fig, axes = plt.subplots(1, 2, figsize=(7, 3.3), sharey=True)
for ax, (title, mix) in zip(axes, courses.items()):
    for pos, parts in enumerate((("always", "hurt"), ("always", "helped"))):
        bottom = 0
        for part in parts:
            ax.bar(pos, mix[part], bottom=bottom, width=0.55, color=shade[part],
                   edgecolor="white")
            if mix[part] > 0:
                ax.text(pos, bottom + mix[part] / 2, f"{part}\n{mix[part]:.0%}",
                        ha="center", va="center", color="white", fontsize=8.5)
            bottom += mix[part]
        ax.text(pos, bottom + 0.02, f"{bottom:.2f}", ha="center", color=INK)
    ax.set_xticks([0, 1], ["employed\nwithout the course",
                           "employed\nwith the course"])
    ax.set_title(title, loc="left", fontsize=10, color=INK)
    ax.set_ylim(0, 0.75)
axes[0].set_ylabel("Share of the population")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Average effects: ATE, ATT and conditional effects

# %%
print(f"Pr[Y(1)=1] = {y1.mean():.3f}")
print(f"Pr[Y(0)=1] = {y0.mean():.3f}")
print(f"ATE        = {(y1 - y0).mean():.3f}")

# %%
pd.DataFrame({
    "Pr[Y(1)=1]": [y1[x == v].mean() for v in (0, 1)],
    "Pr[Y(0)=1]": [y0[x == v].mean() for v in (0, 1)],
    "effect": [(y1 - y0)[x == v].mean() for v in (0, 1)],
}, index=["short-term unemployed", "long-term unemployed"]).round(3)

# %%
# Figure: Employment rates with and without the course, in each group and in the whole population.
panels = {"short-term\nunemployed": x == 0, "long-term\nunemployed": x == 1,
          "everyone": np.ones(n, dtype=bool)}

fig, ax = plt.subplots(figsize=(7, 3.4))
for slot, (name, rows) in enumerate(panels.items()):
    pos = 1.5 * slot
    without, with_course = y0[rows].mean(), y1[rows].mean()
    ax.bar(pos - 0.19, without, width=0.36, color=ORANGE)
    ax.bar(pos + 0.19, with_course, width=0.36, color=BLUE)
    ax.plot([pos + 0.45, pos + 0.45], [without, with_course], color=INK,
            linewidth=1.2, marker="_", markersize=7)
    ax.text(pos + 0.5, (without + with_course) / 2,
            f"+{with_course - without:.2f}", va="center", color=INK)
ax.text(-0.19, y0[x == 0].mean() + 0.015, "without\nthe course", ha="center",
        color=ORANGE, fontsize=8.5)
ax.text(0.19, y1[x == 0].mean() + 0.015, "with\nthe course", ha="center",
        color=BLUE, fontsize=8.5)
ax.set_xticks([0, 1.5, 3], list(panels))
ax.set_xlim(-0.6, 4.0)
ax.set_ylim(0, 0.8)
ax.set_ylabel("Share employed after a year")
fig.tight_layout()
plt.show()


# %% [markdown]
# ## Effect measures: risk difference, risk ratio and odds ratio

# %%
def measures(p1, p0):
    return {"risk difference": p1 - p0,
            "risk ratio": p1 / p0,
            "odds ratio": (p1 / (1 - p1)) / (p0 / (1 - p0)),
            "number needed to treat": 1 / abs(p1 - p0)}

pd.Series(measures(y1.mean(), y0.mean())).round(3)

# %% [markdown]
# ### The odds ratio is not a risk ratio

# %%
# Figure: The odds ratio implied by a risk ratio of 1.5, by the risk in the untreated.
p0 = np.linspace(0.01, 0.63, 200)
p1 = 1.5 * p0
odds_ratio = (p1 / (1 - p1)) / (p0 / (1 - p0))

fig, ax = plt.subplots(figsize=(7, 3.2))
ax.plot(p0, odds_ratio, color=BLUE, linewidth=2)
ax.axhline(1.5, color=MUTED, linewidth=1, linestyle="--")
ax.annotate("risk ratio = 1.5", (0.63, 1.5), xytext=(0, 5),
            textcoords="offset points", ha="right", color=MUTED)
ax.annotate("odds ratio", (0.58, 5.0), xytext=(-8, 0),
            textcoords="offset points", ha="right", va="center", color=INK)
ax.set_xlabel("Risk in the untreated")
ax.set_ylabel("Odds ratio")
ax.set_ylim(0, 12)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The odds ratio is not collapsible

# %%
groups = pd.DataFrame([measures(0.5, 0.2), measures(0.8, 0.5)],
                      index=["group A: 0.2 to 0.5", "group B: 0.5 to 0.8"])
pooled = pd.DataFrame([measures(0.65, 0.35)], index=["both groups together"])
pd.concat([groups, pooled]).drop(columns="number needed to treat").round(3)

# %%
# Figure: Each point is a pair of risks.
grid = np.linspace(0.05, 0.65, 300)
curve = lambda odds_ratio: odds_ratio * grid / (1 + (odds_ratio - 1) * grid)
pooled_odds_ratio = (0.65 / 0.35) / (0.35 / 0.65)

fig, ax = plt.subplots(figsize=(5.2, 4.6))
ax.plot(grid, curve(4), color=BLUE, linewidth=2)
ax.plot(grid, curve(pooled_odds_ratio), color=BLUE, linewidth=1.2,
        linestyle=":")
ax.plot(grid, grid + 0.3, color=ORANGE, linewidth=1.5, linestyle="--")
ax.scatter([0.2, 0.5], [0.5, 0.8], color=INK, zorder=3)
ax.scatter([0.35], [0.65], color="white", edgecolor=INK, linewidth=1.5,
           zorder=3)
leader = {"arrowstyle": "-", "color": MUTED, "linewidth": 0.8}
ax.annotate("group A", (0.2, 0.5), xytext=(-10, 6), textcoords="offset points",
            ha="right", color=INK)
ax.annotate("group B", (0.5, 0.8), xytext=(-10, 6), textcoords="offset points",
            ha="right", color=INK)
ax.annotate("both groups together:\nthe midpoint", (0.356, 0.644),
            xytext=(0.40, 0.56), color=INK, arrowprops=leader)
ax.annotate("odds ratio = 4", (0.31, curve(4)[np.searchsorted(grid, 0.31)]),
            xytext=(0.15, 0.74), color=BLUE, arrowprops=leader)
ax.annotate(f"odds ratio = {pooled_odds_ratio:.2f}",
            (0.45, curve(pooled_odds_ratio)[np.searchsorted(grid, 0.45)]),
            xytext=(0.46, 0.66), color=BLUE, arrowprops=leader)
ax.annotate("risk difference = 0.3", (0.14, 0.44), xytext=(0.2, 0.42),
            color=ORANGE, arrowprops=leader)
ax.set_xlabel("Risk without the course")
ax.set_ylabel("Risk with the course")
ax.set_xlim(0.1, 0.6)
ax.set_ylim(0.4, 0.9)
ax.set_aspect("equal")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The assignment mechanism

# %%
d_coin = rng.binomial(1, 0.5, n)                         # completely randomized
d_strat = rng.binomial(1, np.where(x == 1, 0.8, 0.2))    # randomized given x
p_gain = pd.Series(kind).map(
    {"helped": 0.8, "always": 0.7, "never": 0.3, "hurt": 0.2}).to_numpy()
d_gain = rng.binomial(1, p_gain)                         # depends on the type

# %%
# Figure: The four types among trained and untrained workers under three assignment mechanisms.
order = ["always", "helped", "hurt", "never"]
tone = {"always": INK, "helped": BLUE, "hurt": ORANGE, "never": "#c9ced6"}
rows = [("whole population", np.ones(n, dtype=bool))]
for name, d in (("coin", d_coin), ("given x", d_strat), ("on type", d_gain)):
    rows += [(f"{name}: trained", d == 1), (f"{name}: untrained", d == 0)]

fig, ax = plt.subplots(figsize=(7, 3.6))
positions = [0, 1.4, 2.2, 3.6, 4.4, 5.8, 6.6]
for pos, (name, members) in zip(positions, rows):
    left = 0
    for part in order:
        share = (kind[members] == part).mean()
        ax.barh(pos, share, left=left, height=0.7, color=tone[part],
                edgecolor="white")
        if share > 0.07:
            ax.text(left + share / 2, pos, f"{share:.0%}", ha="center",
                    va="center", fontsize=8.5,
                    color=INK if part == "never" else "white")
        left += share
left = 0
for part in order:
    share = (kind == part).mean()
    ax.text(left + share / 2, -0.75, part, ha="center", fontsize=8.5,
            color=MUTED if part == "never" else tone[part])
    left += share
ax.set_yticks(positions, [name for name, _ in rows])
ax.invert_yaxis()
ax.set_xlim(0, 1)
ax.set_xticks([])
ax.tick_params(length=0)
for side in ("left", "bottom"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
plt.show()


# %%
def summarise(d):
    y = np.where(d == 1, y1, y0)
    effect = y1 - y0
    return {"difference in means": y[d == 1].mean() - y[d == 0].mean(),
            "ATE": effect.mean(),
            "ATT": effect[d == 1].mean(),
            "ATU": effect[d == 0].mean()}

mechanisms = pd.DataFrame(
    [summarise(d_coin), summarise(d_strat), summarise(d_gain)],
    index=["completely randomized", "randomized given x",
           "depends on the type"])
mechanisms.round(3)

# %%
y_strat = np.where(d_strat == 1, y1, y0)
within = pd.Series({
    v: y_strat[(x == v) & (d_strat == 1)].mean()
       - y_strat[(x == v) & (d_strat == 0)].mean()
    for v in (0, 1)})

share_population = pd.Series({v: (x == v).mean() for v in (0, 1)})
share_treated = pd.Series({v: (x[d_strat == 1] == v).mean() for v in (0, 1)})

print("Difference within x = 0:", round(within[0], 3))
print("Difference within x = 1:", round(within[1], 3))
print("Weighted by the population:", round((within * share_population).sum(), 3))
print("Weighted by the treated:   ", round((within * share_treated).sum(), 3))

# %%
# Figure: The same two within-group differences, averaged with two sets of weights.
fig, ax = plt.subplots(figsize=(7, 3.0))
for level, (name, weights) in enumerate(
        (("weights: shares of the population, giving the ATE", share_population),
         ("weights: shares of the treated, giving the ATT", share_treated))):
    height = 2.3 * (1 - level)
    average = (within * weights).sum()
    ax.plot([0.05, 0.35], [height, height], color="#bbbbbb", linewidth=1)
    ax.scatter(within, [height, height], s=2400 * weights, color=BLUE,
               alpha=0.85, zorder=2)
    for v in (0, 1):
        ax.text(within[v], height, f"{weights[v]:.0%}", ha="center",
                va="center", color="white", fontsize=8.5, zorder=3)
    ax.scatter([average], [height - 0.22], marker="^", color=INK, zorder=3)
    ax.text(average, height - 0.36, f"{average:.2f}", ha="center", va="top",
            color=INK)
    ax.text(0.05, height + 0.42, name, color=INK, fontsize=9)
ax.text(within[0], 3.0, "short-term\nunemployed", ha="center", color=MUTED,
        fontsize=8.5)
ax.text(within[1], 3.0, "long-term\nunemployed", ha="center", color=MUTED,
        fontsize=8.5)
ax.set_ylim(-0.75, 3.5)
ax.set_xlim(0.03, 0.37)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Difference in employment rates, trained minus untrained, within a group")
fig.tight_layout()
plt.show()

# %%
y_gain = np.where(d_gain == 1, y1, y0)
pd.DataFrame({
    "difference in means": [y_gain[(x == v) & (d_gain == 1)].mean()
                            - y_gain[(x == v) & (d_gain == 0)].mean()
                            for v in (0, 1)],
    "true effect": [(y1 - y0)[x == v].mean() for v in (0, 1)],
}, index=["short-term unemployed", "long-term unemployed"]).round(3)


# %% [markdown]
# ### Bias is not noise

# %% [markdown]
# ## Selection bias: why a comparison of means can mislead

# %%
def decompose(d):
    effect = y1 - y0
    pi = d.mean()
    ate = effect.mean()
    selection = y0[d == 1].mean() - y0[d == 0].mean()
    heterogeneity = (1 - pi) * (effect[d == 1].mean() - effect[d == 0].mean())
    return {"ATE": ate, "selection bias": selection,
            "heterogeneity bias": heterogeneity,
            "sum": ate + selection + heterogeneity}

pd.DataFrame([decompose(d_coin), decompose(d_strat), decompose(d_gain)],
             index=mechanisms.index).round(3)

# %%
# Figure: From the average effect to the difference in means, one bias term at a time, under each assignment mechanism.
fig, axes = plt.subplots(1, 3, figsize=(7, 3.3), sharey=True)
for ax, (name, d) in zip(axes, (("completely randomized", d_coin),
                                ("randomized given x", d_strat),
                                ("depends on the type", d_gain))):
    parts = decompose(d)
    start = parts["ATE"]
    middle = start + parts["selection bias"]
    ax.bar(0, start, color=INK, width=0.6)
    ax.bar(1, parts["selection bias"], bottom=start, color=ORANGE, width=0.6)
    ax.bar(2, parts["heterogeneity bias"], bottom=middle, color=ORANGE,
           width=0.6, alpha=0.55)
    ax.bar(3, parts["sum"], color=BLUE, width=0.6)
    for left, level in ((0, start), (1, middle), (2, parts["sum"])):
        ax.plot([left + 0.3, left + 0.7], [level, level], color=MUTED,
                linewidth=0.8)
    for pos, value, top in ((0, start, start), (1, parts["selection bias"],
                            max(start, middle)), (2, parts["heterogeneity bias"],
                            max(middle, parts["sum"])), (3, parts["sum"],
                            parts["sum"])):
        value = round(value, 2) + 0.0
        ax.text(pos, top + 0.012, f"{value:+.2f}" if pos in (1, 2)
                else f"{value:.2f}", ha="center", fontsize=8.5, color=INK)
    ax.axhline(0, color="#bbbbbb", linewidth=0.8)
    ax.set_xticks(range(4), ["ATE", "selec-\ntion\nbias", "hetero-\ngeneity\nbias",
                             "differ-\nence in\nmeans"], fontsize=8)
    ax.set_title(name, loc="left", fontsize=9.5, color=INK)
axes[0].set_ylim(0, 0.56)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Consistency, no interference and well-defined treatments

# %%
rng_jobs = np.random.default_rng(404)
workers, jobs = 20_000, 8_000
ability = rng_jobs.normal(size=workers)

def labour_market(share_trained):
    trained = rng_jobs.random(workers) < share_trained
    score = ability + 1.0 * trained
    hired = np.zeros(workers, dtype=bool)
    hired[np.argsort(-score)[:jobs]] = True
    return {"share trained": share_trained,
            "employed, trained": hired[trained].mean(),
            "employed, untrained": hired[~trained].mean(),
            "employed, everyone": hired.mean()}

market = pd.DataFrame([labour_market(s) for s in np.arange(0.1, 0.91, 0.2)])
market["difference in means"] = (market["employed, trained"]
                                 - market["employed, untrained"])
market.round(3)

# %%
# Figure: A labour market with a fixed number of jobs.
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.plot(market["share trained"], market["employed, trained"], color=BLUE,
        linewidth=2, marker="o")
ax.plot(market["share trained"], market["employed, untrained"], color=ORANGE,
        linewidth=2, marker="o")
ax.plot(market["share trained"], market["employed, everyone"], color=INK,
        linewidth=1.2, linestyle="--")
last = market.iloc[-1]
ax.annotate("trained", (0.9, last["employed, trained"]), xytext=(8, 0),
            textcoords="offset points", va="center", color=BLUE)
ax.annotate("untrained", (0.9, last["employed, untrained"]), xytext=(8, 0),
            textcoords="offset points", va="center", color=ORANGE)
ax.annotate("everyone", (0.1, 0.4), xytext=(0, 5), textcoords="offset points",
            color=INK)
ax.set_xlabel("Share of workers trained")
ax.set_ylabel("Share employed")
ax.set_xlim(0.05, 1.05)
ax.set_ylim(0, 0.9)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## In StatsPAI, Stata and R: effect measures from a 2x2 table

# %%
df = sp.datasets.thornton_hiv(complete_case=True)
table = pd.crosstab(df["any"].astype(int), df["got"].astype(int))
table.index = ["no incentive", "incentive"]
table.columns = ["did not collect", "collected"]
table

# %%
# Figure: Share who collected their HIV test result, by whether they were offered an incentive, with 95% confidence intervals.
share = table["collected"] / table.sum(axis=1)
half_width = 1.96 * np.sqrt(share * (1 - share) / table.sum(axis=1))

fig, ax = plt.subplots(figsize=(5.2, 3.2))
ax.bar([0, 1], share, yerr=half_width, color=[ORANGE, BLUE], width=0.55,
       error_kw={"ecolor": INK, "capsize": 3, "linewidth": 1})
for pos, value in enumerate(share):
    ax.text(pos, value / 2, f"{value:.0%}", ha="center", color="white",
            fontsize=12)
ax.plot([1.45, 1.45], share, color=INK, linewidth=1.2, marker="_",
        markersize=7)
ax.text(1.5, share.mean(), f"risk difference\n{share.iloc[1] - share.iloc[0]:.2f}",
        va="center", color=INK)
ax.set_xticks([0, 1], ["no incentive\n(623 people)", "incentive\n(2,211 people)"])
ax.set_xlim(-0.5, 2.3)
ax.set_ylim(0, 1)
ax.set_ylabel("Share who collected their result")
fig.tight_layout()
plt.show()

# %%
a, b = table.loc["incentive", "collected"], table.loc["incentive", "did not collect"]
c, d = table.loc["no incentive", "collected"], table.loc["no incentive", "did not collect"]

rd = sp.risk_difference(a, b, c, d)
rr = sp.relative_risk(a, b, c, d)
orr = sp.odds_ratio(a, b, c, d)
nnt = sp.number_needed_to_treat(a, b, c, d)

pd.DataFrame(
    {"estimate": [rd.estimate, rr.estimate, orr.estimate, nnt.estimate],
     "95% CI, lower": [rd.ci[0], rr.ci[0], orr.ci[0], nnt.ci[0]],
     "95% CI, upper": [rd.ci[1], rr.ci[1], orr.ci[1], nnt.ci[1]]},
    index=["risk difference", "risk ratio", "odds ratio",
           "number needed to treat"]).round(4)

# %% [markdown]
# *Stata:*
#
# ```stata
# use thornton, clear
# cs got any, or
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(epiR)
#
# th <- read_dta("thornton.dta")
# tab <- table(incentive = factor(th$any, c(1, 0)), collected = factor(th$got, c(1, 0)))
# tab
#
# two <- epi.2by2(tab, method = "cohort.count")$massoc.detail
# rbind(RD = two$ARisk.strata.wald / 100, RR = two$RR.strata.wald, OR = two$OR.strata.wald)
# ```

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: eight workers, three terms
#
# Eight workers, of whom the first four took the course. A simulation gives
# both potential outcomes of each.
#
# | worker | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
# |---|---|---|---|---|---|---|---|---|
# | took the course | yes | yes | yes | yes | no | no | no | no |
# | $Y(0)$ | 1 | 1 | 0 | 0 | 1 | 0 | 0 | 0 |
# | $Y(1)$ | 1 | 1 | 1 | 0 | 1 | 1 | 1 | 0 |
#
# \(a\) Name the type of each worker. (b) Compute the ATE, the ATT and the
# ATU. (c) Write down the row of outcomes a study would record, and compute
# the difference in means. (d) Compute selection bias and heterogeneity bias,
# and check that the three terms add up to the difference in means. (e) Which
# of the numbers in (b) to (d) could the study compute from its own data?

# %% [markdown]
# ### By hand: which outcome is the event?
#
# A course moves the employment rate from 0.10 to 0.20 in region A and from
# 0.50 to 0.70 in region B. (a) For each region compute the risk difference,
# the risk ratio and the odds ratio for the outcome "employed". (b) Compute
# the same three measures for the outcome "not employed". (c) In which region
# is the effect larger? Which of the three measures gives an answer that does
# not depend on which outcome was called the event?

# %% [markdown]
# ### Which assumption fails?
#
# For each study say which of these is in doubt: the assignment mechanism
# (treatment depends on potential outcomes), a well-defined treatment, no
# interference, more than one of them, or none. Say what the simple comparison
# of treated and untreated then estimates.
#
# (a) A tutoring trial flips a coin for each pupil in a classroom. Tutored
# pupils pass their worksheets to the pupils sitting next to them.
#
# (b) A survey compares the blood pressure of adults who say they "exercise
# regularly" with that of adults who say they do not.
#
# (c) A coin decides which unemployed workers are offered the course. One in
# five of those offered never attends. The analysis compares everyone offered
# with everyone not offered.
#
# (d) Caseworkers decide who gets the course. They use the file, and also
# their impression of the worker at interview, which is not recorded.

# %% [markdown]
# ### Compute: how many people did the money move?
#
# In Thornton's table, 79 per cent of those offered an incentive collected
# their result and 34 per cent of the others did. A report says "the incentive
# changed the behaviour of 45 per cent of people". Call a person *moved* if
# they collect only with an incentive and *deterred* if they collect only
# without one. (a) Using the counts `a`, `b`, `c`, `d`, compute the smallest
# and the largest share moved that is compatible with the two rates. (b) What
# assumption turns the report's sentence into a correct one? (c) Does a larger
# experiment narrow the range?

# %%
p_paid, p_unpaid = a / (a + b), c / (c + d)
moved_min = p_paid - p_unpaid
moved_max = min(p_paid, 1 - p_unpaid)
print(f"collect if paid {p_paid:.3f}, collect if not paid {p_unpaid:.3f}")
print(f"share moved:    from {moved_min:.3f} to {moved_max:.3f}")
print(f"share deterred: from {0:.3f} to {moved_max - moved_min:.3f}")

# %% [markdown]
# ### Compute: three districts, three estimands
#
# The chapter ended by saying that the probability of an incentive differed
# across the three districts of Thornton's study, and that the average effect
# estimated district by district is 0.441 and not 0.451. Show it. The columns
# `rumphi` and `balaka` of `df` mark two of the districts, and the third is
# Mchinji. (a) Tabulate the share offered an incentive and the two collection
# rates by district. (b) Standardize the three within-district differences to
# the population, to the treated and to the untreated. Which estimands are
# these? (c) Split the gap between 0.451 and 0.441 into the two bias terms of
# this chapter.

# %%
thd = df.assign(district=np.where(df["rumphi"] == 1, "Rumphi",
                         np.where(df["balaka"] == 1, "Balaka", "Mchinji")))
rate = thd.groupby(["district", "any"])["got"].mean().unstack()
by = pd.DataFrame({
    "share offered": thd.groupby("district")["any"].mean(),
    "collected, not offered": rate[0],
    "collected, offered": rate[1],
    "difference": rate[1] - rate[0],
    "w: everyone": thd["district"].value_counts(normalize=True),
    "w: offered": thd.loc[thd["any"] == 1, "district"].value_counts(normalize=True),
    "w: not offered": thd.loc[thd["any"] == 0, "district"].value_counts(normalize=True)})
by.round(3)

# %%
ate, att, atu = [(by["difference"] * by[w]).sum()
                 for w in ("w: everyone", "w: offered", "w: not offered")]
unpaid = by["collected, not offered"]
selection = (unpaid * by["w: offered"]).sum() - (unpaid * by["w: not offered"]).sum()
heterogeneity = (1 - thd["any"].mean()) * (att - atu)
print(f"ATE {ate:.4f}   ATT {att:.4f}   ATU {atu:.4f}")
print(f"selection bias {selection:.4f}   heterogeneity bias {heterogeneity:.4f}")
print(f"sum of the three terms     {ate + selection + heterogeneity:.4f}")
print(f"pooled difference in means {rd.estimate:.4f}")

# %% [markdown]
# ### Simulation: equal baselines are not enough
#
# A colleague says: "The two groups would have had the same employment rate
# without the course. So the comparison between them is the effect of the
# course." Build 200,000 workers. Forty per cent would be employed without the
# course, and the course changes nothing for them. Of the other sixty per
# cent, the course gets half into work. Workers enrol by choice. Those who
# would be employed anyway enrol with probability 0.5. Among the rest, those
# the course would help enrol with probability 0.8 and the others with
# probability 0.2. (a) Check the colleague's premise. (b) Compute the
# difference in means, the ATE, the ATT and the ATU. (c) What is right and
# what is wrong in the colleague's sentence?

# %%
rng_eq = np.random.default_rng(406)
m = 200_000
eq_y0 = rng_eq.binomial(1, 0.4, m)
eq_helped = (eq_y0 == 0) & (rng_eq.random(m) < 0.5)
eq_y1 = np.maximum(eq_y0, eq_helped)
eq_d = rng_eq.binomial(1, np.where(eq_y0 == 1, 0.5, np.where(eq_helped, 0.8, 0.2)))

eq_y = np.where(eq_d == 1, eq_y1, eq_y0)
eq_effect = eq_y1 - eq_y0
print(pd.Series({
    "Y(0) among the enrolled": eq_y0[eq_d == 1].mean(),
    "Y(0) among the others": eq_y0[eq_d == 0].mean(),
    "difference in means": eq_y[eq_d == 1].mean() - eq_y[eq_d == 0].mean(),
    "ATE": eq_effect.mean(),
    "ATT": eq_effect[eq_d == 1].mean(),
    "ATU": eq_effect[eq_d == 0].mean(),
    "heterogeneity bias": (1 - eq_d.mean()) * (eq_effect[eq_d == 1].mean()
                                               - eq_effect[eq_d == 0].mean()),
}).round(3).to_string())

# %% [markdown]
# ### Simulation: randomize the markets
#
# The labour market of [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/04-potential-outcomes.html#fig-interference) had a fixed number of jobs. Make it
# a little kinder: a market has 100 workers and 40 jobs, and employers open
# one more job for every ten workers trained. As before, the jobs go to the
# workers with the highest scores, and the course adds one point to a score.
# There are 200 such markets. (a) What is the effect on the employment rate
# of training everyone against training nobody? (b) Randomize half of the
# workers within every market to the course and compute the difference in
# means. (c) Randomize 100 whole markets to have everyone trained, leave the
# other 100 untrained, and compare employment rates. Which design answers
# (a)?

# %%
rng_mk = np.random.default_rng(407)
n_markets, size = 200, 100


def one_market(trained):
    """Who is hired in one market; `trained` marks the trained workers."""
    score = rng_mk.normal(size=size) + 1.0 * trained
    n_jobs = 40 + trained.sum() // 10
    hired = np.zeros(size, dtype=bool)
    hired[np.argsort(-score)[:n_jobs]] = True
    return hired


gaps = []                                   # design 1: half the workers of every market
for _ in range(n_markets):
    trained = rng_mk.permutation(size) < size // 2
    hired = one_market(trained)
    gaps.append(hired[trained].mean() - hired[~trained].mean())

whole = rng_mk.permutation(n_markets) < n_markets // 2      # design 2: whole markets
employment = np.array([one_market(np.full(size, t)).mean() for t in whole])

print(f"workers randomized within markets: {np.mean(gaps):.3f}")
print(f"whole markets randomized:          "
      f"{employment[whole].mean() - employment[~whole].mean():.3f}")

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent Thornton's data and ask for "the effect of the
# incentive". It returns this.
#
# > The incentive was randomized, so I compared the two groups directly
# > (n = 2,834). The odds ratio is 7.31 (95% CI 6.02 to 8.88): people offered
# > an incentive were about seven times as likely to collect their result.
# > The risk difference is 0.45, so the incentive changed the behaviour of 45
# > per cent of people and had no effect on the rest. Conclusion: paying
# > people raises HIV testing in Malawi by 45 percentage points.
#
# Find four problems. Then write the instruction you would have given at the
# start to prevent them.
