# %% [markdown]
# # Chapter 22. Panel Data and Fixed Effects
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Panel Data and Fixed Effects](https://brycewang-stanford.github.io/statspai-book/chapters/22-panel-data.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/22-panel-data.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# states = sp.load_dataset("castle_doctrine")     # 50 states, 2000 to 2010
# model = "l_homicide ~ l_police + unemployrt + poverty"
# for name, effects in [("no fixed effects", ""), ("state", " | sid"),
#                       ("state and year", " | sid + year")]:
#     fit = sp.feols(model + effects, states, vcov={"CRV1": "sid"})
#     b, se = fit.params["l_police"], fit.std_errors["l_police"]
#     print(f"{name:18s}{b:.3f}  (se {se:.3f})")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from scipy import stats

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN, PURPLE = "#2a9d6f", "#8e5bd0"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})
warnings.filterwarnings("ignore")      # sp counts the specifications fitted in a session

def slope(x, y):
    """Slope of the least-squares line of y on x."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    return ((x - x.mean()) * (y - y.mean())).sum() / ((x - x.mean()) ** 2).sum()

def pooled(x, y):
    """Pooled OLS slope for arrays shaped (..., units, periods)."""
    xd = x - x.mean((-1, -2), keepdims=True)
    return (xd * y).sum((-1, -2)) / (xd ** 2).sum((-1, -2))

def within(x, y):
    """Within slope: subtract each unit's mean, then OLS."""
    xd = x - x.mean(-1, keepdims=True)
    return (xd * y).sum((-1, -2)) / (xd ** 2).sum((-1, -2))


# %% [markdown]
# ## Within and between variation

# %% [markdown]
# ### Four towns, three years

# %%
towns = pd.DataFrame({
    "town": np.repeat(list("ABCD"), 3), "year": np.tile([1, 2, 3], 4),
    "police": [1, 2, 3, 4, 3, 5, 5, 7, 6, 8, 9, 7],
    "burglary": [9, 4, 5, 8, 13, 9, 17, 13, 12, 16, 17, 21],
})
towns.pivot(index="town", columns="year", values=["police", "burglary"])

# %%
means = towns.groupby("town")[["police", "burglary"]].transform("mean")
towns["police_dm"] = towns.police - means.police          # deviation from the town's mean
towns["burglary_dm"] = towns.burglary - means.burglary

town_means = towns.groupby("town")[["police", "burglary"]].mean()
print(town_means.T)

b_pooled = slope(towns.police, towns.burglary)
b_between = slope(town_means.police, town_means.burglary)
b_within = (towns.police_dm * towns.burglary_dm).sum() / (towns.police_dm ** 2).sum()
print(f"\npooled {b_pooled:.2f}   between {b_between:.2f}   within {b_within:.2f}")

# %%
# Figure: Four towns, three years each.
colours = dict(zip("ABCD", [BLUE, ORANGE, GREEN, PURPLE]))
fig, ax = plt.subplots(figsize=(7, 3.8))
for name, g in towns.groupby("town"):
    c, mx, my = colours[name], g.police.mean(), g.burglary.mean()
    ax.scatter(g.police, g.burglary, color=c, s=42, zorder=3)
    span = np.array([g.police.min() - 0.5, g.police.max() + 0.5])
    ax.plot(span, my + b_within * (span - mx), color=c, lw=2)
    ax.scatter(mx, my, s=70, facecolor="white", edgecolor=c, linewidth=1.6, zorder=2)
    ax.text(span[1] + 0.12, my + b_within * (span[1] - mx), f"town {name}", color=c,
            fontsize=9, va="center")
grid = np.array([0.3, 9.6])
ax.plot(grid, towns.burglary.mean() + b_pooled * (grid - towns.police.mean()),
        color=INK, lw=1.6, ls="--")
ax.plot(grid, towns.burglary.mean() + b_between * (grid - towns.police.mean()),
        color=MUTED, lw=1.1, ls=":")
ax.text(9.75, 19.0, f"pooled, slope {b_pooled:.2f}", color=INK, fontsize=9, va="center")
ax.text(9.75, 21.3, "between, slope 2", color=MUTED, fontsize=9, va="center")
ax.text(0.3, 21.3, "within: slope −2 in every town", color=INK, fontsize=9, va="center")
ax.set_xlim(0, 12.2)
ax.set_ylim(0, 23)
ax.set_xlabel("police officers per 1,000 residents")
ax.set_ylabel("burglaries per 1,000 residents")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Three ways to the within slope

# %%
dummies = sp.regress("burglary ~ police + C(town)", towns)
absorbed = sp.feols("burglary ~ police | town", towns)

change = towns.assign(d_police=towns.groupby("town").police.diff(),
                      d_burglary=towns.groupby("town").burglary.diff()).dropna()
b_fd = (change.d_police * change.d_burglary).sum() / (change.d_police ** 2).sum()

two = towns[towns.year <= 2][["town", "police", "burglary"]]       # the first two years only
dm = two[["police", "burglary"]] - two.groupby("town").transform("mean")
ch = two.groupby("town").diff().dropna()

print("sp.regress:", dummies.params.round(2).to_dict())
pd.Series({
    "demeaned by hand": b_within,
    "town dummies, sp.regress": dummies.params["police"],
    "town effects absorbed, sp.feols": absorbed.params["police"],
    "first differences, three years": b_fd,
    "two years only: demeaned": (dm.police * dm.burglary).sum() / (dm.police ** 2).sum(),
    "two years only: first differences": (ch.police * ch.burglary).sum() / (ch.police ** 2).sum(),
}).round(3).to_frame("slope on police")

# %% [markdown]
# ### How wrong pooled OLS is depends on one correlation

# %%
gen = np.random.default_rng(31)
base = {"a": gen.normal(0, 1, 40), "u": gen.normal(0, 1, (40, 5)), "e": gen.normal(0, 1, (40, 5))}

def forty_towns(lam):
    x = 5 + lam * base["a"][:, None] + base["u"]
    y = 20 + 6 * base["a"][:, None] - 2 * x + base["e"]
    return pd.Series({"pooled": pooled(x, y), "between": slope(x.mean(1), y.mean(1)),
                      "within": within(x, y), "share of police variation within":
                      ((x - x.mean(1, keepdims=True)) ** 2).sum() / ((x - x.mean()) ** 2).sum()})

pd.DataFrame({lam: forty_towns(lam) for lam in (-1.0, 0.0, 1.0, 1.5)}).round(2).rename_axis(
    columns="lambda")

# %% [markdown]
# ### A real panel: 257 providers, four sessions each

# %%
sasp = (sp.load_dataset("sasp_panel", analytic_sample=True)
        .sort_values(["id", "session"]).reset_index(drop=True))
print(f"simulated: {sasp.attrs['simulated']};  {len(sasp):,} sessions, "
      f"{sasp.id.nunique()} providers, {sasp.groupby('id').size().unique()} sessions each")

# %%
cols = ["lnw", "unsafe", "llength", "reg", "schooling"]
by_id = sasp.groupby("id")[cols]
pd.DataFrame({"overall": sasp[cols].std(), "between": by_id.mean().std(),
              "within": (sasp[cols] - by_id.transform("mean")).std()}).round(3)

# %% [markdown]
# *Stata:*
#
# ```stata
# use sasp22, clear
# xtset id session
# xtsum lnw unsafe schooling
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
#
# sasp <- as.data.frame(read_dta("sasp22.dta"))
# spread <- function(v) {
#   between <- ave(sasp[[v]], sasp$id)
#   c(overall = sd(sasp[[v]]), between = sd(between[!duplicated(sasp$id)]),
#     within = sd(sasp[[v]] - between))
# }
# round(t(sapply(c("lnw", "unsafe", "schooling"), spread)), 7)
# ```

# %%
varies = sasp.groupby("id").unsafe.nunique() > 1
print(f"providers whose 'unsafe' differs across their sessions: {varies.sum()} of {len(varies)}")
spec = "lnw ~ unsafe + llength + reg"
fits = {m: sp.panel(sasp, spec, entity="id", time="session", method=m)
        for m in ("pooled", "be", "fe", "fd")}
pd.DataFrame({name: fits[m].params.drop("Intercept", errors="ignore") for name, m in
              [("pooled", "pooled"), ("between", "be"), ("within", "fe"),
               ("first differences", "fd")]}).round(3)


# %% [markdown]
# ## What fixed effects adjust for, and what they cannot

# %% [markdown]
# ### In the language of graphs

# %%
# Figure: Left: the unit effect is the only common cause of treatment and outcome, and conditioning on the unit (the box) blocks every backdoor path.
def draw_dag(ax, pos, edges, styles=None, boxed=(), title=None, width=0.3, height=0.17):
    """A small causal-graph drawer, as in the chapter on graphs."""
    styles = styles or {}
    xs, ys = zip(*pos.values())
    ax.set_xlim(min(xs) - 0.65, max(xs) + 0.65)
    ax.set_ylim(min(ys) - 0.25, max(ys) + 0.25)
    ax.axis("off")
    ax.set_title(title, fontsize=10, loc="left", color=INK)
    patches = {}
    for name, (x, y) in pos.items():
        w = width if name.startswith("$") else 0.065 * len(name) + 0.16
        square = name in boxed
        patches[name] = FancyBboxPatch(
            (x - w / 2, y - height / 2), w, height,
            boxstyle="square,pad=0.01" if square else "round,pad=0.01,rounding_size=0.07",
            facecolor="white", edgecolor=INK if square else "#bbbbbb",
            linewidth=1.6 if square else 1, zorder=2)
        ax.add_patch(patches[name])
        ax.text(x, y, name, ha="center", va="center", fontsize=9, color=INK, zorder=3)
    for a, b in edges:
        colour, lw = styles.get((a, b), (MUTED, 1.2))
        ax.add_patch(FancyArrowPatch(pos[a], pos[b], patchA=patches[a], patchB=patches[b],
                                     arrowstyle="-|>", mutation_scale=13, color=colour,
                                     linewidth=lw, shrinkA=2, shrinkB=2, zorder=1))

unit = "unit effect"
d1, y1, d2, y2, shock = "$D_{i1}$", "$Y_{i1}$", "$D_{i2}$", "$Y_{i2}$", "shock, period 2"
pos = {unit: (1.0, 1.0), d1: (0.0, 0.5), y1: (0.6, 0.0), d2: (2.0, 0.5), y2: (1.4, 0.0)}
edges = [(unit, k) for k in pos if k != unit] + [(d1, y1), (d2, y2)]
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3), gridspec_kw={"width_ratios": [1, 1.3]})
draw_dag(axes[0], pos, edges, boxed=(unit,), title="What a unit effect blocks")
pos2 = {**pos, shock: (2.75, 0.0)}
extra = [(shock, d2), (shock, y2), (y1, d2)]
draw_dag(axes[1], pos2, edges + extra, boxed=(unit,), title="What it leaves open",
         styles={e: (ORANGE, 1.8) for e in extra})
fig.tight_layout()
plt.show()


# %%
def town_panel(T, fixed=0.0, moving=0.0, feedback=0.0, reps=400, n=200, seed=11):
    """reps panels of n towns and T years. True effect of police: -2."""
    g = np.random.default_rng(seed)
    a = g.normal(0, 1, (reps, n, 1))                     # town effect
    w = g.normal(0, 1, (reps, n, T))                     # a shock that changes each year
    e = g.normal(0, 1, (reps, n, T))
    last = np.concatenate([np.zeros((reps, n, 1)), e[:, :, :-1]], axis=2)   # last year's shock
    x = fixed * a + moving * w + feedback * last + g.normal(0, 1, (reps, n, T))
    y = 2 * a - 2 * x + 2 * moving * w + e
    return x, y

cases = {"no confounding": {}, "town effect drives police": {"fixed": 1.0},
         "yearly shock drives police and burglary": {"moving": 1.0},
         "police respond to last year's burglaries": {"feedback": 0.5}}
rows = []
for name, arrows in cases.items():
    for T in (3, 5, 20):
        x, y = town_panel(T, **arrows)
        rows.append({"scenario": name, "years": T, "pooled": pooled(x, y).mean(),
                     "within": within(x, y).mean()})
scen = pd.DataFrame(rows).set_index(["scenario", "years"])
scen.round(2).unstack("years").loc[list(cases)]

# %%
# Figure: Average estimate over 400 simulated panels of five years, by scenario.
five = scen.xs(5, level="years").loc[list(cases)[::-1]]
fig, ax = plt.subplots(figsize=(7, 2.6))
ax.axvline(-2, color=INK, lw=1)
ax.hlines(range(4), five.pooled, five.within, color="#cccccc", lw=1.5, zorder=1)
ax.scatter(five.pooled, range(4), color=ORANGE, s=50, zorder=2)
ax.scatter(five.within, range(4), color=BLUE, s=50, zorder=3)
ax.text(-1.03, 2.32, "pooled", color=ORANGE, fontsize=9, ha="center")
ax.text(-2.0, 2.32, "within", color=BLUE, fontsize=9, ha="center")
ax.text(-1.98, 3.42, "truth", color=INK, fontsize=9)
ax.set_yticks(range(4))
ax.set_yticklabels(five.index)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.5, 3.7)
ax.set_xlim(-2.3, -0.8)
ax.set_xlabel("average estimate of the effect of police")
fig.tight_layout()
plt.show()


# %%
def first_diff(x, y):
    """First-difference slope for arrays shaped (..., units, periods)."""
    dx, dy = np.diff(x, axis=-1), np.diff(y, axis=-1)
    return (dx * dy).sum((-1, -2)) / (dx ** 2).sum((-1, -2))

fb_strengths = np.round(np.arange(0, 1.001, 0.05), 2)       # extra police per unit of last year's shock
fb_years = np.arange(2, 21)
fb_est = {k: np.empty((len(fb_strengths), len(fb_years))) for k in ("pooled", "within", "fd")}
for i, phi in enumerate(fb_strengths):
    for j, n_years in enumerate(fb_years):
        fb_x, fb_y = town_panel(n_years, feedback=phi, reps=200, seed=2201)
        for name, estimator in [("pooled", pooled), ("within", within), ("fd", first_diff)]:
            fb_est[name][i, j] = estimator(fb_x, fb_y).mean()

fb_half = list(fb_strengths).index(0.5)
pd.DataFrame({name: est[fb_half] for name, est in fb_est.items()},
             index=pd.Index(fb_years, name="years")).loc[[2, 3, 5, 10, 20]].T.round(3).rename(
    index={"fd": "first differences"})

# %% [markdown]
# ### What does not vary cannot be estimated

# %%
with warnings.catch_warnings(record=True) as notes:
    warnings.simplefilter("always")
    no_school = sp.feols("lnw ~ unsafe + llength + reg + schooling | id", sasp)
print("\n".join(str(n.message) for n in notes if "omitted" in str(n.message)))
print(no_school.params.round(3).to_dict())

# %% [markdown]
# ### Two-way fixed effects: demean twice

# %%
castle = sp.load_dataset("castle_doctrine")
print(f"simulated: {castle.attrs['simulated']};  {castle.sid.nunique()} states, "
      f"{castle.year.min()} to {castle.year.max()}, {len(castle)} rows")

def demean_twice(v):
    return (v - v.groupby(castle.sid).transform("mean")
            - v.groupby(castle.year).transform("mean") + v.mean())

xs = ["l_police", "unemployrt", "poverty"]
X2 = np.column_stack([demean_twice(castle[v]) for v in xs])
by_hand = np.linalg.lstsq(X2, demean_twice(castle.l_homicide), rcond=None)[0]

m_pooled = sp.feols("l_homicide ~ l_police + unemployrt + poverty", castle, vcov={"CRV1": "sid"})
m_state = sp.feols("l_homicide ~ l_police + unemployrt + poverty | sid", castle,
                   vcov={"CRV1": "sid"})
m_twoway = sp.feols("l_homicide ~ l_police + unemployrt + poverty | sid + year", castle,
                    vcov={"CRV1": "sid"})
print("demeaned twice by hand:", dict(zip(xs, by_hand.round(4))))
print(sp.regtable(m_pooled, m_state, m_twoway, model_labels=["Pooled", "State FE", "Two-way FE"],
                  stats=["N", "r2"], digits=3).to_text())


# %% [markdown]
# ### Fixed effects magnify measurement error

# %%
# Figure: Estimate as a share of the true effect when the regressor is measured with classical error, against the share of the true regressor's variance that lies betw...
def noisy_regressor(between_share, reps=200, n=300, T=5, seed=3):
    g = np.random.default_rng(seed)
    truth = (g.normal(0, np.sqrt(4 * between_share), (reps, n, 1))
             + g.normal(0, np.sqrt(4 * (1 - between_share)), (reps, n, T)))
    y = -2 * truth + g.normal(0, 1, (reps, n, T))
    measured = truth + g.normal(0, 1, (reps, n, T))
    return pooled(measured, y).mean() / -2, within(measured, y).mean() / -2

shares = np.array([0, 0.25, 0.5, 0.75, 0.9, 0.95])
kept = np.array([noisy_regressor(s) for s in shares])
print(pd.DataFrame(kept, index=pd.Index(shares, name="between share"),
                   columns=["pooled", "within"]).round(3).T)

fine = np.linspace(0, 0.95, 96)
fig, ax = plt.subplots(figsize=(7, 3))
ax.plot(fine, np.full_like(fine, 0.8), color=ORANGE, lw=1.6)
ax.plot(fine, 4 * (1 - fine) / (4 * (1 - fine) + 1), color=BLUE, lw=1.6)
ax.scatter(shares, kept[:, 0], color=ORANGE, s=32, zorder=3)
ax.scatter(shares, kept[:, 1], color=BLUE, s=32, zorder=3)
ax.text(0.3, 0.84, "pooled", color=ORANGE, fontsize=9)
ax.text(0.5, 0.56, "within", color=BLUE, fontsize=9)
ax.set_xlabel("share of the true regressor's variance that is between units")
ax.set_ylabel("estimate / true effect")
ax.set_ylim(0, 1)
fig.tight_layout()
plt.show()


# %% [markdown]
# ## The experiment a fixed-effects regression imitates

# %% [markdown]
# ### Timing that is chosen

# %%
# Figure: Two-way fixed-effects estimates of the effect of a course in 2,000 simulated panels.
def twoway(z):
    """Subtract unit and period means from arrays shaped (..., units, periods)."""
    return (z - z.mean(-1, keepdims=True) - z.mean(-2, keepdims=True)
            + z.mean((-1, -2), keepdims=True))

def course(after_bad_year, reps=2000, n=200, T=5, seed=5):
    g = np.random.default_rng(seed)
    shock = g.normal(0, 1, (reps, n, T))
    d = (g.random((reps, n, T)) < 0.5).astype(float)          # a coin each year
    if after_bad_year:
        d[:, :, 1:] = shock[:, :, :-1] < 0                    # last year was below par
    d[:, :, 0] = 0
    y = g.normal(0, 1, (reps, n, 1)) + 1.0 * d + shock
    dd = twoway(d)
    return (dd * y).sum((1, 2)) / (dd ** 2).sum((1, 2))

by_coin, by_choice = course(False), course(True)
print(f"mean estimate, timing by coin: {by_coin.mean():.2f};  "
      f"course after a bad year: {by_choice.mean():.2f}")

fig, ax = plt.subplots(figsize=(7, 2.8))
bins = np.linspace(0.7, 1.7, 61)
ax.hist(by_coin, bins=bins, color=BLUE, alpha=0.75)
ax.hist(by_choice, bins=bins, color=ORANGE, alpha=0.75)
ax.axvline(1, color=INK, lw=1.2)
top = ax.get_ylim()[1]
ax.set_ylim(0, top * 1.18)
ax.text(0.99, top * 1.07, "timing by coin", color=BLUE, fontsize=9, ha="right")
ax.text(1.4, top * 1.07, "course after a bad year", color=ORANGE, fontsize=9, ha="center")
ax.set_xlabel("estimated effect of the course (truth: 1)")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()


# %% [markdown]
# ### Yesterday's outcome as a control

# %%
def with_lag(T, n_units=4_000, rho=0.5, seed=22):
    """A panel in which each value is half the last one, plus a unit effect and a shock."""
    g = np.random.default_rng(seed)
    unit_effect = g.normal(0, 1, n_units)
    series = np.zeros((n_units, T + 51))
    for t in range(1, T + 51):                                 # the first 50 periods are thrown away
        series[:, t] = rho * series[:, t - 1] + unit_effect + g.normal(0, 1, n_units)
    return series[:, -(T + 1):]

rows = {}
for T in (4, 8, 16, 32, 64):
    panel_t = with_lag(T)
    rows[T] = {"within estimate": within(panel_t[:, :-1], panel_t[:, 1:]),
               "true value minus (1 + rho)/(T - 1)": 0.5 - 1.5 / (T - 1)}
table_lag = pd.DataFrame(rows).T
table_lag.index.name = "periods"
print(table_lag.round(3).to_string())

short = with_lag(5, n_units=1_000)
long_form = pd.DataFrame({"id": np.repeat(np.arange(1_000), 6), "t": np.tile(np.arange(6), 1_000),
                          "y": short.ravel()})
gmm = sp.xtabond(long_form, y="y", id="id", time="t")
print(f"\n5 periods, 1,000 units: within {within(short[:, :-1], short[:, 1:]):.3f}, "
      f"Arellano-Bond {gmm.params.iloc[0]:.3f} (SE {gmm.std_errors.iloc[0]:.3f})")

# %% [markdown]
# ### Whose effect it is

# %%
g = np.random.default_rng(1)
n_p, T_p = 30_000, 4
periods_treated = g.integers(0, 3, n_p)                         # 0, 1 or 2
effect = np.array([5.0, 3.0, 1.0])[periods_treated]            # the never-treated: 5, never seen
order = g.random((n_p, T_p)).argsort(1)
d = (order < periods_treated[:, None]).astype(float)           # which periods, at random
y = g.normal(0, 1, (n_p, 1)) + effect[:, None] * d + g.normal(0, 1, (n_p, T_p))

v = d.var(1)                                         # within-patient variance of treatment
print(f"within estimate:               {within(d, y):.2f}")
print(f"average effect, all patients:  {effect.mean():.2f}")
print(f"average effect, ever treated:  {effect[periods_treated > 0].mean():.2f}")
print(f"variance-weighted average:     {(v * effect).sum() / v.sum():.2f}")
print("within-patient variance of treatment by group:",
      [round(float(v[periods_treated == k].mean()), 4) for k in range(3)])

# %%
# Figure: Whose effect the within estimator reports.
wt_groups = pd.DataFrame({
    "patients": pd.Series(periods_treated).value_counts(normalize=True).sort_index(),
    "weight": pd.Series(v).groupby(periods_treated).sum() / v.sum()})
print(wt_groups.round(3).rename(index={0: "never treated", 1: "1 of 4", 2: "2 of 4"}).T)

wt_colours = [MUTED, ORANGE, BLUE]
wt_labels = ["never treated\neffect 5", "1 of 4\neffect 3", "2 of 4\neffect 1"]
fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.8), gridspec_kw={"width_ratios": [1, 1.25]})
p_grid = np.linspace(0, 1, 101)
axes[0].plot(p_grid, p_grid * (1 - p_grid), color="#bbbbbb", lw=1.6)
p_dots = np.arange(5) / 4
axes[0].scatter(p_dots, p_dots * (1 - p_dots), s=44, zorder=3,
                color=wt_colours + ["#bbbbbb", "#bbbbbb"], clip_on=False)
for k, (dx, dy, ha) in enumerate([(0.03, 0.025, "left"), (0, 0.02, "center"), (0, 0.012, "center")]):
    axes[0].text(p_dots[k] + dx, p_dots[k] * (1 - p_dots[k]) + dy, wt_labels[k],
                 color=wt_colours[k], fontsize=8.5, ha=ha, va="bottom")
axes[0].set_ylim(0, 0.34)
axes[0].set_xticks(p_dots)
axes[0].set_xlabel("share of periods treated, p")
axes[0].set_ylabel("weight, p(1 − p)")
for row, col in enumerate(["weight", "patients"]):
    left = 0.0
    for k, share in enumerate(wt_groups[col]):
        axes[1].barh(row, share, left=left, color=wt_colours[k], height=0.55)
        if share > 0.05:
            axes[1].text(left + share / 2, row, f"{share:.0%}", color="white", fontsize=9,
                         ha="center", va="center")
        left += share
axes[1].set_yticks([0, 1])
axes[1].set_yticklabels(["share of the\nweight", "share of the\npatients"])
axes[1].tick_params(axis="y", length=0, labelcolor=INK)
axes[1].spines["left"].set_visible(False)
axes[1].set_xlim(0, 1)
axes[1].set_xlabel("share")
fig.tight_layout()
plt.show()

# %%
switchers = sasp[sasp.id.map(varies)]
pd.Series({
    "unsafe only, all 257 providers": sp.feols("lnw ~ unsafe | id", sasp).params["unsafe"],
    "unsafe only, the 66 who switch": sp.feols("lnw ~ unsafe | id", switchers).params["unsafe"],
    "with llength and reg, all 257": sp.feols(spec + " | id", sasp).params["unsafe"],
}).round(4).to_frame("within coefficient on unsafe")


# %% [markdown]
# ## High-dimensional fixed effects: sp.feols and reghdfe

# %% [markdown]
# ### Why not dummies, and why not demean twice

# %%
def sweep(v, groups):
    """Subtract group means, for one grouping after another."""
    for g in groups:
        v = v - (np.bincount(g, v) / np.bincount(g))[g]
    return v

gap = towns.drop(index=11)
codes = [pd.factorize(gap[c])[0] for c in ("town", "year")]
v = gap.police.to_numpy(float)
for k in range(1, 7):
    v = sweep(v, codes)
    town_mean = np.bincount(codes[0], v) / np.bincount(codes[0])
    print(f"after sweep {k}: largest town mean left in the residual = "
          f"{np.abs(town_mean).max():.6f}")


# %% [markdown]
# ### Workers, firms and years

# %%
def make_jobs(n_workers=3000, n_firms=150, years=6, seed=23):
    g = np.random.default_rng(seed)
    ability = g.normal(0, 1, n_workers)
    premium = np.sort(g.normal(0, 1, n_firms))              # firm 0 pays least

    def pick_firm(i):                                       # able workers land at better payers
        return int(np.clip(g.normal(0.5 + 0.2 * ability[i], 0.2), 0, 0.999) * n_firms)

    rows = []
    for i in range(n_workers):
        first = g.integers(0, years)
        last = min(years, first + g.integers(1, years + 1))
        firm = pick_firm(i)
        for t in range(first, last):
            if t > first and g.random() < 0.2:
                firm = pick_firm(i)
            rows.append((i, firm, 2015 + t))
    jobs = pd.DataFrame(rows, columns=["worker", "firm", "year"])
    a, p = ability[jobs.worker], premium[jobs.firm]
    jobs["training"] = np.clip(10 + 3 * a + 3 * p + g.normal(0, 3, len(jobs)), 0, None).round(1)
    jobs["lwage"] = (3 + 0.3 * a + 0.2 * p + 0.02 * (jobs.year - 2015)
                     + 0.01 * jobs.training + g.normal(0, 0.1, len(jobs)))
    return jobs

jobs = make_jobs()
seen_once = jobs.groupby("worker").worker.transform("size") == 1
print(f"{len(jobs):,} rows; {jobs.worker.nunique():,} workers, of whom {seen_once.sum()} are "
      f"seen in one year only and {(jobs.groupby('worker').firm.nunique() > 1).sum()} change firm")

# %%
# Figure: The coefficient on training after each sweep of demeaning by worker, firm and year, for the first 60 sweeps.
groups = [pd.factorize(jobs[c])[0] for c in ("worker", "firm", "year")]
y_t, x_t = jobs.lwage.to_numpy(), jobs.training.to_numpy(float)
path = []
for n_sweeps in range(1, 5001):
    y_new, x_new = sweep(y_t, groups), sweep(x_t, groups)
    path.append((x_new @ y_new) / (x_new @ x_new))
    moved = max(np.abs(y_new - y_t).max(), np.abs(x_new - x_t).max())
    y_t, x_t = y_new, x_new
    if moved < 1e-8:
        break
print(f"{n_sweeps} sweeps; coefficient {path[0]:.5f} after one, {path[9]:.5f} after ten, "
      f"{path[-1]:.7f} at the end")

fig, ax = plt.subplots(figsize=(7, 2.8))
ax.axhline(path[-1], color=INK, lw=1)
ax.plot(range(1, 61), path[:60], color=BLUE, lw=2)
ax.text(60, path[-1] + 0.0004, "three-way estimate", color=INK, fontsize=9, ha="right")
ax.set_xlabel("sweeps of worker, firm and year means")
ax.set_ylabel("coefficient on training")
fig.tight_layout()
plt.show()

# %%
ols = sp.feols("lwage ~ training", jobs)
one = sp.feols("lwage ~ training | worker", jobs, vcov={"CRV1": "worker"})
three = sp.feols("lwage ~ training | worker + firm + year", jobs, vcov={"CRV1": "worker"})
kept = sp.feols("lwage ~ training | worker + firm + year", jobs, vcov={"CRV1": "worker"},
                fixef_rm="none")
fe_sasp = sp.feols(spec + " | id", sasp, vcov={"CRV1": "id"})
for name, r, v in [("no fixed effects", ols, "training"), ("worker", one, "training"),
                   ("worker + firm + year", three, "training"),
                   ("the same, singletons kept", kept, "training"),
                   ("providers: unsafe", fe_sasp, "unsafe"),
                   ("providers: llength", fe_sasp, "llength"), ("providers: reg", fe_sasp, "reg")]:
    print(f"{name:26s} {r.params[v]:10.7f}  se {r.std_errors[v]:.7f}  rows {int(r.nobs):,}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use jobs22, clear
# reghdfe lwage training, absorb(worker firm year) vce(cluster worker)
#
# use sasp22, clear
# xtset id session
# xtreg lnw unsafe llength reg, fe vce(cluster id)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(fixest)
#
# jobs <- as.data.frame(read_dta("jobs22.dta"))
# feols(lwage ~ training | worker + firm + year, data = jobs, cluster = ~worker,
#       fixef.rm = "singleton")
# feols(lnw ~ unsafe + llength + reg | id, data = sasp, cluster = ~id)
# ```

# %% [markdown]
# ### What movers can tell

# %%
# Figure: Mean log wage around a change of firm in the simulated panel, for workers who move between the lowest and the highest quarter of firms, ranked by the pay of...
big_jobs = make_jobs(n_workers=20_000, n_firms=400, seed=2213).sort_values(["worker", "year"])
by_firm = big_jobs.groupby("firm").lwage
others_pay = (by_firm.transform("sum") - big_jobs.lwage) / (by_firm.transform("size") - 1)
big_jobs["quarter"] = pd.qcut(others_pay, 4, labels=False) + 1
w = big_jobs.groupby("worker")
moved_now = (w.firm.shift(1).notna() & (w.firm.shift(1) != big_jobs.firm)
             & (w.firm.shift(2) == w.firm.shift(1)) & (w.firm.shift(-1) == big_jobs.firm))
around = pd.DataFrame({"before": w.quarter.shift(1), "after": big_jobs.quarter,
                       **{k: w.lwage.shift(-k) for k in (-2, -1, 0, 1)}})[moved_now]
paths = around.groupby(["before", "after"]).mean()
size = around.groupby(["before", "after"]).size()

fig, ax = plt.subplots(figsize=(7, 3.2))
for (a, b), colour in {(4, 4): MUTED, (4, 1): ORANGE, (1, 4): BLUE, (1, 1): MUTED}.items():
    line = paths.loc[(a, b), [-2, -1, 0, 1]]
    ax.plot([-2, -1, 0, 1], line, "o-", color=colour, lw=2, ms=5)
    ax.text(1.06, line[1], f"{a} to {b}  (n = {size[(a, b)]})", va="center", fontsize=9, color=colour)
ax.set_xticks([-2, -1, 0, 1])
ax.set_xlim(-2.1, 1.75)
ax.set_xlabel("years from the move (0 = first year in the new firm)")
ax.set_ylabel("mean log wage")
fig.tight_layout()
plt.show()
up, down = (paths.loc[k, 0] - paths.loc[k, -1] for k in ((1, 4), (4, 1)))
print(f"change at the move: lowest to highest {up:+.2f}, highest to lowest {down:+.2f}")

# %%
split = sp.akm(big_jobs, "lwage", "worker", "firm", time="year", covariates="training", seed=1).decomposition
parts = split.loc[["var_alpha", "var_psi", "cov"]].rename(
    index={"var_alpha": "worker effects", "var_psi": "firm effects", "cov": "sorting (2 x covariance)"})
parts.loc["sorting (2 x covariance)"] *= 2
(parts / split.loc["var_y"])[["plugin", "kss"]].rename(
    columns={"plugin": "as estimated", "kss": "corrected for noise"}).round(3)

# %% [markdown]
# ## Clustering in panels

# %% [markdown]
# ### Why the default standard error is too small

# %%
Y = castle.pivot(index="sid", columns="year", values="l_homicide").to_numpy()

def placebo(Y, stays_on=True, n_treated=21, reps=2000, seed=7):
    """Rejection rates of three standard errors for a regressor that does nothing."""
    g = np.random.default_rng(seed)
    n, T = Y.shape[-2:]
    if stays_on:
        chosen = g.random((reps, n)).argsort(1) < n_treated
        start = g.integers(2, T - 1, (reps, n))
        d = ((np.arange(T) >= start[:, :, None]) & chosen[:, :, None]).astype(float)
    else:
        d = (g.random((reps, n, T)) < 0.2).astype(float)
    dd, yy = twoway(d), twoway(Y) if Y.ndim == 3 else twoway(Y)[None]
    ssd = (dd ** 2).sum((1, 2))
    b = (dd * yy).sum((1, 2)) / ssd
    e = yy - b[:, None, None] * dd
    N = n * T
    se = {"default": np.sqrt((e ** 2).sum((1, 2)) / (N - n - T) / ssd),
          "robust (HC1)": np.sqrt((dd ** 2 * e ** 2).sum((1, 2)) * N / (N - n - T)) / ssd,
          "clustered by state": np.sqrt(((dd * e).sum(2) ** 2).sum(1)
                                        * n / (n - 1) * (N - 1) / (N - T - 1)) / ssd}
    crit = {"clustered by state": stats.t.ppf(0.975, n - 1)}
    out = {k: (np.abs(b / s) > crit.get(k, 1.96)).mean() for k, s in se.items()}
    out["sd of the estimates"] = b.std()
    out["mean default se"] = se["default"].mean()
    out["mean clustered se"] = se["clustered by state"].mean()
    return pd.Series(out)

rates = pd.DataFrame({"a policy that stays on": placebo(Y),
                      "redrawn every year": placebo(Y, stays_on=False)})
rates.round(3)

# %%
# Figure: Share of 2,000 placebo policies found significant at the 5 per cent level in the real state-year homicide panel, by standard error.
fig, ax = plt.subplots(figsize=(7, 3))
kinds = ["default", "robust (HC1)", "clustered by state"]
for j, (kind, colour) in enumerate(zip(kinds, [ORANGE, PURPLE, BLUE])):
    heights = rates.loc[kind].to_numpy(float)
    ax.bar(np.arange(2) + (j - 1) * 0.26, heights, width=0.24, color=colour)
    ax.text(-0.26 + j * 0.26, heights[0] + 0.008, kind.replace(" by", "\nby"), color=colour,
            fontsize=8.5, ha="center", va="bottom")
ax.axhline(0.05, color=INK, lw=1)
ax.text(1.42, 0.056, "nominal 5%", color=INK, fontsize=8.5, ha="right")
ax.set_xticks([0, 1])
ax.set_xticklabels(rates.columns)
ax.tick_params(axis="x", length=0, labelcolor=INK)
ax.set_ylabel("share found significant")
ax.set_ylim(0, 0.3)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### In sp.feols, and when clusters are few

# %%
few = pd.Series({k: placebo(Y, n_treated=k)["clustered by state"] for k in (2, 4, 8, 21)})
print(few.round(3).rename_axis("states adopting").to_frame("rejection rate, clustered").T)

adopters = np.random.default_rng(404).choice(castle.sid.unique(), 2, replace=False)
fake = castle.assign(policy=(castle.sid.isin(adopters) & (castle.year >= 2006)).astype(int))
for name, how in [("default", {}), ("robust (HC1)", {"vcov": "HC1"}),
                  ("clustered by state", {"vcov": {"CRV1": "sid"}}),
                  ("wild cluster bootstrap", {"vce": "wild", "cluster": "sid", "seed": 22})]:
    r = sp.feols("l_homicide ~ policy | sid + year", fake, **how)
    print(f"{name:24s} coefficient {r.params['policy']:.4f}   p = {r.pvalues['policy']:.3f}")

# %% [markdown]
# ## Random effects and the Hausman test

# %% [markdown]
# ### A weighted average of within and between

# %%
xcols, T_s, n_s = ["unsafe", "llength", "reg"], 4, sasp.id.nunique()
unit_mean = sasp.groupby("id")[["lnw"] + xcols].transform("mean")

def partial_demean(theta):
    """OLS after subtracting theta times the unit mean; returns coefficients and their variance."""
    X = np.column_stack([np.full(len(sasp), 1 - theta), sasp[xcols] - theta * unit_mean[xcols]])
    y = (sasp.lnw - theta * unit_mean.lnw).to_numpy()
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    resid = y - X @ b
    return pd.Series(b[1:], xcols), resid, np.linalg.pinv(X.T @ X)[1:, 1:]

b_fe, e_fe, xtx_fe = partial_demean(1.0)
s2_e = (e_fe ** 2).sum() / (n_s * T_s - n_s - 3)
between = sasp.groupby("id")[["lnw"] + xcols].mean()
Xb = np.column_stack([np.ones(n_s), between[xcols]])
e_b = between.lnw - Xb @ np.linalg.lstsq(Xb, between.lnw, rcond=None)[0]
s2_a = (e_b ** 2).sum() / (n_s - 4) - s2_e / T_s
theta = 1 - np.sqrt(s2_e / (s2_e + T_s * s2_a))
b_re, e_re, xtx_re = partial_demean(theta)
print(f"sigma_e = {np.sqrt(s2_e):.4f}, sigma_alpha = {np.sqrt(s2_a):.4f}, theta = {theta:.4f}")
pd.DataFrame({"pooled (theta = 0)": partial_demean(0.0)[0],
              f"random effects (theta = {theta:.2f})": b_re, "within (theta = 1)": b_fe}).round(4)

# %%
theta_grid = np.linspace(0, 1, 101)
curve = pd.DataFrame([partial_demean(t)[0] for t in theta_grid])

# %% [markdown]
# ### The Hausman test

# %%
V_fe = s2_e * xtx_fe
V_re = (e_re ** 2).sum() / (len(sasp) - 4) * xtx_re
gap_fe_re = (b_fe - b_re).to_numpy()
H = gap_fe_re @ np.linalg.solve(V_fe - V_re, gap_fe_re)
print(f"by hand: H = {H:.2f}, p = {stats.chi2.sf(H, 3):.1e}")

re = sp.panel(sasp, spec, entity="id", time="session", method="re")
test = sp.hausman_test(sasp, y="lnw", x=xcols, id="id", time="session")
print(f"sp.panel, method='re': theta = {re.model_info['theta']:.4f}, "
      f"coefficients {re.params[xcols].round(4).to_dict()}")
print(f"sp.hausman_test: chi2({test['df']}) = {test['statistic']:.2f}, p = {test['pvalue']:.1e}, "
      f"recommendation: {test['recommendation']}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use sasp22, clear
# xtset id session
# quietly xtreg lnw unsafe llength reg, fe
# estimates store fe
# quietly xtreg lnw unsafe llength reg, re
# estimates store re
# display "theta = " e(theta) ",  sigma_u = " e(sigma_u) ",  sigma_e = " e(sigma_e)
# hausman fe re
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(plm)
#
# panel <- pdata.frame(sasp, index = c("id", "session"))
# fe <- plm(lnw ~ unsafe + llength + reg, data = panel, model = "within")
# re <- plm(lnw ~ unsafe + llength + reg, data = panel, model = "random")
# re$ercomp$theta
# round(cbind(fe = coef(fe), re = coef(re)[-1]), 7)
# phtest(fe, re)
# ```

# %%
cre = sp.panel(sasp, spec, entity="id", time="session", method="mundlak", cluster="id")
joint = cre.test("_mean_unsafe = 0, _mean_llength = 0, _mean_reg = 0")
print(pd.DataFrame({"coefficient": cre.params, "clustered se": cre.std_errors}).round(4).T)
print(f"\njoint test of the three means, clustered by provider: "
      f"chi2(3) = {joint['statistic']:.2f}, p = {joint['pvalue']:.1e}")
print(sp.regtable(fits["pooled"], re, fe_sasp, stats=["N"], digits=3,
                  model_labels=["Pooled", "Random effects", "Fixed effects"]).to_text())

# %% [markdown]
# ## Asking the agent, and where agents go wrong: fixed effects that absorb the treatment

# %%
castle["ever"] = castle.effyear.notna().astype(int)
castle["region"] = castle[["northeast", "midwest", "south", "west"]].to_numpy().argmax(1) + 1
castle["region_year"] = castle.region * 10_000 + castle.year
castle["state_year"] = castle.sid * 10_000 + castle.year

with warnings.catch_warnings(record=True) as notes:
    warnings.simplefilter("always")
    lsdv = sp.regress("l_homicide ~ ever + C(sid)", castle)
print(f"sp.regress with state dummies: ever = {lsdv.params['ever']:.4f}, "
      f"se = {lsdv.std_errors['ever']:.4f}, t = {lsdv.tvalues['ever']:.1f}")
print("  " + next(str(w.message) for w in notes if "omitted" in str(w.message))[:88])
state_means = castle.groupby("state").l_homicide.mean()
print(f"  mean log homicide rate, Alabama minus Wyoming: "
      f"{state_means['Alabama'] - state_means['Wyoming']:.4f}")
for formula in ("l_homicide ~ ever | sid + year", "l_homicide ~ post | state_year"):
    try:
        sp.feols(formula, castle)
    except Exception as err:
        print(f"sp.feols('{formula}'): {type(err).__name__}: {str(err).splitlines()[0][:75]}")


# %% [markdown]
# *Stata:*
#
# ```stata
# use castle22, clear
# generate byte ever = !missing(effyear)
# regress l_homicide ever i.sid, notable
# display "ever = " _b[ever] ",  se = " _se[ever] ",  t = " _b[ever]/_se[ever]
# ```

# %% [markdown]
# *R:*
#
# ```r
# castle <- as.data.frame(read_dta("castle22.dta"))
# castle$ever <- as.integer(!is.na(castle$effyear))
# lsdv <- lm(l_homicide ~ ever + factor(sid), data = castle)
# summary(lsdv)$coefficients["ever", ]
# names(which(is.na(coef(lsdv))))
#
# tryCatch(feols(l_homicide ~ ever | sid + year, data = castle),
#          error = function(e) cat(conditionMessage(e), "\n"))
# ```

# %%
def identifying_variation(data, treat, fes, unit):
    """What a set of fixed effects leaves of a treatment."""
    left = sp.demean(data[[treat]].to_numpy(float), data[fes], drop_singletons=False)[0][:, 0]
    by_unit = pd.Series(left ** 2).groupby(data[unit].to_numpy()).sum()
    fit = sp.feols(f"l_homicide ~ {treat} | {' + '.join(fes)}", data, vcov={"CRV1": unit})
    total = ((data[treat] - data[treat].mean()) ** 2).sum()
    return {"units whose treatment changes": int((data.groupby(unit)[treat].nunique() > 1).sum()),
            "share of treatment variance left": (left ** 2).sum() / total,
            "units with any variation left": int((by_unit > 1e-10).sum()),
            "std. error of the coefficient": fit.std_errors[treat]}

pd.DataFrame({" + ".join(f): identifying_variation(castle, "post", f, "sid")
              for f in (["sid"], ["sid", "year"], ["sid", "region_year"])}).round(3)

# %%
# Figure: States and adopting states by census region.
regions = castle.drop_duplicates("sid").assign(
    region=lambda d: d.region.map({1: "Northeast", 2: "Midwest", 3: "South", 4: "West"}))
count = regions.groupby("region").ever.agg(["size", "sum"]).loc[
    ["West", "South", "Midwest", "Northeast"]]
fig, ax = plt.subplots(figsize=(7, 2.2))
ax.barh(count.index, count["size"], color="#d5d8dd", height=0.6)
ax.barh(count.index, count["sum"], color=BLUE, height=0.6)
for k, (states, adopters) in enumerate(count.to_numpy()):
    ax.text(states + 0.2, k, f"{adopters} of {states} adopt", va="center", fontsize=9, color=INK)
ax.set_xlim(0, 21)
ax.set_xticks(range(0, 21, 4))
ax.set_xlabel("states")
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: three towns, two years
#
# Three more towns are observed for two years.
#
# | Town | Police, year 1 | Police, year 2 | Burglaries, year 1 | Burglaries, year 2 |
# |---|---|---|---|---|
# | E | 1 | 3 | 10 | 6 |
# | F | 4 | 6 | 20 | 16 |
# | G | 7 | 9 | 30 | 26 |
#
# \(a\) Compute the between slope from the three town means. (b) Compute the
# within slope from deviations from town means, and the first-difference
# slope. (c) Compute $S_W$ and $S_B$ and use the identity to get the pooled
# slope without fitting a line to six points. (d) Suppose town F had 5
# officers and 18 burglaries in both years. What happens to the within
# slope, and what is it now based on?

# %% [markdown]
# ### By hand: whose effect?
#
# Four patients are observed for four periods each. The order of treated and
# untreated periods was decided by a coin, and there are no period effects.
#
# | Patient | Periods treated | Effect of the drug for this patient |
# |---|---|---|
# | 1 | 1 of 4 | 4 |
# | 2 | 2 of 4 | 1 |
# | 3 | 4 of 4 | 10 |
# | 4 | 0 of 4 | not known |
#
# \(a\) Compute each patient's within-patient variance of treatment, $V_i$.
# (b) What does the within estimator converge to? (c) Compare it with the
# average effect among the three patients who were ever treated. Which
# patient explains the gap?

# %% [markdown]
# ### What does the town effect remove?
#
# A regression of burglaries on police uses 40 towns over five years, with
# town effects and year effects. For each of the following, say whether it
# is removed by the town effects, by the year effects or by neither, and
# what follows.
#
# \(a\) Some towns sit on a motorway junction, which makes for an easy
# getaway.
#
# \(b\) In year 3 the national rules for recording a burglary change.
#
# \(c\) A factory closes in one town in year 2. Unemployment rises there and
# the council's budget for police falls.
#
# \(d\) Some towns are richer than others in every year. Rich towns have more
# police and fewer burglaries. Income is not in the file.
#
# \(e\) Councils hire officers in the year after burglaries have been high.
#
# \(f\) The commissioner asks whether coastal towns have more burglaries than
# inland ones.
#
# \(g\) Police numbers come from a payroll file with clerical errors.

# %% [markdown]
# ### Compute: the identity on the provider panel
#
# The chapter stated two identities for a single regressor: pooled OLS is an
# average of the within and between slopes with weights $S_W$ and $S_B$, and
# random effects is the same average with the between weight multiplied by
# $\psi = (1 - \theta)^2$. Check both on the provider panel for the
# regression of `lnw` on `unsafe` alone. Take $\theta$ from
# `sp.panel(..., method="re")`. (a) What share of the variation in `unsafe`
# is within providers? (b) What weight does each estimator put on the
# between slope? (c) The three estimates differ. Is any of them evidence
# about a premium?

# %%
x_s, y_s = sasp.unsafe, sasp.lnw
x_bar, y_bar = x_s.groupby(sasp.id).transform("mean"), y_s.groupby(sasp.id).transform("mean")
S_W, S_B = ((x_s - x_bar) ** 2).sum(), ((x_bar - x_s.mean()) ** 2).sum()
b_w = ((x_s - x_bar) * (y_s - y_bar)).sum() / S_W
b_b = ((x_bar - x_s.mean()) * (y_bar - y_s.mean())).sum() / S_B
re_one = sp.panel(sasp, "lnw ~ unsafe", entity="id", time="session", method="re")
psi = (1 - re_one.model_info["theta"]) ** 2

print(f"S_W = {S_W:.1f}, S_B = {S_B:.1f}; share of the variation in unsafe that is within: "
      f"{S_W / (S_W + S_B):.3f}")
print(f"within {b_w:.4f}   between {b_b:.4f}")
print(f"pooled: identity {(S_W * b_w + S_B * b_b) / (S_W + S_B):.4f}, regression {slope(x_s, y_s):.4f}; "
      f"weight on between {S_B / (S_W + S_B):.2f}")
print(f"random effects (theta {re_one.model_info['theta']:.3f}, psi {psi:.3f}): identity "
      f"{(S_W * b_w + psi * S_B * b_b) / (S_W + psi * S_B):.4f}, sp.panel {re_one.params['unsafe']:.4f}; "
      f"weight on between {psi * S_B / (S_W + psi * S_B):.2f}")
print(f"standard errors: random effects {re_one.std_errors['unsafe']:.3f}, within, clustered "
      f"{sp.feols('lnw ~ unsafe | id', sasp, vcov={'CRV1': 'id'}).std_errors['unsafe']:.3f}")

# %% [markdown]
# ### Compute: the product of two persistences, lag by lag
#
# The chapter said that the default variance is too small by about
# $1 + (T - 1)\rho_x \rho_e$. Take the castle-doctrine indicator `post` and
# the log homicide rate in the state panel, with state and year effects.
# (a) Compute the default and the clustered standard error from the
# twice-demeaned arrays, and the ratio of the two variances. (b) For the
# demeaned policy and for the residual, compute the correlation between a
# state's values $k$ years apart, for $k = 1$ to 10, and evaluate
# $1 + 2 \sum_k \frac{T - k}{T} \rho_x(k)\,\rho_e(k)$. (c) Compute the
# average correlation over all pairs of different years. Why can a single
# $\rho$ not be used here?

# %%
wide = lambda col: castle.pivot(index="sid", columns="year", values=col).to_numpy(float)
d_res, y_res = twoway(wide("post")), twoway(wide("l_homicide"))
n_st, n_yr = d_res.shape
ssd = (d_res ** 2).sum()
b_post = (d_res * y_res).sum() / ssd
e_res = y_res - b_post * d_res
se_default = np.sqrt((e_res ** 2).sum() / (n_st * n_yr - n_st - n_yr) / ssd)
se_cluster = np.sqrt(((d_res * e_res).sum(1) ** 2).sum() * n_st / (n_st - 1)
                     * (n_st * n_yr - 1) / (n_st * n_yr - n_yr - 1)) / ssd
fit_cl = sp.feols("l_homicide ~ post | sid + year", castle, vcov={"CRV1": "sid"})
print(f"coefficient {b_post:.4f}; default se {se_default:.4f}; clustered se {se_cluster:.4f} "
      f"(sp.feols {fit_cl.std_errors['post']:.4f}); variance ratio {(se_cluster / se_default) ** 2:.2f}")

def lag_corr(z, k):
    """Correlation between a state's value in one year and its value k years later."""
    return (z[:, k:] * z[:, :-k]).mean() / (z ** 2).mean()

lags = pd.DataFrame({"policy": [lag_corr(d_res, k) for k in range(1, n_yr)],
                     "residual": [lag_corr(e_res, k) for k in range(1, n_yr)]},
                    index=pd.Index(range(1, n_yr), name="years apart"))
lags["product"] = lags.policy * lags.residual
pairs = n_yr - lags.index.to_numpy()
print(lags.round(2).T.to_string())
print(f"1 + 2 x sum of (pairs / years) x product: {1 + 2 * (pairs / n_yr * lags['product']).sum():.2f}")

all_pairs = lambda z: ((z.sum(1) ** 2 - (z ** 2).sum(1)).sum() / (n_yr - 1)) / (z ** 2).sum()
print(f"average correlation over all pairs of years: policy {all_pairs(d_res):.2f}, "
      f"residual {all_pairs(e_res):.2f}")


# %% [markdown]
# ### Simulation: a test for feedback
#
# Strict exogeneity says that this year's shock is unrelated to treatment in
# every year, including next year. That suggests a test: add *next* year's
# treatment to the within regression. The future cannot cause the present,
# so its coefficient should be zero unless this year's shock helps to decide
# next year's treatment.
#
# Use `town_panel` with `fixed=1.0`, five years, 400 panels and seed 2206,
# with `feedback` of 0, 0.25 and 0.5. In each panel run the within
# regression of burglaries on police and next year's police (the last year
# is lost), with standard errors clustered by town. (a) What is the
# coefficient on next year's police, and how often is it significant? (b)
# Why is its sign positive? (c) Run the same test for `post` in the castle
# panel with state and year effects. What does it show?

# %%
def lead_test(feedback, T=5, reps=400, seed=2206):
    """Within regression of burglaries on this year's and next year's police, in each panel."""
    x, y = town_panel(T, fixed=1.0, feedback=feedback, reps=reps, seed=seed)
    dm = lambda z: z - z.mean(-1, keepdims=True)
    now, nxt, out = dm(x[:, :, :-1]), dm(x[:, :, 1:]), dm(y[:, :, :-1])      # the last year has no next year
    rows = []
    for a, b, c in zip(now, nxt, out):
        Z = np.column_stack([a.ravel(), b.ravel()])
        coef = np.linalg.lstsq(Z, c.ravel(), rcond=None)[0]
        score = (Z * (c.ravel() - Z @ coef)[:, None]).reshape(*a.shape, 2).sum(1)   # summed within each town
        bread = np.linalg.inv(Z.T @ Z)
        rows.append((*coef, coef[1] / np.sqrt((bread @ score.T @ score @ bread)[1, 1])))
    rows = np.array(rows)
    return {"within estimate of the effect (truth -2)": within(x, y).mean(),
            "coefficient on next year's police": rows[:, 1].mean(),
            "share of panels where it is significant": (np.abs(rows[:, 2]) > 1.96).mean(),
            "effect of police with next year's police in the model": rows[:, 0].mean()}

pd.DataFrame({f"feedback {f}": lead_test(f) for f in (0.0, 0.25, 0.5)}).round(3)

# %%
ahead = castle.sort_values(["sid", "year"]).assign(post_next=lambda d: d.groupby("sid").post.shift(-1))
lead_fit = sp.feols("l_homicide ~ post + post_next | sid + year", ahead.dropna(subset=["post_next"]),
                    vcov={"CRV1": "sid"})
print(pd.DataFrame({"coefficient": lead_fit.params, "clustered se": lead_fit.std_errors,
                    "p": lead_fit.pvalues}).round(3).to_string())

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent for "the effect of castle-doctrine laws on
# homicide, with fixed effects", and it returns this.
#
# > I regressed the log homicide rate on the law indicator with state and
# > year fixed effects. These control for all differences between states and
# > for national trends, so the coefficient can be read causally.
# > Castle-doctrine laws raise homicide by 6.9 per cent (robust SE 0.034,
# > p = 0.044, N = 550). As a robustness check I added region-by-year fixed
# > effects. The coefficient is 0.058, similar in size, so the result is
# > robust.
#
# \(a\) Reproduce the agent's numbers, and compute what it left out. (b) Find
# five problems. (c) Write the instruction that would have prevented them.

# %%
report = {}
for fes in ("sid + year", "sid + region_year"):
    for label, how in [("robust (HC1)", "HC1"), ("clustered by state", {"CRV1": "sid"})]:
        f_r = sp.feols(f"l_homicide ~ post | {fes}", castle, vcov=how)
        report[(fes, label)] = {"coefficient": f_r.params["post"], "se": f_r.std_errors["post"],
                                "p": f_r.pvalues["post"]}
print(pd.DataFrame(report).T.round(3).to_string(), "\n")
pd.DataFrame({" + ".join(f): identifying_variation(castle, "post", f, "sid")
              for f in (["sid", "year"], ["sid", "region_year"])}).round(3)
