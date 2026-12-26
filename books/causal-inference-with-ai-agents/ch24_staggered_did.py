# %% [markdown]
# # Chapter 24. Staggered Adoption and Event Studies
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Staggered Adoption and Event Studies](https://brycewang-stanford.github.io/statspai-book/chapters/24-staggered-did.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/24-staggered-did.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# castle = sp.load_dataset("castle_doctrine")              # state by year
# castle["g"] = castle.effyear.fillna(0).astype(int)       # year of law, 0 = never
#
# twfe = sp.feols("l_homicide ~ post | sid + year", castle, vcov={"CRV1": "sid"})
# cs = sp.callaway_santanna(castle, y="l_homicide", g="g", t="year", i="sid")
# print(f"two-way fixed effects  {twfe.params['post']:.3f}  "
#       f"(se {twfe.std_errors['post']:.3f})")
# print(f"cohort by cohort       {cs.estimate:.3f}  (se {cs.se:.3f})")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN, PURPLE = "#2a9d6f", "#8e5bd0"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})
warnings.filterwarnings("ignore")      # sp counts the specifications fitted in a session

# %% [markdown]
# ## The question: did castle doctrine laws change homicides?

# %%
castle = sp.load_dataset("castle_doctrine")
print(f"simulated: {castle.attrs['simulated']};  {castle.sid.nunique()} states, "
      f"{castle.year.min()} to {castle.year.max()}")

castle["g"] = castle.effyear.fillna(0).astype(int)      # first year with a law in force; 0 = never
castle["treated"] = ((castle.g > 0) & (castle.year >= castle.g)).astype(int)
states = castle.drop_duplicates("sid")
adoption = castle[castle.year == castle.g].set_index("g").cdl
pd.DataFrame({"states": states.groupby("g").size(),
              "share of adoption year in force": adoption.groupby(level=0).mean().round(2)}
             ).rename_axis("first year in force (0 = never)").T

# %%
# Figure: When each state's castle doctrine law was in force.
order = states[states.g > 0].sort_values(["g", "state"])
fig, ax = plt.subplots(figsize=(7, 4.6))
for row, (_, s) in enumerate(order.iterrows()):
    cells = castle[castle.sid == s.sid]
    for year, share in zip(cells.year, cells.cdl):
        ax.add_patch(plt.Rectangle((year - 0.46, row - 0.42), 0.92, 0.84, color="#e6e8ec"))
        if share > 0:
            ax.add_patch(plt.Rectangle((year - 0.46, row - 0.42), 0.92, 0.84, color=BLUE,
                                       alpha=0.25 + 0.75 * share, lw=0))
for year in range(2000, 2011):
    ax.add_patch(plt.Rectangle((year - 0.46, len(order) + 0.2), 0.92, 0.84, color="#e6e8ec"))
ax.set_yticks(list(range(len(order))) + [len(order) + 0.62])
ax.set_yticklabels(list(order.state) + ["29 states with no law"], fontsize=7.5)
ax.set_xticks(range(2000, 2011))
ax.set_xlim(1999.5, 2010.5)
ax.set_ylim(len(order) + 1.2, -0.6)
ax.tick_params(length=0, labelcolor=INK)
for side in ("left", "bottom"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
plt.show()

# %%
default = sp.feols("l_homicide ~ post | sid + year", castle, vcov={"CRV1": "sid"})
lo, hi = default.conf_int().loc["post"]
print(f"coefficient on post: {default.params['post']:.4f}   se {default.std_errors['post']:.4f}   "
      f"95% interval {lo:.3f} to {hi:.3f}")


# %% [markdown]
# ## The target trial: a stepped-wedge trial that randomizes when each state adopts

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# d = df.sort_values(["unit", "year"])
# exits = ((d.treated == 0) & (d.groupby("unit").treated.shift() == 1)).sum()
# ```

# %% [markdown]
# ## What replaces randomization: parallel trends and no anticipation, cohort by cohort

# %% [markdown]
# ### A regression with the wrong sign

# %%
def make_panel(n=(90, 90, 20), starts=(2, 6, 0), T=10, jump=0.5, growth=(1.0, 1.0),
               noise=0.5, seed=24):
    """Staggered panel with parallel trends; effect = jump + growth x years since adoption."""
    g = np.random.default_rng(seed)
    first = np.repeat(starts, n)
    slope = np.repeat(list(growth) + [0.0], n)
    N, t = len(first), np.arange(1, T + 1)
    e = t[None, :] - first[:, None]                          # years since adoption
    d = ((first[:, None] > 0) & (e >= 0)).astype(int)
    tau = d * (jump + slope[:, None] * e)
    y = g.normal(0, 1, (N, 1)) + 0.3 * t + tau + g.normal(0, noise, (N, T))
    return pd.DataFrame({"unit": np.repeat(np.arange(N), T), "t": np.tile(t, N),
                         "first": np.repeat(first, T), "e": e.ravel(), "d": d.ravel(),
                         "tau": tau.ravel(), "y": y.ravel()})

panel = make_panel()
truth = panel.tau[panel.d == 1].mean()
twfe = sp.feols("y ~ d | unit + t", panel, vcov={"CRV1": "unit"})
cs_sim = sp.callaway_santanna(panel, y="y", g="first", t="t", i="unit")
print(f"average effect over all treated district-years: {truth:.2f}")
print(f"two-way fixed effects:                          {twfe.params['d']:.2f}  "
      f"(se {twfe.std_errors['d']:.2f})")
print(f"sp.callaway_santanna:                           {cs_sim.estimate:.2f}  (se {cs_sim.se:.2f})")

# %%
# Figure: Mean outcome by cohort in the simulation.
means = panel.groupby(["first", "t"]).agg(y=("y", "mean"), tau=("tau", "mean")).reset_index()
fig, ax = plt.subplots(figsize=(7, 3.4))
for first, colour, name in [(2, BLUE, "early: adopts in year 2"), (6, PURPLE, "late: adopts in year 6"),
                            (0, ORANGE, "never adopts")]:
    m = means[means["first"] == first]
    ax.plot(m.t, m.y, color=colour, lw=2.2)
    if first:
        ax.plot(m.t, m.y - m.tau, color=colour, lw=1.3, ls="--")
        ax.axvline(first, color=MUTED, lw=0.8, ls=":")
    ax.text(10.15, m.y.iloc[-1], name, color=colour, fontsize=8.5, va="center")
ax.set_xlim(1, 12.9)
ax.set_xticks(range(1, 11))
ax.set_xlabel("year")
ax.set_ylabel("mean outcome")
fig.tight_layout()
plt.show()


# %%
def noise_free(growth, never_share, jump=0.5, starts=(2, 6), T=10):
    """TWFE coefficient and true average effect from cohort means, no noise."""
    w = np.array([(1 - never_share) / 2, (1 - never_share) / 2, never_share])[:, None]
    t = np.arange(1, T + 1)
    D = np.array([(t >= s).astype(float) for s in starts] + [np.zeros(T)])
    tau = np.array([D[k] * (jump + growth * (t - s)) for k, s in enumerate(starts)] + [np.zeros(T)])
    demean = lambda z: z - z.mean(1, keepdims=True) - (w * z).sum(0) + (w * z).sum(0).mean()
    d = demean(D)
    return (w * d * demean(tau)).sum() / (w * d * d).sum(), (w * D * tau).sum() / (w * D).sum()

pd.DataFrame({f"growth {gr}, {int(100 * nv)}% never treated": noise_free(gr, nv)
              for gr, nv in [(0, 0.1), (0.5, 0.1), (1, 0.1), (1, 0.5)]},
             index=["two-way fixed effects", "true average effect"]).round(2)

# %% [markdown]
# ## Doing it by hand: the Goodman-Bacon decomposition of two-way fixed effects

# %% [markdown]
# ### Three states, six years

# %%
tiny = pd.DataFrame({"C": [10, 11, 12, 13, 14, 15], "A": [20, 21, 24, 27, 30, 33],
                     "B": [15, 16, 17, 18, 21, 22]}, index=pd.RangeIndex(1, 7, name="year"))
start = {"A": 3, "B": 5}

def dd(treated, control, pre, post):
    """Difference-in-differences of two states between two sets of years."""
    change = tiny.loc[post].mean() - tiny.loc[pre].mean()
    return change[treated] - change[control]

two_by_twos = pd.DataFrame([
    ("A against C, never treated", dd("A", "C", [1, 2], [3, 4, 5, 6]), 5.0),
    ("B against C, never treated", dd("B", "C", [1, 2, 3, 4], [5, 6]), 2.0),
    ("A against B, not yet treated", dd("A", "B", [1, 2], [3, 4]), 3.0),
    ("B against A, already treated", dd("B", "A", [3, 4], [5, 6]), 2.0),
], columns=["comparison", "2x2 estimate", "true average effect in its window"]).set_index("comparison")
tiny.T

# %%
# Figure: The four two-by-two comparisons in a panel with an early adopter (A), a late adopter (B) and a never-treated state (C).
panels = [("A", "C", (1, 6), 3, "A against C: never treated"), ("B", "C", (1, 6), 5, "B against C: never treated"),
          ("A", "B", (1, 4), 3, "A against B: not yet treated"), ("B", "A", (3, 6), 5, "B against A: already treated")]
fig, axes = plt.subplots(2, 2, figsize=(7, 4.6), sharex=True, sharey=True)
for ax, (treated, control, (lo, hi), cut, title), est in zip(axes.ravel(), panels, two_by_twos["2x2 estimate"]):
    for s in tiny.columns:
        ax.plot(tiny.index, tiny[s], color="#d5d8dd", lw=1.2)
    window = tiny.loc[lo:hi]
    ax.plot(window.index, window[treated], color=BLUE, lw=2.4, marker="o", ms=3.5)
    ax.plot(window.index, window[control], color=ORANGE, lw=2.4, marker="o", ms=3.5)
    ax.axvspan(cut - 0.5, hi + 0.5, color=BLUE, alpha=0.07, lw=0)
    ax.text(window.index[0], window[treated].iloc[0] + 1.6, treated, color=BLUE, fontsize=9)
    ax.text(window.index[0], window[control].iloc[0] + 1.6, control, color=ORANGE, fontsize=9)
    ax.set_title(f"{title}\nestimate {est:+.0f}", fontsize=9, color=INK, loc="left")
    ax.set_xticks(range(1, 7))
    ax.set_ylim(8, 36)
for ax in axes[1]:
    ax.set_xlabel("year")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The weights

# %%
n = {s: 1 / 3 for s in "ABC"}
Dbar = {"A": 4 / 6, "B": 2 / 6}
raw = np.array([n["A"] * n["C"] * Dbar["A"] * (1 - Dbar["A"]),
                n["B"] * n["C"] * Dbar["B"] * (1 - Dbar["B"]),
                n["A"] * n["B"] * (Dbar["A"] - Dbar["B"]) * (1 - Dbar["A"]),
                n["A"] * n["B"] * Dbar["B"] * (Dbar["A"] - Dbar["B"])])
two_by_twos["weight"] = raw / raw.sum()
two_by_twos["weight x estimate"] = two_by_twos.weight * two_by_twos["2x2 estimate"]
print(two_by_twos.round(4).to_string())

long = tiny.reset_index().melt("year", var_name="state", value_name="y")
long["d"] = (long.year >= long.state.map(start).fillna(99)).astype(int)
print(f"\nsum of weight x estimate:  {two_by_twos['weight x estimate'].sum():.6f}")
print(f"sp.feols, state and year effects: {sp.feols('y ~ d | state + year', long).params['d']:.6f}")
print(f"true average over the six treated state-years: {(2 + 4 + 6 + 8 + 2 + 2) / 6:.2f}")

# %%
bacon_sim = sp.bacon_decomposition(panel, y="y", treat="d", time="t", id="unit")
print(bacon_sim["decomposition"].drop(columns="is_forbidden").round(3).to_string(index=False))
print(f"\nweighted sum {bacon_sim['weighted_sum']:.4f};  TWFE coefficient {bacon_sim['beta_twfe']:.4f}")

# %% [markdown]
# ### Two real panels

# %%
divorce = sp.load_dataset("bacon_divorce")
bacon_div = sp.bacon_decomposition(divorce, y="asmrs", treat="post", time="year", id="stfips")
bacon_castle = sp.bacon_decomposition(castle, y="l_homicide", treat="treated", time="year", id="sid")
print(f"divorce data simulated: {divorce.attrs['simulated']}")
for name, b in [("divorce reform and suicide", bacon_div), ("castle doctrine and homicide", bacon_castle)]:
    print(f"\n{name}: TWFE {b['beta_twfe']:.4f} from {b['n_comparisons']} comparisons, "
          f"{100 * b['already_treated_control_weight_share']:.0f}% of weight on forbidden ones")
    print(b["by_type"].round(3).to_string(index=False))

# %%
# Figure: Goodman-Bacon decomposition of the two-way fixed-effects estimate of the effect of unilateral divorce on female suicide.
dec = bacon_div["decomposition"]
fig, ax = plt.subplots(figsize=(7, 3.6))
styles = {"Treated vs Untreated": (BLUE, True, "treated against never treated"),
          "Earlier vs Later Treated": (GREEN, True, "earlier against not yet treated"),
          "Later vs Earlier Treated": (ORANGE, False, "later against already treated"),
          "Later vs Always Treated": (PURPLE, False, "later against treated before 1964")}
for k, (kind, (colour, filled, label)) in enumerate(styles.items()):
    rows = dec[dec.type == kind]
    ax.scatter(rows.weight, rows.estimate, s=26, facecolors=colour if filled else "none",
               edgecolors=colour, linewidths=1.2)
    ax.text(0.062, 29 - 5.2 * k, label, color=colour, fontsize=8.5, va="center")
ax.axhline(bacon_div["beta_twfe"], color=INK, lw=1)
ax.text(0.112, bacon_div["beta_twfe"] + 1.3, "TWFE", color=INK, fontsize=8.5, ha="right")
ax.set_xlabel("weight")
ax.set_ylabel("2x2 estimate")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Negative weights

# %%
# Figure: The weight the two-way fixed-effects regression puts on each treated cohort-year in the simulation.
decomp = sp.twfe_decomposition(panel, y="y", group="unit", time="t", first_treat="first")
cells = decomp.model_info["dcdh_weights"].merge(
    panel[panel.d == 1].groupby(["first", "t"]).tau.mean().rename("effect"),
    left_on=["cohort", "period"], right_index=True)
print(f"weights sum to {cells.dcdh_weight.sum():.3f};  negative weights sum to "
      f"{cells.dcdh_weight[cells.dcdh_weight < 0].sum():.3f};  "
      f"sum of weight x true effect = {(cells.dcdh_weight * cells.effect).sum():.3f}")

fig, ax = plt.subplots(figsize=(7, 2.8))
for cohort, colour, shift in [(2, BLUE, -0.2), (6, PURPLE, 0.2)]:
    c = cells[cells.cohort == cohort]
    ax.bar(c.period + shift * (c.period >= 6), c.dcdh_weight, width=0.38, color=colour)
ax.axhline(0, color=INK, lw=0.8)
ax.text(3.5, 0.215, "early cohort", color=BLUE, fontsize=8.5, ha="center")
ax.text(8.6, 0.18, "late cohort", color=PURPLE, fontsize=8.5, ha="center")
ax.text(7.4, -0.15, "early cohort, years 6 to 10", color=BLUE, fontsize=8.5, ha="center")
ax.set_xticks(range(2, 11))
ax.set_ylim(-0.19, 0.25)
ax.set_xlabel("year")
ax.set_ylabel("weight on the cell")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.callaway_santanna and sp.sun_abraham; csdid and eventstudyinteract; did and sunab

# %% [markdown]
# ### One group-time effect from four means

# %%
mp = sp.load_dataset("mpdta")
cell = mp.groupby(["first_treat", "year"]).lemp.mean().unstack()
print(f"simulated: {mp.attrs['simulated']}")
print(cell.round(4).to_string())

never = (cell.loc[2006, 2007] - cell.loc[2006, 2005]) - (cell.loc[0, 2007] - cell.loc[0, 2005])
waiting = mp[(mp.first_treat == 0) | (mp.first_treat > 2005)].groupby("year").lemp.mean()
not_yet = (cell.loc[2004, 2005] - cell.loc[2004, 2003]) - (waiting[2005] - waiting[2003])

args = dict(y="lemp", g="first_treat", t="year", i="countyreal")
cs_mp = sp.callaway_santanna(mp, **args)
cs_mp_nyt = sp.callaway_santanna(mp, control_group="notyettreated", **args)
cell_of = lambda r, g, t: r.detail.query("group == @g and time == @t").att.iloc[0]
print(f"\nATT(2006, 2007), never-treated controls:   by hand {never:.4f}   "
      f"sp.callaway_santanna {cell_of(cs_mp, 2006, 2007):.4f}")
print(f"ATT(2004, 2005), not-yet-treated controls: by hand {not_yet:.4f}   "
      f"sp.callaway_santanna {cell_of(cs_mp_nyt, 2004, 2005):.4f}")

# %% [markdown]
# ### The castle laws, cohort by cohort

# %%
castle_args = dict(y="l_homicide", g="g", t="year", i="sid")
cs = sp.callaway_santanna(castle, **castle_args)
cs_nyt = sp.callaway_santanna(castle, control_group="notyettreated", **castle_args)
print(f"never-treated controls:   {cs.estimate:.4f}  (se {cs.se:.4f})")
print(f"not-yet-treated controls: {cs_nyt.estimate:.4f}  (se {cs_nyt.se:.4f})\n")

size = states[states.g > 0].groupby("g").size()
by_cohort = sp.aggte(cs, type="group").detail.set_index("group")[["att", "se"]]
print(by_cohort.assign(states=size).round(3).T.to_string())
montana = cs.detail.query("group == 2009 and time == 2002").iloc[0]
print(f"\nATT(2009, 2002), seven years before Montana's law: {montana.att:.3f}  (se {montana.se:.3f})")

# %% [markdown]
# ### From twenty effects to one

# %%
at_zero = cs.detail[cs.detail.relative_time == 0].set_index("group").att
treated_cells = cs.detail[cs.detail.relative_time >= 0]
weight = treated_cells.group.map(size)
es = sp.aggte(cs, type="dynamic")
event = es.detail.set_index("relative_time")
print(f"effect in the adoption year, by hand: {(size * at_zero).sum() / size.sum():.4f}   "
      f"sp.aggte: {event.att[0]:.4f}")
print(f"overall, by hand: {(weight * treated_cells.att).sum() / weight.sum():.4f}   "
      f"sp.aggte: {sp.aggte(cs, type='simple').estimate:.4f}")

# %%
# Figure: Event study for castle doctrine laws and log homicide rates, from sp.callaway_santanna with never-treated controls.
n_states = pd.Series({e: int(size[[g for g in size.index if 2000 <= g + e <= 2010]].sum())
                      for e in range(-9, 6)})
show = event.loc[-6:5]
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.axhline(0, color=INK, lw=0.8)
ax.axvline(-0.5, color=MUTED, lw=0.8, ls=":")
ax.errorbar(show.index, show.att, yerr=1.96 * show.se, fmt="o", color=BLUE, ms=5, lw=1.4, capsize=0)
ax.plot(-1, 0, "o", mfc="white", mec=BLUE, ms=6)
for e in range(-6, 6):
    ax.text(e, -0.185, str(n_states[e]), ha="center", fontsize=8, color=MUTED)
ax.text(-6.4, -0.155, "states:", fontsize=8, color=MUTED, ha="left")
ax.text(-0.6, 0.26, "law not yet in force", ha="right", fontsize=8.5, color=MUTED)
ax.text(-0.4, 0.26, "law in force", ha="left", fontsize=8.5, color=BLUE)
ax.set_xticks(range(-6, 6))
ax.set_ylim(-0.2, 0.29)
ax.set_xlabel("years since the law took effect")
ax.set_ylabel("effect on log homicide rate")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The adoption year

# %%
castle["g_next"] = np.where(castle.g > 0, castle.g + 1, 0)
next_args = dict(castle_args, g="g_next")
timing = {"law year is the first treated year (ours)": cs,
          "year after is the first treated year (post)": sp.callaway_santanna(castle, **next_args),
          "year after, allowing one year of anticipation": sp.callaway_santanna(
              castle, anticipation=1, **next_args)}
print(pd.DataFrame({k: {"estimate": r.estimate, "se": r.se} for k, r in timing.items()}).T.round(4))

# %%
# Figure: The castle event study from sp.callaway_santanna with two adoption dates, drawn on one axis of years since the law took effect.
ev_next = sp.aggte(timing["year after is the first treated year (post)"], type="dynamic"
                   ).detail.set_index("relative_time")
ev_next.index = ev_next.index + 1                     # count from the law year, not the year after
base_shift = pd.DataFrame({"base: year before the law": event.att, "base: law year": ev_next.att}).loc[-6:5]
base_shift["blue minus orange"] = base_shift.iloc[:, 0] - base_shift.iloc[:, 1]

fig, ax = plt.subplots(figsize=(7, 3.4))
ax.axhline(0, color=INK, lw=0.8)
ax.axvline(-0.5, color=MUTED, lw=0.8, ls=":")
for ev, colour, shift, ref in [(event, BLUE, -0.12, -1), (ev_next, ORANGE, 0.12, 0)]:
    ev = ev.loc[-6:5].drop(ref, errors="ignore")
    ax.errorbar(ev.index + shift, ev.att, yerr=1.96 * ev.se, fmt="o", color=colour, ms=4.5, lw=1.2)
    ax.plot(ref + shift, 0, "o", mfc="white", mec=colour, ms=6)
ax.text(-6.2, 0.31, "base is the year before the law (ours)", color=BLUE, fontsize=8.5)
ax.text(-6.2, 0.25, "base is the law year (the file's post)", color=ORANGE, fontsize=8.5)
ax.set_xticks(range(-6, 6))
ax.set_ylim(-0.3, 0.36)
ax.set_xlabel("years since the law took effect")
ax.set_ylabel("effect on log homicide rate")
fig.tight_layout()
plt.show()
print(base_shift.T.round(3).to_string())
bs_lead = ev_next.loc[-1]
print(f"\norange point in the year before the law: {bs_lead.att:.3f}, "
      f"interval {bs_lead.att - 1.96 * bs_lead.se:.3f} to {bs_lead.att + 1.96 * bs_lead.se:.3f}")

# %% [markdown]
# ### Sun and Abraham: the same effects from one regression

# %%
# Figure: A plain event-study regression and the Sun-Abraham estimator on simulated data with no pre-trend, where the effect grows in one cohort and is flat in the other.
hetero = make_panel(n=(200, 200, 100), starts=(4, 7, 0), growth=(1.0, 0.0), seed=25)
hetero["first_nan"] = hetero["first"].replace(0, np.nan)
plain = sp.event_study(hetero, y="y", treat_time="first_nan", time="t", unit="unit",
                       window=(-6, 6)).detail.set_index("relative_time")
sa_sim = sp.sun_abraham(hetero, y="y", g="first", t="t", i="unit").detail.set_index("relative_time")
true_e = hetero[hetero.d == 1].groupby("e").tau.mean().reindex(range(-6, 7), fill_value=0.0)

fig, ax = plt.subplots(figsize=(7, 3.2))
ax.step(true_e.index, true_e, where="mid", color=GREEN, lw=1.8)
ax.errorbar(plain.index - 0.12, plain.att, yerr=1.96 * plain.se, fmt="o", color=ORANGE, ms=4.5, lw=1.2)
ax.errorbar(sa_sim.index + 0.12, sa_sim.att, yerr=1.96 * sa_sim.se, fmt="o", color=BLUE, ms=4.5, lw=1.2)
ax.axvline(-0.5, color=MUTED, lw=0.8, ls=":")
ax.text(-6.2, 1.9, "plain event-study regression", color=ORANGE, fontsize=8.5)
ax.text(-6.2, 2.7, "Sun-Abraham", color=BLUE, fontsize=8.5)
ax.text(-6.2, 3.5, "truth", color=GREEN, fontsize=8.5)
ax.set_xticks(range(-6, 7))
ax.set_xlabel("years since adoption")
ax.set_ylabel("estimate")
fig.tight_layout()
plt.show()
print(pd.DataFrame({"truth": true_e, "plain": plain.att, "Sun-Abraham": sa_sim.att}
                   ).loc[[-6, -5, -4, -3, -2, 0, 1]].round(2).T.to_string())

# %%
cell_names = {}
for (g_, e_), _ in hetero[(hetero["first"] > 0) & (hetero.e != -1)].groupby(["first", "e"]):
    name = f"c{g_}e{e_}".replace("-", "m")
    hetero[name] = ((hetero["first"] == g_) & (hetero.e == e_)).astype(int)
    cell_names[name] = (g_, e_)
saturated = sp.feols("y ~ " + " + ".join(cell_names) + " | unit + t", hetero)
by_cell = pd.Series({ge: saturated.params[nm] for nm, ge in cell_names.items()}).unstack(0)
check = by_cell.loc[[-2, 0, 1, 2, 3]].rename(columns=lambda g_: f"cohort {g_}")
check["average"] = check.mean(axis=1)                    # the two cohorts are the same size
check["sp.sun_abraham"] = sa_sim.att
check.round(3).T


# %%
def plain_event_study(jump, growth):
    """Plain event-study coefficients on a noise-free copy of the districts above."""
    p = make_panel(n=(200, 200, 100), starts=(4, 7, 0), jump=jump, growth=growth, noise=0, seed=2401)
    p["first_nan"] = p["first"].replace(0, np.nan)
    return sp.event_study(p, y="y", treat_time="first_nan", time="t", unit="unit",
                          window=(-6, 6)).detail.set_index("relative_time").att

cz_basis = pd.DataFrame({"jump": plain_event_study(1, (0, 0)),
                         "early": plain_event_study(0, (1, 0)),
                         "late": plain_event_study(0, (0, 1))})
cz_gap = (plain_event_study(0.5, (1, 0)) - cz_basis @ [0.5, 1, 0]).abs().max()
print((cz_basis.T.round(3) + 0.0).to_string())             # + 0.0 turns -0.0 into 0.0
print(f"\njump 0.5, growth 1 and 0: sum of the parts against a direct fit, largest gap {cz_gap:.0e}")

# %%
sa = sp.sun_abraham(castle, **castle_args)
both = pd.DataFrame({"Callaway-Sant'Anna": event.att, "se": event.se,
                     "Sun-Abraham": sa.detail.set_index("relative_time").att,
                     "se ": sa.detail.set_index("relative_time").se}).loc[-4:5]
print(both.round(4).to_string())
print(f"\noverall: Callaway-Sant'Anna {cs.estimate:.4f} (se {cs.se:.4f});  "
      f"Sun-Abraham {sa.estimate:.4f} (se {sa.se:.4f})")

# %% [markdown]
# *Stata:*
#
# ```stata
# use castle24, clear
# xtset sid year
# bacondecomp l_homicide treated, nograph
# quietly csdid l_homicide, ivar(sid) time(year) gvar(g) long2
# estat simple
# estat event, window(0 5)
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# generate byte never = g == 0
# generate rel = year - g if g > 0
# forvalues k = 9(-1)2 {
#     generate byte lead`k' = rel == -`k'
# }
# forvalues k = 0/5 {
#     generate byte lag`k' = rel == `k'
# }
# quietly eventstudyinteract l_homicide lead* lag*, cohort(effyear) control_cohort(never) ///
#     absorb(i.sid i.year) vce(cluster sid)
# matrix list e(b_iw)
# did_multiplegt_dyn l_homicide sid year treated, effects(5) placebo(4) cluster(sid) graph_off
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(did)
# library(bacondecomp)
#
# castle <- as.data.frame(read_dta("castle24.dta"))
# parts <- bacon(l_homicide ~ treated, data = castle, id_var = "sid", time_var = "year")
#
# cs <- att_gt(yname = "l_homicide", tname = "year", idname = "sid", gname = "g",
#              data = castle, base_period = "universal", bstrap = FALSE, cband = FALSE)
# simple <- aggte(cs, type = "simple")
# c(ATT = simple$overall.att, se = simple$overall.se)
# event <- aggte(cs, type = "dynamic", min_e = 0, max_e = 5)
# data.frame(e = event$egt, att = event$att.egt, se = event$se.egt)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(fixest)
#
# castle$cohort <- ifelse(castle$g == 0, 10000, castle$g)  # a year outside the data: never
# sa <- feols(l_homicide ~ sunab(cohort, year) | sid + year, data = castle, cluster = ~sid)
# round(coeftable(sa)[, 1:2], 4)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(polars)  # DIDmultiplegtDYN needs it attached
# library(DIDmultiplegtDYN)
#
# dcdh <- did_multiplegt_dyn(castle, outcome = "l_homicide", group = "sid", time = "year",
#                            treatment = "treated", effects = 5, placebo = 4, cluster = "sid",
#                            graph_off = TRUE)
# round(dcdh$results$Effects[, 1:4], 4)
# ```

# %% [markdown]
# ### How wrong could parallel trends be? sp.honest_did

# %%
honest_rm = sp.honest_did(es, e=0, method="relative_magnitude", window=(-5, 4),
                          m_grid=[0, 0.25, 0.5, 0.75, 1])
honest_sd = sp.honest_did(es, e=0, method="smoothness", window=(-5, 4),
                          m_grid=[0, 0.01, 0.02, 0.03, 0.04])
print("relative magnitudes\n" + honest_rm.round(3).to_string(index=False))
print("\nsmoothness\n" + honest_sd.round(3).to_string(index=False))
breakdown = {(m, tgt): sp.breakdown_m(es, method=m, window=(-5, 4),
                                      **({"e": 0} if tgt == "e = 0" else {"l_vec": "average"}))
             for m in ("relative_magnitude", "smoothness") for tgt in ("e = 0", "average of e = 0 to 4")}
print("\nbreakdown values\n" + pd.Series(breakdown).unstack().round(3).to_string())

# %% [markdown]
# *Stata:*
#
# ```stata
# quietly csdid l_homicide, ivar(sid) time(year) gvar(g) long2
# quietly csdid_estat event, window(-4 4) estore(cs)
# estimates restore cs
# honestdid, pre(3/6) post(7/11) mvec(0(0.25)1)
# honestdid, pre(3/6) post(7/11) mvec(0(0.01)0.04) delta(sd)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(HonestDiD)
#
# es <- aggte(cs, type = "dynamic", min_e = -5, max_e = 4)
# keep <- es$egt != -1  # the reference year
# n <- length(unique(castle$sid))
# V <- crossprod(es$inf.function$dynamic.inf.func.e[, keep]) / n^2
# arg <- list(betahat = es$att.egt[keep], sigma = V, numPrePeriods = 4, numPostPeriods = 5)
#
# # the solver behind the package warns about accuracy; the bounds below are the check
# suppressWarnings({
#   relative <- do.call(createSensitivityResults_relativeMagnitudes, c(arg, list(Mbarvec = seq(0, 1, 0.25))))
#   smooth <- do.call(createSensitivityResults, c(arg, list(Mvec = seq(0, 0.04, 0.01))))
# })
# as.data.frame(relative[, c("Mbar", "lb", "ub")])
# as.data.frame(smooth[, c("M", "lb", "ub")])
# ```

# %%
# Figure: Intervals for the effect of castle doctrine laws on log homicide in the adoption year, as the bound on post-adoption violations of parallel trends is relaxed.
curve = sp.honest_did(es, e=0, method="relative_magnitude", window=(-5, 4),
                      m_grid=list(np.round(np.arange(0, 1.01, 0.1), 2)))
m_star = breakdown[("relative_magnitude", "e = 0")]
fig, ax = plt.subplots(figsize=(7, 3))
ax.vlines(curve.M, curve.ci_lower, curve.ci_upper, color=[BLUE if r else ORANGE for r in curve.rejects_zero],
          lw=5)
ax.axhline(0, color=INK, lw=0.8)
ax.axvline(m_star, color=MUTED, lw=1, ls=":")
ax.text(m_star + 0.015, 0.29, f"breakdown value {m_star:.2f}", fontsize=8.5, color=MUTED)
ax.text(0.03, -0.09, "excludes zero", color=BLUE, fontsize=8.5)
ax.text(0.62, -0.13, "includes zero", color=ORANGE, fontsize=8.5)
ax.set_ylim(-0.16, 0.32)
ax.set_xlabel(r"$\bar M$: allowed violation after adoption, as a multiple of the largest before")
ax.set_ylabel("effect in the adoption year")
fig.tight_layout()
plt.show()

# %%
lead_path = np.r_[event.att.loc[-5:-2].to_numpy(), 0.0]
fine = sp.honest_did(es, e=0, method="relative_magnitude", window=(-5, 4),
                     m_grid=list(np.round(np.arange(0, 1.01, 0.05), 2)))

# %% [markdown]
# ## Asking the agent, and where agents go wrong: defaulting to two-way fixed effects

# %%
# Figure: Seven estimates of the effect of castle doctrine laws on log homicide rates from the same 550 rows, with 95 per cent intervals.
treated_fe = sp.feols("l_homicide ~ treated | sid + year", castle, vcov={"CRV1": "sid"})
imputed = sp.did_imputation(castle, y="l_homicide", group="sid", time="year", first_treat="g",
                            cluster="sid")
rows = [("TWFE on the file's post (agent default)", default.params["post"], default.std_errors["post"], ORANGE),
        ("TWFE, law year treated", treated_fe.params["treated"], treated_fe.std_errors["treated"], ORANGE),
        ("Imputation, all earlier years as base", imputed.estimate, imputed.se, PURPLE),
        ("Callaway-Sant'Anna, never treated", cs.estimate, cs.se, BLUE),
        ("Callaway-Sant'Anna, not yet treated", cs_nyt.estimate, cs_nyt.se, BLUE),
        ("Sun-Abraham", sa.estimate, sa.se, BLUE),
        ("Callaway-Sant'Anna on the file's later date", *[getattr(list(timing.values())[1], k)
                                                         for k in ("estimate", "se")], MUTED)]
fig, ax = plt.subplots(figsize=(7, 3.3))
for y, (name, est, se, colour) in enumerate(rows[::-1]):
    ax.plot([est - 1.96 * se, est + 1.96 * se], [y, y], color=colour, lw=1.8)
    ax.plot(est, y, "o", color=colour, ms=6)
ax.axvline(0, color=INK, lw=0.8)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([r[0] for r in rows[::-1]], fontsize=8.5)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlabel("effect on log homicide rate")
fig.tight_layout()
plt.show()
print(pd.DataFrame([(r[0], r[1], r[2]) for r in rows], columns=["", "estimate", "se"]
                   ).set_index("").round(3).to_string())


# %% [markdown]
# ## Against the experimental benchmark: a simulated staggered rollout with randomized timing, and sp.honest_did

# %%
def rollout(selected, seed=2024, n=150, T=9, waves=(4, 5, 6, 7, 0)):
    g = np.random.default_rng(seed)
    trend = g.normal(0, 0.15, n)                              # each clinic's own trend
    order = g.permutation(n)                                  # the lottery
    if selected:                                              # flattest trends wait
        last = np.argsort(trend + g.normal(0, 0.10, n))[: n // 5]
        order = np.r_[g.permutation(np.setdiff1d(np.arange(n), last)), last]
    first = np.empty(n, int)
    first[order] = np.repeat(waves, n // len(waves))
    t = np.arange(1, T + 1)
    e = t[None, :] - first[:, None]
    d = ((first[:, None] > 0) & (e >= 0)).astype(int)
    tau = d * (1.0 + 0.5 * np.minimum(e, 2))
    y = g.normal(0, 1, (n, 1)) + 0.2 * t + trend[:, None] * t + tau + g.normal(0, 0.5, (n, T))
    return pd.DataFrame({"clinic": np.repeat(np.arange(n), T), "t": np.tile(t, n),
                         "first": np.repeat(first, T), "e": e.ravel(), "d": d.ravel(),
                         "tau": tau.ravel(), "y": y.ravel()})

def estimates(p):
    ro = sp.cluster_staggered_rollout(p, y="y", cluster="clinic", time="t", first_treat="first",
                                      leads=3, lags=2)
    cs_ = sp.callaway_santanna(p, y="y", g="first", t="t", i="clinic")
    return cs_, ro, pd.Series({
        "truth, all treated clinic-quarters": p.tau[p.d == 1].mean(),
        "two-way fixed effects": sp.feols("y ~ d | clinic + t", p).params["d"],
        "sp.callaway_santanna": cs_.estimate,
        "sp.sun_abraham": sp.sun_abraham(p, y="y", g="first", t="t", i="clinic").estimate,
        "truth, mean of quarters 0 to 2": 1.5,
        "sp.cluster_staggered_rollout": ro.overall_att})

lottery, chosen = rollout(False), rollout(True)
(cs_lot, ro_lot, est_lot), (cs_cho, ro_cho, est_cho) = estimates(lottery), estimates(chosen)
pd.DataFrame({"timing by lottery": est_lot, "slow clinics held back": est_cho}).round(3)


# %%
def one_draw(selected, seed):
    p = rollout(selected, seed)
    Y, D = (p.pivot(index="clinic", columns="t", values=v).to_numpy(float) for v in ("y", "d"))
    demean = lambda z: z - z.mean(1, keepdims=True) - z.mean(0) + z.mean()
    return ((demean(D) * demean(Y)).sum() / (demean(D) ** 2).sum(),
            sp.callaway_santanna(p, y="y", g="first", t="t", i="clinic").estimate)

mc = {name: np.array([one_draw(sel, s) for s in range(200)])
      for name, sel in [("timing by lottery", False), ("slow clinics held back", True)]}
pd.DataFrame({k: v.mean(0) for k, v in mc.items()},
             index=["two-way fixed effects, mean of 200", "sp.callaway_santanna, mean of 200"]).round(3)

# %%
# Figure: Event studies from sp.callaway_santanna on the simulated rollout, against the true effect (green).
truth_e = pd.Series([0, 0, 0, 1.0, 1.5, 2.0], index=range(-3, 3))
fig, axes = plt.subplots(1, 2, figsize=(7, 3.3), sharey=True)
honest_rows = {}
for ax, (name, fit) in zip(axes, [("timing by lottery", cs_lot), ("slow clinics held back", cs_cho)]):
    dyn = sp.aggte(fit, type="dynamic")
    ev = dyn.detail.set_index("relative_time").loc[-3:2]
    ax.step(truth_e.index, truth_e, where="mid", color=GREEN, lw=1.8)
    ax.errorbar(ev.index, ev.att, yerr=1.96 * ev.se, fmt="o", color=BLUE, ms=4.5, lw=1.3)
    ax.plot(-1, 0, "o", mfc="white", mec=BLUE, ms=5.5)
    for e in (0, 1, 2):
        h = sp.honest_did(dyn, e=e, method="smoothness", window=(-3, 2), m_grid=[0.0]).iloc[0]
        honest_rows[(name, e)] = (ev.att[e] - 1.96 * ev.se[e], ev.att[e] + 1.96 * ev.se[e],
                                  h.ci_lower, h.ci_upper)
        if name != "timing by lottery":
            ax.plot([e + 0.22, e + 0.22], [h.ci_lower, h.ci_upper], color=PURPLE, lw=4)
    ax.axhline(0, color=INK, lw=0.6)
    ax.set_title(name, fontsize=9.5, color=INK, loc="left")
    ax.set_xlabel("quarters since the clinic started")
axes[0].set_ylabel("effect on the score")
axes[1].text(-3.1, 2.6, "usual interval", color=BLUE, fontsize=8.5)
axes[1].text(-3.1, 2.25, "trend-robust interval", color=PURPLE, fontsize=8.5)
axes[1].text(-3.1, 1.9, "truth", color=GREEN, fontsize=8.5)
fig.tight_layout()
plt.show()
print(pd.DataFrame(honest_rows, index=["usual, lower", "usual, upper", "honest M = 0, lower",
                                       "honest M = 0, upper"]).round(2).T.to_string())

# %%
pd.Series({name: sp.breakdown_m(sp.aggte(fit, type="dynamic"), l_vec="average",
                                method="relative_magnitude", window=(-3, 2))
           for name, fit in [("timing by lottery", cs_lot), ("slow clinics held back", cs_cho)]}
          ).round(2).to_frame("breakdown value, average of quarters 0 to 2")

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: a regression that returns zero
#
# Two states are observed for three years. State E adopts a law in year 2 and
# state L in year 3. Without the law both would rise by 1 a year. The law
# raises E's outcome by 2 in year 2 and by 6 in year 3, and L's by 2 in
# year 3.
#
# |         | year 1 | year 2 | year 3 |
# |---------|-------:|-------:|-------:|
# | state E |     10 |     13 |     18 |
# | state L |      5 |      6 |      9 |
#
# \(a\) Compute the two two-by-two comparisons the panel allows: E against L
# between years 1 and 2, and L against E between years 2 and 3. (b) Use the
# weights of this chapter to find the two-way fixed-effects coefficient, and
# compare it with the average effect over the three treated state-years.
# (c) Which of the three effects $ATT(2,2)$, $ATT(2,3)$ and $ATT(3,3)$ can be
# estimated from a clean comparison, and what should a report on this panel
# say?

# %%
two_states = pd.DataFrame({"state": list("EEELLL"), "year": [1, 2, 3] * 2,
                           "y": [10, 13, 18, 5, 6, 9], "d": [0, 1, 1, 0, 0, 1]})
b_two = sp.feols("y ~ d | state + year", two_states).params["d"]
print(f"two-way fixed effects: {abs(round(b_two, 6)):.2f}   true average effect: {(2 + 6 + 2) / 3:.2f}")

# %% [markdown]
# ### By hand: an effect that seems to fade
#
# A clean-comparison estimator returns these group-time effects for two
# cohorts. The early cohort has 10 units and is seen for three treated
# periods. The late cohort has 30 units and is seen for two.
#
# | cohort | units | $e = 0$ | $e = 1$ | $e = 2$ |
# |--------|------:|--------:|--------:|--------:|
# | early  |    10 |       1 |       1 |       1 |
# | late   |    30 |       3 |       3 |         |
#
# \(a\) Compute $\theta(0)$, $\theta(1)$ and $\theta(2)$ with the formula of
# this chapter. (b) A reader of the event-study plot says the effect fades
# after two periods. Is that right? (c) Compute three overall effects: the
# average over all treated unit-periods, the average of the two cohorts'
# own effects weighted by cohort size, and the plain average of
# $\theta(0), \theta(1), \theta(2)$. Which question does each answer?

# %% [markdown]
# ### Which assumption fails?
#
# For each story about the castle doctrine laws, say whether it violates
# parallel trends, no anticipation, both or neither for the estimator
# `sp.callaway_santanna` with never-treated controls, and in which direction
# it moves the estimated effect on homicide. Each story is a supposition,
# not a fact about these states.
#
# (a) Each law is signed in the spring and takes effect the following
# January, and people change how they behave as soon as it is signed.
#
# (b) The effect of the law is twice as large in the states that adopted
# first, and in every state it grows for several years.
#
# (c) Legislatures pass the law in response to a jump in homicides the year
# before.
#
# (d) In the 29 states that never adopt, homicide falls steadily through the
# decade for reasons that have nothing to do with self-defence law. In the
# adopting states it would have stayed flat.
#
# (e) A national change in policing in 2008 lowers homicide by the same
# proportion in every state.

# %% [markdown]
# ### Compute: four averages of twenty effects
#
# `sp.aggte(cs, type=...)` accepts `"simple"`, `"group"`, `"dynamic"` and
# `"calendar"`. The last averages the effects on the cohorts treated in each
# calendar year, and then averages the years. (a) Compute all four overall
# estimates for the castle panel. (b) One of them is a third smaller than the
# others. Find the reason in its `detail` table. (c) Which average would you
# put in the abstract, and what does this exercise say about choosing it
# after seeing the four numbers?

# %%
averages = {kind: sp.aggte(cs, type=kind) for kind in ("simple", "group", "dynamic", "calendar")}
print(pd.DataFrame({k: {"estimate": a.estimate, "se": a.se} for k, a in averages.items()}
                   ).round(3).to_string())
by_year = averages["calendar"].detail.set_index("time")[["att", "se"]]
by_year["states treated"] = [int(size[size.index <= t].sum()) for t in by_year.index]
print("\n" + by_year.round(3).T.to_string())
print(f"\ncalendar average without 2005: {by_year.att.loc[2006:].mean():.3f}")

# %% [markdown]
# ### Compute: shuffle the adoption dates
#
# The standard error of 0.039 on the castle estimate comes from a formula
# that, as Montana showed, gets too little from cohorts of one. A check that
# uses no formula: keep the outcomes, deal the 50 adoption dates (one state
# in 2005, thirteen in 2006, four in 2007, two in 2008, one in 2009 and 29
# never) out to the states at random, and re-estimate with
# `sp.callaway_santanna`. Do this 200 times with
# `np.random.default_rng(2405)`. (a) What hypothesis does the shuffled
# distribution describe? (b) Where does the real estimate of 0.110 fall in
# it? (c) Compare the standard deviation of the shuffled estimates with
# 0.039. (d) What can this check not tell you?

# %%
rng_perm = np.random.default_rng(2405)
dates = states.set_index("sid").g

def shuffled_estimate():
    fake = pd.Series(rng_perm.permutation(dates.to_numpy()), index=dates.index)
    return sp.callaway_santanna(castle.assign(g=castle.sid.map(fake)), **castle_args).estimate

null = np.array([shuffled_estimate() for _ in range(200)])
print(f"shuffled estimates: mean {null.mean():.3f}, standard deviation {null.std():.3f}, "
      f"central 95% from {np.quantile(null, 0.025):.3f} to {np.quantile(null, 0.975):.3f}")
print(f"at least as far from zero as {cs.estimate:.3f}: {(np.abs(null) >= abs(cs.estimate)).sum()} of 200")
print(f"estimate / standard deviation of shuffles: {cs.estimate / null.std():.2f};   "
      f"estimate / reported se: {cs.estimate / cs.se:.2f}")


# %% [markdown]
# ### Compute: the effect four years out
#
# This chapter ran `sp.honest_did` for the effect in the adoption year. Run
# it with `method="relative_magnitude"` and `window=(-5, 4)` for each event
# time from 0 to 4, at $\bar M = 0$ and $\bar M = 1$, and compute the
# breakdown value for each. (a) How does the width of the interval at
# $\bar M = 1$ change with the horizon, and why? (b) Some breakdown values
# are zero. What does that mean? (c) A report says "homicides were still 9
# per cent higher four years after the laws". What should it say instead?

# %%
def horizon(e):
    h = sp.honest_did(es, e=e, method="relative_magnitude", window=(-5, 4), m_grid=[0.0, 1.0])
    return {"estimate": event.att[e], "states": n_states[e],
            "lower, M = 0": h.ci_lower[0], "upper, M = 0": h.ci_upper[0],
            "lower, M = 1": h.ci_lower[1], "upper, M = 1": h.ci_upper[1],
            "breakdown value": sp.breakdown_m(es, e=e, method="relative_magnitude", window=(-5, 4))}

pd.DataFrame({e: horizon(e) for e in range(5)}).round(3)


# %% [markdown]
# ### Simulation: differences across cohorts, or changes over time?
#
# "Two-way fixed effects fails when treatment effects are heterogeneous" is
# the usual summary. Test which kind of heterogeneity matters. Simulate 330
# units over ten years: 150 adopt in year 3, 150 in year 7 and 30 never.
# Each unit has its own level, all share a trend of 0.3 a year, and the
# noise has standard deviation 0.5. Use `np.random.default_rng(2407)` and
# three worlds. In world 1 the effect is 2 for every treated unit in every
# year. In world 2 the effect is 4 for the early cohort and 1 for the late
# cohort, constant over time. In world 3 the effect is 0.5 in the adoption
# year and grows by 0.5 a year, the same for both cohorts.
#
# Before running anything, predict in which worlds the regression is far
# from the average effect on the treated, and in which the forbidden
# comparison gives a wrong answer. Then compute, for each world: the true
# average, the two-way fixed-effects coefficient, `sp.callaway_santanna`, the
# weight `sp.bacon_decomposition` puts on forbidden comparisons, and the
# estimate from the forbidden comparison.

# %%
def cohort_panel(early, late, n=(150, 150, 30), starts=(3, 7), T=10, seed=2407):
    """Two cohorts and a never-treated group; early(s), late(s) give the effect s years after adoption."""
    r = np.random.default_rng(seed)
    first_k = np.repeat(list(starts) + [0], n)[:, None]
    yr = np.arange(1, T + 1)[None, :]
    since = yr - first_k
    on = ((first_k > 0) & (since >= 0)).astype(int)
    eff = on * np.where(first_k == starts[0], early(since), late(since))
    out = r.normal(0, 1, first_k.shape) + 0.3 * yr + eff + r.normal(0, 0.5, since.shape)
    return pd.DataFrame({"id": np.repeat(np.arange(len(first_k)), T), "yr": np.tile(yr.ravel(), len(first_k)),
                         "first_k": np.repeat(first_k.ravel(), T), "on": on.ravel(),
                         "eff": eff.ravel(), "out": out.ravel()})

worlds = {"1: same, constant": (lambda s: 2.0 + 0 * s, lambda s: 2.0 + 0 * s),
          "2: different, constant": (lambda s: 4.0 + 0 * s, lambda s: 1.0 + 0 * s),
          "3: same, growing": (lambda s: 0.5 + 0.5 * s, lambda s: 0.5 + 0.5 * s)}
compare = {}
for name, (early, late) in worlds.items():
    w = cohort_panel(early, late)
    b = sp.bacon_decomposition(w, y="out", treat="on", time="yr", id="id")
    bad = b["decomposition"].query("is_forbidden")
    cs_w = sp.callaway_santanna(w, y="out", g="first_k", t="yr", i="id")
    compare[name] = {"truth": w.eff[w.on == 1].mean(), "TWFE": b["beta_twfe"],
                     "Callaway-Sant'Anna": cs_w.estimate, "(se)": cs_w.se,
                     "weight on forbidden": b["already_treated_control_weight_share"],
                     "forbidden 2x2": np.average(bad.estimate, weights=bad.weight)}
pd.DataFrame(compare).T.round(2)

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent the castle panel and ask for "the effect of castle
# doctrine laws on homicide, with a modern DiD estimator". It returns this.
#
# > Adoption is staggered, so two-way fixed effects is biased and I used
# > Callaway and Sant'Anna instead. Dating adoption from the `post` column,
# > the ATT is 0.019 (SE 0.038, p = 0.61): no effect. An event-study
# > regression with leads and lags shows one significant lead, $-0.092$ two
# > years before adoption (p = 0.04). The others are not significant, so
# > parallel trends holds. By cohort, the effect is clearest for the first state to
# > adopt, 0.256 (SE 0.032, p < 0.001), and is negative for the last,
# > $-0.211$ (SE 0.034, p < 0.001), which suggests that later laws worked
# > differently.
#
# The agent's arithmetic is right: each number is what the function returns.
# Find five problems. Then write the instruction you would have given at the
# start.
