# %% [markdown]
# # Chapter 23. Difference-in-Differences
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Difference-in-Differences](https://brycewang-stanford.github.io/statspai-book/chapters/23-difference-in-differences.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/23-difference-in-differences.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# med = sp.load_dataset("jel_medicaid", sample="2x2")      # county by year
# med["expand"] = (med.treat_year == 2014).astype(int)
# med["post"] = (med.year >= 2014).astype(int)
# two = med[med.year.isin([2013, 2014])]
#
# did = sp.did_2x2(two, y="crude_rate_20_64", treat="expand", time="post",
#                  weights="set_wt", cluster="state")
# print(f"effect {did.estimate:.2f}  ({did.ci[0]:.2f} to {did.ci[1]:.2f})")
# ```

# %%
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
# ## The question: did Medicaid expansion change outcomes?

# %%
med = sp.load_dataset("jel_medicaid", sample="2x2")
print("simulated:", med.attrs["simulated"])
print(med.attrs["source_origin"])

med = med.rename(columns={"crude_rate_20_64": "rate"})
med["expand"] = (med.treat_year == 2014).astype(int)     # 1 if the state expanded in 2014
med["post"] = (med.year >= 2014).astype(int)
print(f"{len(med):,} rows: {med.county_code.nunique():,} counties, {med.year.min()} to {med.year.max()}")
med.groupby("expand").agg(states=("state", "nunique"), counties=("county_code", "nunique"),
                          adults_2013_millions=("set_wt", lambda s: s.sum() / 11 / 1e6)).round(1)


# %%
def wmean(g, col="rate"):
    return np.average(g[col], weights=g.set_wt)

by_year = med.groupby(["year", "expand"]).apply(wmean).unstack()
by_year.columns = ["did not expand", "expanded in 2014"]
after = med[med.post == 1]
print(f"2014 to 2019, expanded minus not: {wmean(after[after.expand == 1]) - wmean(after[after.expand == 0]):.1f}")
ex = med[med.expand == 1]
print(f"expansion states, 2014-19 minus 2009-13: {wmean(ex[ex.post == 1]) - wmean(ex[ex.post == 0]):.1f}")
by_year.round(1).T

# %%
# Figure: Deaths per 100,000 adults aged 20 to 64, by year, in counties of states that expanded Medicaid in 2014 and of states that had not expanded by 2019.
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.plot(by_year.index, by_year["did not expand"], color=ORANGE, lw=2.2, marker="o", ms=4)
ax.plot(by_year.index, by_year["expanded in 2014"], color=BLUE, lw=2.2, marker="o", ms=4)
ax.axvline(2013.5, color=INK, lw=0.9)
ax.text(2013.6, 304, "expansion", fontsize=9, color=INK)
ax.text(2009, 380, "did not expand", color=ORANGE, fontsize=9)
ax.text(2009, 329, "expanded in 2014", color=BLUE, fontsize=9)
ax.set_ylim(300, 410)
ax.set_xticks(range(2009, 2020))
ax.set_ylabel("deaths per 100,000\nadults aged 20 to 64")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The target trial: randomize which states expand

# %% [markdown]
# ### A world where both paths are known

# %%
YEARS = np.arange(2009, 2020)

def world(seed, assign="coin", effect=-10.0, drift=0.0, n_states=40, n_counties=20, anticipate=0.0):
    """Counties in states, 2009-2019. Half the states expand in 2014."""
    r = np.random.default_rng(seed)
    T = len(YEARS)
    level = r.normal(420, 50, n_states)                 # state's usual mortality rate
    slope = r.normal(0, 1.0, n_states)                  # state's own yearly drift
    shock = np.zeros((n_states, T))                     # state-year shocks, persistent
    shock[:, 0] = r.normal(0, 5, n_states)
    for t in range(1, T):
        shock[:, t] = 0.7 * shock[:, t - 1] + r.normal(0, 5 * np.sqrt(1 - 0.7 ** 2), n_states)
    # who expands
    noise = r.normal(0, 1, n_states)
    if assign == "coin":
        score = noise
    elif assign == "levels":                            # healthier states expand
        score = -(level - 420) / 50 + 0.6 * noise
    elif assign == "trends":                            # states on a better path expand
        score = -slope / 1.0 + 0.6 * noise
    else:
        raise ValueError(assign)
    expand_s = (score > np.median(score)).astype(int)
    state = np.repeat(np.arange(n_states), n_counties)
    n = len(state)
    county = r.normal(0, 60, n)                         # county's own level
    t = np.arange(T) - 4                                # 0 in 2013
    y0 = (level[state] + county)[:, None] + 6.0 * t[None, :] + (slope[state] + drift * expand_s[state])[:, None] * t[None, :] \
         + shock[state] + r.normal(0, 25, (n, T))
    post = (YEARS >= 2014)[None, :]
    d = expand_s[state][:, None] * post
    y1 = y0 + effect
    y = np.where(d == 1, y1, y0)
    if anticipate:
        y = y + anticipate * expand_s[state][:, None] * (YEARS == 2013)[None, :]
    return {"y": y, "y0": y0, "expand": expand_s[state], "state": state, "expand_s": expand_s, "effect": effect}

sim = world(2014, assign="levels")
E, C = sim["expand"] == 1, sim["expand"] == 0
pre, post = YEARS < 2014, YEARS >= 2014
pd.Series({
    "counties in expanding states": E.sum(),
    "mean rate 2009-13, expanding states": sim["y"][E][:, pre].mean(),
    "mean rate 2009-13, other states": sim["y"][C][:, pre].mean(),
    "after 2014, expanding minus other": sim["y"][E][:, post].mean() - sim["y"][C][:, post].mean(),
    "expanding states, after minus before": sim["y"][E][:, post].mean() - sim["y"][E][:, pre].mean(),
    "true effect on expanding states": (sim["y"] - sim["y0"])[E][:, post].mean(),
}).round(1).to_frame("value")

# %%
# Figure: The simulated country, with healthier states more likely to expand.
m = lambda a, rows: a[rows].mean(0)
fig, ax = plt.subplots(figsize=(7, 3.5))
ax.plot(YEARS, m(sim["y"], C), color=ORANGE, lw=2.2, marker="o", ms=4)
ax.plot(YEARS, m(sim["y"], E), color=BLUE, lw=2.2, marker="o", ms=4)
ax.plot(YEARS[4:], m(sim["y0"], E)[4:], color=BLUE, lw=1.6, ls="--")
ax.axvline(2013.5, color=INK, lw=0.9)
top, bottom = m(sim["y0"], E)[-1], m(sim["y"], E)[-1]
ax.annotate("", xy=(2019.25, top), xytext=(2019.25, bottom), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.1))
ax.text(2019.4, (top + bottom) / 2, "effect,\n$-10$", fontsize=8.5, va="center")
ax.text(2009, m(sim["y"], C)[0] + 7, "do not expand: observed", color=ORANGE, fontsize=9)
ax.text(2011.3, m(sim["y"], E)[2] - 9, "expand: observed", color=BLUE, fontsize=9)
ax.text(2016.2, m(sim["y0"], E)[7] + 9, "expand, had they not:\nnever observed", color=BLUE, fontsize=8.5, ha="right")
ax.set_xlim(2008.6, 2020.6)
ax.set_xticks(range(2009, 2020))
ax.set_ylabel("deaths per 100,000")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Whose effect

# %% [markdown]
# ## What replaces randomization: parallel trends and no anticipation

# %% [markdown]
# ### Four means

# %%
cells = pd.DataFrame(
    {"2009-13": [sim["y"][E][:, pre].mean(), sim["y"][C][:, pre].mean()],
     "2014-19": [sim["y"][E][:, post].mean(), sim["y"][C][:, post].mean()]},
    index=["expanding states", "other states"])
cells["change"] = cells["2014-19"] - cells["2009-13"]
cells.loc["difference"] = cells.loc["expanding states"] - cells.loc["other states"]
cells.round(1)

# %% [markdown]
# ### Parallel trends

# %% [markdown]
# ### The scale decides which trends are parallel

# %%
# Figure: Two groups whose untreated outcomes both grow by 5 per cent a year.
yrs = np.arange(6)
hi, lo = 370 * 1.05 ** yrs, 320 * 1.05 ** yrs
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3))
for ax, f, label in [(axes[0], lambda v: v, "rate per 100,000"), (axes[1], np.log, "log of the rate")]:
    ax.plot(yrs, f(hi), color=ORANGE, lw=2.2, marker="o", ms=4)
    ax.plot(yrs, f(lo), color=BLUE, lw=2.2, marker="o", ms=4)
    ax.set_ylabel(label)
    ax.set_xlabel("year")
axes[0].set_title(f"gap grows from {hi[0] - lo[0]:.0f} to {hi[-1] - lo[-1]:.0f}", fontsize=9.5, color=INK)
axes[1].set_title("gap constant", fontsize=9.5, color=INK)
fig.tight_layout()
plt.show()


# %% [markdown]
# ### No anticipation

# %%
# Figure: Two ways the assumptions fail, in the simulated country with a true effect of minus 10.
def gap_by_year(w):
    d = w["y"][w["expand"] == 1].mean(0) - w["y"][w["expand"] == 0].mean(0)
    return d - d[4]

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.2), sharey=True)
panels = [("on a better path already", [gap_by_year(world(s, drift=-1.5)) for s in range(200)]),
          ("a bad last year before", [gap_by_year(world(s, anticipate=8.0)) for s in range(200)])]
for ax, (title, gaps) in zip(axes, panels):
    g = np.mean(gaps, axis=0)
    ax.axhline(0, color=MUTED, lw=1, ls="--")
    ax.axhline(-10, color=GREEN, lw=1.2)
    ax.plot(YEARS, g, color=BLUE, lw=2, marker="o", ms=4)
    ax.axvline(2013.5, color=INK, lw=0.9)
    ax.set_title(title, fontsize=9.5, color=INK)
    ax.set_xticks([2009, 2011, 2013, 2015, 2017, 2019])
    print(f"{title}: 2014 gap {g[5]:.1f}, mean gap 2014-19 {g[5:].mean():.1f}")
axes[0].text(2009, -11.5, "true effect", color=GREEN, fontsize=8.5, va="top")
axes[0].set_ylabel("expanding minus other,\nrelative to 2013")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### The same people, before and after

# %% [markdown]
# ### When would parallel trends be believable?

# %%
def untreated_gap(rule, shocks, r, n=200_000):
    """Change in untreated outcomes, treated minus others, when `rule` decides who is treated."""
    fixed, taste, path = r.normal(0, 10, n), r.normal(0, 1, n), r.normal(0, 3, n)
    e0 = r.normal(0, 5, n)
    e1 = r.normal(0, 5, n) + (e0 if shocks == "lasting" else 0)
    before, after = 300 + fixed + e0, 306 + fixed + path + e1
    score = {"by a coin": taste, "by its usual level": fixed + 4 * taste,
             "by its last outcome": before + 4 * taste, "by where it is heading": path + taste}[rule]
    treated = score > np.median(score)
    return (after - before)[treated].mean() - (after - before)[~treated].mean()

rng_s = np.random.default_rng(1978)
rules = ["by a coin", "by its usual level", "by its last outcome", "by where it is heading"]
pd.DataFrame({f"shocks that {w}": [untreated_gap(rule, kind, rng_s) for rule in rules]
              for w, kind in (("pass", "passing"), ("last", "lasting"))},
             index=pd.Index(rules, name="treated")).round(1)

# %% [markdown]
# ## Doing it by hand: the 2x2 table of means

# %% [markdown]
# ### Four means from the county file

# %%
two = med[med.year.isin([2013, 2014])]
cells = two.groupby(["expand", "year"]).apply(wmean).unstack()
cells.index = ["did not expand", "expanded in 2014"]
cells["change"] = cells[2014] - cells[2013]
did_hand = cells.loc["expanded in 2014", "change"] - cells.loc["did not expand", "change"]
print(cells.round(2))
print(f"\ndifference in differences: {did_hand:.3f}")

plain = two.groupby(["expand", "year"]).rate.mean().unstack()
print(f"without population weights: {(plain.loc[1, 2014] - plain.loc[1, 2013]) - (plain.loc[0, 2014] - plain.loc[0, 2013]):.3f}")

# %%
# Figure: The 2x2 comparison for Medicaid expansion, 2013 to 2014.
c0, c1 = cells.loc["did not expand", [2013, 2014]]
t0, t1 = cells.loc["expanded in 2014", [2013, 2014]]
fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.2, 4.2), sharex=True)
a1.plot([2013, 2014], [c0, c1], color=ORANGE, lw=2.2, marker="o")
a1.text(2013.02, c0 + 2.2, f"{c0:.1f}", color=ORANGE, fontsize=9)
a1.text(2013.98, c1 + 1.2, f"{c1:.1f}", color=ORANGE, fontsize=9, ha="right")
a1.text(2013.5, c0 - 1.5, f"did not expand: change {c1 - c0:+.2f}", color=ORANGE, fontsize=9, ha="center")
a1.set_ylim(c0 - 4, c1 + 5)
a2.plot([2013, 2014], [t0, t1], color=BLUE, lw=2.2, marker="o")
a2.plot([2013, 2014], [t0, t0 + c1 - c0], color=BLUE, lw=1.5, ls="--")
a2.text(2013.02, t0 + 2.2, f"{t0:.1f}", color=BLUE, fontsize=9)
a2.text(2013.5, t0 - 1.5, f"expanded: change {t1 - t0:+.2f}", color=BLUE, fontsize=9, ha="center")
a2.annotate("", xy=(2014.04, t0 + c1 - c0), xytext=(2014.04, t1), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.1))
a2.text(2014.07, (t1 + t0 + c1 - c0) / 2, f"DiD\n{did_hand:.2f}", fontsize=9, va="center")
a2.set_ylim(t0 - 4, t0 + c1 - c0 + 5)
a2.set_xticks([2013, 2014])
a2.set_xlim(2012.9, 2014.3)
for a in (a1, a2):
    a.set_ylabel("deaths per 100,000")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### The same number from a regression

# %%
def wls(X, y, w):
    Xw = X * w[:, None]
    return np.linalg.solve(Xw.T @ X, Xw.T @ y)

y, w = two.rate.to_numpy(), two.set_wt.to_numpy()
X = np.column_stack([np.ones(len(two)), two.expand, two.post, two.expand * two.post])
coef = wls(X, y, w)
print(pd.Series(coef, index=["constant", "expand", "post", "expand x post"]).round(3).to_string())

wide = two.pivot(index="county_code", columns="year", values="rate")
change = (wide[2014] - wide[2013]).to_numpy()
first = two[two.year == 2013].set_index("county_code").loc[wide.index]
Xd = np.column_stack([np.ones(len(first)), first.expand])
print(f"\nregression of each county's change on expand: {wls(Xd, change, first.set_wt.to_numpy())[1]:.3f}")

# %% [markdown]
# ### The standard error: how many independent things are there?

# %%
for label, kw in [("default (robust, no clustering)", {}),
                  ("clustered by county", {"cluster": "county_code"}),
                  ("clustered by state", {"cluster": "state"})]:
    r = sp.did_2x2(two, y="rate", treat="expand", time="post", weights="set_wt", **kw)
    print(f"{label:34s} estimate {r.estimate:.3f}   standard error {r.se:6.3f}")


# %%
def twfe(y, expand, state, years=YEARS, first=2014):
    """TWFE estimate on a balanced panel with one adoption date, and three standard errors."""
    post = (years >= first).astype(float)
    d = expand[:, None] * post[None, :]
    dd = d - d.mean(1, keepdims=True) - d.mean(0, keepdims=True) + d.mean()
    yy = y - y.mean(1, keepdims=True) - y.mean(0, keepdims=True) + y.mean()
    sdd = (dd ** 2).sum()
    b = (dd * yy).sum() / sdd
    e = yy - b * dd
    n, T = y.shape
    se_iid = np.sqrt((e ** 2).sum() / (n * T - n - T) / sdd)
    score_c = (dd * e).sum(1)
    se_county = np.sqrt((score_c ** 2).sum()) / sdd
    score_s = np.bincount(state, weights=score_c)
    G = len(score_s)
    se_state = np.sqrt(G / (G - 1) * (score_s ** 2).sum()) / sdd
    return b, se_iid, se_county, se_state

runs = np.array([twfe(w["y"], w["expand"], w["state"])
                 for w in (world(s, "coin", effect=0.0) for s in range(1000))])
placebo = pd.DataFrame({
    "mean standard error": runs[:, 1:].mean(0),
    "share of runs with |t| > 1.96": (np.abs(runs[:, [0]] / runs[:, 1:]) > 1.96).mean(0),
}, index=["default", "clustered by county", "clustered by state"])
print(f"standard deviation of the 1,000 estimates: {runs[:, 0].std():.2f}")
placebo.round(3)

# %%
# Figure: One thousand simulated countries in which expansion does nothing.
fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.7), sharey=True)
bins = np.linspace(-8, 8, 41)
for ax, k, label in zip(axes, [1, 2, 3], placebo.index):
    t = np.clip(runs[:, 0] / runs[:, k], -7.9, 7.9)
    ax.hist(t[np.abs(t) <= 1.96], bins=bins, color=MUTED, alpha=0.55)
    ax.hist(t[np.abs(t) > 1.96], bins=bins, color=ORANGE)
    for v in (-1.96, 1.96):
        ax.axvline(v, color=INK, lw=0.8)
    ax.set_title(f"{label}\n{(np.abs(t) > 1.96).mean():.0%} significant", fontsize=9.5, color=INK)
    ax.set_xlabel("t-statistic")
axes[0].set_ylabel("simulated countries")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### One estimate per year: the event study

# %%
def event_study(y, expand, state, w=None):
    """Event-study estimates relative to 2013 from state means, with a covariance clustered by state."""
    w = np.ones(len(expand)) if w is None else w
    groups = np.unique(state)
    ys = np.vstack([np.average(y[state == s], axis=0, weights=w[state == s]) for s in groups])
    ws = np.array([w[state == s].sum() for s in groups])
    ex = np.array([expand[state == s][0] for s in groups])
    ch = np.delete(ys - ys[:, [4]], 4, axis=1)                    # change from 2013: ten columns
    coef, V = np.zeros(10), np.zeros((10, 10))
    for g, sign in [(1, 1), (0, -1)]:
        a, share = ch[ex == g], ws[ex == g] / ws[ex == g].sum()
        mean_g = share @ a
        coef += sign * mean_g
        dev = (a - mean_g) * share[:, None]
        V += dev.T @ dev * len(a) / (len(a) - 1)
    return coef, V, len(groups)

Y = med.pivot(index="county_code", columns="year", values="rate")
info = med[med.year == 2013].set_index("county_code").loc[Y.index]
state_code = info.state.astype("category").cat.codes.to_numpy()
es_coef, es_V, G = event_study(Y.to_numpy(), info.expand.to_numpy(), state_code, info.set_wt.to_numpy())
es = pd.DataFrame({"estimate": es_coef, "standard error": np.sqrt(np.diag(es_V))},
                  index=pd.Index(np.delete(YEARS, 4), name="year"))
es["t"] = es.estimate / es["standard error"]
es.round(2).T

# %%
# Figure: Event study for Medicaid expansion: the difference between expansion states and other states in the change in the death rate since 2013, with 95 per cent int...
fig, ax = plt.subplots(figsize=(7, 3.4))
yrs = es.index.to_numpy()
ax.axhline(0, color=MUTED, lw=1)
ax.axvline(2013.5, color=INK, lw=0.9)
ax.errorbar(yrs, es.estimate, yerr=1.96 * es["standard error"], fmt="o", color=BLUE, ecolor=BLUE, elinewidth=1.3, capsize=3, ms=5)
ax.plot([2013], [0], "o", color=INK, ms=5)
ax.text(2013, 1.2, "reference\nyear", fontsize=8, ha="center", color=INK)
ax.set_xticks(range(2009, 2020))
ax.set_ylabel("difference in change since 2013,\ndeaths per 100,000")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### How large an effect could this design see?

# %%
by_state = (med.groupby(["state", "year"]).apply(wmean).unstack())
resid = by_state.sub(by_state.mean(1), axis=0).sub(by_state.mean(0), axis=1) + by_state.to_numpy().mean()
sigma = resid.to_numpy().std()
rho = np.corrcoef(resid.to_numpy()[:, :-1].ravel(), resid.to_numpy()[:, 1:].ravel())[0, 1]
print(f"state-year residual: standard deviation {sigma:.1f}, correlation with the year before {rho:.2f}")
for effect in (-2.5, -5.0, -10.0):
    p = sp.power_did(n=39, effect_size=effect, n_periods=2, n_treated_periods=1, rho=rho, sigma=sigma,
                     prop_treat=22 / 39)
    print(f"true effect {effect:6.1f}: power {p.power:.2f}")

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.did and sp.event_study; didregress; feols

# %% [markdown]
# ### The 2x2

# %%
did = sp.did_2x2(two, y="rate", treat="expand", time="post", weights="set_wt", cluster="state")
print(did.summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# use medicaid23, clear
# keep if inlist(year, 2013, 2014)
# didregress (rate) (treated) [aweight=set_wt], group(state_id) time(year)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
#
# med <- as.data.frame(read_dta("medicaid23.dta"))
# two <- subset(med, year %in% c(2013, 2014))
# did <- feols(rate ~ treated | state_id + year, data = two, weights = ~set_wt, cluster = ~state_id)
# did
#
# # Stata's didregress also counts the 39 state effects
# se(did, ssc = ssc(K.fixef = "full"))["treated"]
# ```

# %%
fe2 = sp.feols("rate ~ treated | state + year", data=two.assign(treated=two.expand * two.post),
               weights="set_wt", vcov={"CRV1": "state"})
n_obs, n_states = len(two), two.state.nunique()
se_fe = fe2.std_errors["treated"]
print(f"sp.feols: estimate {fe2.params['treated']:.6f}, standard error {se_fe:.6f}")
k_stata = n_states + 2
print(f"times sqrt((N - 3) / (N - {k_stata})): {se_fe * np.sqrt((n_obs - 3) / (n_obs - k_stata)):.6f}")

# %% [markdown]
# ### All eleven years

# %%
med["treated"] = med.expand * med.post
fe = sp.feols("rate ~ treated | county_code + year", data=med, weights="set_wt", vcov={"CRV1": "state"})
print(fe.summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# use medicaid23, clear
# xtset county_code year
# xtdidregress (rate) (treated) [aweight=set_wt], group(state_id) time(year)
# ```

# %% [markdown]
# *R:*
#
# ```r
# feols(rate ~ treated | county_code + year, data = med, weights = ~set_wt, cluster = ~state_id)
# ```

# %% [markdown]
# ### The event study

# %%
med["first_year"] = np.where(med.expand == 1, 2014.0, np.nan)
ev = sp.event_study(med, y="rate", treat_time="first_year", time="year", unit="county_code",
                    window=(-5, 5), cluster="state", weights="set_wt")
table = ev.model_info["event_study"]
table[["relative_time", "att", "se", "ci_lower", "ci_upper"]].round(2).T

# %% [markdown]
# ### Adding covariates

# %%
X = ["perc_female", "perc_white", "perc_hispanic", "unemp_rate", "poverty_rate", "median_income"]
base = two[two.year == 2013].set_index("county_code")[X]
two13 = two.drop(columns=X).join(base, on="county_code")           # covariates held at their 2013 values
rows = {}
for name, est in [("outcome regression", "reg"), ("inverse probability weights", "ipw"), ("doubly robust", "dr")]:
    r = sp.did(two13, y="rate", treat="expand", time="post", id="county_code", covariates=X,
               weights="set_wt", cluster="state", estimator=est)
    rows[name] = {"estimate": r.estimate, "standard error": r.se}
pd.DataFrame(rows).T.round(2)

# %% [markdown]
# ## Asking the agent, and where agents go wrong: treating a passed pre-trend test as proof

# %% [markdown]
# ### Two tests, one file, two verdicts

# %% [markdown]
# *Stata:*
#
# ```stata
# estat ptrends
# estat granger
# ```

# %% [markdown]
# *R:*
#
# ```r
# pre <- subset(med, year <= 2013)
#
# # linear trends: does the slope before treatment differ between the groups?
# trend <- feols(rate ~ expand:year | county_code + year, data = pre,
#                weights = ~set_wt, cluster = ~state_id)
# unlist(wald(trend, "expand", print = FALSE)[c("stat", "p", "df1", "df2")])
#
# # the four event-study coefficients before treatment, 2013 as the reference
# event <- feols(rate ~ i(year, expand, ref = 2013) | county_code + year, data = med,
#                weights = ~set_wt, cluster = ~state_id)
# unlist(wald(event, "year::(2009|2010|2011|2012)", print = FALSE)[c("stat", "p", "df1", "df2")])
# ```

# %%
pt = sp.pretrends_test(ev)
print(f"{pt['stat_label']} = {pt['statistic']:.2f}, p = {pt['pvalue']:.4f}")

pre_years = np.array([-4.0, -3.0, -2.0, -1.0, 0.0])               # 2009 to 2013; 2013 is the reference
pre_coef = np.append(es_coef[:4], 0.0)
slope = np.polyfit(pre_years, pre_coef, 1)[0]
print(f"slope of a line through the five pre-period points: {slope:.2f} per year")


# %% [markdown]
# ### What a passed test is worth

# %%
def pretest(coef, V, G, k=4):
    """Joint test that the first k (pre-period) event-study coefficients are zero."""
    wald = coef[:k] @ np.linalg.solve(V[:k, :k], coef[:k])
    f = wald * (G - 1 - k) / ((G - 2) * k)                        # Hotelling's scaling
    return stats.f.sf(f, k, G - 1 - k)

def one_country(seed, drift):
    w = world(seed, "coin", drift=drift)
    coef, V, G = event_study(w["y"], w["expand"], w["state"])
    b, _, _, se = twfe(w["y"], w["expand"], w["state"])
    return pretest(coef, V, G), b, se

rows = []
for drift in (0.0, -0.5, -1.0, -1.5, -2.0):
    out = np.array([one_country(5000 + s, drift) for s in range(1000)])
    passed = out[:, 0] > 0.05
    covers = np.abs(out[:, 1] + 10) < stats.t.ppf(0.975, 39) * out[:, 2]
    rows.append({"drift per year": drift, "test passes": passed.mean(),
                 "mean estimate, all": out[:, 1].mean(), "mean estimate, passed": out[passed, 1].mean(),
                 "interval covers -10, passed": covers[passed].mean()})
    if drift == -1.0:
        kept = out
pass_table = pd.DataFrame(rows).set_index("drift per year")
pass_table.round(3)

# %%
# Figure: One thousand simulated countries in which the expanding states' death rates drift down by 1 a year relative to the others whatever happens.
passed = kept[:, 0] > 0.05
fig, ax = plt.subplots(figsize=(7, 3.2))
bins = np.linspace(-24, -6, 37)
ax.hist([kept[passed, 1], kept[~passed, 1]], bins=bins, stacked=True, color=[BLUE, ORANGE],
        label=[f"test passed ({passed.mean():.0%})", f"test rejected ({1 - passed.mean():.0%})"])
ax.axvline(-10, color=GREEN, lw=2)
ax.text(-9.8, ax.get_ylim()[1] * 0.92, "true effect", color=GREEN, fontsize=9)
ax.set_xlabel("two-way fixed effects estimate")
ax.set_ylabel("simulated countries")
ax.legend(frameon=False, fontsize=9, loc="upper left")
fig.tight_layout()
plt.show()

# %%
for s in (0.5, 1.0, 2.0):
    pw = sp.pretrends_power(ev, slope=s)
    print(f"true drift of {s:.1f} a year: individual tests reject with probability {pw['power']:.2f}, "
          f"joint test {pw['power_joint']:.2f}")

# %% [markdown]
# ### Bounding the damage instead of testing for it

# %%
honest = sp.honest_did(ev, e=0)
honest.round(2)

# %%
# Figure: Sensitivity of the 2014 effect of Medicaid expansion to violations of parallel trends.
lo0, hi0 = ev.model_info["event_study"].set_index("relative_time").loc[0, ["ci_lower", "ci_upper"]]
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.axhline(0, color=MUTED, lw=1)
ax.vlines(-1, lo0, hi0, color=INK, lw=3)
ax.vlines(range(len(honest)), honest.ci_lower, honest.ci_upper, color=BLUE, lw=3)
ax.set_xticks([-1] + list(range(len(honest))))
ax.set_xticklabels(["parallel\ntrends"] + [f"M = {m:.1f}" for m in honest.M], fontsize=8.5)
ax.set_ylabel("95 per cent interval for the\n2014 effect, deaths per 100,000")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### What to ask for

# %% [markdown]
# ## Against the experimental benchmark: simulated data where expansion is randomized, then selected

# %%
def four_estimates(w):
    y, ex = w["y"], w["expand"] == 1
    cross = y[ex][:, post].mean() - y[~ex][:, post].mean()
    before_after = y[ex][:, post].mean() - y[ex][:, pre].mean()
    did_2x2 = (y[ex][:, 5] - y[ex][:, 4]).mean() - (y[~ex][:, 5] - y[~ex][:, 4]).mean()
    did_all = twfe(y, w["expand"], w["state"])[0]
    return cross, before_after, did_2x2, did_all

names = ["after: expanding minus other", "expanding: after minus before",
         "DiD, 2013 to 2014", "DiD, all years"]
bench = {a: np.array([four_estimates(world(1000 + s, a)) for s in range(500)])
         for a in ("coin", "levels", "trends")}
summary = pd.concat(
    {a: pd.DataFrame({"mean": v.mean(0), "sd": v.std(0)}, index=names) for a, v in bench.items()}, axis=1)
summary.round(1)

# %%
# Figure: Estimates from 500 simulated countries under each assignment rule.
fig, axes = plt.subplots(3, 3, figsize=(7.6, 4.6), sharey="row")
titles = {"coin": "a coin", "levels": "healthier states expand", "trends": "states on a better path expand"}
for j, a in enumerate(bench):
    for i, k in enumerate([0, 2, 3]):
        ax = axes[i, j]
        lim = (-130, 50) if k == 0 else (-26, 2)
        ax.hist(bench[a][:, k], bins=np.linspace(*lim, 46), color=BLUE if k else MUTED, alpha=0.85)
        ax.axvline(-10, color=GREEN, lw=1.6)
        ax.set_xlim(*lim)
        if i == 0:
            ax.set_title(titles[a], fontsize=9.5, color=INK)
        if j == 0:
            ax.set_ylabel(["across groups,\nafter", "DiD,\n2013 to 2014", "DiD,\nall years"][i], fontsize=9)
fig.tight_layout()
plt.show()


# %% [markdown]
# ## Where there should be no effect: falsification tests

# %% [markdown]
# ### First, did the policy bite?

# %% [markdown]
# ### The same outcome, other people

# %%
def two_ages(shared, adults_only, r, effect=-10.0, n=40):
    """DiD for adults aged 20 to 64, and for people aged 65 or over, whom the policy cannot reach."""
    late = YEARS >= 2014
    expand = np.arange(n) < n // 2
    common = 6.0 * np.arange(len(YEARS)) + r.normal(0, 4, (n, len(YEARS)))        # felt at every age
    out = {}
    for age, reach, noise in (("20 to 64", 1, 6), ("65 and over", 0, 12)):
        y = r.normal(0, 40, n)[:, None] + common + r.normal(0, noise, (n, len(YEARS)))
        y = y + np.outer(expand, late) * (shared + reach * (effect + adults_only))
        change = y[:, late].mean(1) - y[:, ~late].mean(1)
        out[age] = change[expand].mean() - change[~expand].mean()
    return out

rng_w = np.random.default_rng(65)
worlds = {"nothing else happened": (0, 0), "a better economy, felt at every age": (-6, 0),
          "fewer overdoses, felt under 65": (0, -6)}
falsify = {}
for name, (shared, adults_only) in worlds.items():
    runs = pd.DataFrame([two_ages(shared, adults_only, rng_w) for _ in range(500)])
    falsify[name] = {"DiD, 20 to 64": runs["20 to 64"].mean(), "DiD, 65 and over": runs["65 and over"].mean(),
                     "its standard deviation": runs["65 and over"].std(),
                     "first minus second": (runs["20 to 64"] - runs["65 and over"]).mean()}
pd.DataFrame(falsify).T.round(1)

# %% [markdown]
# ### The same people, another outcome

# %% [markdown]
# ### What agents do with it

# %% [markdown]
# ## A second comparison group: triple differences with sp.ddd

# %% [markdown]
# ### Two DiDs and their difference

# %%
pov13 = med[med.year == 2013].set_index("county_code").poverty_rate
med["poor"] = (med.county_code.map(pov13) >= pov13.median()).astype(int)      # fixed before treatment
two = med[med.year.isin([2013, 2014])].copy()

cells = (two.groupby(["poor", "expand", "year"])
         .apply(lambda g: np.average(g.rate, weights=g.set_wt), include_groups=False).unstack())
cells["change"] = cells[2014] - cells[2013]
print(f"median poverty rate in 2013: {pov13.median():.1f} per cent")
print(cells.round(2), "\n")

dd = cells.change.unstack()                       # rows: poor; columns: expand
dd = dd[1] - dd[0]
print(f"DiD, low-poverty counties:  {dd[0]:.2f}")
print(f"DiD, high-poverty counties: {dd[1]:.2f}")
print(f"triple difference:          {dd[1] - dd[0]:.2f}")

# %% [markdown]
# ### What the third difference assumes

# %% [markdown]
# ### In StatsPAI, Stata and R

# %%
ddd = sp.ddd(two, y="rate", treat="expand", time="post", subgroup="poor", weights="set_wt", cluster="state")
print(f"triple difference {ddd.estimate:.4f}, standard error {ddd.se:.4f}, "
      f"95% interval {ddd.ci[0]:.2f} to {ddd.ci[1]:.2f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use ddd23, clear
# keep if inlist(year, 2013, 2014)
# regress rate i.expand##i.post##i.poor [aweight=set_wt], vce(cluster state_id)
# ```

# %% [markdown]
# *R:*
#
# ```r
# ddd <- as.data.frame(read_dta("ddd23.dta"))
# two <- subset(ddd, year %in% c(2013, 2014))
# triple <- feols(rate ~ expand * post * poor, data = two, weights = ~set_wt, cluster = ~state_id)
# keep <- c("expand:post", "post:poor", "expand:post:poor")
# cbind(coeftable(triple)[keep, 1:2], confint(triple)[keep, ])
# ```

# %%
med["triple"] = med.expand * med.post * med.poor
med["state_year"] = med.state.astype(str) + " " + med.year.astype(str)
med["poor_year"] = med.poor.astype(str) + " " + med.year.astype(str)
for label, years in [("2013 and 2014", [2013, 2014]), ("all eleven years", range(2009, 2020))]:
    ddd_fe = sp.feols("rate ~ triple | county_code + state_year + poor_year", data=med[med.year.isin(years)],
                      weights="set_wt", vcov={"CRV1": "state"})
    print(f"{label}: {ddd_fe.params['triple']:.4f} (standard error {ddd_fe.std_errors['triple']:.4f})")

# %%
# Figure: Expanding states minus the others, relative to 2013, for counties above and below the median poverty rate.
event = med.assign(**{f"t{y}": med.expand * med.poor * (med.year == y) for y in range(2009, 2020) if y != 2013})
names = [c for c in event.columns if c.startswith("t2")]
ddd_ev = sp.feols("rate ~ " + " + ".join(names) + " | county_code + state_year + poor_year", data=event,
                  weights="set_wt", vcov={"CRV1": "state"})
series = (med.groupby(["year", "poor", "expand"])
          .apply(lambda g: np.average(g.rate, weights=g.set_wt), include_groups=False).unstack())
series = (series[1] - series[0]).unstack()
series = series - series.loc[2013]

fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.1), sharey=True)
for g, colour, label in [(1, BLUE, "high-poverty counties"), (0, ORANGE, "low-poverty counties")]:
    axes[0].plot(series.index, series[g], color=colour, lw=2, marker="o", ms=4, label=label)
axes[0].legend(frameon=False, fontsize=8.5, loc="upper right")
axes[0].set_title("two DiDs", loc="left", fontsize=9.5, color=INK)
axes[0].set_ylabel("deaths per 100,000, against 2013")
b = pd.Series({int(c[1:]): ddd_ev.params[c] for c in names} | {2013: 0.0}).sort_index()
s = pd.Series({int(c[1:]): ddd_ev.std_errors[c] for c in names} | {2013: 0.0}).sort_index()
axes[1].errorbar(b.index, b, yerr=1.96 * s, fmt="o", ms=4.5, color=INK, ecolor="#999999", elinewidth=1.2)
axes[1].set_title("their difference", loc="left", fontsize=9.5, color=INK)
for ax in axes:
    ax.axhline(0, color="#bbbbbb", lw=0.8)
    ax.axvline(2013.5, color=MUTED, lw=0.8, ls=":")
    ax.set_xticks(range(2009, 2020, 2))
fig.tight_layout()
plt.show()
print(pd.DataFrame({"triple difference": b, "standard error": s}).T.round(1).to_string())

# %% [markdown]
# ## When treatment comes in doses: sp.cgs_continuous_did

# %% [markdown]
# ### Three groups by hand

# %% [markdown]
# ### What the regression does with the doses

# %%
doses, effect = np.array([0, 1, 2]), np.array([0, 2, 6])
for shares in ([1/3, 1/3, 1/3], [0.2, 0.5, 0.3], [0.1, 0.6, 0.3]):
    p = np.array(shares)
    dbar = p @ doses
    w = p * (doses - dbar) / (p @ (doses - dbar) ** 2)
    print(f"shares {p.round(2)}: mean dose {dbar:.2f}, weight on low {w[1]:+.2f}, on high {w[2]:+.2f}, "
          f"slope {w @ effect:.2f}")


# %% [markdown]
# ### Two worlds

# %%
def dose_world(selection, n=3000, seed=2301):
    """Two periods. selection=0: the dose is random. selection=1: it follows the gain."""
    r = np.random.default_rng(seed)
    gain, treated = r.uniform(size=n), r.uniform(size=n) < 0.75
    order = pd.Series(selection * gain + (1 - selection) * r.uniform(size=n))
    dose = np.where(treated, 0.05 + 0.95 * order.rank(pct=True), 0.0)
    before = 50 + r.normal(0, 5, n)
    after = before + 2 + r.normal(size=n) + 20 * gain * (dose - dose ** 2 / 2)
    wide = pd.DataFrame({"unit": range(n), "gain": gain, "dose": dose, "y1": before, "y2": after})
    long = wide.melt(["unit", "gain", "dose"], ["y1", "y2"], var_name="t", value_name="y")
    long["t"] = long.t.str[1].astype(int)
    long["first"] = np.where(long.dose > 0, 2, 0)          # first treated period, 0 if never
    return wide, long

worlds, fits, rows = {}, {}, {}
for name, selection in [("random dose", 0.0), ("higher gain, higher dose", 1.0)]:
    wide, long = dose_world(selection)
    fit = sp.cgs_continuous_did(long, y="y", dose="dose", time="t", unit="unit", cohort="first",
                                dose_grid=np.linspace(0.1, 0.95, 18))
    slope = sp.feols("y ~ now | unit + t", data=long.assign(now=long.dose * (long.t == 2)),
                     vcov={"CRV1": "unit"}).params["now"]
    on = wide[wide.dose > 0]
    rows[name] = {"true effect of the dose taken": (20 * on.gain * (on.dose - on.dose ** 2 / 2)).mean(),
                  "estimate": fit.overall_att,
                  "true effect of one more unit": (20 * on.gain * (1 - on.dose)).mean(),
                  "estimate ": fit.overall_acrt, "fixed-effects slope": slope}
    worlds[name], fits[name] = wide, fit
pd.DataFrame(rows).round(2)

# %%
# Figure: The same response in two worlds.
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.2), sharey=True)
grid = np.linspace(0.05, 1, 60)
for ax, (name, wide) in zip(axes, worlds.items()):
    on, off = wide[wide.dose > 0], wide[wide.dose == 0]
    base = (off.y2 - off.y1).mean()
    bins = (on.y2 - on.y1 - base).groupby(pd.cut(on.dose, 18)).mean()
    ax.plot([i.mid for i in bins.index], bins, "o", ms=5, color=MUTED, alpha=0.7)
    ax.plot(fits[name].dose, fits[name].att_d, color=BLUE, lw=2.2)
    ax.plot(grid, 10 * (grid - grid ** 2 / 2), color=GREEN, lw=1.8, ls="--")
    ax.set_title(name, loc="left", fontsize=9.5, color=INK)
    ax.set_xlabel("dose")
axes[0].set_ylabel("effect against no treatment")
axes[0].text(0.07, 8.6, "estimated curve", color=BLUE, fontsize=9)
axes[0].text(0.07, 7.8, "true average response", color=GREEN, fontsize=9)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### In Stata and in R

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# fit = sp.cgs_continuous_did(long, y="y", dose="dose", time="t", unit="unit", cohort="first")
# print(f"at the doses taken {fit.overall_att:.6f}, per unit of dose {fit.overall_acrt:.6f}")
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# use dose23, clear
# quietly summarize change if dose == 0
# scalar base = r(mean)
# quietly regress change c.dose##c.dose##c.dose if dose > 0, vce(robust)
# margins, expression(predict(xb) - scalar(base))
# margins, dydx(dose) vce(unconditional)
# ```

# %% [markdown]
# *R:*
#
# ```r
# dose <- as.data.frame(read_dta("dose23.dta"))
# base <- mean(dose$change[dose$dose == 0])
# treated <- subset(dose, dose > 0)
# cubic <- lm(change ~ dose + I(dose^2) + I(dose^3), data = treated)
#
# b <- coef(cubic)
# slope <- b[2] + 2 * b[3] * treated$dose + 3 * b[4] * treated$dose^2
# c(att = mean(fitted(cubic)) - base, acrt = mean(slope))
# ```

# %%
f = fits["higher gain, higher dose"]
print(f"overall ATT {f.overall_att:.6f}, overall ACRT {f.overall_acrt:.6f} (standard error {f.overall_acrt_se:.6f})")


# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: one table, two scales
#
# A programme starts in region A at the beginning of year 2. Mean earnings, in
# dollars a week, are
#
# |          | year 1 | year 2 |
# |----------|-------:|-------:|
# | region A |    100 |    132 |
# | region B |    200 |    250 |
#
# \(a\) Compute the difference in differences in dollars. (b) Compute it for the
# logarithm of earnings. (c) The two answers have opposite signs. What does
# each one assume region A's earnings would have been in year 2 without the
# programme, and how would you decide between them?

# %% [markdown]
# ### Which assumption fails?
#
# For each story about the Medicaid expansion of 2014, say whether it violates
# parallel trends, no anticipation, both or neither, and in which direction it
# moves a DiD estimate of the effect on the death rate.
#
# (a) Expansion states are richer and have lower death rates in every year.
#
# (b) In 2013, uninsured adults in expansion states put off operations until
# their coverage begins in January, and some die waiting.
#
# (c) From 2014 the opioid epidemic grows faster in the states that did not
# expand.
#
# (d) A national recession raises death rates everywhere by the same amount
# in 2014.

# %% [markdown]
# ### Compute: move the two years
#
# The 2x2 estimate of this chapter compares 2013 with 2014. Using `med` and
# `sp.did_2x2` with population weights and standard errors clustered by state,
# compute the difference in differences for these pairs of years: 2013 and
# 2014, 2012 and 2014, 2013 and 2015, 2013 and 2019. (a) How do the estimates
# relate to the points of [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/23-difference-in-differences.html#fig-did-event)? (b) Why does the standard error grow
# with the gap between the two years? (c) A researcher runs all four and
# reports the one from 2012 to 2014. What is wrong with that?

# %%
def did_pair(first, last):
    d = med[med.year.isin([first, last])].assign(later=lambda x: (x.year == last).astype(int))
    r = sp.did_2x2(d, y="rate", treat="expand", time="later", weights="set_wt", cluster="state")
    return {"estimate": r.estimate, "standard error": r.se, "p-value": r.pvalue}

pd.DataFrame({f"{a} to {b}": did_pair(a, b)
              for a, b in [(2013, 2014), (2012, 2014), (2013, 2015), (2013, 2019)]}).T.round(2)

# %% [markdown]
# ### Compute: a placebo expansion
#
# Pretend the expansion happened in January 2013 instead of 2014. Estimate its
# "effect" with a 2x2 of 2012 against 2013. What should the estimate be if
# parallel trends held before the real expansion? What do you find, and what
# does it tell you about the real estimate of $-2.56$?

# %%
placebo = med[med.year.isin([2012, 2013])].assign(later=lambda x: (x.year == 2013).astype(int))
pl = sp.did_2x2(placebo, y="rate", treat="expand", time="later", weights="set_wt", cluster="state")
print(f"placebo, 2012 to 2013: {pl.estimate:.2f} (standard error {pl.se:.2f}, p = {pl.pvalue:.2f})")
print(f"real,    2013 to 2014: {did.estimate:.2f} (standard error {did.se:.2f}, p = {did.pvalue:.2f})")

# %% [markdown]
# ### Compute: selection on a bad year
#
# Programmes often enrol people because something has just gone wrong for
# them: workers join training after a fall in earnings, and firms get a
# subsidy after a bad quarter. Simulate 4,000 units over six periods with
# $Y_{it} = 300 + a_i + 2t + e_{it}$, where $a_i \sim N(0, 10^2)$ is fixed for
# each unit and $e_{it} \sim N(0, 5^2)$ is drawn afresh each period. Here a high
# outcome is the bad one, as with a death rate. Units
# whose shock in period 5 is above 4 are treated in period 6. The treatment
# does nothing. (a) Compute the gap in means between treated and untreated
# units in each period. (b) Compute the difference in differences for period 6
# using period 5 as the base, and again using period 4. (c) Which assumption
# has failed, and would a test for diverging trends in periods 1 to 4 have
# found it?

# %%
rng_dip = np.random.default_rng(2306)
n_units, n_periods = 4000, 6
a_i = rng_dip.normal(0, 10, n_units)
e_it = rng_dip.normal(0, 5, (n_units, n_periods))
y_dip = 300 + a_i[:, None] + 2 * np.arange(n_periods)[None, :] + e_it
joins = e_it[:, 4] > 4                                   # a bad period 5 leads to treatment in period 6

gap = y_dip[joins].mean(0) - y_dip[~joins].mean(0)
print(f"share treated: {joins.mean():.2f}")
print("gap in means, periods 1 to 6:", gap.round(2))
print(f"DiD with period 5 as the base: {gap[5] - gap[4]:.2f}")
print(f"DiD with period 4 as the base: {gap[5] - gap[3]:.2f}")

# %% [markdown]
# ### Simulation: who answers the survey
#
# A survey draws 4,000 people from each group in each wave. Fans spend 30 and
# others 10, everyone spends 1 more in the second wave, and Napster lowers the
# spending of everybody online by 2. The shares of fans are those of the
# table in the text: 80 and then 40 per cent online, 20 and then 10 per cent
# offline.
#
# \(a\) Use [Equation](https://brycewang-stanford.github.io/statspai-book/chapters/23-difference-in-differences.html#eq-did-composition) to say what the DiD will give. (b) Simulate it. Then
# run the DiD with the share of fans as the outcome. (c) Repair the estimate
# with a regression that lets fans and others have their own levels and their own
# trends. (d) `sp.drdid` has estimators for repeated cross-sections. Try it
# with `covariates=["fan"]` and `est_method` set to `"reg"`, `"ipw"` and `"dr"`. Why do two of
# them fail, although they know who is a fan?

# %%
rng_c = np.random.default_rng(1999)
fans = {("online", 0): 0.8, ("online", 1): 0.4, ("offline", 0): 0.2, ("offline", 1): 0.1}
waves = []
for (group, after), share in fans.items():
    fan, online = (rng_c.random(4000) < share).astype(int), int(group == "online")
    spending = 10 + 20 * fan + after - 2 * online * after + rng_c.normal(0, 8, 4000)
    waves.append(pd.DataFrame({"spending": spending, "fan": fan, "online": online, "after": after}))
waves = pd.concat(waves, ignore_index=True)

results = {}
for name, y in (("spending", "spending"), ("share of fans", "fan")):
    fit = sp.did(waves, y=y, treat="online", time="after")
    results[f"DiD of {name}"] = (fit.estimate, fit.se)
fit = sp.regress("spending ~ online*after + fan*after", waves, robust="hc1")
results["DiD of spending, fans and others apart"] = (fit.params["online:after"], fit.std_errors["online:after"])
for method in ("reg", "ipw", "dr"):
    fit = sp.drdid(waves, y="spending", treat="online", time="after", covariates=["fan"], est_method=method)
    results[f"sp.drdid, {method}"] = (fit.estimate, fit.se)
pd.DataFrame(results, index=["estimate", "standard error"]).T.round(2)

# %% [markdown]
# ### Compute: the average county
#
# Redo the 2013 to 2014 comparison without population weights, clustering by
# state. State the estimand in words. Is the unweighted answer evidence
# against the weighted one?

# %%
unw = sp.did_2x2(two, y="rate", treat="expand", time="post", cluster="state")
print(f"unweighted: {unw.estimate:.2f}, 95% interval {unw.ci[0]:.1f} to {unw.ci[1]:.1f}")
print(f"weighted:   {did.estimate:.2f}, 95% interval {did.ci[0]:.1f} to {did.ci[1]:.1f}")
print(f"median county: {two.set_wt.median():,.0f} adults; the largest tenth hold "
      f"{two[two.year == 2013].nlargest(len(two) // 20, 'set_wt').set_wt.sum() / two[two.year == 2013].set_wt.sum():.0%} of all adults")

# %% [markdown]
# ### By hand: a third difference
#
# A city in one region makes buses free for people over 65. Mean weekly bus
# trips per person, before and after:
#
# | | Over 65, before | Over 65, after | Aged 50 to 64, before | Aged 50 to 64, after |
# |:--|--:|--:|--:|--:|
# | The city | 4.0 | 6.5 | 3.0 | 4.0 |
# | Other cities | 4.2 | 4.6 | 3.1 | 3.4 |
#
# \(a\) Compute the two DiDs and the triple difference. (b) The city also
# opened a new bus line that year. Under what condition does the triple
# difference remove its effect? (c) People over 65 now often travel with a
# younger spouse. Which condition does that break, and in which direction is
# the triple difference wrong?

# %% [markdown]
# ### Compute: the same clinics, a different slope
#
# Take the three groups of clinics of the dose section, with effects of 2 for
# the low dose and 6 for the high dose. (a) Find shares of the three groups for
# which the fixed-effects slope is as large as it can be, and shares for which
# it is close to 2. (b) What does the range say about comparing the "effect per
# session" across two studies?

# %%
slopes = []
for none in np.arange(0.02, 0.97, 0.02):
    for low in np.arange(0.02, 0.985 - none, 0.02):
        p = np.array([none, low, 1 - none - low])
        dbar = p @ doses
        slopes.append((*p.round(2), p @ ((doses - dbar) * effect) / (p @ (doses - dbar) ** 2)))
slopes = pd.DataFrame(slopes, columns=["none", "low", "high", "slope"]).sort_values("slope")
print(slopes.iloc[[0, -1]].round(2).to_string(index=False))

# %% [markdown]
# ### Compute: four hundred and ten restaurants
#
# Card keeps the survey of card1994minimum on his page at Berkeley, as a text
# file with a codebook. The cell loads the columns you need. Full-time
# equivalents count managers and full-time workers as one and part-time
# workers as one half; `nj` is 1 for New Jersey.

# %%
from pathlib import Path
from urllib.request import urlretrieve
from zipfile import ZipFile

STORES = Path("fastfood_1992.dta")
if not STORES.exists():                        # download once, then work offline
    zipped, _ = urlretrieve("https://davidcard.berkeley.edu/data_sets/njmin.zip")
    columns = {3: "nj", 11: "full1", 12: "part1", 13: "mgr1", 31: "full2", 32: "part2", 33: "mgr2"}
    raw = pd.read_csv(ZipFile(zipped).open("public.dat"), sep=r"\s+", header=None, na_values=".")
    raw[list(columns)].rename(columns=columns).to_stata(STORES, write_index=False)
stores = pd.read_stata(STORES)
for wave in (1, 2):
    stores[f"fte{wave}"] = stores[f"full{wave}"] + stores[f"mgr{wave}"] + 0.5 * stores[f"part{wave}"]
stores["change"] = stores.fte2 - stores.fte1
print(f"{len(stores)} restaurants, {stores.change.notna().sum()} with employment in both waves")

# %% [markdown]
# \(a\) Rebuild the first three rows of their Table 3: the four means and the
# difference in differences. (b) Keep the stores with both waves, and estimate
# the effect twice: regress the change on `nj`, and run the usual regression on
# store-waves with `nj`, `post` and their product, with robust standard errors.
# Why do the standard errors differ? (c) Plot or list the changes in
# Pennsylvania. How much of the estimate comes from a few stores? (d) Regress
# the change on `nj` and employment before. The estimate halves. Which of the
# two regressions is right?

# %%
cell_means = stores.groupby("nj")[["fte1", "fte2"]].mean()
print(cell_means.round(2).to_string())
print(f"difference in differences, all available stores: "
      f"{cell_means.diff(axis=1).fte2.diff().iloc[-1]:.2f}\n")

both = stores.dropna(subset=["change"]).reset_index(drop=True)
long_form = pd.concat([both.assign(fte=both.fte1, post=0), both.assign(fte=both.fte2, post=1)])
long_form["nj_post"] = long_form.nj * long_form.post
pa_worst = both[both.nj == 0].nsmallest(3, "change").index
fits_nj = {"change on nj": (sp.regress("change ~ nj", both, robust="hc1"), "nj"),
           "store-waves, robust": (sp.regress("fte ~ nj + post + nj_post", long_form, robust="hc1"), "nj_post"),
           "change on nj, less 3 PA stores": (sp.regress("change ~ nj", both.drop(pa_worst), robust="hc1"), "nj"),
           "change on nj and fte before": (sp.regress("change ~ nj + fte1", both, robust="hc1"), "nj")}
print("largest falls in Pennsylvania:", both.loc[pa_worst, "change"].round(1).tolist())
pd.DataFrame({k: {"estimate": f.params[x], "se": f.std_errors[x]} for k, (f, x) in fits_nj.items()}).T.round(2)

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent for "the effect of Medicaid expansion on mortality,
# using DiD", and it returns this.
#
# > I estimated a two-way fixed effects model on the county panel, 2013 and
# > 2014. The pre-trend test on 2009 to 2013 does not reject (p = 0.68), so the
# > parallel trends assumption is satisfied. Expansion reduced mortality by 2.6
# > deaths per 100,000 (SE 1.5, clustered by county), significant at the 10 per cent
# > level. Adding the yearly poverty and unemployment rates as controls
# > strengthens the result.
#
# Find four problems. Then write the instruction you would have given at the
# start to prevent them.
