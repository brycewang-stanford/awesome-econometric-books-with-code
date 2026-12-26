# %% [markdown]
# # Chapter 20. Instrumental Variables
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Instrumental Variables](https://brycewang-stanford.github.io/statspai-book/chapters/20-instrumental-variables.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/20-instrumental-variables.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# card = sp.datasets.card_1995()
# x = "exper + expersq + black + south + smsa"
# ols = sp.regress(f"lwage ~ educ + {x}", card, robust="hc1")
# iv = sp.ivreg(f"lwage ~ (educ ~ nearc4) + {x}", card, robust="hc1")
# for name, fit in [("OLS", ols), ("IV", iv)]:
#     low, high = fit.conf_int().loc["educ"]
#     print(f"{name:4s}{fit.params['educ']:.3f}  ({low:.3f} to {high:.3f})")
# ```

# %%
import warnings
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
import statspai as sp

warnings.filterwarnings("ignore")
BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## The question: what is the return to schooling?

# %%
card = sp.datasets.card_1995()
controls = ["exper", "expersq", "black", "south", "smsa"]
rhs = " + ".join(controls)
print("simulated:", card.attrs["simulated"], "| source:", card.attrs["data_source"])

ols = sp.regress(f"lwage ~ educ + {rhs}", card, robust="hc1")
print(f"OLS coefficient on schooling: {ols.params['educ']:.4f} (se {ols.std_errors['educ']:.4f})")
print("published:", {k: v for k, v in card.attrs.items() if k.startswith("published")})

# %% [markdown]
# ### A world where the answer is known

# %%
TRUE_RETURN = 0.08

def school_world(rng, n, first_stage=1.0, ability_wage=0.35, direct=0.0, samples=None):
    """Ability raises schooling and wages; living near a college raises schooling."""
    shape = n if samples is None else (samples, n)
    ability = rng.normal(size=shape)
    near = rng.binomial(1, 0.5, shape).astype(float)
    school = 12 + first_stage * near + 2 * ability + rng.normal(size=shape)
    lwage = (5 + TRUE_RETURN * school + ability_wage * ability + direct * near
             + rng.normal(0, 0.2, shape))
    return near, school, lwage, ability

def centre(x):
    return x - x.mean(axis=-1, keepdims=True)

def ols_and_wald(near, school, lwage):
    """Slope of wage on schooling, and the Wald ratio, along the last axis."""
    z, s, y = centre(near), centre(school), centre(lwage)
    return (s * y).sum(-1) / (s * s).sum(-1), (z * y).sum(-1) / (z * s).sum(-1)

near, school, lwage, ability = school_world(np.random.default_rng(2020), 3000)
one = pd.DataFrame({"near": near, "school": school, "lwage": lwage, "ability": ability})
b_ols, b_wald = ols_and_wald(near, school, lwage)
b_long = sp.regress("lwage ~ school + ability", one).params["school"]
gaps = one.groupby("near")[["school", "lwage"]].mean().diff().iloc[1]

print(f"OLS of wage on schooling            : {b_ols:.3f}")
print(f"OLS with ability in the regression  : {b_long:.3f}   (not available in real data)")
print(f"near minus far: schooling {gaps.school:.3f} years, log wage {gaps.lwage:.4f}")
print(f"ratio of the two differences        : {b_wald:.3f}")

# %%
# Figure: Estimates of the return to schooling in 1,000 simulated samples of 3,000 men.
sim_ols, sim_wald = ols_and_wald(*school_world(np.random.default_rng(1), 3000, samples=1000)[:3])
print(f"OLS : mean {sim_ols.mean():.3f}, sd {sim_ols.std():.4f}")
print(f"Wald: mean {sim_wald.mean():.3f}, sd {sim_wald.std():.4f}")

fig, ax = plt.subplots(figsize=(7, 2.9))
bins = np.linspace(0, 0.25, 101)
ax.hist(sim_wald, bins=bins, color=BLUE, alpha=0.8)
ax.hist(sim_ols, bins=bins, color=ORANGE, alpha=0.8)
ax.axvline(TRUE_RETURN, color=INK, lw=1.2)
top = ax.get_ylim()[1]
ax.text(TRUE_RETURN - 0.004, top * 0.93, "truth 0.08", ha="right", fontsize=9, color=INK)
ax.text(0.118, top * 0.35, "instrument:\nwage gap / schooling gap", color=BLUE, fontsize=9)
ax.text(sim_ols.mean() - 0.006, top * 0.75, "regression of\nwage on schooling", color=ORANGE,
        fontsize=9, ha="right")
ax.set_xlabel("estimated return to a year of schooling")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The target trial: an encouragement design that randomizes the instrument, not the treatment

# %%
by_near = card.groupby("nearc4")[["educ", "lwage", "black", "south", "smsa", "exper"]].mean()
by_near.index = ["no college nearby", "college nearby"]
by_near.assign(men=card.groupby("nearc4").size().to_numpy()).round(3)


# %% [markdown]
# ## What replaces randomization: relevance, exclusion and monotonicity

# %%
# Figure: Left: a valid instrument.
def draw_graph(ax, pos, edges, title, bad=(), bend=None):
    for a, b in edges:
        colour, style = (ORANGE, "--") if (a, b) in bad else (MUTED, "-")
        ax.annotate("", xy=pos[b], xytext=pos[a], arrowprops=dict(
            arrowstyle="-|>", color=colour, lw=1.5, ls=style, shrinkA=22, shrinkB=24,
            connectionstyle=f"arc3,rad={(bend or {}).get((a, b), 0)}"))
    for name, (x, y) in pos.items():
        hidden = name.startswith("U")
        ax.text(x, y, name, ha="center", va="center", fontsize=9, color=MUTED if hidden else INK,
                bbox=dict(boxstyle="round,pad=0.4", fc="white", ec="#bbbbbb",
                          ls="--" if hidden else "-"))
    ax.set_title(title, loc="left", fontsize=10, color=INK)
    ax.set_xlim(-0.35, 2.35)
    ax.set_ylim(-0.75, 1.3)
    ax.axis("off")

pos = {"Z\ncollege nearby": (0, 0), "D\nschooling": (1, 0), "Y\nwage": (2, 0),
       "U\nability, family": (1.5, 1)}
Z, D, Y, U = pos
edges = [(Z, D), (D, Y), (U, D), (U, Y)]
fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.7))
draw_graph(axes[0], pos, edges, "A valid instrument")
pos_bad = {**pos, "W\ncity, region": (0.45, 1)}
W = "W\ncity, region"
bad = [(Z, Y), (W, Z), (W, Y)]
draw_graph(axes[1], pos_bad, edges + bad, "Two violations", bad=bad, bend={(Z, Y): 0.42, (W, Y): -0.1})
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Relevance: the first stage

# %%
first = sp.regress(f"educ ~ nearc4 + {rhs}", card, robust="hc1")
reduced = sp.regress(f"lwage ~ nearc4 + {rhs}", card, robust="hc1")
fs, rf = first.params["nearc4"], reduced.params["nearc4"]
f_first = (fs / first.std_errors["nearc4"]) ** 2

print(f"first stage : college nearby adds {fs:.4f} years of schooling "
      f"(se {first.std_errors['nearc4']:.4f}), F = {f_first:.2f}")
print(f"reduced form: college nearby adds {rf:.4f} to the log wage "
      f"(se {reduced.std_errors['nearc4']:.4f})")

# %% [markdown]
# ### Monotonicity: whose return?

# %%
rng = np.random.default_rng(1994)
n = 60_000
kind = rng.choice(["always-taker", "complier", "never-taker"], n, p=[0.3, 0.2, 0.5])
gain = rng.normal(pd.Series(kind).map({"always-taker": 0.25, "complier": 0.50,
                                       "never-taker": 0.20}).to_numpy(), 0.08)
near = rng.binomial(1, 0.5, n)
college = ((kind == "always-taker") | ((kind == "complier") & (near == 1))).astype(int)
wage = 6 + 0.3 * (kind == "always-taker") + rng.normal(0, 0.3, n) + gain * college
late = pd.DataFrame({"kind": kind, "gain": gain, "near": near, "college": college, "wage": wage})

m = late.groupby("near")[["wage", "college"]].mean()
late_wald = (m.wage[1] - m.wage[0]) / (m.college[1] - m.college[0])
print(late.groupby("kind").gain.agg(["size", "mean"]).round(3).to_string())
print(f"\naverage gain, all men (ATE) : {late.gain.mean():.3f}")
print(f"Wald ratio                  : {late_wald:.3f}")
print(f"college minus no college    : "
      f"{late.wage[late.college == 1].mean() - late.wage[late.college == 0].mean():.3f}")

# %%
# Figure: Individual gains from college for 600 simulated men, by type.
show = late.sample(600, random_state=3)
order = ["always-taker", "complier", "never-taker"]
fig, ax = plt.subplots(figsize=(7, 3.1))
jitter = np.random.default_rng(5).uniform(-0.3, 0.3, len(show))
for i, k in enumerate(order):
    pick = (show.kind == k).to_numpy()
    ax.scatter(i + jitter[pick], show.gain[pick], s=9, alpha=0.55,
               color=BLUE if k == "complier" else MUTED, lw=0)
    ax.text(i, 0.78, f"{k}s\n{(late.kind == k).mean():.0%} of men", ha="center", fontsize=9, color=INK)
ax.plot([0.62, 1.38], [late_wald, late_wald], color=BLUE, lw=2.5)
ax.text(1.42, late_wald, f"Wald ratio {late_wald:.2f}", color=BLUE, fontsize=9, va="center")
ax.plot([-0.4, 2.4], [late.gain.mean()] * 2, color=INK, lw=1.3, ls="--")
ax.text(2.42, late.gain.mean(), f"all men {late.gain.mean():.2f}", color=INK, fontsize=9, va="center")
ax.set_xticks([])
ax.set_xlim(-0.5, 3.0)
ax.set_ylim(-0.05, 0.92)
ax.set_ylabel("gain in log wage from college")
ax.spines["bottom"].set_visible(False)
fig.tight_layout()
plt.show()


# %%
def wald_by_type(share, gain):
    """Reduced form, first stage and Wald ratio from each type's share and mean gain."""
    reduced = share["complier"] * gain["complier"] - share["defier"] * gain["defier"]
    first = share["complier"] - share["defier"]
    return reduced, first, reduced / first

type_share = {"always-taker": 0.3, "complier": 0.3, "defier": 0.1, "never-taker": 0.3}
type_gain = {"always-taker": 0.25, "complier": 0.2, "defier": 0.6, "never-taker": 0.2}
rng_def = np.random.default_rng(2041)
n_def = 200_000
kind_def = rng_def.choice(list(type_share), n_def, p=list(type_share.values()))
gain_def = rng_def.normal(pd.Series(kind_def).map(type_gain).to_numpy(), 0.08)
near_def = rng_def.binomial(1, 0.5, n_def)
college_def = ((kind_def == "always-taker") | ((kind_def == "complier") & (near_def == 1))
               | ((kind_def == "defier") & (near_def == 0))).astype(int)   # defiers go only if far
defy = pd.DataFrame({"near": near_def, "college": college_def,
                     "wage": 6 + rng_def.normal(0, 0.3, n_def) + gain_def * college_def})
iv_def = sp.ivreg("wage ~ (college ~ near)", defy)

print("by formula: reduced form {:.3f}, first stage {:.3f}, Wald ratio {:.3f}".format(
    *wald_by_type(type_share, type_gain)))
print(f"simulated : Wald ratio {iv_def.params['college']:.3f} (se {iv_def.std_errors['college']:.3f})")
print(f"average gain over all men: {gain_def.mean():.3f}")

# %%
# Figure: Where a college nearby moves schooling in Card's data.
Wc = np.column_stack([np.ones(len(card)), card[controls]])

def partial_out(v):
    """Residual of v after regression on the controls."""
    return v - Wc @ np.linalg.lstsq(Wc, v, rcond=None)[0]

z_res = partial_out(card.nearc4.to_numpy(float))
years = np.arange(2, 19)
moved = np.array([z_res @ (card.educ.to_numpy() >= j) / (z_res @ z_res) for j in years])
print(f"sum of the bars: {moved.sum():.4f}   first stage: {fs:.4f}")
print(f"share of the first stage from the steps 13 to 16: {moved[(years >= 13) & (years <= 16)].sum() / fs:.2f}")

fig, ax = plt.subplots(figsize=(7, 2.9))
ax.bar(years[6:], moved[6:], color=BLUE, width=0.7)
ax.axhline(0, color=INK, lw=0.8)
ax.set_xticks(years[6:])
ax.set_xlabel("at least this many years of schooling")
ax.set_ylabel("change in share of men\nwith a college nearby")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Exclusion: a small violation, divided by the first stage

# %%
for pi in (1.0, 0.34):
    _, w = ols_and_wald(*school_world(np.random.default_rng(7), 2_000_000, first_stage=pi, direct=0.01)[:3])
    print(f"first stage {pi:.2f}: Wald ratio {w:.4f}   truth {TRUE_RETURN} + 0.01/{pi:.2f} = "
          f"{TRUE_RETURN + 0.01 / pi:.4f}")

# %% [markdown]
# ## Doing it by hand: the Wald ratio and two-stage least squares with NumPy

# %% [markdown]
# ### A two-by-two table

# %%
gap = by_near.loc["college nearby"] - by_near.loc["no college nearby"]
print(f"reduced form {gap.lwage:.4f} / first stage {gap.educ:.4f} years = {gap.lwage / gap.educ:.4f}")
print(f"with controls: reduced form {rf:.4f} / first stage {fs:.4f} years = {rf / fs:.4f}")

# %% [markdown]
# ### Two-stage least squares: two regressions, or one formula

# %%
y = card.lwage.to_numpy()
d = card.educ.to_numpy(float)
n = len(card)
W = np.column_stack([np.ones(n), card[controls]])           # constant and controls
X = np.column_stack([d, W])                                  # regressors of interest
Zm = np.column_stack([card.nearc4.to_numpy(float), W])       # instrument and controls

d_hat = Zm @ np.linalg.lstsq(Zm, d, rcond=None)[0]           # stage one
X_hat = np.column_stack([d_hat, W])
b_two = np.linalg.lstsq(X_hat, y, rcond=None)[0]             # stage two
b_one = np.linalg.solve(X_hat.T @ X, X_hat.T @ y)            # one formula

iv = sp.ivreg(f"lwage ~ (educ ~ nearc4) + {rhs}", card)
print(f"two regressions: {b_two[0]:.6f}")
print(f"one formula    : {b_one[0]:.6f}")
print(f"sp.ivreg       : {iv.params['educ']:.6f}")

# %%
k = X.shape[1]
bread = np.linalg.inv(X_hat.T @ X_hat)
e_wrong = y - X_hat @ b_one          # what a hand-run second stage uses
e_right = y - X @ b_one              # the structural residual
se_wrong = np.sqrt(e_wrong @ e_wrong / (n - k) * bread[0, 0])
se_right = np.sqrt(e_right @ e_right / (n - k) * bread[0, 0])
meat = (X_hat * e_right[:, None] ** 2).T @ X_hat
se_robust = np.sqrt((bread @ meat @ bread)[0, 0] * n / (n - k))

print(f"se from a hand-run second stage : {se_wrong:.5f}")
print(f"se with the structural residual : {se_right:.5f}   sp.ivreg: {iv.std_errors['educ']:.5f}")
print(f"robust (HC1)                    : {se_robust:.5f}   sp.ivreg: "
      f"{sp.ivreg(f'lwage ~ (educ ~ nearc4) + {rhs}', card, robust='hc1').std_errors['educ']:.5f}")
print(f"se(reduced form) / first stage  : {reduced.std_errors['nearc4'] / fs:.5f}")


# %% [markdown]
# ### When the first stage is weak

# %%
def weak_draws(first_stage, ability_wage=0.35, samples=4000, n=1000, seed=20):
    """2SLS, its standard error, first-stage F and the AR t statistic at the truth."""
    near, school, lwage, _ = school_world(np.random.default_rng(seed), n, first_stage,
                                          ability_wage, samples=samples)
    z, s, y = centre(near), centre(school), centre(lwage)
    zz, zs, zy = (z * z).sum(1), (z * s).sum(1), (z * y).sum(1)
    b = zy / zs
    se = np.sqrt(((y - b[:, None] * s) ** 2).sum(1) / (n - 2) * zz) / np.abs(zs)
    f = (zs ** 2 / zz) / (((s - (zs / zz)[:, None] * z) ** 2).sum(1) / (n - 2))
    r = y - TRUE_RETURN * s                    # wage with the true effect of schooling removed
    g = (z * r).sum(1) / zz
    ar_t = g / np.sqrt(((r - g[:, None] * z) ** 2).sum(1) / (n - 2) / zz)
    return pd.DataFrame({"b": b, "se": se, "f": f, "ar_t": ar_t,
                         "ols": (s * y).sum(1) / (s * s).sum(1)})

strengths = [1.5, 0.47, 0.21, 0.0]
draws = {(a, p): weak_draws(p, a) for a in (0.35, 0.1) for p in strengths}
weak_table = pd.DataFrame({
    key: {"median first-stage F": g.f.median(), "mean OLS": g.ols.mean(),
          "median 2SLS": g.b.median(),
          "2.5th percentile": g.b.quantile(0.025), "97.5th percentile": g.b.quantile(0.975),
          "'significant' at 5%": (np.abs(g.b / g.se) > 1.96).mean(),
          "95% interval covers the truth": (np.abs(g.b - TRUE_RETURN) < 1.96 * g.se).mean(),
          "AR interval covers the truth": (np.abs(g.ar_t) < 1.96).mean()}
    for key, g in draws.items()}).T.rename_axis(["ability in wage", "first stage"])
weak_table.iloc[:, :6].round(3)

# %%
# Figure: 2SLS estimates in 4,000 samples of 1,000 men at three strengths of the first stage, with ability strongly in the wage equation.
fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.9), sharex=True)
edges = np.linspace(-0.4, 0.6, 51)
for ax, p in zip(axes, strengths[:3]):
    g = draws[(0.35, p)]
    ax.hist(np.clip(g.b, -0.399, 0.599), bins=edges, color=BLUE)
    ax.axvline(TRUE_RETURN, color=INK, lw=1.2)
    ax.axvline(g.ols.mean(), color=ORANGE, lw=1.2, ls="--")
    ax.set_title(f"first stage {p}, F about {g.f.median():.0f}", loc="left", fontsize=9.5, color=INK)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
axes[1].set_xlabel("2SLS estimate in one sample")
top = axes[0].get_ylim()[1]
axes[0].text(0.06, top * 0.9, "truth", color=INK, fontsize=8.5, ha="right")
axes[0].text(0.24, top * 0.9, "OLS", color=ORANGE, fontsize=8.5)
fig.tight_layout()
plt.show()

# %%
weak_table.iloc[:, [0, 6, 7]].round(3)

# %% [markdown]
# ### An interval that does not divide: Anderson and Rubin

# %%
y_res, d_res = partial_out(card.lwage.to_numpy()), partial_out(card.educ.to_numpy(float))
crit = stats.f.ppf(0.95, 1, n - 7)

def ar_curve(instrument, grid):
    """Robust F statistic of the instrument in the regression of y - b0*d, for each b0."""
    z = partial_out(card[instrument].to_numpy(float))
    r = y_res[None, :] - grid[:, None] * d_res[None, :]
    g = r @ z / (z @ z)
    e = r - g[:, None] * z[None, :]
    return g ** 2 / ((e ** 2) @ (z ** 2) / (z @ z) ** 2 * n / (n - 7))

def ar_edges(instrument, grid=np.linspace(-3, 3, 60001)):
    inside = ar_curve(instrument, grid) < crit
    return grid[1:][inside[1:] != inside[:-1]], bool(inside[0]), bool(inside[-1])

for name in ("nearc4", "nearc2"):
    cuts, left, right = ar_edges(name)
    print(f"{name}: the test changes verdict at {np.round(cuts, 4)}; "
          f"far left accepted: {left}; far right accepted: {right}")

ar4 = sp.anderson_rubin_test(card, y="lwage", endog="educ", instruments=["nearc4"],
                             exog=controls, ar_vcov="HC1")
ar2 = sp.anderson_rubin_test(card, y="lwage", endog="educ", instruments=["nearc2"],
                             exog=controls, ar_vcov="HC1")
print(f"sp.anderson_rubin_test, nearc4: {np.round(ar4['ar_ci'], 4)}")
print(f"sp.anderson_rubin_test, nearc2: {ar2['ar_ci']}, disjoint: {ar2['ar_ci_disjoint']}, "
      f"first-stage F {ar2['effective_F']:.2f}")

# %%
# Figure: The Anderson-Rubin statistic for each candidate return, with Card's two instruments.
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3), sharey=True)
grid = np.linspace(-2, 2, 2001)
iv_hc1 = sp.ivreg(f"lwage ~ (educ ~ nearc4) + {rhs}", card, robust="hc1")
for ax, name, title in zip(axes, ("nearc4", "nearc2"),
                           ("four-year college nearby, F = 17.5", "two-year college nearby, F = 2.8")):
    curve = ar_curve(name, grid)
    ax.plot(grid, curve, color=MUTED, lw=1.2)
    ax.plot(grid, np.where(curve < crit, curve, np.nan), color=BLUE, lw=3)
    ax.axhline(crit, color=INK, lw=0.9, ls="--")
    ax.set_title(title, loc="left", fontsize=9.5, color=INK)
    ax.set_xlabel("candidate return $\\beta_0$")
    ax.set_ylim(0, 12)
lo, hi = iv_hc1.conf_int().loc["educ"]
axes[0].plot([lo, hi], [0.5, 0.5], color=ORANGE, lw=4, solid_capstyle="butt")
axes[0].text(hi + 0.08, 0.5, "usual 95% interval", color=ORANGE, fontsize=8.5, va="center")
axes[0].text(-1.9, crit + 0.3, "5% critical value", fontsize=8.5, color=INK)
axes[0].text(0.4, 2.4, "not\nrejected", color=BLUE, fontsize=8.5)
axes[1].text(0.7, 2.2, "not rejected", color=BLUE, fontsize=8.5)
axes[1].text(-1.95, 2.2, "not\nrejected", color=BLUE, fontsize=8.5)
axes[0].set_ylabel("Anderson-Rubin F statistic")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Many weak instruments: the quarter of birth

# %%
QOB = Path("qob20.dta")
if not QOB.exists():                           # download once, then work offline
    zipped, _ = urlretrieve("https://economics.mit.edu/sites/default/files/publications/asciiqob.zip")
    pd.read_csv(zipped, sep=r"\s+", header=None, compression="zip",
                names=["lwage", "educ", "yob", "qob", "pob"]).to_stata(QOB, write_index=False)
ak = pd.read_stata(QOB)
print(f"{len(ak):,} men")
ak.groupby("qob")[["educ", "lwage"]].mean().round(4).T

# %%
# Figure: Mean years of schooling and mean log weekly wage by quarter of birth, men born 1930 to 1939.
cell = ak.groupby(["yob", "qob"])[["educ", "lwage"]].mean().reset_index()
cell["when"] = 1900 + cell.yob + (cell.qob - 1) / 4
fig, axes = plt.subplots(2, 1, figsize=(7, 4), sharex=True)
for ax, col, name in zip(axes, ("educ", "lwage"), ("years of schooling", "log weekly wage")):
    ax.plot(cell.when, cell[col], color=BLUE, lw=1.3, marker="o", ms=3.5)
    q1 = cell[cell.qob == 1]
    ax.plot(q1.when, q1[col], ls="", marker="s", ms=6, color=ORANGE)
    ax.set_ylabel(name)
axes[0].text(1930.3, 13.0, "orange: born January to March", color=ORANGE, fontsize=8.5)
axes[1].set_xlabel("date of birth")
fig.tight_layout()
plt.show()

# %%
ak["q1"] = (ak.qob == 1).astype(int)
m = ak.groupby("q1")[["lwage", "educ"]].mean()
print(f"first quarter minus the rest: schooling {m.educ[1] - m.educ[0]:.4f}, "
      f"log wage {m.lwage[1] - m.lwage[0]:.4f}, Wald {(m.lwage[1] - m.lwage[0]) / (m.educ[1] - m.educ[0]):.4f}")

ols_ak = sp.regress("lwage ~ educ + C(yob)", ak, robust="hc1")
iv3 = sp.ivreg("lwage ~ (educ ~ C(qob)) + C(yob)", ak, robust="hc1")
iv30 = sp.ivreg("lwage ~ (educ ~ C(qob):C(yob)) + C(yob)", ak)
liml30 = sp.iv("lwage ~ (educ ~ C(qob):C(yob)) + C(yob)", data=ak, method="liml")
print(f"OLS                 : {ols_ak.params['educ']:.4f} (se {ols_ak.std_errors['educ']:.4f})")
for name, r in [("2SLS, 3 instruments ", iv3), ("2SLS, 30 instruments", iv30), ("LIML, 30 instruments", liml30)]:
    f_stat = r.diagnostics.get("First-stage F (educ)", np.nan)
    print(f"{name}: {r.params['educ']:.4f} (se {r.std_errors['educ']:.4f})   first-stage F {f_stat:.2f}")


# %%
def cells(*columns):
    return pd.MultiIndex.from_arrays(columns).factorize()[0]

def tsls_cells(y, d, instrument_cell, control_cell):
    """2SLS and OLS when instruments are dummies for cells nested in the control cells."""
    y, d = pd.Series(y), pd.Series(d)
    within = lambda v: (v - v.groupby(control_cell).transform("mean")).to_numpy()
    yw, dw, fw = within(y), within(d), within(d.groupby(instrument_cell).transform("mean"))
    n_c, n_z = len(np.unique(control_cell)), len(np.unique(instrument_cell))
    b = fw @ yw / (fw @ dw)
    e = yw - b * dw
    return {"instruments": n_z - n_c, "2SLS": b, "se": np.sqrt(e @ e / (len(y) - n_c - 1) / (fw @ fw)),
            "first-stage F": (fw @ fw / (n_z - n_c)) / (((dw - fw) ** 2).sum() / (len(y) - n_z)),
            "OLS": dw @ yw / (dw @ dw)}

nobody = np.zeros(len(ak), int)
designs = {
    "quarter": lambda q: (cells(q), nobody),
    "quarter x year": lambda q: (cells(q, ak.yob), cells(ak.yob)),
    "quarter x year x state": lambda q: (cells(q, ak.yob, ak.pob), cells(ak.yob, ak.pob)),
}
real = pd.DataFrame({k: tsls_cells(ak.lwage, ak.educ, *make(ak.qob)) for k, make in designs.items()}).T

rng_q = np.random.default_rng(1991)
fake = {k: pd.DataFrame([tsls_cells(ak.lwage, ak.educ, *make(rng_q.integers(1, 5, len(ak))))
                         for _ in range(20)]) for k, make in designs.items()}
random_q = pd.DataFrame({k: {"2SLS, mean of 20": f["2SLS"].mean(), "sd of the 20": f["2SLS"].std(),
                             "min": f["2SLS"].min(), "max": f["2SLS"].max(),
                             "mean reported se": f.se.mean(), "first-stage F": f["first-stage F"].mean(),
                             "share 'significant'": (np.abs(f["2SLS"] / f.se) > 1.96).mean()}
                         for k, f in fake.items()}).T
print(real.round(4).to_string(), "\n")
print(random_q.round(4).to_string())

# %%
# Figure: Returns to schooling from 2SLS with 3, 30 and 1,523 quarter-of-birth instruments.
fig, ax = plt.subplots(figsize=(7, 2.9))
for row, k in enumerate(designs):
    yy = 2 - row
    ax.plot([real.OLS[k]] * 2, [yy - 0.3, yy + 0.3], color=INK, lw=1.6)
    ax.scatter(fake[k]["2SLS"], np.full(20, yy - 0.14), s=14, color=ORANGE, alpha=0.75, lw=0)
    ax.plot([real["2SLS"][k] - 1.96 * real.se[k], real["2SLS"][k] + 1.96 * real.se[k]],
            [yy + 0.14] * 2, color=BLUE, lw=2)
    ax.scatter(real["2SLS"][k], yy + 0.14, s=34, color=BLUE, zorder=3)
ax.set_yticks([2, 1, 0])
ax.set_yticklabels([f"{k}\n{int(real.instruments[k]):,} instruments" for k in designs], fontsize=8.5)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.32, 0.5)
ax.set_ylim(-0.5, 2.6)
ax.text(0.16, 2.14, "real quarter of birth, 95% interval", color=BLUE, fontsize=8.5, va="center")
ax.text(0.16, -0.14, "random quarter, 20 runs", color=ORANGE, fontsize=8.5, va="center")
ax.text(real.OLS.iloc[0] - 0.004, 2.42, "OLS", color=INK, fontsize=8.5, ha="right")
ax.set_xlabel("estimated return to a year of schooling")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.ivreg; ivregress 2sls and ivreg2; feols

# %%
iv = sp.ivreg(f"lwage ~ (educ ~ nearc4) + {rhs}", card, robust="hc1")
ci = iv.conf_int().loc["educ"]
print(f"return to schooling : {iv.params['educ']:.7f}   se {iv.std_errors['educ']:.7f}")
print(f"usual 95% interval  : {ci.iloc[0]:.7f} to {ci.iloc[1]:.7f}")
for key in ("First-stage F (educ)", "Partial R² (educ)", "Olea-Pflueger effective F"):
    print(f"{key:<26}: {iv.diagnostics[key]:.4f}")

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# card.to_stata("card20.dta", write_index=False)
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# use card20, clear
# ivregress 2sls lwage (educ = nearc4) exper expersq black south smsa, vce(robust) small
# estat firststage
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
#
# card <- as.data.frame(read_dta("card20.dta"))
# iv <- feols(lwage ~ exper + expersq + black + south + smsa | educ ~ nearc4,
#             data = card, vcov = "HC1")
# coeftable(iv)["fit_educ", ]
# confint(iv)["fit_educ", ]
# fitstat(iv, ~ ivwald1)
# ```

# %%
verdict = iv.report()
print("status   :", verdict["status"], "| interval used:", verdict["ci_method"],
      np.round(verdict["ci"], 4))
print("basis    :", verdict["basis"][0])
print("usual    :", np.round(verdict["conventional"]["ci"], 4))
print("tF       :", np.round(verdict["alternatives"]["tF"]["ci"], 4),
      "with critical value", round(verdict["alternatives"]["tF"]["critical_value"], 3))

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# verdict = iv.report()
# print(f"first-stage F {iv.diagnostics['First-stage F (educ)']:.3f}")
# print(verdict["ci_method"], [round(end, 4) for end in verdict["ci"]])
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# ivreg2 lwage (educ = nearc4) exper expersq black south smsa, robust small
# weakiv
# ```

# %% [markdown]
# *R:*
#
# ```r
# # Anderson-Rubin with robust errors: regress y - b * educ on the instrument and
# # the controls, and keep every b at which the instrument's t test does not reject
# ar_p <- function(b) {
#   card$left <- card$lwage - b * card$educ
#   m <- feols(left ~ nearc4 + exper + expersq + black + south + smsa, data = card, vcov = "HC1")
#   pvalue(m)[["nearc4"]]
# }
# ar_p(0)  # H0: no return to schooling
# edge <- function(lo, hi) uniroot(function(b) ar_p(b) - 0.05, c(lo, hi), tol = 1e-9)$root
# c(edge(-0.1, coef(iv)["fit_educ"]), edge(coef(iv)["fit_educ"], 0.5))
# ```

# %% [markdown]
# ### When exclusion is doubted: sp.iv_bounds

# %%
for sign in ("positive", "negative"):
    nr = sp.iv_bounds(card, y="lwage", treatment="educ", instrument="nearc4",
                      controls=controls, xu_sign=sign, n_boot=200, random_state=20)
    print(f"schooling's correlation with the error {sign}: return in [{nr.lower:.4f}, {nr.upper:.4f}]")

v1 = card.nearc4.std() * card.educ - card.educ.std() * card.nearc4      # the second instrument
print(f"by hand, 2SLS with the second instrument: "
      f"{partial_out(v1.to_numpy()) @ y_res / (partial_out(v1.to_numpy()) @ d_res):.4f}")

r = np.random.default_rng(12)                  # a world where proximity is related to ability
a = r.normal(size=20_000)
zbad = (r.normal(size=a.size) + 0.3 * a > 0).astype(float)
sbad = 12 + 0.5 * zbad + 2 * a + r.normal(size=a.size)
world_bad = pd.DataFrame({"z": zbad, "s": sbad,
                          "w": 5 + TRUE_RETURN * sbad + 0.35 * a + r.normal(0, 0.2, a.size)})
nr_sim = sp.iv_bounds(world_bad, y="w", treatment="s", instrument="z", n_boot=50)
print(f"simulated world, truth {TRUE_RETURN}: 2SLS {nr_sim.model_info['beta_iv_z']:.3f}, "
      f"bound [{nr_sim.lower:.3f}, {nr_sim.upper:.3f}]")


# %% [markdown]
# ### Genes as instruments: sp.mendelian_randomization

# %%
def gene_summaries(seed, direct_mean=0.0, direct_sd=0.0, n=20_000, variants=30, effect=0.3):
    r = np.random.default_rng(seed)
    freq, gamma = r.uniform(0.1, 0.5, variants), r.uniform(0.05, 0.15, variants)
    direct = r.normal(direct_mean, direct_sd, variants) if direct_sd else np.zeros(variants)

    def sample():
        g, u = r.binomial(2, freq, (n, variants)).astype(float), r.normal(size=n)
        x = g @ gamma + u + r.normal(size=n)
        return g, x, effect * x + g @ direct + u + r.normal(size=n)

    def slopes(g, v):
        gc, vc = g - g.mean(0), v - v.mean()
        b = (gc * vc[:, None]).sum(0) / (gc ** 2).sum(0)
        return b, np.sqrt(((vc[:, None] - gc * b) ** 2).sum(0) / (n - 2) / (gc ** 2).sum(0))

    (g1, x1, _), (g2, _, y2) = sample(), sample()
    return pd.DataFrame(dict(zip(["bx", "sx", "by", "sy"], [*slopes(g1, x1), *slopes(g2, y2)])))

for label, kw in [("valid variants", {}), ("directional pleiotropy", dict(direct_mean=0.03, direct_sd=0.02))]:
    snp = gene_summaries(7, **kw)
    mr = sp.mendelian_randomization(snp, beta_exposure="bx", beta_outcome="by",
                                    se_exposure="sx", se_outcome="sy", seed=1)
    w = 1 / snp.sy ** 2
    est = mr.estimates.set_index(mr.estimates.columns[0]).iloc[:, :2].round(3)
    print(f"{label}: IVW by hand {(w * snp.bx * snp.by).sum() / (w * snp.bx ** 2).sum():.4f}")
    print(est.to_string(), "\n")

# %%
# Figure: Summary data for 30 simulated genetic variants, with 95 per cent intervals.
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3), sharey=True)
x_line = np.array([0, 0.21])
for ax, (label, kw) in zip(axes, [("valid variants", {}),
                                  ("directional pleiotropy", dict(direct_mean=0.03, direct_sd=0.02))]):
    variants = gene_summaries(7, **kw)
    weight = 1 / variants.sy ** 2
    ivw = (weight * variants.bx * variants.by).sum() / (weight * variants.bx ** 2).sum()
    egger_slope, egger_intercept = np.polyfit(variants.bx, variants.by, 1, w=np.sqrt(weight))
    print(f"{label}: IVW {ivw:.3f}; MR-Egger slope {egger_slope:.3f}, intercept {egger_intercept:.4f}")
    ax.errorbar(variants.bx, variants.by, xerr=1.96 * variants.sx, yerr=1.96 * variants.sy,
                fmt="o", ms=3.5, color=MUTED, ecolor="#cccccc", elinewidth=0.8, zorder=2)
    ax.plot(x_line, 0.3 * x_line, color=INK, lw=1.2, ls="--")
    ax.plot(x_line, ivw * x_line, color=ORANGE, lw=2)
    ax.plot(x_line, egger_intercept + egger_slope * x_line, color=BLUE, lw=2)
    ax.axhline(0, color="#bbbbbb", lw=0.8)
    ax.set_xlim(0, 0.21)
    ax.set_title(label, loc="left", fontsize=9.5, color=INK)
    ax.set_xlabel("association with the exposure")
axes[0].set_ylabel("association with the outcome")
for yy, text, colour in [(0.14, "IVW: a line through the origin", ORANGE),
                         (0.125, "MR-Egger: a line with an intercept", BLUE),
                         (0.11, "dashed: the true effect, 0.3", INK)]:
    axes[0].text(0.006, yy, text, color=colour, fontsize=8.5, va="center")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Asking the agent, and where agents go wrong: weak instruments and an exclusion story nobody checked

# %%
specs = {
    "nearc4 and nearc2, controls": (["nearc4", "nearc2"], controls),
    "nearc4, no controls": (["nearc4"], []),
    "nearc2, controls": (["nearc2"], controls),
    "nearc4, controls": (["nearc4"], controls),
}
rows = {}
for name, (zs, ws) in specs.items():
    formula = f"lwage ~ (educ ~ {' + '.join(zs)})" + "".join(f" + {w}" for w in ws)
    fit = sp.ivreg(formula, card, robust="hc1")
    ar = sp.anderson_rubin_test(card, y="lwage", endog="educ", instruments=zs,
                                exog=ws or None, ar_vcov="HC1")
    lo, hi = fit.conf_int().loc["educ"]
    rows[name] = {"2SLS": fit.params["educ"], "se": fit.std_errors["educ"], "p": fit.pvalues["educ"],
                  "usual low": lo, "usual high": hi, "first-stage F": ar["effective_F"],
                  "AR low": ar["ar_ci"][0], "AR high": ar["ar_ci"][1], "AR in pieces": ar["ar_ci_disjoint"]}
reports = pd.DataFrame(rows).T
both = sp.ivreg(f"lwage ~ (educ ~ nearc4 + nearc2) + {rhs}", card, robust="hc1")
print(f"first row: Hansen J p-value {both.diagnostics['Hansen J p-value']:.3f}")
print("first row, last lines of summary():", both.summary().split("Report:")[1].split("(result")[0].rstrip())
reports.astype({c: float for c in reports.columns[:-1]}).round(3)

# %%
# Figure: Four instrumental-variable analyses of Card's data that an agent could run.
fig, ax = plt.subplots(figsize=(7, 2.9))
left_edge, right_edge = -0.6, 1.0
for row, (name, r) in enumerate(reports.iterrows()):
    yy = len(reports) - 1 - row
    ax.plot([r["usual low"], r["usual high"]], [yy + 0.13] * 2, color=ORANGE, lw=3, solid_capstyle="butt")
    ax.scatter(r["2SLS"], yy + 0.13, color=ORANGE, s=22, zorder=3)
    if r["AR in pieces"]:
        cuts, _, _ = ar_edges("nearc2")
        ax.annotate("", xy=(right_edge - 0.02, yy - 0.13), xytext=(cuts[1], yy - 0.13),
                    arrowprops=dict(arrowstyle="->", color=BLUE, lw=3))
        ax.text(left_edge + 0.02, yy - 0.13, f"← and below {cuts[0]:.2f}".replace("-", "−"),
                color=BLUE, fontsize=8.5, va="center")
    else:
        ax.plot([r["AR low"], r["AR high"]], [yy - 0.13] * 2, color=BLUE, lw=3, solid_capstyle="butt")
ax.axvline(ols.params["educ"], color=INK, lw=1, ls=":")
ax.text(ols.params["educ"] - 0.015, 3.45, "OLS", fontsize=8.5, color=INK, ha="right")
ax.text(0.3, 3.13, "usual interval", color=ORANGE, fontsize=8.5, va="center")
ax.text(0.36, 2.87, "Anderson-Rubin", color=BLUE, fontsize=8.5, va="center")
ax.set_yticks(range(len(reports)))
ax.set_yticklabels(reports.index[::-1], fontsize=8.5)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlim(left_edge, right_edge)
ax.set_ylim(-0.5, 3.65)
ax.set_xlabel("return to a year of schooling")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### An agent that proposes the instrument

# %% [markdown]
# ### Asking for the pieces in order

# %% [markdown]
# ## Against the experimental benchmark: the noncompliance experiment of Chapter 8, where the instrument was randomized

# %%
TH = Path("thornton_hiv.dta")
if not TH.exists():                            # the file Chapter 8 downloads
    urlretrieve("https://github.com/scunning1975/mixtape/raw/master/thornton_hiv.dta", TH)
th = pd.read_stata(TH)
th = th[th.site == 3].dropna(subset=["got", "any", "numcond"]).copy()
th_covs = ["age", "male", "mar", "educ2004", "distvct"]
th_c = th.dropna(subset=th_covs)

def std_diff(data, column, by):
    a, b = data.loc[data[by] == 1, column], data.loc[data[by] == 0, column]
    return (a.mean() - b.mean()) / np.sqrt((a.var() + b.var()) / 2)

balance = {"Thornton: cash offer (randomized)": pd.Series({c: std_diff(th_c, c, "any") for c in th_covs}),
           "Card: college nearby (not randomized)": pd.Series(
               {c: std_diff(card, c, "nearc4") for c in ["exper", "black", "south", "smsa"]})}

moves = pd.DataFrame({
    "instrument alone": [sp.ivreg("numcond ~ (got ~ any)", th_c, robust="hc1").params["got"],
                         sp.ivreg("lwage ~ (educ ~ nearc4)", card, robust="hc1").params["educ"]],
    "with covariates": [sp.ivreg("numcond ~ (got ~ any) + " + " + ".join(th_covs), th_c,
                                 robust="hc1").params["got"], iv.params["educ"]],
    "standard error": [sp.ivreg("numcond ~ (got ~ any)", th_c, robust="hc1").std_errors["got"],
                       iv.std_errors["educ"]],
}, index=[f"Thornton, {len(th_c)} people with covariates", "Card, 3,010 men"])
moves.round(3)

# %%
# Figure: Standardized differences in baseline covariates between the two values of the instrument.
fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.6), sharex=True)
labels = {"age": "age", "male": "male", "mar": "married", "educ2004": "years of schooling",
          "distvct": "distance to centre", "exper": "experience (age − schooling − 6)", "black": "Black",
          "south": "South", "smsa": "metropolitan area"}
for ax, (title, sdiff), colour in zip(axes, balance.items(), (BLUE, ORANGE)):
    ax.scatter(sdiff, range(len(sdiff)), color=colour, s=45, zorder=3)
    ax.hlines(range(len(sdiff)), 0, sdiff, color=colour, lw=1.5)
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_yticks(range(len(sdiff)))
    ax.set_yticklabels([labels[c] for c in sdiff.index], fontsize=8.5)
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-0.6, len(sdiff) - 0.4)
    ax.set_title(title, loc="left", fontsize=9.5, color=INK)
    ax.set_xlim(-0.85, 0.85)
fig.supxlabel("standardized difference, instrument on minus instrument off", fontsize=9, color=INK)
fig.tight_layout()
plt.show()
print(pd.concat(balance).round(3).to_string())

# %%
th["bought_any"] = (th.numcond > 0).astype(int)
bp = sp.balke_pearl(th, y="bought_any", treat="got", instrument="any")
late_any = sp.ivreg("bought_any ~ (got ~ any)", th, robust="hc1")
print(f"compliers ({bp.detail['first_stage']:.3f} of people): {late_any.params['got']:.3f} "
      f"(se {late_any.std_errors['got']:.3f})")
print(f"everyone: between {bp.lower:.3f} and {bp.upper:.3f}, width {bp.width:.3f}; "
      f"with monotonicity {bp.lower_monotone:.3f} to {bp.upper_monotone:.3f}")

# %% [markdown]
# ### Lotteries as instruments: Oregon and Moving to Opportunity

# %% [markdown]
# ### Two instruments graded by a lottery

# %% [markdown]
# ## An instrument made of many shocks: shift-share designs with sp.bartik

# %% [markdown]
# ### Three regions by hand

# %% [markdown]
# ### The estimate, in StatsPAI, Stata and R

# %%
adh = sp.load_dataset("china_shock")
print("simulated:", adh.attrs["simulated"], "|", adh.attrs["paper"][:30])
regions = " + ".join(c for c in adh if c.startswith("reg_"))
specs = {
    "period only": "t2",
    "+ manufacturing share": "t2 + l_shind_manuf_cbp",
    "+ region and workforce": f"t2 + l_shind_manuf_cbp + {regions} + l_sh_popedu_c + l_sh_popfborn"
                              " + l_sh_empl_f + l_sh_routine33 + l_task_outsource",
}
china = {}
for name, spec in specs.items():
    fit_ols = sp.regress(f"d_sh_empl_mfg ~ {spec} + d_tradeusch_pw", data=adh, weights="timepwt48", cluster="statefip")
    fit_iv = sp.ivreg(f"d_sh_empl_mfg ~ {spec} + (d_tradeusch_pw ~ d_tradeotch_pw_lag)", data=adh,
                  weights="timepwt48", cluster="statefip")
    china[name] = {"OLS": fit_ols.params["d_tradeusch_pw"], "2SLS": fit_iv.params["d_tradeusch_pw"],
                  "standard error": fit_iv.std_errors["d_tradeusch_pw"],
                  "first-stage F": fit_iv.diagnostics["First-stage F (d_tradeusch_pw)"]}
pd.DataFrame(china).T.round(3)

# %% [markdown]
# *Stata:*
#
# ```stata
# use adh20, clear
# ivregress 2sls d_sh_empl_mfg t2 l_shind_manuf_cbp reg_* l_sh_popedu_c ///
#     l_sh_popfborn l_sh_empl_f l_sh_routine33 l_task_outsource ///
#     (d_tradeusch_pw = d_tradeotch_pw_lag) [aweight=timepwt48], vce(cluster statefip)
# estat firststage
# ```

# %% [markdown]
# *R:*
#
# ```r
# adh <- as.data.frame(read_dta("adh20.dta"))
# china <- feols(d_sh_empl_mfg ~ t2 + l_shind_manuf_cbp + .[grep("^reg_", names(adh), value = TRUE)] +
#                  l_sh_popedu_c + l_sh_popfborn + l_sh_empl_f + l_sh_routine33 + l_task_outsource |
#                  d_tradeusch_pw ~ d_tradeotch_pw_lag,
#                data = adh, weights = ~timepwt48, cluster = ~statefip)
# coeftable(china)["fit_d_tradeusch_pw", ]
# fitstat(china, ~ ivwald1)
# ```

# %% [markdown]
# ### Who was randomized?

# %%
adh["manufacturing_in_t2"] = adh.t2 * adh.l_shind_manuf_cbp
iv_total = sp.ivreg(f"d_sh_empl_mfg ~ {specs['+ region and workforce']} + manufacturing_in_t2"
                    " + (d_tradeusch_pw ~ d_tradeotch_pw_lag)", data=adh, weights="timepwt48", cluster="statefip")
print(f"one effect of the manufacturing share:       {china['+ region and workforce']['2SLS']:.3f}")
print(f"one in each period: {iv_total.params['d_tradeusch_pw']:.3f} "
      f"(standard error {iv_total.std_errors['d_tradeusch_pw']:.3f})")


# %% [markdown]
# ### Regions that share a shock share an error

# %%
def exposure(seed, n=400, industries=40):
    """Employment shares of n regions: a few industries each, 20 to 60 per cent of jobs in total."""
    r = np.random.default_rng(seed)
    return r.dirichlet(np.full(industries, 0.15), size=n) * r.uniform(0.2, 0.6, (n, 1))

def placebo(shares, common, draws=400, seed=2022):
    """t statistics for a shift-share variable with no effect. `common`: size of other industry-wide shocks."""
    r = np.random.default_rng(seed)
    n, k = shares.shape
    out = []
    for _ in range(draws):
        frame = pd.DataFrame({"y": common * shares @ r.normal(size=k) + r.normal(0, 0.3, n),
                              "z": shares @ r.normal(size=k), "total": shares.sum(1),
                              "state": np.repeat(np.arange(n // 10), 10)})
        fit = sp.ssaggregate(frame, y="y", x="z", shares=shares, controls=["total"], cluster="state")
        out.append([fit.params["z"] / fit.diagnostics[f"SE ({kind})"] for kind in ("EHW", "Reg. cluster", "AKM")])
    return pd.DataFrame(out, columns=["robust", "clustered by state", "by shock (AKM)"])

shares = exposure(2021)
t_stats = {common: placebo(shares, common) for common in (0, 1, 2)}
pd.DataFrame({f"other shocks: {c}": (t.abs() > 1.96).mean() for c, t in t_stats.items()}).T.round(3)

# %%
# Figure: Four hundred placebo regressions with industry shocks drawn at random and no effect, when the same industries also carry other shocks of size 1.
fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.9), sharex=True, sharey=True)
bins, line = np.linspace(-7, 7, 43), np.linspace(-7, 7, 200)
for ax, kind in zip(axes, ["clustered by state", "by shock (AKM)"]):
    t = t_stats[1][kind]
    ax.hist(t[t.abs() <= 1.96], bins=bins, color=BLUE, alpha=0.8)
    ax.hist(t[t.abs() > 1.96], bins=bins, color=ORANGE, alpha=0.9)
    ax.plot(line, len(t) * (bins[1] - bins[0]) * np.exp(-line ** 2 / 2) / np.sqrt(2 * np.pi), color=INK, lw=1.2)
    ax.set_title(f"{kind}: {(t.abs() > 1.96).mean():.0%} rejected", loc="left", fontsize=9.5, color=INK)
    ax.set_xlabel("t statistic")
    ax.set_xticks([-6, -3, 0, 3, 6])
axes[0].set_ylabel("placebo regressions")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Which industries carry the estimate

# %%
draw = np.random.default_rng(2024)
industry_names = [f"industry {k + 1}" for k in range(shares.shape[1])]
shock = pd.Series(np.abs(draw.normal(0, 2, len(industry_names))), index=industry_names)
shock["industry 7"] = 10.0                                            # one large shock
S = pd.DataFrame(shares, columns=industry_names)
demand = draw.normal(size=len(S))
towns = pd.DataFrame({"total": shares.sum(1)})
towns["imports"] = S @ shock + 0.3 * demand + draw.normal(0, 0.2, len(S))
towns["jobs"] = -0.6 * towns.imports + 0.3 * demand - 4 * S["industry 7"] + draw.normal(0, 0.1, len(S))

ss = sp.bartik(towns, y="jobs", endog="imports", shares=S, shocks=shock, covariates=["total"])
rotemberg = ss.model_info["rotemberg_weights"].sort_values("weight", ascending=False)
print(f"shift-share estimate {ss.params['imports']:.3f}; truth -0.6")
print(rotemberg.head(4).round(3).to_string(index=False))

rest = S.drop(columns="industry 7")
without = sp.bartik(towns.assign(seven=S["industry 7"]), y="jobs", endog="imports", shares=rest,
                    shocks=shock.drop("industry 7"), covariates=["total", "seven"])
print(f"without industry 7, holding its share fixed: {without.params['imports']:.3f} "
      f"(standard error {without.std_errors['imports']:.3f})")

# %% [markdown]
# ### What agents do with it

# %% [markdown]
# ## An instrument made of people: the magistrate on duty

# %% [markdown]
# ### Two magistrates by hand

# %% [markdown]
# ### What the rota randomized

# %%
BAIL = Path("judge_fe.dta")
if not BAIL.exists():                          # 58 MB, downloaded once
    urlretrieve("https://github.com/scunning1975/mixtape/raw/master/judge_fe.dta", BAIL)
traits = ["black", "male", "age", "fel", "priorCases", "prior_guilt"]
dummies = [f"judge_pre_{k}" for k in range(1, 9)]
bail = pd.read_stata(BAIL, columns=["guilt", "jail3", "bailDate", "morning", "evening"] + traits + dummies)
bail["magistrate"] = bail[dummies].to_numpy().argmax(1) + 1
bail["turn"] = np.select([bail.morning == 1, bail.evening == 1], ["morning", "evening"], "night")
bail["month"] = bail.bailDate.dt.strftime("%Y-%m")
bail["cell"] = bail.month + " " + bail.turn
bail = bail.astype({c: float for c in ["jail3", "guilt"] + traits})

# a tour of duty: the same magistrate, the same time of day, day after day
day = (bail.groupby(["turn", "bailDate"]).magistrate.agg(lambda v: v.mode()[0]).reset_index())
last = day.groupby("turn")[["bailDate", "magistrate"]].shift()
day["tour"] = ((day.bailDate - last.bailDate).dt.days.ne(1) | day.magistrate.ne(last.magistrate)).cumsum()
length = day.groupby("tour").size()
print(f"{len(bail):,} hearings, {bail.magistrate.nunique()} magistrates, {len(day):,} shifts, {len(length):,} tours")
print(f"tours of exactly five days: {(length == 5).sum():,}")
bail.groupby("magistrate").agg(hearings=("guilt", "size"), detained=("jail3", "mean"),
                               convicted=("guilt", "mean")).round(3).T

# %%
shifts = (bail.groupby(["bailDate", "turn", "cell", "magistrate"], as_index=False)
          .agg(cases=("guilt", "size"), **{c: (c, "mean") for c in ["jail3", "guilt"] + traits})
          .merge(day[["bailDate", "turn", "tour"]], on=["bailDate", "turn"]))
m = [f"m{k}" for k in range(1, 8)]             # one dummy per magistrate, the eighth left out
for k, name in enumerate(m, start=1):
    shifts[name], bail[name] = (shifts.magistrate == k).astype(float), (bail.magistrate == k).astype(float)
z = " + ".join(m)

naive_ols = sp.feols("guilt ~ jail3 | cell", bail, vcov="hetero")
naive_iv = sp.feols(f"guilt ~ 1 | cell | jail3 ~ {z}", bail, vcov="hetero")
no_time = sp.ivreg(f"guilt ~ (jail3 ~ {z})", shifts, weights="cases", cluster="tour")
by_tour = sp.ivreg(f"guilt ~ (jail3 ~ {z}) + C(cell)", shifts, weights="cases", cluster="tour")

bail_rows = {"OLS, defendants": naive_ols, "2SLS, defendants": naive_iv,
             "2SLS, clustered by tour": by_tour, "the same, no time controls": no_time}
pd.DataFrame({name: {"units": len(bail) if "defend" in name else len(length),
                     "estimate": r.params["jail3"], "standard error": r.std_errors["jail3"],
                     "first-stage F": r.diagnostics.get("First-stage F (jail3)", np.nan) if "defend" not in name else np.nan,
                     "Hansen J, p": r.diagnostics.get("Hansen J p-value", np.nan) if "defend" not in name else np.nan}
              for name, r in bail_rows.items()}).T.round(4)


# %% [markdown]
# ### The estimate in one picture

# %%
# Figure: One point per magistrate: how much more often than colleagues in the same month and shift their defendants are detained (across) and convicted (up).
def relative(column, data=shifts, weight="cases"):
    """Mean of a column by magistrate relative to the same months and time of day, standard error over tours."""
    w, v = data[weight], data[column]
    gap = v - (v * w).groupby(data.cell).transform("sum") / w.groupby(data.cell).transform("sum")
    total = w.groupby(data.magistrate).sum()
    mean = (gap * w).groupby(data.magistrate).sum() / total
    left = ((gap - data.magistrate.map(mean)) * w).groupby([data.magistrate, data.tour]).sum()
    return pd.DataFrame({"mean": mean, "se": np.sqrt((left ** 2).groupby("magistrate").sum()) / total}) * 100

held, guilty = relative("jail3"), relative("guilt")
size = bail.groupby("magistrate").size()
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.axhline(0, color="#dddddd", lw=1)
ax.axvline(0, color="#dddddd", lw=1)
line = np.array([-2.4, 3.6])
ax.plot(line, by_tour.params["jail3"] * line, color=ORANGE, lw=2)
ax.errorbar(held["mean"], guilty["mean"], xerr=1.96 * held.se, yerr=1.96 * guilty.se, fmt="none",
            ecolor="#a9c9f2", elinewidth=1.2, zorder=1)
ax.scatter(held["mean"], guilty["mean"], s=size / 350, color=BLUE, zorder=2, edgecolor="white")
for k in held.index:
    ax.annotate(str(k), (held["mean"][k], guilty["mean"][k]), xytext=(7, 7), textcoords="offset points",
                color=INK, fontsize=9)
ax.text(3.55, 0.30, "slope 0.16", color=ORANGE, ha="right", fontsize=9)
ax.set_xlabel("detained, percentage points above colleagues")
ax.set_ylabel("convicted, percentage\npoints above colleagues")
fig.tight_layout()
plt.show()

# %%
root = np.sqrt(shifts.cases)
def partial(column):                           # the shift's value net of its month-by-shift cell, weighted
    w = shifts.cases
    return (shifts[column] - (shifts[column] * w).groupby(shifts.cell).transform("sum")
            / w.groupby(shifts.cell).transform("sum")) * root

clean = pd.DataFrame({c: partial(c) for c in ["guilt", "jail3"] + m}).assign(tour=shifts.tour)
ar_bail = sp.anderson_rubin_test(clean, y="guilt", endog="jail3", instruments=m, cluster="tour")
low, high = by_tour.conf_int().loc["jail3"]
print(f"usual interval          {low:.2f} to {high:.2f}")
print(f"Anderson-Rubin interval {ar_bail['ar_ci'][0]:.2f} to {ar_bail['ar_ci'][1]:.2f}")


# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# iv_bail = sp.ivreg("guilt ~ (jail3 ~ C(magistrate)) + C(cell)", shifts,
#                    weights="cases", cluster="tour")
# print(f"{iv_bail.params['jail3']:.7f}  standard error {iv_bail.std_errors['jail3']:.7f}")
# print(f"first-stage F {iv_bail.diagnostics['First-stage F (jail3)']:.4f}")
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# use bail_shifts, clear
# encode cell, generate(when)
# ivregress 2sls guilt i.when (jail3 = i.magistrate) ///
#     [aweight=cases], vce(cluster tour) small
# estat firststage
# ```

# %% [markdown]
# *R:*
#
# ```r
# bail <- as.data.frame(read_dta("bail_shifts.dta"))
# iv_bail <- feols(guilt ~ 1 | cell | jail3 ~ factor(magistrate), data = bail,
#                  weights = ~cases, cluster = ~tour)
# print(coeftable(iv_bail)["fit_jail3", ], digits = 7)
# fitstat(iv_bail, ~ ivwald1)
# ```

# %% [markdown]
# ### The defendant's own case

# %%
def court(n_cases, rng_, judges=150, spread=0.05, effect=0.10):
    judge = np.repeat(np.arange(judges), n_cases)
    trait = np.clip(rng_.normal(size=len(judge)), -2, 2)            # seen by the judge, not by us
    strict = rng_.normal(0, spread, judges)[judge]
    held_ = (rng_.random(len(judge)) < 0.42 + strict + 0.15 * trait).astype(float)
    convicted = (rng_.random(len(judge)) < 0.45 + effect * held_ - 0.12 * trait).astype(float)
    return pd.DataFrame({"judge": judge, "held": held_, "convicted": convicted})

def three_ways(d):
    by_judge = d.groupby("judge").held
    total, n = by_judge.transform("sum"), by_judge.transform("size")
    ratio = lambda inst: np.cov(inst, d.convicted)[0, 1] / np.cov(inst, d.held)[0, 1]
    return {"OLS": ratio(d.held), "own case in": ratio(total / n), "own case out": ratio((total - d.held) / (n - 1))}

rng_j = np.random.default_rng(1999)
own = {}
for n_cases in (25, 100, 400, 1000):
    runs = pd.DataFrame([three_ways(court(n_cases, rng_j)) for _ in range(200)])
    own[n_cases] = {"first-stage F, about": 1 + n_cases * 0.05 ** 2 / 0.244,
                    **{f"{k}: median": runs[k].median() for k in runs},
                    "own case out: sd": runs["own case out"].std()}
one = court(100, rng_j)
cols = pd.get_dummies(one.judge, prefix="j", drop_first=True, dtype=float)
jive = sp.jive(pd.concat([one, cols], axis=1), y="convicted", x_endog=["held"], z=list(cols))
print(f"one court of 100 cases a judge: by hand {three_ways(one)['own case out']:.4f}, "
      f"sp.jive {jive.params['held']:.4f}")
pd.DataFrame(own).T.rename_axis("cases per judge").round(3)


# %% [markdown]
# ### Does every magistrate rank defendants the same way?

# %%
# Figure: How much more often than colleagues each magistrate detains, for defendants charged with a misdemeanour (left) and with a felony (right), with 95 per cent in...
def detained_by(group):
    part = (bail[group].groupby(["bailDate", "turn", "cell", "magistrate"], as_index=False)
            .agg(jail3=("jail3", "mean"), cases=("jail3", "size"))
            .merge(day[["bailDate", "turn", "tour"]], on=["bailDate", "turn"]))
    return relative("jail3", part)

minor, felony = detained_by(bail.fel == 0), detained_by(bail.fel == 1)
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.axhline(0, color="#dddddd", lw=1)
for k in minor.index:
    moved = k in (2, 4, 8)
    color, shift_x = (ORANGE if moved else "#9aa5b5"), (k - 4.5) * 0.008
    ax.errorbar([shift_x, 1 + shift_x], [minor["mean"][k], felony["mean"][k]],
                yerr=[1.96 * minor.se[k], 1.96 * felony.se[k]], color=color, lw=2 if moved else 1.3,
                marker="o", ms=5, elinewidth=0.9, zorder=3 if moved else 2)
    if moved or k == 6:
        ax.text(-0.07, minor["mean"][k], f"magistrate {k}", color=color if moved else MUTED,
                ha="right", va="center", fontsize=8.5)
ax.set_xticks([0, 1])
ax.set_xticklabels(["misdemeanours", "felonies"])
ax.set_xlim(-0.5, 1.12)
ax.set_ylabel("detained, percentage\npoints above colleagues")
fig.tight_layout()
plt.show()
both_kinds = pd.DataFrame({"misdemeanours": minor["mean"], "se ": minor.se, "felonies": felony["mean"], "se": felony.se})
print(both_kinds.round(1).T.to_string())

# %% [markdown]
# ### Were the magistrates dealt the same cases, and do they do only one thing?

# %%
within_cell = lambda v: v - v.groupby(bail.cell).transform("mean")
clean_people = pd.DataFrame({c: within_cell(bail[c]) for c in traits + ["jail3"] + m})
balance = {}
for c in traits + ["jail3"]:
    row = {"mean": bail[c].mean()}
    for unit, data, option in [("tours", shifts, {"cluster": "tour", "weights": "cases"}),
                               ("defendants", clean_people, {"robust": "hc1"})]:
        fit = sp.regress(f"{c} ~ {z}" + (" + C(cell)" if unit == "tours" else ""), data, **option)
        joint = fit.test(" = ".join(m) + " = 0")
        if unit == "tours":
            gaps = np.r_[fit.params[m].to_numpy(), 0.0]
            row["highest minus lowest"] = gaps.max() - gaps.min()
        row |= {f"F, {unit}": joint["statistic"], f"p, {unit}": joint["pvalue"]}
    balance[c] = row
pd.DataFrame(balance).T.round(3)

# %% [markdown]
# ### What agents do with it

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: four numbers and a fifth
#
# Of 100 men who grew up near a college, 50 went to college, and the mean
# log wage of the 100 is 6.40. Of 100 men who did not grow up near one, 30
# went, and the mean log wage of the 100 is 6.31.
#
# \(a\) Compute the reduced form, the first stage and the Wald ratio. (b)
# Under monotonicity, what share of men are always-takers, compliers and
# never-takers? (c) Suppose a college nearby also raises every man's log wage
# by 0.02 through the local labour market. What is the compliers' gain from
# college now, and by how much was the Wald ratio off? (d) Suppose instead
# that exclusion holds but monotonicity does not: 25 per cent of men are
# compliers with a gain of 0.3 and 5 per cent are defiers with a gain of 0.6.
# What is the Wald ratio, and whose effect is it?

# %% [markdown]
# ### Which condition fails?
#
# The instrument is `nearc4`, the treatment is years of schooling and the
# outcome is the log wage. For each statement say which of relevance,
# independence, exclusion and monotonicity it violates, or that it violates
# none.
#
# \(a\) Able boys stay longer in school and earn more at every level of
# schooling.
#
# \(b\) Parents who care most about education move to towns with a college
# before their sons are born.
#
# \(c\) Among men alike in experience, race, region and city, those who grew
# up near a college earn 4.5 per cent more. A referee writes: "an instrument
# must be unrelated to the outcome, and this one is not."
#
# \(d\) Employers in college towns pay more to men at every level of
# schooling.
#
# \(e\) Some boys who would have left home for a four-year degree elsewhere
# enrol instead in the local college, live at home, take a job in town in
# their second year and leave without a degree.
#
# \(f\) Among men who grew up in the rural South the first stage is 0.02
# years with a standard error of 0.15.

# %% [markdown]
# ### Compute: which control does the work?
#
# The chapter showed that the estimate falls from 0.188 to 0.132 when the
# five controls enter. Run the first stage, the reduced form and 2SLS with
# `nearc4` as the instrument and these sets of controls: none; `black`;
# `south` and `smsa`; `exper` and `expersq`; `black`, `south` and `smsa`; all
# five. Use robust standard errors. (a) Which controls account for the fall?
# (b) What happens with experience alone, and why should that control be
# handled with care? (c) What happens to the first-stage F when experience is
# dropped from the full set?

# %%
control_sets = {"none": [], "black": ["black"], "south, smsa": ["south", "smsa"],
                "exper, expersq": ["exper", "expersq"],
                "black, south, smsa": ["black", "south", "smsa"], "all five": controls}
by_set = {}
for name, ws in control_sets.items():
    tail = "".join(f" + {w}" for w in ws)
    f1 = sp.regress(f"educ ~ nearc4{tail}", card, robust="hc1")
    r1 = sp.regress(f"lwage ~ nearc4{tail}", card, robust="hc1")
    fit = sp.ivreg(f"lwage ~ (educ ~ nearc4){tail}", card, robust="hc1")
    by_set[name] = {"first stage": f1.params["nearc4"], "its se": f1.std_errors["nearc4"],
                    "first-stage F": (f1.params["nearc4"] / f1.std_errors["nearc4"]) ** 2,
                    "reduced form": r1.params["nearc4"], "2SLS": fit.params["educ"],
                    "se": fit.std_errors["educ"]}
pd.DataFrame(by_set).T.round(3)

# %% [markdown]
# ### Compute: has the instrument shown that OLS is wrong?
#
# The 2SLS estimate of 0.132 is nearly twice the OLS coefficient of 0.074,
# and papers often report such a gap as evidence that OLS understates the
# return. Test it without dividing by anything, in the manner of Anderson
# and Rubin: subtract the OLS coefficient times schooling from the log wage,
# regress what is left on `nearc4` and the controls, and test the coefficient
# on `nearc4`. (a) What is that coefficient, in terms of the reduced form and
# the first stage? (b) What does the test say? (c) The interactive figure
# after the exclusion section reports the "direct effect that takes Card to
# OLS". How is it related to your coefficient?

# %%
ols_return = ols.params["educ"]
net = card.assign(net_wage=card.lwage - ols_return * card.educ)
at_ols = sp.regress(f"net_wage ~ nearc4 + {rhs}", net, robust="hc1")
print(f"coefficient on nearc4: {at_ols.params['nearc4']:.4f} (se {at_ols.std_errors['nearc4']:.4f}), "
      f"p = {at_ols.pvalues['nearc4']:.3f}")
print(f"reduced form - OLS x first stage: {rf:.4f} - {ols_return:.4f} x {fs:.4f} = {rf - ols_return * fs:.4f}")
print(f"2SLS minus OLS: {iv.params['educ'] - ols_return:.4f}; "
      f"robust test of endogeneity from sp.ivreg: p = {iv.diagnostics['Robust regression F p-value']:.3f}")

# %% [markdown]
# ### Simulation: keep the sample only if F is above 10
#
# A common routine is to compute the first-stage F, go ahead with 2SLS and
# the usual interval if it is above 10, and look for another instrument if it
# is not. Use `weak_draws` with a first stage of 0.3 years, the strong
# confounding of the chapter (`ability_wage=0.35`) and seed 2005 to draw
# 4,000 samples of 1,000 men. The true return is 0.08. (a) What share of
# samples pass the screen? (b) Among those that pass, what is the median
# estimate and how often does the usual 95 per cent interval cover the truth?
# Compare with the samples that fail and with all samples. (c) Why does a
# rule that sounds cautious make things worse?

# %%
screen = weak_draws(0.3, 0.35, samples=4000, n=1000, seed=2005)
groups = {"all samples": screen, "F above 10": screen[screen.f > 10], "F of 10 or less": screen[screen.f <= 10]}
pd.DataFrame({name: {"share of samples": len(g) / len(screen), "median F": g.f.median(),
                     "median 2SLS": g.b.median(),
                     "usual interval covers": (np.abs(g.b - TRUE_RETURN) < 1.96 * g.se).mean(),
                     "'significant' at 5%": (np.abs(g.b / g.se) > 1.96).mean(),
                     "AR interval covers": (np.abs(g.ar_t) < 1.96).mean()}
              for name, g in groups.items()}).T.round(3)

# %%
# the same draws again, to look at the ability that weak_draws does not return
near_s, _, _, ability_s = school_world(np.random.default_rng(2005), 1000, 0.3, 0.35, samples=4000)
ability_gap = pd.Series((ability_s * near_s).sum(1) / near_s.sum(1)
                        - (ability_s * (1 - near_s)).sum(1) / (1 - near_s).sum(1))
print(f"mean ability, near minus far: {ability_gap[screen.f > 10].mean():+.3f} in samples with F above 10, "
      f"{ability_gap[screen.f <= 10].mean():+.3f} in the rest")

# %% [markdown]
# ### Simulation: two instruments that disagree, two that agree
#
# College is binary. Two coins, `z1` and `z2`, each move a different fifth of
# men into college; a further fifth always go and two fifths never do.
#
# World A: both coins are valid instruments. Men moved by `z1` gain 0.2 from
# college and men moved by `z2` gain 0.6.
#
# World B: everyone gains 0.3, and each coin also raises the log wage
# directly by 0.02.
#
# In each world, with 100,000 men, estimate the effect with `z1` alone, with
# `z2` alone and with both, and read the Hansen J test of overidentification
# from the last fit. Which world fails the test? What does the test test?

# %%
rng_j = np.random.default_rng(2007)
n_j = 100_000
z1, z2 = rng_j.binomial(1, 0.5, n_j), rng_j.binomial(1, 0.5, n_j)
kind_j = rng_j.choice(["always", "moved by z1", "moved by z2", "never"], n_j, p=[0.2, 0.2, 0.2, 0.4])
went = ((kind_j == "always") | ((kind_j == "moved by z1") & (z1 == 1))
        | ((kind_j == "moved by z2") & (z2 == 1))).astype(int)
gain_a = np.select([kind_j == "moved by z1", kind_j == "moved by z2"], [0.2, 0.6], 0.3)
base_j = 6 + 0.3 * (kind_j == "always") + rng_j.normal(0, 0.3, n_j)
worlds = {"A: valid, different compliers": base_j + gain_a * went,
          "B: invalid in the same way": base_j + 0.3 * went + 0.02 * z1 + 0.02 * z2}

overid = {}
for name, wage_j in worlds.items():
    w_j = pd.DataFrame({"wage": wage_j, "went": went, "z1": z1, "z2": z2})
    fits = {z: sp.ivreg(f"wage ~ (went ~ {z})", w_j, robust="hc1") for z in ("z1", "z2", "z1 + z2")}
    overid[name] = {**{f"2SLS, {z}": f.params["went"] for z, f in fits.items()},
                    "se, both": fits["z1 + z2"].std_errors["went"],
                    "Hansen J p-value": fits["z1 + z2"].diagnostics["Hansen J p-value"]}
pd.DataFrame(overid).T.round(3)

# %% [markdown]
# ### By hand: whose shock?
#
# In a country with two exposed industries, steel gets a shock of 4 and shoes
# a shock of 1. Everything else gets none. Region A has 20 per cent of its
# jobs in steel and 10 per cent in shoes. Region B has 5 per cent in steel and
# 60 per cent in shoes.
#
# \(a\) Compute the instrument for both. (b) The two regions have different
# total shares. Suppose the average shock had been 2 in both industries. What
# would the instruments have been, and why does that matter if it is the
# shocks that were as good as random? (c) Region C has exactly A's shares and
# lies a thousand miles away, in another state. Why can A and C not count as
# two independent observations?

# %% [markdown]
# ### Compute: the price of fish after a storm
#
# By how much do buyers cut back when fish gets dearer? Regressing quantity
# on price does not say, because prices are high on the days when demand is
# high. graddy2006fulton recorded the whiting sold by one dealer at the Fulton
# Fish Market in New York on 111 days between December 1991 and May 1992. Storms
# at sea keep the boats in, and buyers on shore should not care why fish is scarce.
# angrist2000interpretation use the storm as an instrument for the price. In the file, `Stormy` is 1
# after high waves and wind offshore, `p` and `q` are the logs of price and
# quantity, and `Rainy` and `Cold` describe the weather on shore.
#
# \(a\) Before computing any ratio, draw three pictures: the instrument over
# time, the price by instrument (the first stage), the quantity by instrument
# (the reduced form). What does each one tell you that a table of 2SLS
# estimates does not? (b) Estimate the demand elasticity by OLS and by 2SLS, with
# dummies for the day of the week, and give the Anderson-Rubin interval. (c) Name
# two ways in which the storm could reach the quantity sold other than through
# the price, and do what the file allows about them. (d) How many storms are
# there?

# %%
FISH = Path("Fulton.dta")
if not FISH.exists():                          # download once, then work offline
    urlretrieve("https://github.com/scunning1975/mixtape/raw/master/Fulton.dta", FISH)
fish = pd.read_stata(FISH).astype(float).rename(columns={"p": "price", "q": "quantity"})
fish["week"] = (fish.Mon.diff() > 0).cumsum()
fish["spring"] = (fish.Date >= 920401).astype(float)          # dates are written yymmdd
weekday = "Mon + Tue + Wed + Thu"
storms = (fish.Stormy.diff() == 1).sum() + fish.Stormy[0]
print(f"{len(fish)} market days in {fish.week.nunique()} weeks, {fish.Stormy.sum():.0f} stormy, in {storms:.0f} spells; "
      f"last stormy day {fish.Date[fish.Stormy == 1].max():.0f}")
fish.groupby("Stormy")[["price", "quantity", "Cold", "Rainy"]].mean().round(3)

# %%
# Figure: Three pictures before the ratio, for 111 days at the Fulton Fish Market.
rng_f = np.random.default_rng(1992)
fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.7), gridspec_kw={"width_ratios": [1.35, 1, 1]})
days = np.arange(len(fish))
axes[0].plot(days, fish.price, color=MUTED, lw=1)
axes[0].scatter(days[fish.Stormy == 1], fish.price[fish.Stormy == 1], color=ORANGE, s=13, zorder=3)
axes[0].set_title("the instrument: storms", fontsize=9.5, loc="left")
axes[0].set_xlabel("market day")
axes[0].set_ylabel("log price")
for ax, col, name in ((axes[1], "price", "first stage"), (axes[2], "quantity", "reduced form")):
    for stormy, color in ((0, BLUE), (1, ORANGE)):
        v = fish.loc[fish.Stormy == stormy, col]
        ax.scatter(stormy + rng_f.uniform(-0.16, 0.16, len(v)), v, s=9, color=color, alpha=0.45, linewidth=0)
        ax.errorbar(stormy, v.mean(), yerr=1.96 * v.std() / np.sqrt(len(v)), color=INK, marker="_", ms=26, lw=1.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["calm", "stormy"])
    ax.set_xlim(-0.45, 1.45)
    ax.set_title(name, fontsize=9.5, loc="left")
    ax.set_ylabel(f"log {col}")
fig.tight_layout()
plt.show()


# %%
def demand(controls_, **se):
    fit = sp.ivreg(f"quantity ~ (price ~ Stormy) + {controls_}", fish, **se)
    first = sp.regress(f"price ~ Stormy + {controls_}", fish, **se)
    reduced = sp.regress(f"quantity ~ Stormy + {controls_}", fish, **se)
    robust = {"cluster": "week"} if "cluster" in se else {"ar_vcov": "HC1"}
    ar = sp.anderson_rubin_test(fish, y="quantity", endog="price", instruments=["Stormy"],
                                exog=controls_.split(" + "), **robust)["ar_ci"]
    return {"first stage": first.params["Stormy"], "reduced form": reduced.params["Stormy"],
            "elasticity": fit.params["price"], "se": fit.std_errors["price"],
            "F": fit.diagnostics["First-stage F (price)"], "AR low": ar[0], "AR high": ar[1]}

ols_fish = sp.regress(f"quantity ~ price + {weekday}", fish, robust="hc1")
print(f"OLS elasticity {ols_fish.params['price']:.2f} (se {ols_fish.std_errors['price']:.2f})")
pd.DataFrame({"weekdays": demand(weekday, robust="hc1"),
              "+ weather on shore": demand(f"{weekday} + Rainy + Cold", robust="hc1"),
              "+ April and May": demand(f"{weekday} + spring", robust="hc1"),
              "weekdays, clustered by week": demand(weekday, cluster="week")}).T.round(2)

# %% [markdown]
# ### Compute: sixty-four former colonies
#
# Acemoglu keeps the files of acemoglu2001colonial on his data page, and
# QuantEcon has an identical copy that is easier to fetch. The cell loads the
# base sample of their Table 4: `logpgp95` is log GDP per capita in
# 1995, `avexpr` the average protection against expropriation, 0 to 10, and
# `logem4` the log of settler mortality.

# %%
COLONIES = Path("maketable4.dta")
if not COLONIES.exists():                      # download once, then work offline
    urlretrieve("https://raw.githubusercontent.com/QuantEcon/QuantEcon.lectures.code/master/ols/maketable4.dta", COLONIES)
colonies = pd.read_stata(COLONIES).query("baseco == 1").reset_index(drop=True)
print(f"{len(colonies)} countries")

# %% [markdown]
# \(a\) Reproduce column 1 of the table: OLS 0.52, first stage $-0.61$, 2SLS
# 0.94 with a standard error of 0.16. (b) 2SLS is nearly twice OLS. The
# authors' explanation is that an index of institutions is measured with
# error. How noisy would it have to be? (c) Repeat the analysis without the
# four countries with `rich4 == 1`, Australia, Canada, New Zealand and the
# United States, and without Africa. Compute the Anderson-Rubin interval each
# time. (d) How many different values does the instrument take? What should
# that do to the standard errors?

# %%
colonies["source"] = colonies.logem4.round(4).rank(method="dense").astype(int)   # one code per mortality rate

def settlers(d, **se):
    ols_ = sp.regress("logpgp95 ~ avexpr", d, **se)
    first = sp.regress("avexpr ~ logem4", d, **se)
    iv_ = sp.ivreg("logpgp95 ~ (avexpr ~ logem4)", d, **se)
    grid, inside = np.arange(-5, 15, 0.01), []
    for b in grid:                             # Anderson-Rubin: which returns leave no reduced form?
        ar = sp.regress("net ~ logem4", d.assign(net=d.logpgp95 - b * d.avexpr), **se)
        inside.append(ar.pvalues["logem4"] > 0.05)
    kept = grid[np.array(inside)]
    return {"n": len(d), "OLS": ols_.params["avexpr"], "first stage": first.params["logem4"],
            "F": (first.params["logem4"] / first.std_errors["logem4"]) ** 2,
            "2SLS": iv_.params["avexpr"], "se": iv_.std_errors["avexpr"],
            "AR low": kept.min(), "AR high": kept.max()}

world_rows = {"all 64": settlers(colonies),
              "without the rich four": settlers(colonies[colonies.rich4 != 1]),
              "without Africa": settlers(colonies[colonies.africa != 1]),
              "all 64, clustered by rate": settlers(colonies, cluster="source"),
              "without the rich four, clustered": settlers(colonies[colonies.rich4 != 1], cluster="source")}
shared = colonies.groupby("source").source.transform("size")
print(f"{colonies.source.nunique()} different mortality rates; {(shared > 1).sum()} countries share theirs with another")
pd.DataFrame(world_rows).T.round(2)

# %% [markdown]
# ### By hand: what "no significant effect" leaves room for
#
# In the Oregon lottery, being drawn raised the share of people with Medicaid
# by 24.1 percentage points among those examined after two years.
# baicker2013oregon report these effects of coverage, estimated by 2SLS with
# the lottery as the instrument.
#
# | Outcome | Control mean | Effect of coverage (95% interval) |
# |---|---:|---:|
# | Positive screen for depression, % | 30.0 | −9.15 (−16.70 to −1.60) |
# | Elevated blood pressure, % | 16.3 | −1.33 (−7.16 to 4.49) |
# | Glycated haemoglobin, % of haemoglobin | 5.3 | 0.01 (−0.09 to 0.11) |
# | Takes medication for diabetes, % | 6.4 | 5.43 (1.39 to 9.48) |
#
# \(a\) What was the effect of being drawn on the depression screen? What
# happens to its t statistic when it is divided by the first stage? (b) A news
# report says that the study "showed Medicaid does not lower blood pressure".
# Use the interval to answer it. (c) Trials find that diabetes drugs lower
# glycated haemoglobin by about 1 point on average. Given the effect on
# medication, how large an effect of coverage on the average level should one
# have expected? What chance did the study have of detecting it at the 5 per
# cent level? (d) Anyone in a household could be put on the list, and a
# household was in if any of its members was drawn. Why must the regressions
# control for the number of listed members?

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent the census extract `ak` and ask for "a precise IV
# estimate of the return to schooling using quarter of birth". It returns
# this.
#
# > To maximise precision I used the full set of quarter-of-birth dummies
# > interacted with year and state of birth, 1,523 instruments. The
# > instruments are jointly significant in the first stage (p < 0.001), so
# > the relevance condition holds. The 2SLS estimate of the return to
# > schooling is 0.071 (SE 0.005, t = 14.9). It is close to the OLS
# > estimate of 0.067, which confirms that OLS was not seriously biased.
# > Quarter of birth is as good as randomly assigned, so the estimate is the
# > causal return to a year of schooling for American men.
#
# \(a\) Check the agent's first-stage p-value from the numbers in the table
# `real`. Is it wrong? (b) Find six problems with the report. (c) Write the
# instruction that would have prevented them.

# %%
big = real.loc["quarter x year x state"]
k_z = int(big.instruments)
df_resid = len(ak) - k_z - len(np.unique(cells(ak.yob, ak.pob)))
print(f"{k_z:,} instruments, first-stage F {big['first-stage F']:.3f} on {k_z:,} and {df_resid:,} "
      f"degrees of freedom, p = {stats.f.sf(big['first-stage F'], k_z, df_resid):.5f}")
print(f"t statistic: {big['2SLS'] / big.se:.1f}")
print(f"random quarter, same design: mean first-stage F "
      f"{random_q.loc['quarter x year x state', 'first-stage F']:.3f}, "
      f"mean 2SLS {random_q.loc['quarter x year x state', '2SLS, mean of 20']:.3f}")
