# %% [markdown]
# # Chapter 29. From the Trial to the Target Population
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [From the Trial to the Target Population](https://brycewang-stanford.github.io/statspai-book/chapters/29-transport.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/29-transport.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import pandas as pd
# import statspai as sp
#
# trial = pd.DataFrame({"long_term": [1] * 80 + [0] * 20, "trained": [1, 0] * 50})
# trial["earnings"] = trial.trained * (500 + 1500 * trial.long_term)
# target = pd.DataFrame({"long_term": [1] * 30 + [0] * 70})
#
# fit = sp.transport.weights(trial, target, features=["long_term"],
#                            treatment="trained", outcome="earnings", truncate=None)
# print(f"effect in the trial     {fit.effect_source:,.0f}")
# print(f"effect in the target    {fit.effect_transported:,.0f}")
# print(f"effective sample size   {fit.ess:.0f} of {len(trial)}")
# ```

# %%
import textwrap
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from scipy import stats
import statspai as sp

BLUE, ORANGE, INK, MUTED, GREEN = "#257de0", "#f47230", "#1c2333", "#666666", "#2a9d6f"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## Internal and external validity

# %% [markdown]
# ### Two strata, two mixtures

# %%
effect = pd.Series({"long-term unemployed": 2000, "others": 500})
trial_mix = pd.Series({"long-term unemployed": 0.80, "others": 0.20})
target_mix = pd.Series({"long-term unemployed": 0.30, "others": 0.70})

print(f"average effect in the trial : {(effect * trial_mix).sum():,.0f}")
print(f"average effect in the target: {(effect * target_mix).sum():,.0f}")

# %%
# Figure: The average effect of one programme as the make-up of the population changes.
fig, ax = plt.subplots(figsize=(7, 3.1))
average = lambda share: share * effect["long-term unemployed"] + (1 - share) * effect["others"]
ax.axhline(average(0.8), xmin=0.03, color=MUTED, lw=1, ls=(0, (4, 3)))
ax.text(0.0, 1740, "the same effect for everyone", color=MUTED, fontsize=8.5, va="bottom")
ax.plot([0, 1], [average(0), average(1)], color=INK, lw=2)
for share, word, colour, dy in [(0.8, "trial", BLUE, -1), (0.3, "target", GREEN, -1)]:
    ax.plot([share, share], [0, average(share)], color=colour, lw=1, ls=":")
    ax.scatter(share, average(share), s=60, color=colour, zorder=3)
    ax.text(share + 0.02, average(share) - 60, f"{word}: {average(share):,.0f}", color=colour, va="top")
ax.text(0.02, average(0) - 50, "others: 500", color=INK, fontsize=8.5, ha="left", va="top")
ax.text(1.02, average(1), "long-term\nunemployed: 2,000", color=INK, fontsize=8.5, va="center")
ax.set_xlim(-0.03, 1.25)
ax.set_ylim(0, 2250)
ax.set_xticks([0, 0.3, 0.8, 1], ["0", "30%", "80%", "100%"])
ax.set_yticks([0, 500, 1000, 1500, 2000], ["0", "500", "1,000", "1,500", "2,000"])
ax.set_xlabel("share of long-term unemployed in the population")
ax.set_ylabel("average effect, dollars")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### The general statement

# %% [markdown]
# ### The transport diagram

# %%
# Figure: Two selection diagrams for a randomized treatment A, an outcome Y and a measured effect modifier X.
def draw_dag(ax, pos, edges, title, boxed=("S",), highlight=()):
    """A small causal graph. Square nodes are selection nodes."""
    ax.set_xlim(-0.35, 2.35)
    ax.set_ylim(-0.3, 1.3)
    ax.axis("off")
    ax.set_title(title, fontsize=10, loc="left", color=INK)
    patch = {}
    for name, (x, y) in pos.items():
        square = name in boxed
        patch[name] = FancyBboxPatch(
            (x - 0.13, y - 0.09), 0.26, 0.18,
            boxstyle="square,pad=0.01" if square else "round,pad=0.01,rounding_size=0.07",
            facecolor="white", edgecolor=INK if square else "#bbbbbb", linewidth=1.5 if square else 1)
        ax.add_patch(patch[name])
        ax.text(x, y, name, ha="center", va="center", fontsize=10, color=INK)
    for a, b in edges:
        hot = (a, b) in highlight
        ax.add_patch(FancyArrowPatch(pos[a], pos[b], patchA=patch[a], patchB=patch[b], arrowstyle="-|>",
                                     mutation_scale=13, color=ORANGE if hot else MUTED,
                                     linewidth=2 if hot else 1.2, shrinkA=2, shrinkB=2))


pos = {"S": (0, 1), "X": (1, 1), "A": (0, 0), "Y": (2, 0)}
fig, axes = plt.subplots(1, 2, figsize=(7, 2.3))
draw_dag(axes[0], pos, [("S", "X"), ("X", "Y"), ("A", "Y")], "Transportable given X")
draw_dag(axes[1], pos, [("S", "X"), ("X", "Y"), ("A", "Y"), ("S", "Y")], "Not transportable",
         highlight=[("S", "Y")])
fig.tight_layout()
plt.show()

# %%
for spec in ["A -> Y; X -> Y; S -> X", "A -> Y; X -> Y; S -> X; S -> Y",
             "A -> Y; X -> Y; U -> Y; S -> X; S -> U"]:
    graph = sp.dag(spec)
    if "U" in spec:
        graph.set_latent("U")
    check = sp.transport.identify_transport(graph, treatment="A", outcome="Y", selection_nodes="S")
    print(f"{spec:<40} transportable: {check.transportable!s:<6} {check.formula}")


# %% [markdown]
# ### Three populations, three effects

# %% [markdown]
# ## Generalizing a trial to the population it was sampled from

# %%
def world(n, rng, share_long, mean_age):
    """Job seekers with both potential outcomes; earnings in thousand dollars."""
    d = pd.DataFrame({"long": rng.binomial(1, share_long, n), "age": rng.normal(mean_age, 8, n).round()})
    d["y0"] = 12 - 3 * d.long + 0.10 * (d.age - 40) + rng.normal(0, 3, n)
    d["tau"] = 1 + 1.5 * d.long - 0.05 * (d.age - 40)
    d["y1"] = d.y0 + d.tau
    return d


rng = np.random.default_rng(2029)
region = world(40_000, rng, share_long=0.35, mean_age=42)
# Who volunteers for the trial: the long-term unemployed and the young
p_join = 1 / (1 + np.exp(-(-2.6 + 1.2 * region.long - 0.05 * (region.age - 40))))
region["s"] = rng.binomial(1, p_join)
# The trial randomizes its volunteers; outcomes exist only for them
region["a"] = np.where(region.s == 1, rng.binomial(1, 0.5, len(region)), np.nan)
region["y"] = np.where(region.s == 1, np.where(region.a == 1, region.y1, region.y0), np.nan)
trial = region[region.s == 1].copy()
trial["a"] = trial.a.astype(int)

pd.DataFrame({
    "people": [len(trial), len(region)],
    "share long-term unemployed": [trial.long.mean(), region.long.mean()],
    "mean age": [trial.age.mean(), region.age.mean()],
    "true average effect": [trial.tau.mean(), region.tau.mean()],
}, index=["trial participants", "all 40,000 job seekers"]).round(2)


# %%
def diff_means(d, w=None):
    """Difference in (weighted) mean outcome between arms, with a robust standard error."""
    w = np.ones(len(d)) if w is None else np.asarray(w, dtype=float)
    out, var = {}, 0.0
    for arm in (1, 0):
        y, wa = d.y[d.a == arm].to_numpy(), w[(d.a == arm).to_numpy()]
        out[arm] = np.sum(wa * y) / wa.sum()
        var += np.sum(wa**2 * (y - out[arm]) ** 2) / wa.sum() ** 2
    return out[1] - out[0], np.sqrt(var)


est_trial, se_trial = diff_means(trial)
print(f"trial estimate {est_trial:.2f} (se {se_trial:.2f}); "
      f"truth for participants {trial.tau.mean():.2f}, for the region {region.tau.mean():.2f}")

# %% [markdown]
# ### Standardization by hand

# %%
b = sp.regress("y ~ a + long + age + a:long + a:age", trial, robust="hc2").params
print(b.round(3).to_string())


def predicted_effect(d):
    """The model's effect for each row: the coefficient on a and its interactions."""
    return b["a"] + b["a:long"] * d.long + b["a:age"] * d.age


std_region = predicted_effect(region).mean()
print(f"\nmean predicted effect over the trial : {predicted_effect(trial).mean():.2f}")
print(f"mean predicted effect over the region: {std_region:.2f}   (truth {region.tau.mean():.2f})")

# %% [markdown]
# ### Weighting by hand

# %%
p_trial = np.asarray(sp.logit("s ~ long + age", region).predict(trial))
w_gen = 1 / p_trial

est_gen, se_gen = diff_means(trial, w_gen)
balance = pd.DataFrame({
    "share long-term unemployed": [trial.long.mean(), np.average(trial.long, weights=w_gen), region.long.mean()],
    "mean age": [trial.age.mean(), np.average(trial.age, weights=w_gen), region.age.mean()],
}, index=["trial", "trial, weighted", "region"])
print(balance.round(2).to_string())
print(f"\nweighted difference in means: {est_gen:.2f}   (truth {region.tau.mean():.2f})")
print(f"sum of weights: {w_gen.sum():,.0f} for a region of {len(region):,}")

# %% [markdown]
# ## Transporting a trial to a different population

# %%
features = ["long", "age"]
target = world(10_000, rng, share_long=0.20, mean_age=46)
truth_target = target.tau.mean()
register = target[features].copy()          # all the analyst gets to see

pd.DataFrame({
    "share long-term unemployed": [trial.long.mean(), register.long.mean()],
    "mean age": [trial.age.mean(), register.age.mean()],
    "true average effect": [trial.tau.mean(), truth_target],
}, index=["trial participants", "second region"]).round(2)

# %% [markdown]
# ### Inverse odds weights by hand

# %%
stack = pd.concat([trial.assign(s=1), register.assign(s=0)], ignore_index=True)
p_stack = np.asarray(sp.logit("s ~ long + age", stack).predict(trial))
w_tr = (1 - p_stack) / p_stack

est_iow, se_iow = diff_means(trial, w_tr)
ess = w_tr.sum() ** 2 / (w_tr**2).sum()
print(f"weighted share long-term unemployed {np.average(trial.long, weights=w_tr):.2f}, "
      f"mean age {np.average(trial.age, weights=w_tr):.1f}")
print(f"transported estimate {est_iow:.2f} (se {se_iow:.2f}); truth {truth_target:.2f}")
print(f"effective sample size {ess:,.0f} of {len(trial):,} participants")

std_target = predicted_effect(register).mean()
print(f"standardization, the same model averaged over the register: {std_target:.2f}")

# %%
# Figure: What the inverse odds weights do to the trial.
rw_bins = np.arange(14, 79, 4)
fig, axes = plt.subplots(1, 2, figsize=(7, 3.2), sharey=True)
for ax, (grp, label) in zip(axes, [(1, "Long-term unemployed"), (0, "Others")]):
    in_tr, in_rg = (trial.long == grp).to_numpy(), (register.long == grp).to_numpy()
    ax.stairs(100 * np.histogram(trial.age[in_tr], rw_bins)[0] / len(trial), rw_bins,
              fill=True, color=BLUE, alpha=0.35, lw=0)
    ax.stairs(100 * np.histogram(register.age[in_rg], rw_bins)[0] / len(register), rw_bins, color=ORANGE, lw=2)
    ax.stairs(100 * np.histogram(trial.age[in_tr], rw_bins, weights=w_tr[in_tr])[0] / w_tr.sum(), rw_bins,
              color=INK, lw=1.2, ls="--")
    ax.set_title(f"{label}\ntrial {in_tr.mean():.0%}, weighted {w_tr[in_tr].sum() / w_tr.sum():.0%}, "
                 f"second region {in_rg.mean():.0%}", fontsize=9, loc="left", color=INK)
    ax.set_xlabel("age")
axes[0].set_ylabel("per cent of the population")
axes[1].text(15, 15, "trial", color=BLUE, fontsize=9)
axes[1].text(15, 13.4, "trial, weighted", color=INK, fontsize=9)
axes[1].text(15, 11.8, "second region", color=ORANGE, fontsize=9)
old_tr, old_rg = (trial.long == 0) & (trial.age >= 62), (register.long == 0) & (register.age >= 62)
axes[1].annotate(f"aged 62 and over:\n{old_rg.mean():.1%} of region\n{old_tr.sum()} in trial\n"
                 f"{w_tr[old_tr.to_numpy()].sum() / w_tr.sum():.1%} of weight",
                 (65, 0.8), xytext=(80, 10.5), ha="right", va="bottom", fontsize=8, color=INK,
                 arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What sp.transport does

# %%
tw = sp.transport.weights(trial, register, features=features, treatment="a", outcome="y", truncate=None)
print(tw.summary())
print(f"\nby hand: {est_iow:.4f} (se {se_iow:.4f}), effective sample size {ess:.1f}")
print(f"largest difference in normalized weights: "
      f"{np.abs(tw.weights / tw.weights.sum() - w_tr / w_tr.sum()).max():.1e}")

clipped = sp.transport.weights(trial, register, features=features, treatment="a", outcome="y")
print(f"\nwith the default clipping: {clipped.effect_transported:.2f} "
      f"(se {clipped.se_transported:.2f}), effective sample size {clipped.ess:,.0f}")


# %%
def logit_fit(X, s, iters=25):
    """Logistic regression by Newton's method; X includes a constant."""
    beta = np.zeros(X.shape[1])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-X @ beta))
        beta += np.linalg.solve((X * (p * (1 - p))[:, None]).T @ X, X.T @ (s - p))
    return beta


def transport_iow(tr, tg, cols):
    """Inverse odds weights and the weighted difference in means."""
    X = np.column_stack([np.ones(len(tr) + len(tg)), pd.concat([tr[cols], tg[cols]]).to_numpy(float)])
    s = np.r_[np.ones(len(tr)), np.zeros(len(tg))]
    w = np.exp(-X[: len(tr)] @ logit_fit(X, s))          # odds of the target file
    return diff_means(tr, w)[0], w


boot_rng = np.random.default_rng(2901)
boot = [transport_iow(trial.sample(len(trial), replace=True, random_state=boot_rng),
                      register.sample(len(register), replace=True, random_state=boot_rng), features)[0]
        for _ in range(300)]
print(f"hand-rolled fit reproduces the estimate: {transport_iow(trial, register, features)[0]:.4f}")
print(f"bootstrap standard error {np.std(boot, ddof=1):.3f}; reported, weights taken as fixed {tw.se_transported:.3f}")

# %% [markdown]
# ### What replaces random sampling

# %% [markdown]
# ### When a modifier was not measured

# %%
u_rng = np.random.default_rng(2902)
u_trial = u_rng.binomial(1, 0.7, len(trial))        # motivated: 70% of volunteers, 30% of the target


def with_modifier(gamma):
    """Trial estimate, transported estimate and truth when motivation adds gamma to the effect."""
    d = trial.assign(y=trial.y + gamma * u_trial * trial.a)
    return {"trial estimate": diff_means(d)[0], "transported estimate": diff_means(d, w_tr)[0],
            "truth in the second region": truth_target + gamma * 0.3}


hidden_table = pd.DataFrame({g: with_modifier(g) for g in (0.0, 0.5, 1.0, 2.0)}).T.rename_axis("gamma")
hidden_table["bias after transport"] = hidden_table.iloc[:, 1] - hidden_table.iloc[:, 2]
hidden_table.round(2)

# %%
h0, h1 = with_modifier(0.0), with_modifier(1.0)


# %% [markdown]
# ### When the target has people the trial never saw

# %%
def shifted(d, rng, n=2000):
    """A trial of n with x ~ N(0, 1), and a target of n with x ~ N(d, 1)."""
    tr = pd.DataFrame({"x": rng.normal(0, 1, n), "a": rng.binomial(1, 0.5, n)})
    tr["y"] = tr.x + tr.a * (1 + 0.5 * tr.x) + rng.normal(0, 1, n)
    return tr, pd.DataFrame({"x": rng.normal(d, 1, n)})


sim_rng = np.random.default_rng(2903)
rows = []
for d in (0, 0.5, 1, 1.5, 2, 2.5, 3):
    est, ess_d, top = [], [], []
    for _ in range(200):
        tr, tg = shifted(d, sim_rng)
        e, w = transport_iow(tr, tg, ["x"])
        est.append(e)
        ess_d.append(w.sum() ** 2 / (w**2).sum())
        top.append(np.sort(w)[-20:].sum() / w.sum())
    rows.append({"shift d": d, "truth": 1 + 0.5 * d, "mean estimate": np.mean(est),
                 "sd of estimate": np.std(est), "effective sample size": np.mean(ess_d),
                 "2000 × exp(−d²)": 2000 * np.exp(-d**2), "weight on the top 1%": np.mean(top)})
overlap = pd.DataFrame(rows).set_index("shift d")
overlap.round(2)

# %%
# Figure: Lack of overlap, for three distances between the trial and the target.
fig, axes = plt.subplots(1, 3, figsize=(7, 3), sharex=True)
grid = np.linspace(-4, 6.5, 300)
fig_rng = np.random.default_rng(2904)
for ax, d in zip(axes, (0.5, 1.5, 3)):
    tr, tg = shifted(d, fig_rng)
    _, w = transport_iow(tr, tg, ["x"])
    ax.fill_between(grid, stats.norm.pdf(grid), color=BLUE, alpha=0.35, lw=0)
    ax.plot(grid, stats.norm.pdf(grid, d), color=ORANGE, lw=1.8)
    ax.set_yticks([])
    ax.set_ylim(0, 0.62)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("modifier x")
    ax.set_title(f"shift {d}: effective n {w.sum() ** 2 / (w**2).sum():,.0f}", fontsize=9.5, loc="left", color=INK)
    twin = ax.twinx()
    twin.scatter(tr.x, 100 * w / w.sum(), s=5, color=INK, alpha=0.5, lw=0)
    twin.set_ylim(0, 100 * (w / w.sum()).max() * 1.6)
    twin.tick_params(axis="y", labelsize=8, length=0)
    twin.yaxis.set_major_formatter(lambda v, _: f"{v:g}%")
axes[0].text(-3.9, 0.56, "trial", color=BLUE, fontsize=9)
axes[0].text(1.9, 0.44, "target", color=ORANGE, fontsize=9)
fig.text(0.995, 0.5, "share of total weight", rotation=90, va="center", ha="right", fontsize=8.5, color=MUTED)
fig.tight_layout(rect=(0, 0, 0.975, 1))
plt.show()

# %% [markdown]
# ### A real case: the NSW experiment and the average worker

# %%
panel = sp.load_dataset("lalonde_panel")
print("simulated:", panel.attrs["simulated"])

earnings = panel.pivot(index="id", columns="year", values="re").rename(columns={1975: "re75", 1978: "re78"})
people = panel[panel.year == 1975].drop(columns=["year", "re"]).merge(earnings, on="id")
nsw = people[(people["sample"] == 1) & (people.dwincl == 1)].rename(columns={"re78": "y"}).copy()
nsw["a"] = nsw.treated.astype(int)
psid = people[people["sample"] == 3]

covs = ["age", "educ", "black", "hisp", "married", "nodegree", "re74", "re75"]
est_nsw, se_nsw = diff_means(nsw)
print(f"experimental estimate: {est_nsw:,.0f} dollars (se {se_nsw:,.0f}), "
      f"{int(nsw.a.sum())} trained and {int((1 - nsw.a).sum())} controls")
pd.DataFrame({"NSW experiment": nsw[covs].mean(), "PSID": psid[covs].mean()}).round(2).T

# %%
nsw_tw = sp.transport.weights(nsw, psid, features=covs, treatment="a", outcome="y", truncate=None)
share = np.sort(nsw_tw.weights)[::-1] / nsw_tw.weights.sum()
print(nsw_tw.summary())
print(f"\nshare of all weight on one man: {share[0]:.0%}; on five men: {share[:5].sum():.0%}")

nsw_clip = sp.transport.weights(nsw, psid, features=covs, treatment="a", outcome="y")
print(f"with the default clipping: {nsw_clip.effect_transported:,.0f} "
      f"(se {nsw_clip.se_transported:,.0f}), effective sample size {nsw_clip.ess:.1f}")

# %%
# Figure: The 445 men of the NSW experiment ranked by their transport weight to the PSID sample, with the cumulative share of all weight.
fig, ax = plt.subplots(figsize=(7, 2.9))
rank = np.arange(1, len(share) + 1)
ax.step(rank, np.cumsum(share), where="post", color=BLUE, lw=2)
ax.plot(rank, rank / len(rank), color=MUTED, lw=1, ls="--")
ax.set_xscale("log")
ax.set_xticks([1, 2, 5, 10, 20, 50, 100, 200, 445], ["1", "2", "5", "10", "20", "50", "100", "200", "445"])
ax.set_ylim(0, 1.05)
ax.set_yticks([0, 0.25, 0.5, 0.75, 1], ["0", "25%", "50%", "75%", "100%"])
ax.text(1.15, share[0] - 0.09, "one man", color=BLUE, fontsize=9)
ax.text(7, 0.12, "if all 445 counted equally", color=MUTED, fontsize=9)
ax.set_xlabel("men of the experiment, ranked by weight (log scale)")
ax.set_ylabel("cumulative share of weight")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Do trials and observational studies agree? sp.rwd_rct_concordance

# %%
obs_rng = np.random.default_rng(2905)
obs = target.copy()
obs["a"] = obs_rng.binomial(1, 1 / (1 + np.exp(-(-0.5 + 1.0 * obs.long - 0.04 * (obs.age - 46)))))
obs["y"] = np.where(obs.a == 1, obs.y1, obs.y0)
obs["long_c"], obs["age_c"] = obs.long - obs.long.mean(), obs.age - obs.age.mean()

obs_fit = sp.regress("y ~ a + long_c + age_c + a:long_c + a:age_c", obs, robust="hc2")
est_obs, se_obs = obs_fit.params["a"], obs_fit.std_errors["a"]
print(f"naive difference in means in the second region: "
      f"{obs.y[obs.a == 1].mean() - obs.y[obs.a == 0].mean():.2f}")
print(f"adjusted observational estimate: {est_obs:.2f} (se {se_obs:.2f}); truth {truth_target:.2f}")


# %%
def compare(est, se):
    c = sp.rwd_rct_concordance(rct_estimate=est, rct_se=se, rwd_estimate=est_obs)
    return {"trial estimate": round(est, 2), "observational": round(est_obs, 2),
            "inside the trial's interval": c.rwd_inside_rct_ci,
            "gap / trial se (the function)": round(c.zscore_difference, 2),
            "gap / se of the gap": round((est_obs - est) / np.sqrt(se**2 + se_obs**2), 2)}


pd.DataFrame({"trial as published": compare(est_trial, se_trial),
              "trial transported to the second region": compare(est_iow, np.std(boot, ddof=1))})

# %%
# Figure: Two sound studies that seem to contradict each other.
fig, ax = plt.subplots(figsize=(7, 2.4))
rows = [("trial, as published", est_trial, se_trial, BLUE),
        ("trial, transported", est_iow, np.std(boot, ddof=1), GREEN),
        ("observational study", est_obs, se_obs, GREEN)]
for x, colour, word in [(trial.tau.mean(), BLUE, "truth for the participants"),
                        (truth_target, GREEN, "truth in the second region")]:
    ax.axvline(x, color=colour, lw=1.2, ls=":")
    ax.text(x, -0.62, word, color=colour, fontsize=8.5, ha="center", va="bottom")
for i, (word, est, se, colour) in enumerate(rows):
    ax.plot([est - 1.96 * se, est + 1.96 * se], [i, i], color=colour, lw=2)
    ax.scatter(est, i, s=46, color=colour, zorder=3)
    ax.text(est, i + 0.2, f"{est:.2f}", color=colour, fontsize=8.5, ha="center", va="top")
ax.set_yticks(range(3), [r[0] for r in rows])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(2.6, -0.7)
ax.set_xlim(0.6, 2.35)
ax.set_xlabel("average effect, thousand dollars")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Combining studies: meta-analysis

# %% [markdown]
# ### Five trials

# %%
meta_rng = np.random.default_rng(2921)
rows = []
for site, share, n in [("A", 0.10, 600), ("B", 0.25, 1200), ("C", 0.45, 400), ("D", 0.65, 900), ("E", 0.85, 500)]:
    d = world(n, meta_rng, share, 40)
    d["a"] = meta_rng.binomial(1, 0.5, n)
    d["y"] = np.where(d.a == 1, d.y1, d.y0)
    e, s = diff_means(d)
    rows.append({"site": site, "n": n, "share_long": d.long.mean(), "est": e, "se": s,
                 "true effect": d.tau.mean()})
studies = pd.DataFrame(rows).round(2)
studies

# %% [markdown]
# ### Fixed effect: one truth, five measurements

# %%
y, s = studies.est.to_numpy(), studies.se.to_numpy()
w = 1 / s**2
fixed = np.sum(w * y) / w.sum()
fixed_se = 1 / np.sqrt(w.sum())

print(pd.DataFrame({"est": y, "se": s, "weight": w, "share of weight": w / w.sum(),
                    "weight × est": w * y}, index=studies.site).round(3).to_string())
print(f"\nsum of weights {w.sum():.1f}, sum of weight × est {np.sum(w * y):.1f}")
print(f"fixed-effect estimate {fixed:.3f}, se {fixed_se:.3f}")

# %% [markdown]
# ### Heterogeneity: Q, tau-squared and I-squared

# %%
k = len(y)
Q = np.sum(w * (y - fixed) ** 2)
C = w.sum() - np.sum(w**2) / w.sum()
tau2 = max(0.0, (Q - (k - 1)) / C)
I2 = max(0.0, (Q - (k - 1)) / Q)
print("standardized gaps (y - pooled) / se:", np.round((y - fixed) / s, 2))
print(f"Q = {Q:.2f} on {k - 1} degrees of freedom, p = {stats.chi2.sf(Q, k - 1):.4f}")
print(f"C = {C:.1f}, tau-squared = {tau2:.3f}, tau = {np.sqrt(tau2):.2f}, I-squared = {I2:.0%}")

# %%
# Figure: Cochran's Q as areas.
gap = (y - fixed) / s
fig, ax = plt.subplots(figsize=(7, 2.9))
x = np.cumsum([0, 2.7, 1.8, 1.3, 1.9])
for i, (site, g) in enumerate(zip(studies.site, gap)):
    ax.add_patch(plt.Rectangle((x[i], 0 if g > 0 else g), abs(g), abs(g), facecolor=BLUE if g > 0 else ORANGE,
                               alpha=0.8, edgecolor="white"))
    ax.text(x[i] + abs(g) / 2, g + (0.12 if g > 0 else -0.12), f"{g:.2f}² = {g * g:.1f}" if g > 0 else f"(−{-g:.2f})² = {g * g:.1f}", ha="center",
            va="bottom" if g > 0 else "top", fontsize=8.5, color=INK)
    ax.text(x[i] + abs(g) / 2, -0.12 if g > 0 else 0.12, f"site {site}", ha="center",
            va="top" if g > 0 else "bottom", fontsize=9, color=MUTED)
expected = np.sqrt((k - 1) / k)
ax.add_patch(plt.Rectangle((10.7, 0), expected, expected, facecolor="none", edgecolor=INK, lw=1.2, ls="--"))
ax.text(10.7 + expected / 2, expected + 0.12, "0.8", ha="center", va="bottom", fontsize=8.5, color=INK)
ax.text(10.7 + expected / 2, -0.12, "average if one\neffect for all", ha="center", va="top", fontsize=8.5, color=MUTED)
ax.axhline(0, color=INK, lw=0.8)
ax.set_aspect("equal")
ax.set_xlim(-0.3, 12.4)
ax.set_ylim(-2.7, 2.8)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_yticks([-2, -1, 0, 1, 2])
ax.set_ylabel("gap from the pooled\nestimate, in own se")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Random effects: the mean of a distribution of effects

# %%
w_star = 1 / (s**2 + tau2)
mu = np.sum(w_star * y) / w_star.sum()
mu_se = 1 / np.sqrt(w_star.sum())
t_crit = stats.t.ppf(0.975, k - 2)
pi = mu - t_crit * np.sqrt(tau2 + mu_se**2), mu + t_crit * np.sqrt(tau2 + mu_se**2)

print("share of weight, fixed :", np.round(w / w.sum(), 2))
print("share of weight, random:", np.round(w_star / w_star.sum(), 2))
print(f"random-effects mean {mu:.3f}, se {mu_se:.3f}, "
      f"95% interval {mu - 1.96 * mu_se:.2f} to {mu + 1.96 * mu_se:.2f}")
print(f"95% prediction interval {pi[0]:.2f} to {pi[1]:.2f}")

ma = sp.meta_analysis(studies.est, studies.se, labels=studies.site.tolist(), method="DL")
print(f"\nsp.meta_analysis: fixed {ma.fixed_estimate:.3f} (se {ma.fixed_se:.3f}), "
      f"random {ma.random_estimate:.3f} (se {ma.random_se:.3f})")
print(f"                  Q {ma.q:.2f}, tau-squared {ma.tau2:.3f}, I-squared {ma.i2:.0%}, "
      f"prediction interval {ma.prediction_interval[0]:.2f} to {ma.prediction_interval[1]:.2f}")

# %%
# Figure: Forest plot of the five site trials.
fig, ax = plt.subplots(figsize=(7, 3.3))
for i, r in studies.iterrows():
    yy = len(studies) + 2.4 - i
    ax.plot([r.est - 1.96 * r.se, r.est + 1.96 * r.se], [yy, yy], color=INK, lw=1.2)
    ax.scatter(r.est, yy, marker="s", s=260 * w[i] / w.max(), color=BLUE, zorder=3)
    ax.text(-0.12, yy, f"Site {r.site}", ha="right", va="center", color=INK)
for yy, name, m, lo, hi, colour in [
        (1.9, "Fixed effect", fixed, fixed - 1.96 * fixed_se, fixed + 1.96 * fixed_se, INK),
        (1.0, "Random effects", mu, mu - 1.96 * mu_se, mu + 1.96 * mu_se, ORANGE)]:
    ax.plot([lo, hi], [yy, yy], color=colour, lw=1.6)
    ax.scatter(m, yy, marker="D", s=70, color=colour, zorder=3)
    ax.text(-0.12, yy, name, ha="right", va="center", color=colour)
ax.plot(pi, [0.1, 0.1], color=GREEN, lw=4, solid_capstyle="butt")
ax.text(-0.12, 0.1, "Prediction interval", ha="right", va="center", color=GREEN)
ax.axvline(0, color="#bbbbbb", lw=0.8)
ax.axhline(2.5, color="#dddddd", lw=0.8)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlim(-1.35, 3.6)
ax.set_xticks([0, 1, 2, 3])
ax.set_ylim(-0.4, 7.9)
ax.set_xlabel("effect on earnings, thousand dollars")
fig.tight_layout()
plt.show()

# %%
cov_rng = np.random.default_rng(2906)
hits = np.zeros(3)
for _ in range(1000):
    theta = cov_rng.normal(1.5, 0.5, 11)                 # ten studied sites and a new one
    s_i = cov_rng.uniform(0.15, 0.35, 10)
    m = sp.meta_analysis(cov_rng.normal(theta[:10], s_i), s_i)
    (lo, hi), (plo, phi) = m.ci, m.prediction_interval
    hits += [lo <= 1.5 <= hi, lo <= theta[10] <= hi, plo <= theta[10] <= phi]
for label, h in zip(["confidence interval contains the mean of the distribution",
                     "confidence interval contains the new site's true effect",
                     "prediction interval contains the new site's true effect"], hits):
    print(f"{label:<58}: {h / 1000:.0%}")

# %% [markdown]
# ### Meta-regression: transport at the level of studies

# %%
mr = sp.meta_regression(studies.est, studies.se, {"share_long": studies.share_long})
print(mr.summary())

new_site = mr.predict({"share_long": [register.long.mean()]})
print(f"\npredicted effect at the second region's share of {register.long.mean():.2f}: "
      f"{new_site.prediction.iloc[0]:.2f} ({new_site.conf_low.iloc[0]:.2f} to {new_site.conf_high.iloc[0]:.2f})")

# %%
# Figure: The five site estimates against the share of long-term unemployed in each site, with the meta-regression line and its 95 per cent band.
grid = np.linspace(0, 1, 50)
band = mr.predict({"share_long": grid})
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.fill_between(grid, band.conf_low, band.conf_high, color=BLUE, alpha=0.12, lw=0)
ax.plot(grid, band.prediction, color=BLUE, lw=2)
ax.plot(grid, 1 + 1.5 * grid, color=INK, lw=1, ls=":")
ax.scatter(studies.share_long, studies.est, s=220 * w / w.max(), color=BLUE, alpha=0.75, zorder=3)
for _, r in studies.iterrows():
    ax.text(r.share_long, r.est + 0.2, r.site, ha="center", color=INK, fontsize=9)
ax.scatter(register.long.mean(), truth_target, color=GREEN, s=45, zorder=4)
ax.annotate("second region:\ntrue effect", (register.long.mean(), truth_target), xytext=(0.27, 0.42),
            color=GREEN, fontsize=8.5, arrowprops=dict(arrowstyle="-", color=GREEN, lw=0.8))
ax.text(1.0, 2.62, "truth at age 40", color=INK, fontsize=8.5, ha="right")
ax.set_xlim(0, 1.02)
ax.set_ylim(0.2, 3)
ax.set_xlabel("share of long-term unemployed in the site")
ax.set_ylabel("effect, thousand dollars")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### Small studies and the studies that are missing

# %%
def literature(rng, n=1000):
    t = pd.DataFrame({"se": rng.uniform(0.05, 0.30, n)})
    t["est"] = rng.normal(0, t.se)
    t["significant"] = t.est / t.se > 1.96
    t["u"] = rng.uniform(size=n)
    return t


def pooled(t, share_null):
    pub = t[t.significant | (t.u < share_null)]
    return sp.meta_analysis(pub.est, pub.se, method="fixed"), len(pub)


trials = literature(np.random.default_rng(2909))
rows = {}
for share_null in (1.0, 0.5, 0.3, 0.1, 0.0):
    m, n_pub = pooled(trials, share_null)
    rows[share_null] = {"published": n_pub, "pooled estimate": m.estimate, "lower": m.ci[0], "upper": m.ci[1]}
pd.DataFrame(rows).T.rename_axis("share of null results published").round(3)

# %%
# Figure: A funnel plot of 1,000 simulated trials of a programme with no effect.
only_sig = trials[trials.significant]
pooled_sig = sp.meta_analysis(only_sig.est, only_sig.se, method="fixed").estimate
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.scatter(trials.est[~trials.significant], trials.se[~trials.significant], s=7, color="#b9bcc2", lw=0)
ax.scatter(only_sig.est, only_sig.se, s=16, color=BLUE, zorder=3)
ax.plot([-1.96 * 0.33, 0, 1.96 * 0.33], [0.33, 0, 0.33], color=MUTED, lw=0.8, ls="--")
ax.axvline(0, color=INK, lw=0.8)
ax.axvline(pooled_sig, color=BLUE, lw=1.4)
ax.text(pooled_sig + 0.015, 0.012, "pooled, published only", color=BLUE, fontsize=8.5, va="top")
ax.text(-0.015, 0.012, "truth", color=INK, fontsize=8.5, ha="right", va="top")
ax.text(-0.82, 0.05, "grey: not published", color=MUTED, fontsize=8.5)
ax.set_ylim(0.33, 0)
ax.set_xlim(-0.85, 0.85)
ax.set_xlabel("estimated effect, standard deviations")
ax.set_ylabel("standard error")
fig.tight_layout()
plt.show()

# %%
rep_rng, rows = np.random.default_rng(2910), {}
for share_null in (0.0, 0.1, 0.3, 1.0):
    fits = [pooled(literature(rep_rng), share_null)[0] for _ in range(200)]
    rows[share_null] = {"mean pooled estimate": np.mean([m.estimate for m in fits]),
                        "interval above zero": np.mean([m.ci[0] > 0 for m in fits]),
                        "Egger rejects at 5%": np.mean([m.egger_test()["p_value"] < 0.05 for m in fits]),
                        "mean after trim and fill": np.mean([m.trim_and_fill().estimate for m in fits])}
print(pd.DataFrame(rows).T.rename_axis("share_null").round(3).to_string())

# %% [markdown]
# ## In StatsPAI, Stata and R

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# (stack[["s", "a", "y", "long", "age"]].rename(columns={"long": "longterm"})     # long is a Stata type name
#  .to_stata("transport_stack.dta", write_index=False))
# studies[["site", "share_long", "est", "se"]].to_stata("site_trials.dta", write_index=False)
# ```

# %% [markdown]
# ### Transport by weighting

# %%
tw = sp.transport.weights(trial, register, features=["long", "age"], treatment="a", outcome="y", truncate=None)
print(f"transported effect {tw.effect_transported:.4f}, se {tw.se_transported:.4f}, "
      f"effective sample size {tw.ess:.1f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use transport_stack, clear
# logit s longterm age
# predict p, pr
# generate w = (1 - p) / p if s == 1
# regress y a [pweight = w] if s == 1
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
#
# d <- as.data.frame(read_dta("transport_stack.dta"))
# p <- fitted(glm(s ~ longterm + age, data = d, family = binomial))
# d$w <- (1 - p) / p
# feols(y ~ a, data = subset(d, s == 1), weights = ~w, vcov = "HC1")
# ```

# %% [markdown]
# ### Meta-analysis and meta-regression

# %%
ma = sp.meta_analysis(studies.est, studies.se, labels=studies.site.tolist(), method="DL")
print(ma.summary())
print(sp.meta_regression(studies.est, studies.se, {"share_long": studies.share_long}).tidy().round(4).to_string())

# %% [markdown]
# *Stata:*
#
# ```stata
# use site_trials, clear
# meta set est se, studylabel(site) random(dlaird)
# meta summarize, fixed
# meta summarize, predinterval
# meta forestplot
# meta regress share_long
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(metafor)
#
# sites <- as.data.frame(read_dta("site_trials.dta"))
# pooled <- rma(yi = est, sei = se, data = sites, method = "DL", slab = site)
# pooled
# predict(pooled, predtype = "riley")
# rma(yi = est, sei = se, mods = ~ share_long, data = sites, method = "DL")
# ```

# %% [markdown]
# ## Asking the agent, and where agents go wrong: treating a trial estimate as universal

# %%
boot_se = np.std(boot, ddof=1)
answers = pd.DataFrame({
    "effect per person": [est_trial, ma.random_estimate, est_iow, truth_target],
    "lower": [est_trial - 1.96 * se_trial, ma.ci[0], est_iow - 1.96 * boot_se, np.nan],
    "upper": [est_trial + 1.96 * se_trial, ma.ci[1], est_iow + 1.96 * boot_se, np.nan],
}, index=["the trial's estimate", "pooled mean of five site trials",
          "trial transported to the register", "truth (known only in a simulation)"])
answers["total, million dollars"] = answers["effect per person"] * len(register) / 1000
answers.round(2)

# %%
print(textwrap.fill(
    f"The trial estimates that the programme raised earnings by {est_trial:.2f} thousand dollars "
    f"(95% interval {est_trial - 1.96 * se_trial:.2f} to {est_trial + 1.96 * se_trial:.2f}) among the "
    f"{len(trial):,} volunteers who took part, {trial.long.mean():.0%} of whom were long-term unemployed. "
    f"The second region's job seekers are older and {register.long.mean():.0%} are long-term unemployed. "
    f"Reweighting the trial to that region's age and unemployment mix gives {est_iow:.2f} "
    f"({est_iow - 1.96 * boot_se:.2f} to {est_iow + 1.96 * boot_se:.2f}); standardization gives "
    f"{std_target:.2f}. The weighted estimate rests on the information of about {ess:,.0f} participants. "
    f"It assumes that age and length of unemployment are the only effect modifiers that differ between "
    f"the two groups. Motivation to take part was not measured in either file; if volunteers gain more "
    f"than others, the effect in the second region is lower than {est_iow:.2f}.", 76))

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: a trial of 200 and a target of 100
#
# A drug for high blood pressure is tested in a randomized trial of 200
# patients. Among the 150 with severe hypertension it lowers systolic pressure
# by 12 mmHg on average, and among the 50 with mild hypertension by 4. A
# health insurer wants the average effect among its own members with
# hypertension, of whom 40 per cent are severe. Assume severity is the only
# effect modifier that differs between the two groups.
#
# \(a\) Compute the average effect in the trial and in the insurer's
# population. (b) Take 100 members with the insurer's mix. Compute the inverse
# odds weight of a severe and of a mild participant, and check that the
# weighted trial reproduces your answer. (c) Compute the effective sample size
# of the weighted trial. Which participants does the transported estimate now
# rest on?

# %% [markdown]
# ### Does the trial's average carry over?
#
# A randomized trial of a job training programme finds an average effect on
# earnings of 1,700 dollars. For each case below, say whether that average can
# be used for the target as it stands, whether it can be repaired with the
# transport formula and the data described, or whether it cannot be repaired,
# and name the condition involved.
#
# (a) Participants earned much less before the trial than people in the
# target. Earlier earnings strongly predict later earnings. Within the trial,
# the effect is the same at every level of earlier earnings.
#
# (b) The programme does twice as much for people without a school-leaving
# certificate. Forty per cent of the participants lack one, and so do 40 per
# cent of the target.
#
# (c) The programme raises everyone's earnings by 10 per cent. People in the
# target earn twice as much as the participants.
#
# (d) The trial enrolled people aged 18 to 40. A third of the target is older
# than 40. Age is in both files.
#
# (e) In the trial the courses were taught by instructors from the firm that
# designed the programme. In the target they will be taught by local staff
# after two days of preparation.

# %% [markdown]
# ### By hand: three trials and a fourth site
#
# Three trials of one programme report effects of 1.0, 2.0 and 3.0 thousand
# dollars with standard errors of 0.5, 0.5 and 1.0. (a) Compute the
# fixed-effect estimate and its standard error. (b) Compute $Q$,
# $\hat\tau^2$ and $I^2$. (c) Compute the random-effects mean, its standard
# error and its 95 per cent confidence interval. (d) Compute the 95 per cent
# prediction interval; the 97.5th percentile of a $t$ distribution with one
# degree of freedom is 12.71. What can a ministry say about a fourth site?

# %%
three = sp.meta_analysis([1.0, 2.0, 3.0], [0.5, 0.5, 1.0], method="DL")
print(f"fixed {three.fixed_estimate:.2f} (se {three.fixed_se:.2f}); Q {three.q:.2f}, "
      f"tau-squared {three.tau2:.3f}, I-squared {three.i2:.0%}")
print(f"random {three.random_estimate:.2f} (se {three.random_se:.2f}), interval {three.ci[0]:.2f} to {three.ci[1]:.2f}; "
      f"prediction interval {three.prediction_interval[0]:.1f} to {three.prediction_interval[1]:.1f}")

# %% [markdown]
# ### Compute: leave a modifier out
#
# The chapter transported the trial to the second region with weights built
# from `long` and `age`. Repeat the transport with `sp.transport.weights` and
# `truncate=None` for three sets of features: both, `long` alone and `age`
# alone. For each, report the weighted share of long-term unemployed and the
# weighted mean age in the trial, the estimate, its standard error and the
# effective sample size. (a) Which rows are wrong, and by how much? (b) The
# true effect is $1 + 1.5 \times \texttt{long} - 0.05 \times (\texttt{age} -
# 40)$. Use it to predict each row's error from the covariate means the
# weighting failed to match. (c) An analyst who cannot see the truth compares
# the three rows by their standard errors and effective sample sizes. Which
# row does that favour?

# %%
leave_out = {}
for name, cols in {"long and age": ["long", "age"], "long alone": ["long"], "age alone": ["age"]}.items():
    t = sp.transport.weights(trial, register, features=cols, treatment="a", outcome="y", truncate=None)
    share_w, age_w = np.average(trial.long, weights=t.weights), np.average(trial.age, weights=t.weights)
    leave_out[name] = {
        "weighted share long": share_w, "weighted mean age": age_w,
        "estimate": t.effect_transported, "se": t.se_transported, "effective n": t.ess,
        "error": t.effect_transported - truth_target,
        "predicted error": 1.5 * (share_w - register.long.mean()) - 0.05 * (age_w - register.age.mean())}
print(f"second region: share long {register.long.mean():.3f}, mean age {register.age.mean():.1f}, "
      f"true effect {truth_target:.2f}")
pd.DataFrame(leave_out).T.round(3)


# %% [markdown]
# ### Compute: two models, one of them wrong
#
# The chapter says that the doubly robust estimators of [Section](https://brycewang-stanford.github.io/statspai-book/chapters/16-doubly-robust.html#sec-doubly-robust)
# combine standardization and weighting, and does not show one. Build it for
# the second region: average the outcome model's predicted effect over the
# register, then add the weighted difference in means of the model's residuals
# in the trial, with the inverse odds weights. Use `diff_means` for the second
# step. Compute standardization, weighting and the doubly robust estimate in
# four cases: the outcome model is the chapter's, or a wrong one with no
# interactions (`y ~ a + long + age`); the weights use `long` and `age`, or
# wrongly `long` alone as in [Exercise](https://brycewang-stanford.github.io/statspai-book/chapters/29-transport.html#exr-tr-leave-out). What does the table show, and
# what does it not protect against?

# %%
def three_estimates(outcome_formula, weight_cols):
    fit = sp.regress(outcome_formula, trial, robust="hc2")
    predicted = lambda d, arm: np.asarray(fit.predict(d.assign(a=arm)))
    w_dr = sp.transport.weights(trial, register, features=weight_cols, treatment="a", outcome="y",
                                truncate=None).weights
    model_part = (predicted(register, 1) - predicted(register, 0)).mean()
    residuals = trial.assign(y=trial.y - np.asarray(fit.predict(trial)))
    return {"standardization": model_part, "weighting": diff_means(trial, w_dr)[0],
            "doubly robust": model_part + diff_means(residuals, w_dr)[0]}


right_y, wrong_y = "y ~ a + long + age + a:long + a:age", "y ~ a + long + age"
dr_table = pd.DataFrame({
    ("right", "right"): three_estimates(right_y, ["long", "age"]),
    ("wrong", "right"): three_estimates(wrong_y, ["long", "age"]),
    ("right", "wrong"): three_estimates(right_y, ["long"]),
    ("wrong", "wrong"): three_estimates(wrong_y, ["long"]),
}).T.rename_axis(["outcome model", "participation model"])
print(f"truth in the second region: {truth_target:.2f}")
dr_table.round(2)

# %% [markdown]
# ### Compute: the part of the target the trial can speak to
#
# The chapter concludes that the NSW experiment does not speak to the PSID
# population, "or that it speaks to a described part of it that resembles the
# trial". Look for that part. Restrict the PSID sample to men who earned less
# than a cap in both 1974 and 1975, for caps of 20,000, 10,000 and 5,000
# dollars, and transport the experiment to each with `sp.transport.weights`,
# the features `covs` and `truncate=None`. Report the number of PSID men, the
# estimate, its standard error, the effective sample size and the share of
# weight on one man. (a) Is there a part of the PSID to which the experiment
# transports? (b) The restriction was chosen by looking at effective sample
# sizes. Is that the search over specifications that [Section](https://brycewang-stanford.github.io/statspai-book/chapters/31-forking-paths.html#sec-forking-paths) warns
# against?

# %%
part = {}
for cap in (np.inf, 20_000, 10_000, 5_000):
    sub = psid[(psid.re74 < cap) & (psid.re75 < cap)]
    t = sp.transport.weights(nsw, sub, features=covs, treatment="a", outcome="y", truncate=None)
    part["all" if np.isinf(cap) else f"under {cap:,}"] = {
        "PSID men": len(sub), "share of PSID": len(sub) / len(psid), "estimate": t.effect_transported,
        "se": t.se_transported, "effective n": t.ess, "weight on one man": t.weights.max() / t.weights.sum()}
pd.DataFrame(part).T.rename_axis("earnings in 1974 and 1975").round(2)

# %% [markdown]
# ### Simulation: two unbiased studies that "disagree"
#
# The chapter says that `sp.rwd_rct_concordance` overstates disagreement when
# the observational study is the noisier of the two. Measure it. Let a trial
# and an observational study both be unbiased for the same effect of 1, in the
# same population. The trial's standard error is 0.10. The observational
# study's is 0.03, 0.10 or 0.30. For each, draw 10,000 pairs of estimates and
# compute how often the observational estimate falls outside the trial's 95
# per cent interval, which is the function's criterion, and how often the gap
# exceeds 1.96 standard errors of the gap. (a) What should both rates be?
# (b) Derive the function's rate in the third case without simulating. (c) A
# literature review counts the share of observational studies that fall
# outside the interval of "their" trial. What does that share measure?

# %%
rng_cc = np.random.default_rng(2941)
se_rct, pairs, flagged = 0.10, 10_000, {}
for se_rwd in (0.03, 0.10, 0.30):
    rct_draws, rwd_draws = rng_cc.normal(1, se_rct, pairs), rng_cc.normal(1, se_rwd, pairs)
    outside = [not sp.rwd_rct_concordance(rct_estimate=t, rct_se=se_rct, rwd_estimate=o).rwd_inside_rct_ci
               for t, o in zip(rct_draws, rwd_draws)]
    flagged[se_rwd] = {
        "outside the trial's interval": np.mean(outside),
        "gap beyond 1.96 se of the gap": np.mean(np.abs(rwd_draws - rct_draws) > 1.96 * np.hypot(se_rct, se_rwd)),
        "the first rate, from the normal distribution": 2 * stats.norm.sf(1.96 * se_rct / np.hypot(se_rct, se_rwd))}
pd.DataFrame(flagged).T.rename_axis("se of the observational study").round(3)

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent the table of five site trials, the first region's
# trial and the second region's register, and ask what the programme would add
# to earnings in the second region. It returns this.
#
# > I pooled the five site trials with `sp.meta_analysis`. The effect of the
# > programme is 1.48 thousand dollars (95% CI 1.14 to 1.83). Heterogeneity is
# > moderate (I² = 61%), and Egger's test finds no publication bias (p =
# > 0.61). As a check I transported the first region's trial to the register
# > with `sp.transport.generalize`. Weighting on age and length of
# > unemployment gave 1.11 but cost two thirds of the sample, so I weighted on
# > length of unemployment alone, which is more stable: 1.38 (SE 0.12), in
# > line with the pooled estimate. For 10,000 job seekers the programme will
# > add about 14 million dollars a year (95% CI 11.4 to 18.3 million).
#
# Find five problems. Then write the instruction you would have given at the
# start to prevent them.

# %%
by_long = sp.transport.generalize(trial, register, features=["long"], treatment="a", outcome="y")
print(f"generalize, long alone: {by_long.effect_transported:.2f} (se {by_long.se_transported:.2f}), "
      f"effective sample size {by_long.ess:,.0f}")
print(f"generalize, long and age: {clipped.effect_transported:.2f}, effective sample size {clipped.ess:,.0f}")
egger = ma.egger_test()
print(f"Egger's test on five trials: p = {egger['p_value']:.2f}, {egger['df']} degrees of freedom")
print(f"prediction interval for a new site: {ma.prediction_interval[0]:.2f} to {ma.prediction_interval[1]:.2f}; "
      f"truth in the second region {truth_target:.2f}")
