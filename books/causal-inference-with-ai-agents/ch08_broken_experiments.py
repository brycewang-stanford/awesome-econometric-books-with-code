# %% [markdown]
# # Chapter 8. When Experiments Break: Noncompliance, Attrition and Interference
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [When Experiments Break: Noncompliance, Attrition and Interference](https://brycewang-stanford.github.io/statspai-book/chapters/08-broken-experiments.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/08-broken-experiments.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import pandas as pd
# import statspai as sp
#
# url = "https://github.com/scunning1975/mixtape/raw/master/thornton_hiv.dta"
# df = pd.read_stata(url).dropna(subset=["got", "any"])
# df = df[df["site"] == 3]         # Rumphi; any = offered, got = learned status
# found = df["numcond"].notna().groupby(df["any"]).mean()
# print(f"followed up: {found[0]:.0%} without the offer, {found[1]:.0%} with it")
# seen = df.dropna(subset=["numcond"])                  # numcond = condoms bought
# itt = sp.regress("numcond ~ any", seen, robust="hc1")
# iv = sp.ivreg("numcond ~ (got ~ any)", seen, robust="hc1")
# for name, fit, x in [("offer", itt, "any"), ("learning", iv, "got")]:
#     low, high = fit.conf_int().loc[x]
#     print(f"{name:9s}{fit.params[x]:.2f}  ({low:.2f} to {high:.2f})")
# ```

# %%
import warnings
from pathlib import Path
from urllib.request import urlretrieve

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
# ## The question: does learning your HIV status change behaviour?

# %%
URL = "https://github.com/scunning1975/mixtape/raw/master/thornton_hiv.dta"
local = Path("thornton_hiv.dta")
if not local.exists():                         # download once, then work offline
    urlretrieve(URL, local)
full = pd.read_stata(local)

df = full.dropna(subset=["got", "any"]).copy()
df["district"] = df["site"].map({1: "Mchinji", 2: "Balaka", 3: "Rumphi"})
df = df[df["district"] != "Mchinji"]           # no follow-up survey there
df["any"] = df["any"].astype(int)
df["got"] = df["got"].astype(int)
df["followed"] = df["numcond"].notna().astype(int)

ru = df[df["district"] == "Rumphi"].copy()
print(f"Balaka and Rumphi: {len(df)} people, {df['followed'].sum()} followed up")
print(f"Rumphi           : {len(ru)} people, {ru['followed'].sum()} followed up")

# %% [markdown]
# ## The design: an encouragement that not everyone takes up

# %%
followed = ru[ru["followed"] == 1]
take_up = followed.groupby("any")["got"].agg(["mean", "size"])
take_up.index = ["no incentive", "incentive"]
take_up.columns = ["share who learned status", "people"]
take_up.round(3)

# %%
p1 = followed.loc[followed["any"] == 1, "got"].mean()
p0 = followed.loc[followed["any"] == 0, "got"].mean()
print(f"always-takers: {p0:.3f}   (collect without an incentive)")
print(f"never-takers : {1 - p1:.3f}   (do not collect with one)")
print(f"compliers    : {p1 - p0:.3f}   (the difference)")

# %% [markdown]
# ### How the shares are read off the two arms

# %%
# Figure: Take-up in the two arms in Rumphi, among people followed up.
fig, ax = plt.subplots(figsize=(7, 2.9))
for row, (arm, share, colour) in enumerate([("no incentive", p0, ORANGE),
                                            ("incentive", p1, BLUE)]):
    ax.barh(row, share, color=colour, edgecolor="white", lw=2)
    ax.barh(row, 1 - share, left=share, color=colour, alpha=0.22,
            edgecolor="white", lw=2)
    ax.text(share / 2, row, f"learned status\n{share:.2f}", ha="center",
            va="center", color="white", fontsize=8.5)
    ax.text((1 + share) / 2, row, f"did not\n{1 - share:.2f}", ha="center",
            va="center", color=INK, fontsize=8.5)
for edge in (p0, p1):
    ax.plot([edge, edge], [-0.45, 1.75], color=INK, lw=1, ls=":")
for centre, name, share in [(p0 / 2, "always-takers", p0),
                            ((p0 + p1) / 2, "compliers", p1 - p0),
                            ((1 + p1) / 2, "never-takers", 1 - p1)]:
    ax.text(centre, 1.95, f"{name}\n{share:.2f}", ha="center", va="center",
            fontsize=9, color=INK)
ax.set_yticks([0, 1])
ax.set_yticklabels(["no incentive", "incentive"])
ax.set_ylim(-0.5, 2.3)
ax.set_xlim(0, 1)
ax.set_xlabel("share of the arm")
ax.spines["left"].set_visible(False)
ax.tick_params(left=False)
fig.tight_layout()
plt.show()

# %%
print(f"of those who collected with an incentive, always-takers: {p0 / p1:.3f}")
print(f"                                          compliers    : {(p1 - p0) / p1:.3f}")

# %% [markdown]
# ## Doing it by hand: intention-to-treat, the Wald ratio and the complier average effect

# %% [markdown]
# ### Three comparisons, one of them wrong

# %%
y, z, d = (followed[c].to_numpy() for c in ("numcond", "any", "got"))

itt_y = y[z == 1].mean() - y[z == 0].mean()
itt_d = d[z == 1].mean() - d[z == 0].mean()
as_treated = y[d == 1].mean() - y[d == 0].mean()

print(f"ITT on condoms bought, by offer     : {itt_y:.4f}")
print(f"ITT on learning status, by offer    : {itt_d:.4f}")
print(f"Wald ratio                          : {itt_y / itt_d:.4f}")
print(f"as-treated: learned vs did not learn: {as_treated:.4f}")

# %% [markdown]
# ### Why dividing works: ten people

# %%
ten = pd.DataFrame({
    "type": ["always"] * 3 + ["complier"] * 4 + ["never"] * 3,
    "D(0)": [1, 1, 1, 0, 0, 0, 0, 0, 0, 0],
    "D(1)": [1, 1, 1, 1, 1, 1, 1, 0, 0, 0],
    "Y(0)": [3, 2, 4, 1, 0, 1, 2, 0, 1, 0],
    "Y(1)": [3, 2, 5, 2, 1, 3, 2, 3, 1, 3],
}, index=pd.RangeIndex(1, 11, name="person"))
ten["bought if not offered"] = np.where(ten["D(0)"] == 1, ten["Y(1)"], ten["Y(0)"])
ten["bought if offered"] = np.where(ten["D(1)"] == 1, ten["Y(1)"], ten["Y(0)"])
ten["effect of the offer"] = ten["bought if offered"] - ten["bought if not offered"]
ten

# %%
ten_itt = ten["effect of the offer"].mean()
ten_first = (ten["D(1)"] - ten["D(0)"]).mean()
ten_effect = ten["Y(1)"] - ten["Y(0)"]

print(f"average bought if nobody is offered : {ten['bought if not offered'].mean():.1f}")
print(f"average bought if everyone is offered: {ten['bought if offered'].mean():.1f}")
print(f"ITT on condoms bought                : {ten_itt:.1f}")
print(f"ITT on learning status (first stage) : {ten_first:.1f}")
print(f"Wald ratio                           : {ten_itt / ten_first:.2f}")
print()
print("average effect of learning one's status, by type:")
print(ten_effect.groupby(ten["type"]).mean().round(2).to_string())
print(f"all ten people: {ten_effect.mean():.2f}")

# %%
# Figure: The effect of the offer on each of the ten people.
fig, ax = plt.subplots(figsize=(7, 3.1))
type_colour = {"always": MUTED, "complier": BLUE, "never": "#c9c9c9"}
ax.bar(ten.index, ten["effect of the offer"], width=0.62,
       color=ten["type"].map(type_colour))
zero = ten["effect of the offer"] == 0
ax.scatter(ten.index[zero], np.zeros(zero.sum()), marker="_", s=420, lw=3,
           color=ten["type"][zero].map(type_colour), zorder=3)
ax.plot([0.55, 10.45], [ten_itt, ten_itt], color=ORANGE, lw=1.8, ls="--")
ax.text(0.55, ten_itt + 0.07, "ITT: 4 / 10 = 0.4",
        ha="left", color=ORANGE, fontsize=9)
ax.plot([3.55, 7.45], [1.0, 1.0], color=INK, lw=1.8)
ax.text(7.6, 1.0, "complier average effect:\n4 condoms over 4 compliers = 1.0",
        va="center", color=INK, fontsize=9)
for centre, name in [(2, "always-takers"), (5.5, "compliers"), (9, "never-takers")]:
    ax.text(centre, 2.2, name, ha="center", fontsize=9, color=INK)
for edge in (3.5, 7.5):
    ax.axvline(edge, color="#bbbbbb", lw=0.8, ls=":")
ax.set_xticks(ten.index)
ax.set_xlim(0.4, 10.6)
ax.set_ylim(-0.12, 2.4)
ax.set_ylabel("effect of the offer\n(condoms bought)")
ax.set_xlabel("person")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### When the offer has an effect of its own

# %%
direct = 0.5
ten_itt_direct = (ten["effect of the offer"] + direct).mean()
print(f"ITT with a direct effect of {direct}: {ten_itt_direct:.2f}")
print(f"first stage                    : {ten_first:.2f}")
print(f"Wald ratio                     : {ten_itt_direct / ten_first:.2f}")
print(f"true complier effect           : {ten_effect[ten['type'] == 'complier'].mean():.2f}")

# %%
for delta in (-0.05, 0.0, 0.05):
    print(f"direct effect of the offer {delta:+.2f}  ->  "
          f"effect among compliers {(itt_y - delta) / itt_d:+.3f}")

# %% [markdown]
# ### What each comparison gets, when the truth is known

# %%
rng = np.random.default_rng(2026)
n = 100_000
kind = rng.choice(["always", "complier", "never"], n, p=[0.35, 0.45, 0.20])
offer = rng.binomial(1, 0.5, n)
learned = np.where(kind == "always", 1, np.where(kind == "never", 0, offer))

baseline = np.select([kind == "always", kind == "complier"], [2.0, 0.8], 0.3)
bought = baseline + 1.0 * learned + rng.normal(0, 1, n)

sim = pd.DataFrame({"y": bought, "z": offer, "d": learned, "kind": kind})
itt = sim.y[sim.z == 1].mean() - sim.y[sim.z == 0].mean()
first = sim.d[sim.z == 1].mean() - sim.d[sim.z == 0].mean()

comparisons = pd.Series({
    "truth: effect of learning status": 1.0,
    "Wald ratio (CACE)": itt / first,
    "ITT (effect of the offer)": itt,
    "as-treated: D = 1 vs D = 0": sim.y[sim.d == 1].mean() - sim.y[sim.d == 0].mean(),
    "per-protocol: (Z=1, D=1) vs (Z=0, D=0)":
        sim.y[(sim.z == 1) & (sim.d == 1)].mean()
        - sim.y[(sim.z == 0) & (sim.d == 0)].mean(),
})
comparisons.round(3).to_frame("estimate")

# %%
# Figure: Four comparisons in the simulated experiment against the true effect of learning one's status.
fig, ax = plt.subplots(figsize=(7, 2.7))
shown = comparisons.iloc[1:][::-1]
bar_colours = [ORANGE, ORANGE, MUTED, BLUE]
ax.barh(range(len(shown)), shown.to_numpy(), color=bar_colours, height=0.62)
for i, value in enumerate(shown):
    ax.text(value + 0.03, i, f"{value:.2f}", va="center", color=INK, fontsize=9)
ax.axvline(1.0, color=INK, lw=1.2, ls="--")
ax.text(0.97, len(shown) - 0.42, "truth: 1.0", ha="right", color=INK, fontsize=9)
ax.set_yticks(range(len(shown)))
ax.set_yticklabels(shown.index)
ax.set_ylim(-0.6, len(shown) - 0.2)
ax.set_xlim(0, 2.3)
ax.set_xlabel("estimate (condoms bought)")
fig.tight_layout()
plt.show()

# %%
sides = {
    "ITT": [("offered", sim.z == 1), ("not offered", sim.z == 0)],
    "as-treated": [("learned", sim.d == 1), ("did not learn", sim.d == 0)],
    "per-protocol": [("offered and learned", (sim.z == 1) & (sim.d == 1)),
                     ("not offered, did not learn", (sim.z == 0) & (sim.d == 0))],
}
mix = pd.DataFrame({
    (name, side): sim.kind[mask].value_counts(normalize=True)
    for name, pair in sides.items() for side, mask in pair
}).T.fillna(0)[["always", "complier", "never"]]
mix["baseline purchases"] = [baseline[mask.to_numpy()].mean()
                             for pair in sides.values() for _, mask in pair]
mix.round(2)

# %%
for name in sides:
    one, other = mix.loc[name, "baseline purchases"]
    print(f"{name:<13} gap in baseline purchases: {one - other:.2f}")

# %%
# Figure: Who is compared with whom.
fig, axes = plt.subplots(3, 1, figsize=(7, 4.3), sharex=True)
for ax, name in zip(axes, sides):
    block = mix.loc[name]
    for row, side in enumerate(block.index[::-1]):
        left = 0
        for k, colour in zip(["always", "complier", "never"], [MUTED, BLUE, "#c9c9c9"]):
            width = block.loc[side, k]
            ax.barh(row, width, left=left, color=colour, edgecolor="white", lw=2)
            if width > 0.08:
                label = {"always": "always-takers", "complier": "compliers",
                         "never": "never-takers"}[k]
                gap = " " if width > 0.3 else "\n"
                ax.text(left + width / 2, row, f"{label}{gap}{width:.2f}", ha="center",
                        va="center", fontsize=8.5,
                        color="white" if k != "never" else INK)
            left += width
    ax.set_yticks([0, 1])
    ax.set_yticklabels(block.index[::-1])
    ax.set_title(name, loc="left", fontsize=10, color=INK)
    ax.set_xlim(0, 1)
    ax.spines["left"].set_visible(False)
    ax.tick_params(left=False)
axes[-1].set_xlabel("share of the group")
fig.tight_layout()
plt.show()

# %%
# Figure: Who is in each cell of the simulated experiment.
shares = {"always": 0.35, "complier": 0.45, "never": 0.20}
fig, ax = plt.subplots(figsize=(8, 2.8))
for row, (arm, treated) in enumerate([("no offer", ["always"]),
                                      ("offer", ["always", "complier"])]):
    left = 0
    for k, colour in zip(["always", "complier", "never"], [MUTED, BLUE, "#c9c9c9"]):
        ax.barh(row, shares[k], left=left, color=colour, edgecolor="white", lw=2)
        took = "learned" if k in treated else "did not learn"
        ax.text(left + shares[k] / 2, row, f"{k}-taker\n{took}".replace("complier-taker", "complier"),
                ha="center", va="center", fontsize=8.5,
                color="white" if k != "never" else INK)
        left += shares[k]
ax.set_yticks([0, 1])
ax.set_yticklabels(["no offer", "offer"])
ax.set_xlabel("share of the population")
ax.set_xlim(0, 1)
ax.spines["left"].set_visible(False)
ax.tick_params(left=False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### When the first stage is small

# %%
rng_weak = np.random.default_rng(404)

def wald_draws(share_compliers, experiments=2_000, size=500):
    """Wald ratio and first-stage F in repeated experiments of 500 people."""
    u = rng_weak.uniform(size=(experiments, size))
    zz = rng_weak.binomial(1, 0.5, (experiments, size))
    always = u < 0.25
    complier = (u >= 0.25) & (u < 0.25 + share_compliers)
    dd = (always | (complier & (zz == 1))).astype(float)
    yy = (np.select([always, complier], [2.0, 0.8], 0.3) + dd
          + rng_weak.normal(0, 1, (experiments, size)))
    n1 = zz.sum(axis=1)
    n0 = size - n1
    d1, d0 = (dd * zz).sum(axis=1) / n1, (dd * (1 - zz)).sum(axis=1) / n0
    itt_draws = (yy * zz).sum(axis=1) / n1 - (yy * (1 - zz)).sum(axis=1) / n0
    f_stat = (d1 - d0) ** 2 / (d1 * (1 - d1) / n1 + d0 * (1 - d0) / n0)
    with np.errstate(divide="ignore"):       # a first stage of exactly zero
        ratio = itt_draws / (d1 - d0)        # gives an infinite ratio
    return ratio, f_stat

weak = {}
rows = {}
for share in (0.45, 0.05):
    ratio, f_stat = wald_draws(share)
    weak[share] = ratio
    rows[f"{share:.0%} compliers"] = {
        "median Wald ratio": np.median(ratio),
        "2.5th percentile": np.percentile(ratio, 2.5),
        "97.5th percentile": np.percentile(ratio, 97.5),
        "share within 0.5 of the truth": np.mean(np.abs(ratio - 1) < 0.5),
        "share with the wrong sign": np.mean(ratio < 0),
        "median first-stage F": np.median(f_stat),
    }
pd.DataFrame(rows).round(2)

# %%
# Figure: The Wald ratio in 2,000 repeated experiments of 500 people, with a strong first stage and a weak one.
fig, axes = plt.subplots(1, 2, figsize=(7, 3), sharex=True)
edges = np.arange(-6, 8.01, 0.25)
for ax, share in zip(axes, (0.45, 0.05)):
    ax.hist(np.clip(weak[share], -5.99, 7.99), bins=edges, color=BLUE)
    ax.axvline(1.0, color=ORANGE, lw=1.5)
    ax.set_title(f"{share:.0%} compliers", loc="left", fontsize=10, color=INK)
    ax.set_xlabel("Wald ratio in one experiment")
axes[0].set_ylabel("experiments out of 2,000")
axes[0].text(1.25, axes[0].get_ylim()[1] * 0.93, "truth: 1.0", color=ORANGE, fontsize=9)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.ivreg and sp.lee_bounds; ivregress and leebounds; feols

# %% [markdown]
# ### The complier average effect

# %%
stage1 = sp.regress("got ~ any", followed)
fitted = stage1.params["Intercept"] + stage1.params["any"] * followed["any"]
print("fitted values of the first stage:",
      ", ".join(f"{v:.3f}" for v in sorted(fitted.unique())))

stage2 = sp.regress("numcond ~ fitted", followed.assign(fitted=fitted))
print(f"second-stage slope: {stage2.params['fitted']:.7f}")
print(f"Wald ratio        : {itt_y / itt_d:.7f}")

# %%
iv = sp.ivreg("numcond ~ (got ~ any)", followed, robust="hc1")
print(f"effect of learning status on condoms bought: {iv.params['got']:.7f}")
print(f"standard error                             : {iv.std_errors['got']:.7f}")
ci = iv.conf_int().loc["got"]
print(f"95% interval                               : {ci.iloc[0]:.4f} to {ci.iloc[1]:.4f}")
print(f"first-stage F                              : "
      f"{iv.diagnostics['First-stage F (got)']:.3f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use thornton_hiv, clear
# keep if site == 3 & !missing(got, any)
# generate followed = !missing(numcond)
# ivregress 2sls numcond (got = any) if followed, vce(robust) small
# estat firststage
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
#
# th <- read_dta("thornton_hiv.dta")
# ru <- subset(th, site == 3 & !is.na(got) & !is.na(any))
# iv <- feols(numcond ~ 1 | got ~ any, data = ru, vcov = "HC1")
# summary(iv)
# fitstat(iv, ~ ivwald1)
# ```

# %%
se_itt = np.sqrt(y[z == 1].var(ddof=1) / (z == 1).sum()
                 + y[z == 0].var(ddof=1) / (z == 0).sum())
print(f"standard error of the ITT          : {se_itt:.4f}")
print(f"divided by the first stage         : {se_itt / itt_d:.4f}")
print(f"standard error from sp.ivreg       : {iv.std_errors['got']:.4f}")
print(f"ITT / its standard error           : {itt_y / se_itt:.2f}")
print(f"CACE / its standard error          : {iv.params['got'] / iv.std_errors['got']:.2f}")

# %%
both = df[df["followed"] == 1].copy()
both["rumphi"] = (both["district"] == "Rumphi").astype(int)
iv2 = sp.ivreg("numcond ~ (got ~ any) + rumphi", both, robust="hc1")
print(f"both districts, n = {int(iv2.nobs)}: {iv2.params['got']:.4f}   "
      f"se {iv2.std_errors['got']:.4f}")

# %% [markdown]
# ### Attrition

# %%
att = sp.attrition_test(ru, "any", "followed", correction=False)
print(f"lost to follow-up, incentive   : {att.treat_rate:.3f}")
print(f"lost to follow-up, no incentive: {att.control_rate:.3f}")
print(f"chi2 = {att.diff_test_stat:.4f}, p = {att.diff_p_value:.4f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# tabulate any followed, row chi2
# ```

# %% [markdown]
# *R:*
#
# ```r
# ru$followed <- as.integer(!is.na(ru$numcond))
# tab <- table(any = ru$any, followed = ru$followed)
# round(prop.table(tab, margin = 1), 4)
# chisq.test(tab, correct = FALSE)
# ```

# %%
from scipy.stats import norm

rng_att = np.random.default_rng(808)
m = 200_000
a_offer = rng_att.binomial(1, 0.5, m)
a_taste = rng_att.normal(0, 1, m)              # what a person buys anyway
a_y = 1.0 + a_taste + 0.5 * a_offer + rng_att.normal(0, 1, m)
a_coin = rng_att.uniform(size=m)

stay = {
    "nobody lost":
        np.ones(m, dtype=bool),
    "lost at random, 25% in both arms":
        a_coin < 0.75,
    "low buyers lost, 25% in both arms":
        a_taste > norm.ppf(0.25),
    "incentive keeps 10% more, at random":
        a_coin < 0.70 + 0.10 * a_offer,
    "incentive keeps 10% more, low buyers":
        a_taste > np.where(a_offer == 1, norm.ppf(0.20), norm.ppf(0.30)),
}
attrition_cases = pd.DataFrame({
    name: {
        "followed up, no incentive": keep[a_offer == 0].mean(),
        "followed up, incentive": keep[a_offer == 1].mean(),
        "difference in means": a_y[keep & (a_offer == 1)].mean()
                               - a_y[keep & (a_offer == 0)].mean(),
    } for name, keep in stay.items()
}).T
attrition_cases.round(3)

# %%
# Figure: The difference in means among people followed up, under five patterns of loss.
fig, ax = plt.subplots(figsize=(7, 2.9))
estimates = attrition_cases["difference in means"][::-1]
ax.barh(range(5), estimates.to_numpy(), height=0.62,
        color=[ORANGE] + [BLUE] * 4)
for i, value in enumerate(estimates):
    ax.text(value + 0.008, i, f"{value:.2f}", va="center", color=INK, fontsize=9)
ax.axvline(0.5, color=INK, lw=1.2, ls="--")
ax.text(0.49, 4.52, "truth: 0.5", ha="right", color=INK, fontsize=9)
ax.set_yticks(range(5))
ax.set_yticklabels(estimates.index)
ax.set_ylim(-0.6, 4.85)
ax.set_xlim(0, 0.62)
ax.set_xlabel("difference in means among those followed up")
fig.tight_layout()
plt.show()

# %%
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    lee = sp.lee_bounds(ru, y="numcond", treat="any", selection="followed",
                        trimming="exact")
info = lee.model_info
print(f"share trimmed from the incentive arm: {info['trimming_fraction']:.4f}")
print(f"bounds, people followed up either way: {info['lower_bound']:.4f} to {info['upper_bound']:.4f}")
print(f"ITT ignoring attrition: {itt_y:.4f}")


# %% [markdown]
# *Stata:*
#
# ```stata
# * community command: ssc install leebounds
# leebounds numcond any, select(followed)
# ```

# %% [markdown]
# *R:*
#
# ```r
# # trim the arm with the higher follow-up rate by its excess share
# rate <- tapply(ru$followed, ru$any, mean)
# p <- (rate["1"] - rate["0"]) / rate["1"]
#
# y1 <- sort(ru$numcond[ru$any == 1 & ru$followed == 1])
# y0 <- ru$numcond[ru$any == 0 & ru$followed == 1]
# k <- round(p * length(y1))  # people to trim
# c(trimmed = k, share = unname(p))
# c(lower = mean(head(y1, -k)) - mean(y0), upper = mean(tail(y1, -k)) - mean(y0))
# ```

# %%
def trimmed_mean(values, share, side):
    """Mean after removing a share of the observations from one end."""
    v = np.sort(values)
    if side == "top":
        v = v[::-1]
    people = share * len(v)                  # need not be a whole number
    weight = np.ones(len(v))
    weight[:int(people)] = 0
    weight[int(people)] = 1 - (people - int(people))
    return np.average(v, weights=weight)

kept1 = ru.loc[ru["any"] == 1, "followed"].mean()
kept0 = ru.loc[ru["any"] == 0, "followed"].mean()
trim = (kept1 - kept0) / kept1
y_incentive = followed.loc[followed["any"] == 1, "numcond"].to_numpy()
y_none_mean = followed.loc[followed["any"] == 0, "numcond"].mean()

print(f"share to trim: {trim:.4f}, or {trim * len(y_incentive):.1f} of {len(y_incentive)} people")
print(f"lower bound, trimming the top   : "
      f"{trimmed_mean(y_incentive, trim, 'top') - y_none_mean:.4f}")
print(f"upper bound, trimming the bottom: "
      f"{trimmed_mean(y_incentive, trim, 'bottom') - y_none_mean:.4f}")
print(f"people in the incentive arm who bought any condoms: {(y_incentive > 0).sum()}")
print(f"mean in the arm with no incentive: {y_none_mean:.4f}")

# %%
# Figure: Lee bounds as trimming, in the simulation where the incentive keeps extra low buyers.
keep_low = stay["incentive keeps 10% more, low buyers"]
sim_y1 = a_y[keep_low & (a_offer == 1)]
sim_y0_mean = a_y[keep_low & (a_offer == 0)].mean()
sim_trim = 1 - keep_low[a_offer == 0].mean() / keep_low[a_offer == 1].mean()
sim_bounds = {side: trimmed_mean(sim_y1, sim_trim, side) - sim_y0_mean
              for side in ("top", "bottom")}

fig, axes = plt.subplots(1, 2, figsize=(7, 3.2), sharex=True, sharey=True)
edges = np.linspace(-4, 7, 56)
panels = [("top", "Remove the top: lower bound", sim_y1 <= np.quantile(sim_y1, 1 - sim_trim)),
          ("bottom", "Remove the bottom: upper bound", sim_y1 >= np.quantile(sim_y1, sim_trim))]
for ax, (side, title, kept) in zip(axes, panels):
    ax.hist([sim_y1[kept], sim_y1[~kept]], bins=edges, stacked=True,
            color=[BLUE, "#c9c9c9"])
    trimmed = sim_y1[kept].mean()
    top = ax.get_ylim()[1]
    ax.axvline(sim_y0_mean, color=ORANGE, lw=1.6)
    ax.axvline(trimmed, color=INK, lw=1.6, ls="--")
    ax.set_title(f"{title} {sim_bounds[side]:.2f}", loc="left", fontsize=10, color=INK)
    ax.set_xlabel("condoms bought (simulated)")
axes[0].set_ylabel("people followed up,\nincentive arm")
axes[0].text(-4.3, top * 0.95, "orange: mean,\nno incentive\n\ndashed:\ntrimmed mean",
             fontsize=8, color=INK, va="top")
axes[0].set_xlim(-4.5, 7.5)
axes[0].text(4.1, top * 0.25, "removed", fontsize=8.5, color=MUTED)
axes[1].text(-3.6, top * 0.25, "removed", fontsize=8.5, color=MUTED)
fig.tight_layout()
plt.show()

print(f"share trimmed: {sim_trim:.3f}")
print(f"difference in means among those followed up: {sim_y1.mean() - sim_y0_mean:.3f}")
print(f"bounds: {sim_bounds['top']:.3f} to {sim_bounds['bottom']:.3f}   (truth 0.5)")

# %% [markdown]
# ### Interference

# %%
spill = sp.spillover(ru.dropna(subset=["villnum"]), y="got", treat="any",
                     cluster="villnum", n_bootstrap=500, random_state=2026)
info = spill.model_info
print(f"own incentive (direct)                       : "
      f"{info['direct_effect']:.3f}  se {info['direct_se']:.3f}")
print(f"more of the village with incentives (spillover): "
      f"{info['spillover_effect']:.3f}  se {info['spillover_se']:.3f}")

# %%
rng_sat = np.random.default_rng(909)
n_villages, village_size = 400, 40
share_treated = rng_sat.permutation(np.repeat([0.0, 0.25, 0.5, 0.75], n_villages // 4))

order = rng_sat.uniform(size=(n_villages, village_size)).argsort(axis=1)
own = (order < (share_treated * village_size)[:, None]).astype(int)
chance = 0.20 + 0.40 * own + 0.20 * share_treated[:, None]
collected = rng_sat.binomial(1, chance)

villages = pd.DataFrame({
    "village": np.repeat(np.arange(n_villages), village_size),
    "share treated": np.repeat(share_treated, village_size),
    "own incentive": own.ravel(),
    "collected": collected.ravel(),
})
cells = (villages.groupby(["share treated", "own incentive"])["collected"].mean()
         .unstack().rename(columns={0: "no incentive", 1: "incentive"}))
cells["difference"] = cells["incentive"] - cells["no incentive"]
cells.round(3)

# %%
# Figure: A two-stage design in a simulation with a known spillover.
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.plot(cells.index, cells["no incentive"], "o-", color=ORANGE, lw=2)
ax.plot(cells.index, cells["incentive"], "o-", color=BLUE, lw=2)
ax.text(0.77, cells["incentive"].iloc[-1], "own incentive", color=BLUE, va="center")
ax.text(0.77, cells["no incentive"].iloc[-1], "no incentive", color=ORANGE, va="center")
pure = cells["no incentive"].iloc[0]
ax.axhline(pure, color=MUTED, lw=1, ls=":")
ax.text(0.25, pure - 0.045, "villages with nobody treated", color=MUTED, fontsize=9)
ax.annotate("", xy=(0.5, cells.loc[0.5, "incentive"]), xytext=(0.5, cells.loc[0.5, "no incentive"]),
            arrowprops=dict(arrowstyle="<->", color=INK))
ax.text(0.515, cells.loc[0.5, ["incentive", "no incentive"]].mean(), "direct effect",
        color=INK, fontsize=9, va="center")
ax.annotate("", xy=(0.75, cells.loc[0.75, "no incentive"]), xytext=(0.75, pure),
            arrowprops=dict(arrowstyle="<->", color=INK))
ax.text(0.735, (cells.loc[0.75, "no incentive"] + pure) / 2, "spillover", color=INK,
        fontsize=9, va="center", ha="right")
ax.set_xticks([0, 0.25, 0.5, 0.75])
ax.set_xlim(-0.04, 0.95)
ax.set_ylim(0, 0.85)
ax.set_xlabel("share of the village offered an incentive")
ax.set_ylabel("share who collected")
fig.tight_layout()
plt.show()

# %%
at75 = cells.loc[0.75]
print(f"individual comparison within villages at 75%   : {at75['difference']:.2f}")
print(f"spillover: no incentive at 75% vs untouched     : {at75['no incentive'] - pure:.2f}")
print(f"total: own incentive at 75% vs untouched        : {at75['incentive'] - pure:.2f}")

village_rate = 0.75 * at75["incentive"] + 0.25 * at75["no incentive"]
print(f"change in a village's collection rate, actual   : {village_rate - pure:.2f}")
print(f"change predicted from the individual comparison : {0.75 * at75['difference']:.2f}")

# %% [markdown]
# ## Asking the agent, and where agents go wrong: per-protocol comparisons and dropped attriters

# %%
flow = pd.DataFrame({
    "randomized": ru.groupby("any").size(),
    "learned status": ru.groupby("any")["got"].sum(),
    "followed up": ru.groupby("any")["followed"].sum(),
    "analysed": followed.groupby("any").size(),
})
flow.index = ["no incentive", "incentive"]
flow["share followed up"] = (flow["followed up"] / flow["randomized"]).round(3)
flow

# %% [markdown]
# ## Where this returns in observational data: instrumental variables, selection bias and spillovers

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: a training offer
#
# A job-training programme is offered by lottery to half of 2,000 applicants.
# Some of those offered do not attend, and some of those not offered find a
# place through another door. Weekly earnings a year later, in dollars:
#
# |             | attended: share | attended: mean earnings | did not attend: share | did not attend: mean earnings |
# |-------------|---:|---:|---:|---:|
# | offered     | 0.60 | 230 | 0.40 | 175 |
# | not offered | 0.10 | 290 | 0.90 | 190 |
#
# \(a\) Give the shares of always-takers, never-takers and compliers. (b)
# Compute the ITT on earnings, the Wald ratio and the as-treated comparison.
# (c) The table also gives the mean earnings of always-takers and of
# never-takers directly. Which cells are they? Use them to work out the mean
# earnings of compliers with training and without it, and check that the
# difference is the Wald ratio. (d) Why is the as-treated comparison so far
# from the Wald ratio?

# %% [markdown]
# ### Which assumption fails?
#
# For each story about the Rumphi experiment, say whether it violates
# randomization of the offer, monotonicity, exclusion, or none of the three,
# and what it does to the Wald ratio as an estimate of the effect of learning
# one's status on condoms bought.
#
# \(a\) People who live far from the results centre are less likely to
# collect their result, and they also buy fewer condoms.
#
# \(b\) Some people take the offer of money as a sign that the news must be
# bad, and stay away from the centre when they would otherwise have gone.
#
# \(c\) The follow-up interviewers sold condoms at a subsidized price, and
# people who still had voucher money in the house bought more of them.
#
# \(d\) In a second study the incentive is so small that it raises collection
# from 38 to 41 per cent.

# %% [markdown]
# ### By hand: bounds for twenty people
#
# Twenty people are randomized, ten to each arm. In the treated arm eight are
# followed up, with outcomes 1, 2, 3, 4, 5, 6, 7 and 8. In the control arm
# six are followed up, with a mean outcome of 4.
#
# \(a\) Compute the difference in means among those followed up. (b) Compute
# the share to trim and the two Lee bounds. (c) State in one sentence each
# the assumption that the bounds need and the group of people they are about.
# (d) Suppose instead that six had been followed up in each arm. What would
# the bounds be, and what would that show?

# %% [markdown]
# ### By hand: a programme that moves jobs
#
# A job-placement service is tried in a two-stage design. In towns where
# nobody is offered the service, 50 per cent of job seekers find work within
# six months. In towns where half are offered it, 60 per cent of those
# offered find work, and 44 per cent of those not offered.
#
# \(a\) Compute the comparison within the half-treated towns, the spillover
# onto people not offered the service, and the effect of the service on a
# person offered it, compared with a town where nobody is. (b) By how much
# does the service raise the employment rate of a town in which half are
# offered it? What would someone predict who had only the comparison within
# towns? (c) An evaluation that randomized individuals within towns, with no
# untouched towns, reports "an effect of 16 points". What is that number?

# %% [markdown]
# ### Compute: who was lost, and the bounds for Balaka
#
# \(a\) In Rumphi (`ru`), tabulate the share followed up by `any` and `got`
# together. What does follow-up depend on? (b) The chapter says that the gap
# in follow-up is larger in Balaka. Compute the follow-up rates, the ITT
# among those followed up and the Lee bounds for Balaka, as the chapter did
# for Rumphi. (c) What can be said about the effect of the offer on condom
# purchases in Balaka?

# %%
lost_table = ru.groupby(["any", "got"])["followed"].agg(["mean", "size"])
lost_table.index = pd.MultiIndex.from_product(
    [["no incentive", "incentive"], ["did not learn status", "learned status"]])
lost_table.columns = ["share followed up", "people"]
lost_table.round(3)

# %%
ba = df[df["district"] == "Balaka"]
for name, part in (("Rumphi", ru), ("Balaka", ba)):
    seen = part[part["followed"] == 1]
    itt_part = (seen.loc[seen["any"] == 1, "numcond"].mean()
                - seen.loc[seen["any"] == 0, "numcond"].mean())
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        b = sp.lee_bounds(part, y="numcond", treat="any", selection="followed",
                          trimming="exact").model_info
    print(f"{name}: followed up {b['retention_control']:.3f} without and "
          f"{b['retention_treated']:.3f} with an incentive "
          f"({(seen['any'] == 0).sum()} and {(seen['any'] == 1).sum()} people)")
    print(f"        share trimmed {b['trimming_fraction']:.3f}, ITT {itt_part:+.3f}, "
          f"bounds {b['lower_bound']:+.3f} to {b['upper_bound']:+.3f}")

# %% [markdown]
# ### Simulation: defiers
#
# Simulate 200,000 people: 30 per cent always-takers, 30 per cent compliers,
# 10 per cent defiers and 30 per cent never-takers, with a fair coin for the
# offer. The outcome is $1 + \tau_i D_i$ plus standard normal noise, where the
# effect $\tau_i$ is 1 for always-takers and never-takers. Compute the first
# stage, the ITT and the Wald ratio in four cases: no defiers (their 10 per
# cent added to the never-takers) with an effect of 1 for compliers; defiers
# present, with an effect of 1 for compliers and for defiers; then with an
# effect of 3 for defiers; then 4.
#
# \(a\) In which cases does the Wald ratio equal the effect on compliers?
# (b) Every person in the fourth case gains from the treatment. What does the
# Wald ratio say? (c) Derive the formula for the Wald ratio with defiers and
# check it against the simulation. (d) Can the data reveal the defiers?

# %%
rng_def = np.random.default_rng(801)
n_def = 200_000


def wald_with_defiers(effect_defier, share_defier=0.10):
    kind_ = rng_def.choice(["always", "complier", "defier", "never"], n_def,
                           p=[0.30, 0.30, share_defier, 0.40 - share_defier])
    z_ = rng_def.binomial(1, 0.5, n_def)
    d_ = np.select([kind_ == "always", kind_ == "complier", kind_ == "defier"],
                   [1, z_, 1 - z_], 0)
    effect_ = np.where(kind_ == "defier", effect_defier, 1.0)
    y_ = 1.0 + effect_ * d_ + rng_def.normal(0, 1, n_def)
    itt_ = y_[z_ == 1].mean() - y_[z_ == 0].mean()
    first_ = d_[z_ == 1].mean() - d_[z_ == 0].mean()
    return {"first stage": first_, "ITT": itt_, "Wald ratio": itt_ / first_}


pd.DataFrame({
    "no defiers": wald_with_defiers(1.0, share_defier=0.0),
    "10% defiers, their effect 1": wald_with_defiers(1.0),
    "10% defiers, their effect 3": wald_with_defiers(3.0),
    "10% defiers, their effect 4": wald_with_defiers(4.0),
}).T.round(3)

# %% [markdown]
# ### Compute: equal attrition, biased comparison
#
# The checklist says that equal follow-up rates do not prove that the same
# kind of people were lost. Build the case in the chapter's attrition
# simulation (`a_offer`, `a_taste`, `a_y`, true effect 0.5). Without the
# incentive, the 30 per cent of people with the lowest `a_taste` are lost.
# With it, the lowest 20 per cent are lost and so are the highest 10 per
# cent, who take the money and move to town.
#
# \(a\) Compute the follow-up rates, the test of differential attrition, the
# difference in means among those followed up and the Lee bounds. (b) Which
# assumption of the bounds has failed? (c) What could an analyst do who
# suspects this?

# %%
keep_swap = np.where(a_offer == 1,
                     (a_taste > norm.ppf(0.20)) & (a_taste < norm.ppf(0.90)),
                     a_taste > norm.ppf(0.30))
swap = pd.DataFrame({"y": np.where(keep_swap, a_y, np.nan), "offer": a_offer,
                     "followed": keep_swap.astype(int)})

att_swap = sp.attrition_test(swap, "offer", "followed", correction=False)
lee_swap = sp.lee_bounds(swap, y="y", treat="offer", selection="followed",
                         trimming="exact", se_method="analytic").model_info
seen_swap = swap[swap["followed"] == 1]
print(f"followed up: {1 - att_swap.control_rate:.3f} without and "
      f"{1 - att_swap.treat_rate:.3f} with an incentive, p = {att_swap.diff_p_value:.2f}")
print(f"difference in means among those followed up: "
      f"{seen_swap.loc[seen_swap.offer == 1, 'y'].mean() - seen_swap.loc[seen_swap.offer == 0, 'y'].mean():.3f}"
      f"   (truth 0.5)")
print(f"share trimmed {lee_swap['trimming_fraction']:.4f}, "
      f"bounds {lee_swap['lower_bound']:.3f} to {lee_swap['upper_bound']:.3f}")
print("mean taste of those followed up, by arm:",
      pd.Series(a_taste[keep_swap]).groupby(a_offer[keep_swap]).mean().round(3).tolist())

# %% [markdown]
# ### Compute: which treatment goes in the denominator?
#
# Return to the Colombian voucher lottery of angrist2002vouchers. Angrist
# keeps the data on his archive at MIT. The cell below loads the 1,147
# applicants of the 1995 Bogotá lottery who were interviewed three years
# later: `vouch0` is 1 for lottery winners, `finish8` is 1 for pupils who had
# finished eighth grade, and `usngsch` is 1 for pupils who were *using* a
# scholarship in the year of the survey.

# %%
VOUCHERS = Path("colombia_vouchers.dta")
if not VOUCHERS.exists():                       # download once, then work offline
    archive = "https://economics.mit.edu/sites/default/files/inline-files/aerdat4.sas7bdat"
    urlretrieve(archive, "aerdat4.sas7bdat")
    raw = pd.read_sas("aerdat4.sas7bdat").rename(columns=str.lower)
    raw.loc[raw.tab3smpl == 1, ["bog95smp", "vouch0", "finish8", "usngsch"]].to_stata(VOUCHERS, write_index=False)
    Path("aerdat4.sas7bdat").unlink()
lottery = pd.read_stata(VOUCHERS).query("bog95smp == 1")
print(f"{len(lottery):,} applicants, {int(lottery.vouch0.sum())} of them winners")

# %% [markdown]
# \(a\) Estimate the effect of winning on finishing eighth grade, with a
# standard error. (b) Compare the pupils who were using a scholarship with
# those who were not. Why is the gap so large? (c) Divide the effect of
# winning by its effect on `usngsch`. Table 7 of the paper, shown in this
# chapter, reports 0.151. Which number is nearer to the effect of a
# scholarship, and which assumption does yours break? (d) By the paper's
# Table 3, winning raised the share who had *ever* used a scholarship from
# 0.243 by 0.672. What does the Wald ratio become?

# %%
win = sp.regress("finish8 ~ vouch0", lottery, robust="hc1")
using = sp.regress("usngsch ~ vouch0", lottery, robust="hc1")
wald_now = sp.ivreg("finish8 ~ (usngsch ~ vouch0)", lottery, robust="hc1")
print(f"winning, finished 8th grade:  {win.params['vouch0']:.3f} (se {win.std_errors['vouch0']:.3f})")
print(f"winning, using a scholarship: {using.params['vouch0']:.3f} (se {using.std_errors['vouch0']:.3f})")
print(f"Wald ratio, use this year:    {wald_now.params['usngsch']:.3f} (se {wald_now.std_errors['usngsch']:.3f})")
print(f"Wald ratio, ever used:        {win.params['vouch0'] / 0.672:.3f}")
lottery.groupby(["vouch0", "usngsch"]).finish8.agg(["mean", "size"]).round(3).T

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent for "the effect of learning one's HIV status on
# condom purchases in Rumphi", and it returns this.
#
# > Thornton's study is a randomized experiment, so there is no confounding.
# > I regressed `numcond` on `got` with robust standard errors: learning
# > one's status changes purchases by -0.26 condoms (SE 0.15, p = 0.08,
# > N = 753). To make sure the estimate reflects the protocol, I then kept
# > only participants who followed their assignment (N = 562), which gives
# > -0.33. The two estimates agree, so the result is robust: learning one's
# > HIV status reduces condom purchases by about a third of a condom.
#
# Find five problems. Then write the instruction you would have given at the
# start.

# %%
as_treated_fit = sp.regress("numcond ~ got", followed, robust="hc1")
protocol = followed[followed["any"] == followed["got"]]
protocol_fit = sp.regress("numcond ~ got", protocol, robust="hc1")
print(f"as-treated  : {as_treated_fit.params['got']:.3f}  se {as_treated_fit.std_errors['got']:.3f}"
      f"  n = {len(followed)}")
print(f"per-protocol: {protocol_fit.params['got']:.3f}  se {protocol_fit.std_errors['got']:.3f}"
      f"  n = {len(protocol)}")
print(f"2SLS        : {iv.params['got']:.3f}  se {iv.std_errors['got']:.3f}"
      f"  n = {len(followed)}, of {len(ru)} randomized")
