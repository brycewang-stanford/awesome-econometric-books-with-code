# %% [markdown]
# # Chapter 15. The Propensity Score: Matching and Weighting
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [The Propensity Score: Matching and Weighting](https://brycewang-stanford.github.io/statspai-book/chapters/15-propensity-score.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/15-propensity-score.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# men = sp.load_dataset("nsw_dw", simulated=False)   # the default is simulated
# men["u74"], men["u75"] = 1 * (men.re74 == 0), 1 * (men.re75 == 0)  # no earnings
# simple = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]
# richer = simple + ["u74", "u75"] + [f"I({v}**2)" for v in ["age", "education", "re74", "re75"]]
# for name, x in [("simple", simple), ("richer", richer)]:
#     fit = sp.ipw(men, y="re78", treat="treat", covariates=x,
#                  estimand="ATT", se_method="sandwich")
#     print(f"{name}: {fit.estimate:,.0f} dollars (SE {fit.se:.0f}), "
#           f"comparison group worth {fit.model_info['ess_control']:.0f} people")
# ```

# %%
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN = "#2a9d6f"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## The question: did job training raise earnings?

# %%
panel = sp.load_dataset("lalonde_panel")
earnings = (panel.pivot(index="id", columns="year", values="re")
            .rename(columns={1975: "re75", 1978: "re78"}))
people = panel[panel.year == 1975].drop(columns=["year", "re"]).merge(earnings, on="id")

def prepare(rows, treat):
    """Add the treatment column and the transformed covariates."""
    d = rows.assign(treat=treat)
    d["re74k"], d["re75k"] = d.re74 / 1000, d.re75 / 1000          # thousands of dollars
    d["u74"], d["u75"] = (d.re74 == 0).astype(int), (d.re75 == 0).astype(int)
    for v in ["age", "educ", "re74k", "re75k"]:
        d[v + "2"] = d[v] ** 2
    return d

nsw = people[(people["sample"] == 1) & (people.dwincl == 1)]
trained = prepare(nsw[nsw.treated == 1], 1)
controls = prepare(nsw[nsw.treated == 0], 0)          # the randomized controls
psid = prepare(people[people["sample"] == 3], 0)

experiment = sp.regress("re78 ~ treat", pd.concat([trained, controls]), robust="hc2")
benchmark, benchmark_se = experiment.params["treat"], experiment.std_errors["treat"]
obs = pd.concat([trained, psid], ignore_index=True)   # the observational study

print(f"simulated data: {panel.attrs['simulated']}")
print(f"experiment           : {benchmark:8,.0f} dollars (standard error {benchmark_se:,.0f})")
print(f"trained minus PSID   : {trained.re78.mean() - psid.re78.mean():8,.0f} dollars")

# %%
x8 = ["age", "educ", "black", "hisp", "married", "nodegree", "re74k", "re75k"]
obs.groupby("treat")[x8 + ["u75"]].mean().round(2).T.rename(columns={0: "PSID", 1: "trained"})

# %% [markdown]
# ## The target trial: a stratified experiment with unknown assignment probabilities

# %% [markdown]
# ### What we would do if we knew the probabilities

# %%
toy = pd.DataFrame({
    "group": ["no job last year"] * 8 + ["had a job"] * 12,
    "p_train": [0.5] * 8 + [1 / 6] * 12,
    "treat": [1, 1, 1, 1, 0, 0, 0, 0] + [1, 1] + [0] * 10,
    "earnings": [6, 4, 7, 3, 3, 5, 2, 2] + [15, 13] + [11, 13, 12, 14, 10, 12, 13, 11, 12, 12],
})
toy.groupby(["group", "treat"], sort=False).earnings.agg(["size", "mean"])

# %%
t, c = toy[toy.treat == 1], toy[toy.treat == 0]
crude = t.earnings.mean() - c.earnings.mean()

# stratify: the effect within each group, averaged over where the trained are
within = toy.groupby("group").apply(
    lambda g: g.earnings[g.treat == 1].mean() - g.earnings[g.treat == 0].mean())
share_trained = t.group.value_counts(normalize=True)
stratified = (within * share_trained).sum()

# weight: each untrained man counts p / (1 - p) times
w = c.p_train / (1 - c.p_train)
weighted = t.earnings.mean() - np.average(c.earnings, weights=w)

print(f"crude {crude:.2f}   stratified {stratified:.2f}   weighted {weighted:.2f}   truth 2.00")
print(f"weights: {w.iloc[0]:.1f} for an untrained man with no job, {w.iloc[-1]:.1f} for one who had a job")

# %%
# Figure: What the weights do to the twenty men.
pp_rows = [("trained", toy[toy.treat == 1], False),
           ("not trained, as they are", toy[toy.treat == 0], False),
           ("not trained, weighted", toy[toy.treat == 0], True)]

fig, ax = plt.subplots(figsize=(8, 3.1))
for pp_i, (pp_name, pp_d, pp_weighted) in enumerate(pp_rows):
    pp_wt = (pp_d.p_train / (1 - pp_d.p_train)).to_numpy() if pp_weighted else np.ones(len(pp_d))
    pp_had_job = (pp_d.group == "had a job").to_numpy()
    ax.scatter(np.arange(len(pp_d)) + 0.6 * pp_had_job, np.full(len(pp_d), 2 - pp_i), s=330 * pp_wt,
               color=np.where(pp_had_job, ORANGE, BLUE), edgecolor="white", linewidth=1.2, zorder=3)
    ax.text(15.4, 2 - pp_i, f"{pp_wt[~pp_had_job].sum():.0f} to {pp_wt[pp_had_job].sum():.0f};  "
            f"mean earnings {np.average(pp_d.earnings, weights=pp_wt):.2f}", va="center", fontsize=9, color=INK)
ax.text(1.5, 2.55, "no job last year", color=BLUE, fontsize=9, ha="center")
ax.text(5.1, 2.55, "had a job", color=ORANGE, fontsize=9, ha="center")
ax.set_yticks([2, 1, 0])
ax.set_yticklabels([r[0] for r in pp_rows])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.set_xticks([])
ax.set_xlim(-0.8, 23.5)
ax.set_ylim(-0.6, 2.9)
for side in ["left", "bottom"]:
    ax.spines[side].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### One number is enough

# %%
# Figure: Two kinds of men with different covariates and the same propensity score, 0.25.
kinds = pd.DataFrame({"kind": ["young, no degree", "older, degree"], "men": [400, 600], "score": [0.25, 0.25]})
kinds["trained"] = kinds.men * kinds.score
kinds["not trained"] = kinds.men - kinds.trained

fig, ax = plt.subplots(figsize=(8, 2.6))
for i, col in enumerate(["trained", "not trained"]):
    left = 0
    for (_, k), colour in zip(kinds.iterrows(), [BLUE, ORANGE]):
        share = k[col] / kinds[col].sum()
        ax.barh(1 - i, share, left=left, color=colour, edgecolor="white", height=0.55)
        ax.text(left + share / 2, 1 - i, f"{k.kind}\n{k[col]:.0f} men, {100 * share:.0f}%",
                ha="center", va="center", color="white", fontsize=8.5)
        left += share
ax.set_yticks([1, 0])
ax.set_yticklabels(["trained (250)", "not trained (750)"])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.set_xlim(0, 1)
ax.set_xticks([])
for side in ["left", "bottom"]:
    ax.spines[side].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## What replaces randomization: unconfoundedness and overlap

# %%
x14 = x8 + ["age2", "educ2", "re74k2", "re75k2", "u74", "u75"]
scores = {"eight covariates": sp.propensity_score(obs, treatment="treat", covariates=x8),
          "with squares and zero-earnings indicators": sp.propensity_score(obs, treatment="treat", covariates=x14)}
obs["ps8"], obs["ps14"] = scores.values()

summary = pd.DataFrame({
    name: {"PSID: median score": s[obs.treat == 0].median(),
           "PSID: share below 0.01": (s[obs.treat == 0] < 0.01).mean(),
           "PSID: number above 0.5": (s[obs.treat == 0] > 0.5).sum(),
           "trained: median score": s[obs.treat == 1].median(),
           "trained: number above 0.9": (s[obs.treat == 1] > 0.9).sum()}
    for name, s in scores.items()})
summary.round(4)


# %%
# Figure: Estimated propensity scores of the 185 trained men (up) and the 2,490 PSID respondents (down), from the model with eight covariates.
def logit_scale(p):
    return np.log(p / (1 - p))

fig, ax = plt.subplots(figsize=(8, 3.6))
edges = np.linspace(-16, 4, 51)
up, _ = np.histogram(logit_scale(obs.ps8[obs.treat == 1]), bins=edges)
down, _ = np.histogram(logit_scale(obs.ps8[obs.treat == 0]).clip(-16, 4), bins=edges)
ax.bar(edges[:-1], np.sqrt(up), width=np.diff(edges), align="edge", color=BLUE, edgecolor="white", linewidth=0.5)
ax.bar(edges[:-1], -np.sqrt(down), width=np.diff(edges), align="edge", color=ORANGE, edgecolor="white", linewidth=0.5)
ax.axhline(0, color=INK, lw=0.8)
ticks = [1e-6, 1e-4, 0.01, 0.1, 0.5, 0.9, 0.98]
ax.set_xticks([logit_scale(p) for p in ticks])
ax.set_xticklabels(["0.000001", "0.0001", "0.01", "0.1", "0.5", "0.9", "0.98"])
counts = [10, 50, 150]
ax.set_yticks([np.sqrt(v) for v in counts[:2]] + [0] + [-np.sqrt(v) for v in counts])
ax.set_yticklabels([10, 50, 0, 10, 50, 150])
ax.text(-15.5, 5, "trained", color=BLUE, fontsize=9)
ax.text(-15.5, -11, "PSID", color=ORANGE, fontsize=9)
ax.set_xlabel("estimated probability of being in the trained group")
ax.set_ylabel("men")
fig.tight_layout()
plt.show()


# %% [markdown]
# ## Doing it by hand: the propensity score, stratification and inverse probability weights

# %% [markdown]
# ### Stratification

# %%
def stratify(d, score, blocks=5):
    cuts = np.quantile(d.loc[d.treat == 1, score], np.linspace(0, 1, blocks + 1))
    cuts[0], cuts[-1] = 0, 1
    block = pd.cut(d[score], cuts, labels=False, include_lowest=True)
    out = d.groupby(block).apply(lambda g: pd.Series({
        "score from": g[score].min(), "to": g[score].max(),
        "trained": (g.treat == 1).sum(), "PSID": (g.treat == 0).sum(),
        "difference in re78": g.re78[g.treat == 1].mean() - g.re78[g.treat == 0].mean(),
        "difference in re75k": g.re75k[g.treat == 1].mean() - g.re75k[g.treat == 0].mean()}))
    return out

blocks8 = stratify(obs, "ps8")
att_strata = np.average(blocks8["difference in re78"], weights=blocks8.trained)
print(blocks8.round(3).to_string())
print(f"\nstratified estimate of the ATT: {att_strata:,.0f} dollars")

# %%
# Figure: The five blocks of the eight-covariate score.
fig, axes = plt.subplots(1, 2, figsize=(8, 3.3))
bk_x = np.arange(len(blocks8))
axes[0].bar(bk_x - 0.2, blocks8.trained, width=0.4, color=BLUE)
axes[0].bar(bk_x + 0.2, blocks8.PSID, width=0.4, color=ORANGE)
for bk_i, bk_r in blocks8.iterrows():
    axes[0].text(bk_i - 0.2, bk_r.trained * 1.15, f"{bk_r.trained:.0f}", ha="center", fontsize=8.5, color=BLUE)
    axes[0].text(bk_i + 0.2, bk_r.PSID * 1.15, f"{bk_r.PSID:,.0f}", ha="center", fontsize=8.5, color=ORANGE)
    bk_gap = bk_r["difference in re75k"]
    axes[1].text(bk_i, bk_gap - 0.9 if bk_gap < -0.5 else 0.4, f"{bk_gap:.1f}", ha="center", fontsize=8.5, color=INK)
axes[0].set_yscale("log")
axes[0].set_ylim(1, 9000)
axes[0].set_ylabel("men in the block (log scale)")
axes[0].text(4.4, 3500, "trained", color=BLUE, fontsize=9, ha="right")
axes[0].text(4.4, 1700, "PSID", color=ORANGE, fontsize=9, ha="right")
axes[1].bar(bk_x, blocks8["difference in re75k"], width=0.6, color=MUTED)
axes[1].axhline(0, color=INK, lw=0.8)
axes[1].set_ylim(-17, 2)
axes[1].set_ylabel("1975 earnings, trained minus PSID\n(thousands of dollars)")
for ax in axes:
    ax.set_xticks(bk_x)
    ax.set_xticklabels([f"{a:.2f}-\n{b:.2f}" for a, b in zip(blocks8["score from"], blocks8["to"])], fontsize=8.5)
    ax.set_xlabel("block: range of the propensity score")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### Weighting

# %%
def ipw_att(d, score):
    """ATT by weighting the comparison group; returns estimate and effective sample size."""
    c = d[d.treat == 0]
    wt = c[score] / (1 - c[score])
    estimate = d.re78[d.treat == 1].mean() - np.average(c.re78, weights=wt)
    return estimate, wt.sum() ** 2 / (wt ** 2).sum(), wt

for name, score in [("eight covariates", "ps8"), ("richer model", "ps14")]:
    estimate, n_eff, wt = ipw_att(obs, score)
    top = wt.sort_values(ascending=False)
    print(f"{name:<17}: ATT {estimate:6,.0f}   effective PSID sample {n_eff:5.1f}   "
          f"largest weight is {100 * top.iloc[0] / wt.sum():4.1f}% of the total, "
          f"top ten {100 * top.iloc[:10].sum() / wt.sum():.0f}%")

# %%
# Figure: How the weight of the comparison group is distributed.
fig, ax = plt.subplots(figsize=(8, 3.3))
for (name, score), colour in zip([("eight covariates", "ps8"), ("richer model", "ps14")], [BLUE, ORANGE]):
    wt = ipw_att(obs, score)[2].sort_values(ascending=False).to_numpy()
    share = np.cumsum(wt) / wt.sum()
    ax.plot(np.arange(1, len(wt) + 1), share, color=colour, lw=2.2)
    k50 = int(np.searchsorted(share, 0.5)) + 1
    ax.scatter(k50, share[k50 - 1], color=colour, zorder=3, s=30)
    where = (k50 * 1.5, 0.42) if colour == BLUE else (1.15, 0.7)
    ax.text(*where, f"{name}: half the weight\nis on {k50} people", color=colour, fontsize=8.5, va="center")
everyone = np.arange(1, 2491)
ax.plot(everyone, everyone / 2490, color=INK, lw=0.9, ls=":")
ax.text(250, 0.2, "equal weights", color=INK, fontsize=8.5, ha="right")
ax.set_xscale("log")
ax.set_xlim(1, 2490)
ax.set_ylim(0, 1.02)
ax.set_xlabel("PSID respondents, from largest weight to smallest (log scale)")
ax.set_ylabel("share of total weight")
fig.tight_layout()
plt.show()

# %%
# Figure: Extreme weights and trimming, with the richer score.
tr_c = obs[obs.treat == 0]
tr_w = tr_c.ps14 / (1 - tr_c.ps14)
tr_rows = []
for tr_cut in [1.0, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5]:
    tr_left = tr_w[tr_c.ps14 <= tr_cut]
    tr_rows.append({"drop scores above": tr_cut, "PSID men dropped": int((tr_c.ps14 > tr_cut).sum()),
                    "trained men kept": int((obs.ps14[obs.treat == 1] <= tr_cut).sum()),
                    "effective PSID sample": tr_left.sum() ** 2 / (tr_left ** 2).sum()})
tr_table = pd.DataFrame(tr_rows)

fig, axes = plt.subplots(1, 2, figsize=(8, 3.5), gridspec_kw={"width_ratios": [1.25, 1]})
tr_e = np.linspace(0.001, 0.99, 300)
axes[0].plot(tr_e, tr_e / (1 - tr_e), color=INK, lw=0.9, ls=":", zorder=2)
axes[0].scatter(tr_c.ps14, tr_w, s=10 + 6 * tr_w, color=ORANGE, alpha=0.55, linewidth=0, zorder=3)
axes[0].axvline(0.9, color=MUTED, lw=1, ls="--")
axes[0].text(0.89, 60, "a cut-off at 0.9", color=MUTED, fontsize=8.5, ha="right")
axes[0].text(0.05, 12, "weight = e / (1 - e)", color=INK, fontsize=8.5)
axes[0].set_xlim(0, 1)
axes[0].set_ylim(0, 75)
axes[0].set_xlabel("propensity score of the PSID respondent")
axes[0].set_ylabel("weight")
axes[1].plot(tr_table["drop scores above"], tr_table["trained men kept"], color=BLUE, lw=2, marker="o", ms=4)
axes[1].plot(tr_table["drop scores above"], tr_table["effective PSID sample"], color=ORANGE, lw=2, marker="o", ms=4)
axes[1].invert_xaxis()
axes[1].set_ylim(0, 195)
axes[1].set_xlabel("drop everyone with a score above")
axes[1].set_ylabel("men")
axes[1].text(0.93, 168, "trained men kept", color=BLUE, fontsize=8.5)
axes[1].text(0.88, 38, "effective PSID sample", color=ORANGE, fontsize=8.5)
fig.tight_layout()
plt.show()
print(f"PSID men with a score above 0.9: {(tr_c.ps14 > 0.9).sum()}, holding "
      f"{100 * tr_w[tr_c.ps14 > 0.9].sum() / tr_w.sum():.0f}% of the weight")
print(tr_table.round({"effective PSID sample": 1}).to_string(index=False))


# %% [markdown]
# ### Matching

# %%
def match_att(d, score):
    """One nearest neighbour on the score, with replacement."""
    t, c = d[d.treat == 1], d[d.treat == 0]
    gap = np.abs(t[score].to_numpy()[:, None] - c[score].to_numpy()[None, :])
    nearest = gap.argmin(axis=1)
    pairs = pd.DataFrame({"score": t[score].to_numpy(), "match_score": c[score].to_numpy()[nearest],
                          "re78": t.re78.to_numpy(), "match_re78": c.re78.to_numpy()[nearest],
                          "match_id": c.id.to_numpy()[nearest]})
    return (pairs.re78 - pairs.match_re78).mean(), pairs

for name, score in [("eight covariates", "ps8"), ("richer model", "ps14")]:
    estimate, pairs = match_att(obs, score)
    used = pairs.match_id.value_counts()
    print(f"{name:<17}: ATT {estimate:6,.0f}   {len(used)} different PSID men used for 185 trained; "
          f"the most used is matched {used.iloc[0]} times; largest score gap {np.abs(pairs.score - pairs.match_score).max():.3f}")

# %%
estimate8, pairs8 = match_att(obs, "ps8")
order = np.random.default_rng(15).permutation(len(pairs8))
shown = pairs8.iloc[order].reset_index(drop=True)
times_used = shown.groupby("match_id").cumcount() + 1


# %% [markdown]
# ### Checking balance, before looking at the outcome

# %%
def smd(d, weights, covariates):
    """Standardized differences, trained minus weighted comparison group."""
    t, c = d[d.treat == 1], d[d.treat == 0]
    w_c = np.asarray(weights)[(d.treat == 0).to_numpy()]
    spread = np.sqrt((t[covariates].var() + c[covariates].var()) / 2)      # raw-sample spread
    weighted_mean = (c[covariates].mul(w_c, axis=0)).sum() / w_c.sum()
    return (t[covariates].mean() - weighted_mean) / spread

def matching_weights(d, score):
    """Weight of each row in the matched sample: how many times it was chosen."""
    counts = match_att(d, score)[1].match_id.value_counts()
    return np.where(d.treat == 1, 1.0, d.id.map(counts).fillna(0))

show = x8 + ["u74", "u75"]
ones = np.ones(len(obs))
balance = pd.DataFrame({
    "unadjusted": smd(obs, ones, show),
    "weighted, eight": smd(obs, np.where(obs.treat == 1, 1, obs.ps8 / (1 - obs.ps8)), show),
    "weighted, richer": smd(obs, np.where(obs.treat == 1, 1, obs.ps14 / (1 - obs.ps14)), show),
    "matched, eight": smd(obs, matching_weights(obs, "ps8"), show),
    "matched, richer": smd(obs, matching_weights(obs, "ps14"), show),
})
experiment_rows = pd.concat([trained, controls])
balance["the experiment"] = smd(experiment_rows, np.ones(len(experiment_rows)), show)
balance.round(2)

# %%
# Figure: Standardized differences between the trained men and each comparison group.
fig, ax = plt.subplots(figsize=(8, 4))
ypos = np.arange(len(show))[::-1]
ax.axvspan(-0.1, 0.1, color="#eeeeee", zorder=0)
ax.axvline(0, color=INK, lw=0.8)
series = [("unadjusted", "#aaaaaa", "o", "PSID, unadjusted"), ("weighted, eight", BLUE, "o", "weighted"),
          ("matched, eight", BLUE, "D", "matched"), ("the experiment", GREEN, "s", "randomized controls")]
for col, colour, marker, label in series:
    ax.scatter(balance[col], ypos, color=colour, marker=marker, s=38, zorder=3,
               facecolor="white" if marker == "D" else colour, linewidth=1.5, label=label)
ax.set_yticks(ypos)
ax.set_yticklabels(show)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlabel("standardized difference, trained minus comparison group")
ax.legend(frameon=False, fontsize=8.5, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4)
fig.tight_layout()
plt.show()
print(balance.abs().max().round(2).to_string())

# %% [markdown]
# ### The same data, six answers

# %%
by_hand = pd.DataFrame({
    "stratified, five blocks": [np.average(stratify(obs, s)["difference in re78"],
                                           weights=stratify(obs, s).trained) for s in ["ps8", "ps14"]],
    "weighted": [ipw_att(obs, s)[0] for s in ["ps8", "ps14"]],
    "matched": [match_att(obs, s)[0] for s in ["ps8", "ps14"]],
}, index=["eight covariates", "richer model"]).T
by_hand["experiment"] = benchmark
by_hand.round(0)

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.match, sp.ipw and sp.ebalance; teffects psmatch and teffects ipw; MatchIt and WeightIt

# %% [markdown]
# ### Matching

# %%
m = sp.match(obs, y="re78", treat="treat", covariates=x8, method="psm",
             se_method="abadie_imbens_2016")
print(f"ATT {m.estimate:.3f}   standard error {m.se:.4f}   "
      f"95% interval {m.ci[0]:,.0f} to {m.ci[1]:,.0f}")
info = m.model_info
print(f"matching: {info['n_matches']} neighbour, with replacement: {info['replace']}, "
      f"trained matched: {info['n_matched_treated']} of {info['n_treated']}")
print(f"largest |standardized difference| before {info['max_abs_smd_before']:.2f}, "
      f"after {info['max_abs_smd_after']:.2f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use nsw15, clear
# teffects psmatch (re78) (treat age educ black hisp married nodegree re74k re75k), atet
# tebalance summarize
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(MatchIt)
#
# obs <- as.data.frame(read_dta("nsw15.dta"))
# f <- treat ~ age + educ + black + hisp + married + nodegree + re74k + re75k
# m <- matchit(f, data = obs, method = "nearest", distance = "glm", replace = TRUE)
# round(summary(m)$sum.matched[, c("Means Treated", "Means Control", "Std. Mean Diff.")], 3)
#
# matched <- match_data(m)
# fit <- lm(re78 ~ treat, data = matched, weights = weights)
# coef(fit)["treat"]
# ```

# %% [markdown]
# ### Weighting

# %%
ipw = sp.ipw(obs, y="re78", treat="treat", covariates=x8, estimand="ATT", se_method="sandwich")
print(f"ATT {ipw.estimate:.3f}   standard error {ipw.se:.4f}   "
      f"95% interval {ipw.ci[0]:,.0f} to {ipw.ci[1]:,.0f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# teffects ipw (re78) (treat age educ black hisp married nodegree re74k re75k), atet
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# quietly logit treat age educ black hisp married nodegree re74k re75k
# predict double ps, pr
# generate double w = cond(treat == 1, 1, ps / (1 - ps))
# regress re78 treat [pweight = w], vce(robust)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(WeightIt)
#
# w <- weightit(f, data = obs, method = "glm", estimand = "ATT")
# fit_w <- lm_weightit(re78 ~ treat, data = obs, weightit = w)
# summary(fit_w)
# summary(w)$effective.sample.size
# ```

# %% [markdown]
# ### Balancing directly

# %%
eb8 = sp.ebalance(obs, y="re78", treat="treat", covariates=x8)
eb14 = sp.ebalance(obs, y="re78", treat="treat", covariates=x14)
for name, r in [("eight covariates", eb8), ("richer set", eb14)]:
    print(f"{name:<17}: ATT {r.estimate:6,.0f}   standard error {r.se:,.0f}")

# %%
w_eb, on = eb8.model_info["weights_full"], obs.treat.to_numpy() == 1
X8, pay = np.column_stack([np.ones(len(obs)), obs[x8].to_numpy(float)]), obs.re78.to_numpy()
fitted_b = np.linalg.lstsq(X8[~on], pay[~on], rcond=None)[0]
noise_b = np.random.default_rng(0).normal(0, 300, X8.shape[1])
for name, b in [("least squares", fitted_b), ("random numbers", noise_b)]:
    miss = pay - X8 @ b
    print(f"{name:<15} regression alone {miss[on].mean():6,.0f}   "
          f"with the weights {miss[on].mean() - np.average(miss[~on], weights=w_eb[~on]):6,.0f}")

# %% [markdown]
# ### Weights that need no cut-off

# %%
e8 = np.asarray(sp.propensity_score(obs, treatment="treat", covariates=x8))
is_trained = obs.treat.to_numpy() == 1
earned_75 = 1000 * obs.re75k.to_numpy()[is_trained]
overlap_rows = {}
for name, estimand, w in [("ATT weights", "ATT", np.ones(is_trained.sum())),
                          ("overlap weights", "ATO", 1 - e8[is_trained])]:
    r = sp.overlap_weights(obs, y="re78", treat="treat", covariates=x8,
                           estimand=estimand, se_method="sandwich")
    overlap_rows[name] = {"estimate": r.estimate, "standard error": r.se,
                          "effective trained": r.model_info["ess_treated"],
                          "effective PSID": r.model_info["ess_control"],
                          "earnings in 1975 of the trained, weighted": np.average(earned_75, weights=w)}
pd.DataFrame(overlap_rows).T.round(0)

# %% [markdown]
# ### Helpers

# %%
times = matching_weights(obs, "ps8").astype(int)       # 185 trained and their 185 matches,
matched_rows = obs.loc[obs.index.repeat(times)]        # a reused man appearing once per use
check_match = sp.balance_vs_randomization(matched_rows, treat="treat", covariates=x8,
                                          n_sim=1000, random_state=15)
check_exp = sp.balance_vs_randomization(experiment_rows, treat="treat", covariates=x8,
                                        n_sim=1000, random_state=15)
pd.DataFrame({"matched sample, p-value": check_match.table["actual"],
              "share of shuffles that balance better": check_match.table["share_better"],
              "experiment, p-value": check_exp.table["actual"],
              "share better ": check_exp.table["share_better"]}).loc[x8 + ["min_p"]].round(3)


# %% [markdown]
# ## Asking the agent, and where agents go wrong: matching on post-treatment variables and ignoring overlap

# %% [markdown]
# ### A covariate measured after treatment

# %%
def job_world(n=4000, seed=15):
    r = np.random.default_rng(seed)
    skill = r.normal(0, 1, n)
    a = r.binomial(1, 1 / (1 + np.exp(skill)))                    # the less skilled enrol more
    luck = r.uniform(size=n)
    job0 = (luck < 1 / (1 + np.exp(-(skill - 0.5)))).astype(int)        # employed if not trained
    job1 = (luck < 1 / (1 + np.exp(-(skill + 1.0)))).astype(int)        # employed if trained
    employed = np.where(a == 1, job1, job0)
    y = 10 + 2 * skill + 10 * employed + r.normal(0, 2, n)        # training acts through employment
    return pd.DataFrame({"y": y, "treat": a, "skill": skill, "employed": employed,
                         "effect": 10 * (job1 - job0)})

def att_weighted(d, covariates):
    e = sp.propensity_score(d, treatment="treat", covariates=covariates)
    c = d.treat == 0
    return d.y[~c].mean() - np.average(d.y[c], weights=(e / (1 - e))[c])

runs = []
for seed in range(200):
    d = job_world(seed=seed)
    runs.append({"true effect on the trained": d.effect[d.treat == 1].mean(),
                 "no adjustment": d.y[d.treat == 1].mean() - d.y[d.treat == 0].mean(),
                 "score on skill": att_weighted(d, ["skill"]),
                 "score on skill and employment": att_weighted(d, ["skill", "employed"])})
runs = pd.DataFrame(runs)
runs.agg(["mean", "std"]).round(2)

# %%
# Figure: Two hundred simulated studies in which training raises earnings only by raising employment.
true_att = runs["true effect on the trained"].mean()
fig, ax = plt.subplots(figsize=(8, 3))
edges = np.linspace(-1.5, 5, 60)
for col, colour in [("no adjustment", "#aaaaaa"), ("score on skill", BLUE), ("score on skill and employment", ORANGE)]:
    ax.hist(runs[col], bins=edges, color=colour, alpha=0.75, edgecolor="white", linewidth=0.4, label=col)
ax.axvline(true_att, color=GREEN, lw=1.8)
ax.text(true_att + 0.08, 62, "true effect", color=GREEN, fontsize=8.5)
ax.set_ylim(0, 72)
ax.legend(frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, 1.0))
ax.set_xlabel("estimated effect of training on earnings")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### An estimand the data cannot support

# %%
e = obs.ps8
w_ate = np.where(obs.treat == 1, 1 / e, 1 / (1 - e))
t_rows = (obs.treat == 1).to_numpy()
ate = (np.average(obs.re78[t_rows], weights=w_ate[t_rows])
       - np.average(obs.re78[~t_rows], weights=w_ate[~t_rows]))
wt_t = w_ate[t_rows]
print(f"'ATE' by inverse probability weighting: {ate:,.0f} dollars")
print(f"largest weight on a trained man: {wt_t.max():,.0f}; "
      f"he is {100 * wt_t.max() / wt_t.sum():.0f}% of the weighted trained group")
print(f"effective number of trained men: {wt_t.sum() ** 2 / (wt_t ** 2).sum():.1f}")

# %%
_, pairs = match_att(obs, "ps8")
gap = np.abs(pairs.score - pairs.match_score)
grid = []
for width in [0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005]:
    keep = gap <= width
    grid.append({"caliper": width, "trained kept": int(keep.sum()),
                 "estimate": (pairs.re78 - pairs.match_re78)[keep].mean(),
                 "mean score of those kept": pairs.score[keep].mean(),
                 "mean 1975 earnings of those kept": 1000 * obs.re75k[obs.treat == 1].to_numpy()[keep.to_numpy()].mean()})
grid = pd.DataFrame(grid)
print(grid.to_string(index=False, formatters={"caliper": "{:g}".format, "estimate": "{:,.0f}".format,
      "mean score of those kept": "{:.2f}".format, "mean 1975 earnings of those kept": "{:,.0f}".format}))

# %%
# Figure: Matching with and without a caliper.
_, cal_pairs = match_att(obs, "ps8")
cal_gap = np.abs(cal_pairs.score - cal_pairs.match_score).clip(lower=6e-6)
cal_band = np.select([cal_gap <= 0.002, cal_gap <= 0.01], [0, 1], default=2)

fig, ax = plt.subplots(figsize=(8, 3.5))
for cal_b, cal_colour in [(0, BLUE), (1, GREEN), (2, "#b9bdc4")]:
    ax.scatter(cal_pairs.score[cal_band == cal_b], cal_gap[cal_band == cal_b], s=16, color=cal_colour,
               linewidth=0, zorder=3)
for cal_width in [0.01, 0.002]:
    ax.axhline(cal_width, color=ORANGE, lw=1.3)
    ax.text(0.01, cal_width * 1.18, f"caliper {cal_width:g}: {(cal_gap <= cal_width).sum()} of 185 kept",
            color=ORANGE, fontsize=8.5)
ax.set_yscale("log")
ax.set_ylim(4e-6, 0.06)
ax.set_xlim(0, 1)
ax.set_xlabel("propensity score of the trained man")
ax.set_ylabel("distance to his nearest match (log scale)")
fig.tight_layout()
plt.show()
print("mean score of the trained men: refused at 0.01, "
      f"{cal_pairs.score[cal_band == 2].mean():.2f}; kept only at 0.01, {cal_pairs.score[cal_band == 1].mean():.2f}; "
      f"kept at 0.002, {cal_pairs.score[cal_band == 0].mean():.2f}")

# %% [markdown]
# ### The other errors, and a request that prevents them

# %% [markdown]
# ## Against the experimental benchmark: balance as in a trial, and the NSW experimental estimate

# %%
placebo = pd.concat([controls.assign(treat=1), psid], ignore_index=True)

def run_all(d, covariates):
    out = {}
    r = sp.match(d, y="re78", treat="treat", covariates=covariates, method="psm",
                 se_method="abadie_imbens_2016")
    out["matching"] = (r.estimate, r.se)
    r = sp.ipw(d, y="re78", treat="treat", covariates=covariates, estimand="ATT", se_method="sandwich")
    out["weighting"] = (r.estimate, r.se)
    r = sp.ebalance(d, y="re78", treat="treat", covariates=covariates)
    out["entropy balancing"] = (r.estimate, r.se)
    return out

rows = []
for who, d in [("trained", obs), ("randomized controls", placebo)]:
    for spec, covs in [("eight covariates", x8), ("richer model", x14)]:
        for method, (estimate, se) in run_all(d, covs).items():
            rows.append({"in place of the treated": who, "score model": spec, "method": method,
                         "estimate": estimate, "se": se})
results = pd.DataFrame(rows)
results.pivot(index=["method", "score model"], columns="in place of the treated",
              values=["estimate", "se"]).round(0)

# %%
# Figure: Propensity-score estimates from the PSID comparison group, with 95 per cent intervals.
fig, axes = plt.subplots(1, 2, figsize=(8, 3.6), sharey=True)
methods = ["matching", "weighting", "entropy balancing"]
for ax, who, target in [(axes[0], "trained", benchmark), (axes[1], "randomized controls", 0.0)]:
    if who == "trained":
        ax.axvspan(benchmark - 1.96 * benchmark_se, benchmark + 1.96 * benchmark_se, color=GREEN, alpha=0.13)
    ax.axvline(target, color=GREEN, lw=1.8)
    for i, method in enumerate(methods):
        for spec, offset, filled in [("eight covariates", 0.15, True), ("richer model", -0.15, False)]:
            r = results[(results["in place of the treated"] == who) & (results.method == method)
                        & (results["score model"] == spec)].iloc[0]
            yy = len(methods) - 1 - i + offset
            ax.plot([r.estimate - 1.96 * r.se, r.estimate + 1.96 * r.se], [yy, yy], color=BLUE, lw=1.8)
            ax.scatter(r.estimate, yy, s=40, zorder=3, edgecolor=BLUE, linewidth=1.6,
                       facecolor=BLUE if filled else "white")
    ax.set_yticks(range(len(methods)))
    ax.set_yticklabels(methods[::-1])
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-0.6, len(methods) - 0.4)
    ax.set_xlim(-3400, 5200)
    ax.set_xlabel("dollars of 1978 earnings")
    ax.set_title("the trained men" if who == "trained" else "placebo: the randomized controls",
                 fontsize=9.5, color=INK, loc="left")
axes[0].text(benchmark + 110, 2.45, "experiment", color=GREEN, fontsize=8.5)
axes[1].text(110, 2.45, "zero", color=GREEN, fontsize=8.5)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Balance as in a trial

# %%
summary_cols = ["unadjusted", "weighted, eight", "matched, eight", "weighted, richer",
                "matched, richer", "the experiment"]
pd.DataFrame({"largest |difference|": balance[summary_cols].abs().max(),
              "median |difference|": balance[summary_cols].abs().median(),
              "covariates beyond 0.1": (balance[summary_cols].abs() > 0.1).sum()}).round(2)

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: thirty applicants
#
# Thirty applicants to a training scheme are of three kinds, ten of each.
# The probability of being trained is known for each kind.
#
# | kind | probability | trained | not trained | mean earnings, trained | mean earnings, not trained |
# |------|------------:|--------:|------------:|-----------------------:|---------------------------:|
# | A    |         0.8 |       8 |           2 |                     10 |                          7 |
# | B    |         0.5 |       5 |           5 |                      8 |                          6 |
# | C    |         0.2 |       2 |           8 |                      6 |                          5 |
#
# \(a\) Compute the crude difference in mean earnings. (b) Give each
# untrained applicant the weight $p/(1-p)$, check that the weighted
# untrained group has the same mix of kinds as the trained, and compute the
# weighted estimate of the ATT. (c) Compute the effective sample size of the
# 15 untrained applicants. (d) Suppose kind A had a probability of 0.95 and,
# out of 20 such applicants, 19 were trained and one was not. What is that
# one person's weight, and what does it do to the effective sample size?

# %% [markdown]
# ### By hand: four matches and a caliper
#
# Four trained people and four comparison people have these propensity
# scores and outcomes.
#
# | trained | score | outcome |   | comparison | score | outcome |
# |---------|------:|--------:|---|------------|------:|--------:|
# | T1      |  0.30 |       9 |   | C1         |  0.10 |      12 |
# | T2      |  0.50 |       8 |   | C2         |  0.28 |       8 |
# | T3      |  0.55 |      10 |   | C3         |  0.52 |       7 |
# | T4      |  0.90 |       4 |   | C4         |  0.60 |       6 |
#
# \(a\) Match each trained person to the nearest comparison person, with
# replacement, and compute the estimate. (b) Repeat with a caliper of 0.05.
# (c) Which estimate is "the effect on the trained"? (d) Why is a paired
# t-test on the four differences not a valid test?

# %% [markdown]
# ### True or false?
#
# Say whether each statement is true, and correct it if not.
#
# \(a\) Two men with the same propensity score have the same covariates.
#
# \(b\) Of two score models, the one that predicts treatment better gives
# the better estimate.
#
# \(c\) After weighting, every covariate has a standardized difference
# below 0.1. So the weighted comparison is as good as a randomized
# experiment.
#
# \(d\) For the ATT, a comparison person with a score of 0.0001 is a
# problem for overlap.
#
# \(e\) If the estimated scores of the treated and the untreated barely
# overlap, a more flexible score model will fix it.

# %% [markdown]
# ### Compute: finer blocks
#
# The chapter found five blocks too coarse and said that finer blocks help.
# Rerun `stratify` on the eight-covariate score with 10, 20 and 40 blocks.
# A block may now contain no PSID respondent at all. For each number of
# blocks report how many blocks are empty in that sense and how many trained
# men are in them, the estimate from the blocks that can be used, and the
# gap in 1975 earnings within the first block. (a) Do finer blocks help? (b)
# What is the estimate from 40 blocks an estimate of? (c) Weighting, the
# limit of ever finer blocks, gave 1,759 with no trained man dropped. How
# did it avoid the empty blocks?

# %%
finer = []
for k in [5, 10, 20, 40]:
    b = stratify(obs, "ps8", blocks=k)
    usable = b.PSID > 0
    finer.append({"blocks": k, "blocks with no PSID man": int((~usable).sum()),
                  "trained men in them": int(b.trained[~usable].sum()),
                  "estimate from usable blocks": np.average(b["difference in re78"][usable], weights=b.trained[usable]),
                  "first block: PSID men": int(b.PSID.iloc[0]),
                  "first block: gap in re75k": b["difference in re75k"].iloc[0]})
pd.DataFrame(finer).set_index("blocks").round({"estimate from usable blocks": 0, "first block: gap in re75k": 1})

# %% [markdown]
# ### Compute: who carries the estimate?
#
# The chapter says that an estimate that leans on ten people is an estimate
# of those ten people's earnings. Test it. For each of the two scores,
# recompute the weighted ATT with `ipw_att` after removing the one PSID
# respondent with the largest weight, and after removing the ten with the
# largest weights. Do not refit the score. Print the 1978 earnings of the
# three with the largest weights. What do you conclude about the estimate
# of 1,759, which was 35 dollars from the experiment?

# %%
for name, score in [("eight covariates", "ps8"), ("richer model", "ps14")]:
    heaviest = ipw_att(obs, score)[2].sort_values(ascending=False).index
    print(f"{name:<17}: all {ipw_att(obs, score)[0]:6,.0f}   "
          f"without the heaviest {ipw_att(obs.drop(index=heaviest[:1]), score)[0]:6,.0f}   "
          f"without the ten heaviest {ipw_att(obs.drop(index=heaviest[:10]), score)[0]:6,.0f}   "
          f"1978 earnings of the top three: {obs.re78[heaviest[:3]].round(0).tolist()}")


# %% [markdown]
# ### Simulation: the true score against the estimated one
#
# In an experiment the probability of treatment is known. Simulate 1,000
# experiments with 400 people each: a fair coin for treatment, a covariate
# $x \sim N(0, 1)$, and an outcome $y = a + 2x + \text{noise}$, so the true
# effect is 1. Estimate the effect in each by inverse probability weighting
# twice: with the true probability, 0.5 for everyone, and with a score
# estimated by a logistic regression of treatment on $x$. (a) Before
# running it, which do you expect to be more precise? (b) Report the mean
# and standard deviation of the two estimators, and the correlation of each
# estimator's error with the chance difference in mean $x$ between the
# arms. (c) Explain.

# %%
def weighted_difference(y, a, e):
    w1, w0 = a / e, (1 - a) / (1 - e)
    return (w1 * y).sum() / w1.sum() - (w0 * y).sum() / w0.sum()

rng_known = np.random.default_rng(1506)
trials = []
for _ in range(1000):
    lab = pd.DataFrame({"x": rng_known.normal(size=400), "treat": rng_known.binomial(1, 0.5, 400)})
    lab["y"] = lab.treat + 2 * lab.x + rng_known.normal(size=400)
    fitted = np.asarray(sp.propensity_score(lab, treatment="treat", covariates=["x"]))
    trials.append({"true score, 0.5": weighted_difference(lab.y, lab.treat, 0.5),
                   "estimated score": weighted_difference(lab.y, lab.treat, fitted),
                   "gap in x": lab.x[lab.treat == 1].mean() - lab.x[lab.treat == 0].mean()})
trials = pd.DataFrame(trials)
print(trials[["true score, 0.5", "estimated score"]].agg(["mean", "std"]).round(3).to_string())
print("correlation of the estimate with the gap in x:",
      trials[["true score, 0.5", "estimated score"]].corrwith(trials["gap in x"]).round(2).to_dict())


# %% [markdown]
# ### Simulation: a variable that predicts only treatment
#
# The chapter warns that variables which predict treatment but not the
# outcome "cost precision and can amplify whatever hidden bias remains".
# Build a world of 2,000 people with a measured confounder $x$, an
# unmeasured confounder $u$, and a variable $z$ that strongly affects
# treatment and has no effect on the outcome:
# $\Pr(A = 1) = \operatorname{expit}(0.8x + 2z + 0.8u - 0.5)$ and
# $y = a + x + u + \text{noise}$. The true effect is 1. In 300 samples,
# estimate the ATT by weighting with a score on $x$ alone and with a score
# on $x$ and $z$. Report the mean and standard deviation of each estimate
# and the mean effective sample size of the comparison group. Which score
# fits treatment better, and which gives the better estimate?

# %%
def expit(v):
    return 1 / (1 + np.exp(-v))

def pushed_world(r, n=2000):
    x, z, u = r.normal(size=n), r.normal(size=n), r.normal(size=n)
    a = r.binomial(1, expit(0.8 * x + 2.0 * z + 0.8 * u - 0.5))
    return pd.DataFrame({"y": 1.0 * a + x + u + r.normal(size=n), "treat": a, "x": x, "z": z})

def att_and_size(d, covariates):
    e = np.asarray(sp.propensity_score(d, treatment="treat", covariates=covariates))
    c = (d.treat == 0).to_numpy()
    wt = (e / (1 - e))[c]
    return d.y[~c].mean() - np.average(d.y[c], weights=wt), wt.sum() ** 2 / (wt ** 2).sum()

rng_push = np.random.default_rng(1507)
pushed = []
for _ in range(300):
    d_push = pushed_world(rng_push)
    (est_x, size_x), (est_xz, size_xz) = att_and_size(d_push, ["x"]), att_and_size(d_push, ["x", "z"])
    pushed.append({("score on x", "estimate"): est_x, ("score on x", "effective sample"): size_x,
                   ("score on x and z", "estimate"): est_xz, ("score on x and z", "effective sample"): size_xz})
pushed = pd.DataFrame(pushed)
pushed.columns = pd.MultiIndex.from_tuples(pushed.columns)
pushed.agg(["mean", "std"]).round(2)

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent for "a propensity score matching estimate of the
# effect of NSW training, against the PSID". It returns this.
#
# > I fitted a logit for treatment on the eight covariates (AUC 0.98, an
# > excellent fit) and matched each trained man to his nearest PSID
# > neighbour. To ensure high-quality matches I applied a caliper of 0.001,
# > which gives 51 matched pairs. Balance is good: no covariate differs
# > significantly between the matched groups (all p > 0.05). The ATT is
# > 2,041 dollars (paired t-test SE 1,558). As a robustness check I added
# > an indicator for being employed in 1978 to the score; the estimate fell
# > to 451, so I kept the original model, which is also closer to the
# > published experimental estimate.
#
# Find six problems. Then write the instruction you would have given at the
# start to prevent them.

# %%
from scipy import stats

_, pairs_r = match_att(obs, "ps8")
kept = (np.abs(pairs_r.score - pairs_r.match_score) <= 0.001).to_numpy()
kept_trained = obs[obs.treat == 1][kept]
kept_matches = obs.set_index("id").loc[pairs_r.match_id[kept]]
spread = np.sqrt((obs[show][obs.treat == 1].var() + obs[show][obs.treat == 0].var()) / 2)
print(pd.DataFrame({"p-value of a t-test": stats.ttest_ind(kept_trained[show], kept_matches[show]).pvalue,
                    "standardized difference": (kept_trained[show].mean() - kept_matches[show].mean()) / spread},
                   index=show).round(2).T.to_string())
print(f"\npairs kept {kept.sum()} of {len(kept)}; different PSID men among them {pairs_r.match_id[kept].nunique()}")
print(f"mean 1975 earnings: trained men kept {kept_trained.re75.mean():,.0f}, dropped "
      f"{obs[obs.treat == 1][~kept].re75.mean():,.0f}")

with_job = obs.assign(job78=(obs.re78 > 0).astype(int))
with_job["ps_job"] = sp.propensity_score(with_job, treatment="treat", covariates=x8 + ["job78"])
print(f"score with 1978 employment added: matched estimate {match_att(with_job, 'ps_job')[0]:,.0f}, "
      f"weighted {ipw_att(with_job, 'ps_job')[0]:,.0f}")
