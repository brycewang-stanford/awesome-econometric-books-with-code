# %% [markdown]
# # Chapter 10. The Target Trial
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [The Target Trial](https://brycewang-stanford.github.io/statspai-book/chapters/10-target-trial.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/10-target-trial.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import numpy as np, pandas as pd
#
# rng, n = np.random.default_rng(2026), 6000
# frail = rng.binomial(1, 0.5, n)
# death = rng.geometric(np.where(frail, 0.04, 0.01))         # month of death
# start = rng.geometric(np.where(frail, 0.05, 0.15)) - 1.0   # month drug starts
# start[(start >= death) | (start >= 24)] = np.nan           # never started it
# df = pd.DataFrame({"frail": frail, "start": start, "died": death <= 24,
#                    "months": np.minimum(death, 24)})       # months followed
#
# ever = df["start"].notna()
# print(f"died: {df.died[ever].mean():.0%} of takers, {df.died[~ever].mean():.0%} of others")
# df["off"] = df["start"].fillna(df["months"])               # months not on it
# df["on"] = df["months"] - df["off"]                        # months on it
# for f, g in df.groupby("frail"):
#     off = 100 * g.died[~ever].sum() / g.off.sum()
#     on = 100 * g.died[ever].sum() / g.on.sum()
#     print(f"frail={f}, deaths per 100 months: {off:.1f} off the drug, {on:.1f} on it")
# ```

# %%
import warnings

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
# ## An observational study as a trial you could not run

# %%
nhefs = sp.load_dataset("nhefs")
print(f"{len(nhefs):,} smokers, {int(nhefs.qsmk.sum())} of whom quit; "
      f"{int(nhefs.wt82_71.isna().sum())} have no weight in 1982")

nh = nhefs[nhefs.wt82_71.notna()].copy()
nh.groupby("qsmk").wt82_71.agg(["size", "mean"]).round(2)

# %%
# Figure: Weight change between the two examinations, for people who quit and people who kept smoking.
fig, ax = plt.subplots(figsize=(8, 3))
bins = np.arange(-42, 50, 3)
for q, colour, name in [(0, ORANGE, "kept smoking"), (1, BLUE, "quit")]:
    y = nh.wt82_71[nh.qsmk == q]
    ax.hist(y, bins=bins, density=True, color=colour, alpha=0.45, edgecolor="white", linewidth=0.6)
    ax.axvline(y.mean(), color=colour, lw=2)
ax.text(nh.wt82_71[nh.qsmk == 0].mean() - 1.2, 0.084, "kept smoking\nmean 2.0 kg", color=ORANGE,
        fontsize=8.5, ha="right", va="top")
ax.text(nh.wt82_71[nh.qsmk == 1].mean() + 1.2, 0.084, "quit\nmean 4.5 kg", color=BLUE,
        fontsize=8.5, ha="left", va="top")
ax.set_xlabel("weight in 1982 minus weight in 1971, kg")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_ylim(0, 0.086)
fig.tight_layout()
plt.show()

# %%
nh.groupby("qsmk")[["age", "sex", "wt71", "smokeintensity", "smokeyrs"]].mean().round(2).T

# %% [markdown]
# ## The protocol: eligibility, strategies, assignment, follow-up, outcome, contrast

# %% [markdown]
# ## Time zero and immortal time bias

# %%
# Figure: Time zero in a trial and three misalignments.
rows = [
    ("Target trial", dict(E=4, A=4, F=4), None,
     "all three on one day"),
    ("Immortal time", dict(E=4, A=9, F=4), (4, 9),
     "group decided by what happens later: nobody in the treated group can die here"),
    ("Prevalent users", dict(E=4, A=1, F=4), (1, 4),
     "treatment began earlier: those who died or stopped here are missing"),
    ("Selection after time zero", dict(E=8, A=4, F=4), (4, 8),
     "eligibility checked later: people lost here are dropped, unevenly by group"),
]
fig, ax = plt.subplots(figsize=(8, 3.8))
for i, (name, ev, shade, note) in enumerate(rows):
    y = len(rows) - 1 - i
    ax.plot([0.5, 12], [y, y], color="#cccccc", lw=1.2, zorder=1)
    if shade:
        ax.plot(shade, [y, y], color=ORANGE, lw=9, alpha=0.45, solid_capstyle="butt", zorder=2)
    for x in sorted(set(ev.values())):
        letters = "".join(k for k in "EAF" if ev[k] == x)
        ax.scatter(x, y, s=42, color=INK, zorder=3)
        ax.text(x, y + 0.2, letters, ha="center", va="bottom", fontsize=10.5,
                color=INK)
    ax.text(0.2, y, name, ha="right", va="center", fontsize=9.5, color=INK)
    ax.text(0.5, y - 0.3, note, ha="left", va="top", fontsize=8.5,
            color=MUTED if shade is None else "#b0531f")
ax.annotate("", xy=(12.3, -0.75), xytext=(0.5, -0.75),
            arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.9))
ax.text(12.3, -0.9, "time", ha="right", va="top", fontsize=8.5, color=MUTED)
ax.set_xlim(-3.6, 12.6)
ax.set_ylim(-1.2, len(rows) - 0.4)
ax.axis("off")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### A drug that does nothing

# %%
rng = np.random.default_rng(2026)
n, months = 6000, 24

frail = rng.binomial(1, 0.5, n)
death = rng.geometric(np.where(frail, 0.04, 0.01))        # month of death
start = rng.geometric(np.where(frail, 0.05, 0.15)) - 1    # month the drug would start
start = np.where((start < death) & (start < months), start.astype(float), np.nan)

cohort = pd.DataFrame({
    "id": np.arange(n), "frail": frail,
    "fu": np.minimum(death, months),            # months followed
    "died": (death <= months).astype(int),
    "start": start,                             # missing if the drug was never started
})
cohort["ever"] = cohort.start.notna().astype(int)
truth = cohort.died.mean()
print(f"24-month risk of death in the whole cohort: {truth:.3f}")

# %% [markdown]
# ### The comparison that looks natural

# %%
cohort.groupby("ever").died.agg(["size", "mean"]).round(3)

# %%
# Figure: Follow-up of eight patients.
show = pd.concat([
    cohort[(cohort.ever == 1) & (cohort.start >= 4)].head(4),
    cohort[(cohort.ever == 0) & (cohort.died == 1)].head(3),
    cohort[(cohort.ever == 0) & (cohort.died == 0)].head(1),
]).reset_index(drop=True)

fig, ax = plt.subplots(figsize=(8, 3.2))
for y, p in show.iterrows():
    y = len(show) - 1 - y
    if p.ever:
        ax.plot([0, p.start], [y, y], color="#bbbbbb", lw=5, solid_capstyle="butt")
        ax.plot([p.start, p.fu], [y, y], color=BLUE, lw=5, solid_capstyle="butt")
    else:
        ax.plot([0, p.fu], [y, y], color=ORANGE, lw=5, solid_capstyle="butt")
    if p.died:
        ax.plot(p.fu, y, marker="x", color=INK, ms=7, mew=1.6)
ax.text(0.3, len(show) - 0.45, "before starting: immortal time", color=MUTED, fontsize=8.5)
ax.text(13, len(show) - 0.45, "on the drug", color=BLUE, fontsize=8.5)
ax.text(8.5, 0.45, "never started", color=ORANGE, fontsize=8.5)
ax.text(24.4, 4.0, "× death", color=INK, fontsize=8.5, va="center")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlim(0, 27)
ax.set_ylim(-0.6, len(show) - 0.1)
ax.set_xticks(range(0, 25, 6))
ax.set_xlabel("months since discharge")
fig.tight_layout()
plt.show()


# %%
# Figure: Share of each group dead by each month.
def dead_by(g):
    return [((g.died == 1) & (g.fu <= t)).mean() for t in range(months + 1)]

fig, ax = plt.subplots(figsize=(8, 3.4))
t_axis = np.arange(months + 1)
ax.plot(t_axis, dead_by(cohort[cohort.ever == 0]), color=ORANGE, lw=2.2)
ax.plot(t_axis, dead_by(cohort[cohort.ever == 1]), color=BLUE, lw=2.2)
ax.plot(t_axis, dead_by(cohort), color=INK, lw=1.4, ls=":")
ax.text(24.3, 0.781, "never took the drug", color=ORANGE, fontsize=8.5, va="center")
ax.text(24.3, 0.270, "ever took the drug", color=BLUE, fontsize=8.5, va="center")
ax.text(24.3, 0.413, "whole cohort", color=INK, fontsize=8.5, va="center")
ax.set_xlim(0, 30)
ax.set_xticks(range(0, 25, 6))
ax.set_ylim(0, 0.85)
ax.set_xlabel("months since discharge")
ax.set_ylabel("share dead")
fig.tight_layout()
plt.show()

# %%
im = cohort.head(300)

# %%
cohort["time_zero"] = 0.0
check = sp.immortal_time_check(cohort, id_col="id", time_col="fu",
                               treatment_start_col="start",
                               eligibility_time_col="time_zero")
print(f"flagged: {check.n_flagged} of {check.n_total}")
print(f"started the drug after time zero: {(cohort.start > cohort.time_zero).sum():,}")

# %% [markdown]
# ### Two repairs that only half work

# %%
users, others = cohort[cohort.ever == 1], cohort[cohort.ever == 0]
from_start = pd.DataFrame({
    "deaths": [others.died.sum(), users.died.sum()],
    "months": [others.fu.sum(), (users.fu - users.start).sum()],
}, index=["never took the drug, from discharge", "took the drug, from the start month"])
from_start["deaths per 100 months"] = 100 * from_start.deaths / from_start.months
from_start.round(2)

# %%
landmark = 6
alive = cohort[cohort.fu > landmark].copy()
alive["by_landmark"] = (alive.start < landmark).astype(int)
print(f"alive at month {landmark}: {len(alive):,} of {n:,}; "
      f"risk of death by month 24 among them: {alive.died.mean():.3f}")
alive.groupby("by_landmark").died.agg(["size", "mean"]).round(3)

# %%
alive.groupby(["frail", "by_landmark"]).died.mean().unstack().round(3).rename_axis(
    columns="started by month 6")

# %% [markdown]
# ### Doing it by hand: put person-time where it belongs

# %%
long = pd.DataFrame({
    "id": np.repeat(cohort.id.to_numpy(), cohort.fu),
    "month": np.concatenate([np.arange(f) for f in cohort.fu]),
}).merge(cohort, on="id")
long["on"] = (long.month >= long.start).astype(int)                  # on the drug this month
long["event"] = ((long.month == long.fu - 1) & (long.died == 1)).astype(int)
long = long[["id", "month", "frail", "on", "event"]]

rates = long.groupby("on").agg(deaths=("event", "sum"), months=("event", "size"))
rates["deaths per 100 months"] = 100 * rates.deaths / rates.months
rates.round(2)

# %%
by = long.groupby(["frail", "on"]).agg(deaths=("event", "sum"), months=("event", "size"))
(100 * by.deaths / by.months).unstack("on").round(2).rename_axis(columns="on the drug")

# %% [markdown]
# ### Doing it by hand: clone, censor, weight

# %%
grace = 6

def follows_start(g):
    return (g["month"].to_numpy() < grace - 1) | (g["on"].to_numpy() == 1)

def follows_never(g):
    return g["on"].to_numpy() == 0

def clone(data, consistent):
    """One copy of every patient, cut off at the first month they deviate."""
    deviates = pd.Series(~consistent(data), index=data.index)
    return data[deviates.groupby(data.id).cumsum() == 0]

def risk(g, weight=None):
    """24-month risk from monthly hazards, optionally weighted."""
    w = g[weight] if weight else pd.Series(1.0, index=g.index)
    hazard = (g.event * w).groupby(g.month).sum() / w.groupby(g.month).sum()
    return 1 - (1 - hazard).prod()

clones = {"start within 6 months": clone(long, follows_start),
          "never start": clone(long, follows_never)}
pd.Series({k: risk(v) for k, v in clones.items()}).round(3).to_frame("24-month risk, unweighted")

# %% [markdown]
# ## Exchangeability, positivity and consistency

# %%
for v in ["age", "wt71", "smokeintensity", "smokeyrs"]:
    nh[v + "_sq"] = nh[v] ** 2
covariates = ["sex", "race", "age", "age_sq", "wt71", "wt71_sq",
              "smokeintensity", "smokeintensity_sq", "smokeyrs", "smokeyrs_sq"]
for v in ["education", "exercise", "active"]:
    dummies = pd.get_dummies(nh[v].astype(int), prefix=v, drop_first=True).astype(int)
    nh = pd.concat([nh, dummies], axis=1)
    covariates += list(dummies.columns)

ps = sp.propensity_score(nh, treatment="qsmk", covariates=covariates)
ps.groupby(nh.qsmk).describe()[["min", "25%", "50%", "75%", "max"]].round(3)

# %%
# Figure: Estimated probability of quitting, for people who quit (up) and people who kept smoking (down).
fig, ax = plt.subplots(figsize=(8, 3.2))
bins = np.linspace(0, 0.8, 41)
top, _ = np.histogram(ps[nh.qsmk == 1], bins=bins)
bottom, _ = np.histogram(ps[nh.qsmk == 0], bins=bins)
ax.bar(bins[:-1], top, width=np.diff(bins), align="edge", color=BLUE, edgecolor="white", linewidth=0.6)
ax.bar(bins[:-1], -bottom, width=np.diff(bins), align="edge", color=ORANGE, edgecolor="white", linewidth=0.6)
ax.axhline(0, color=INK, lw=0.8)
ax.text(0.62, 30, "quit", color=BLUE, fontsize=9)
ax.text(0.62, -70, "kept smoking", color=ORANGE, fontsize=9)
ax.set_yticks([-150, -100, -50, 0, 50])
ax.set_yticklabels([150, 100, 50, 0, 50])
ax.set_xlabel("estimated probability of quitting")
ax.set_ylabel("people")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Writing and checking a protocol with sp.target_trial

# %% [markdown]
# ### The protocol as an object

# %%
protocol = sp.target_trial_protocol(
    eligibility=["cigarette smoker at the 1971 examination", "aged 25 to 74",
                 "weight measured in 1982 (a departure from the target trial)"],
    treatment_strategies=["quit smoking", "keep smoking"],
    assignment="observational emulation",
    time_zero="the 1971 examination",
    followup_end="the 1982 examination",
    outcome="weight in 1982 minus weight in 1971, kg",
    causal_contrast="per-protocol",
    analysis_plan="difference in means, stabilized inverse probability of treatment weights",
    baseline_covariates=covariates,
    notes="Quit date unknown; qsmk is reported at the 1982 examination.",
)
print(protocol.summary())

# %% [markdown]
# ### The emulation

# %%
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    crude = sp.target_trial_emulate(protocol, nh, outcome_col="wt82_71", treatment_col="qsmk")
print(caught[0].category.__name__ + ":", caught[0].message)
print()
print(crude.summary())

# %%
weights = sp.ps_weights(ps, nh.qsmk, estimand="ATE", stabilize=True)
print(f"weights: mean {weights.mean():.3f}, min {weights.min():.3f}, max {weights.max():.3f}")

emulated = sp.target_trial_emulate(protocol, nh, outcome_col="wt82_71",
                                   treatment_col="qsmk", weights=np.asarray(weights))
print(emulated.summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# use nhefs10, clear
# logit qsmk sex race age age_sq wt71 wt71_sq smokeintensity smokeintensity_sq ///
#     smokeyrs smokeyrs_sq education_* exercise_* active_*
# predict double ps, pr
# summarize qsmk, meanonly
# generate double sw = cond(qsmk == 1, r(mean) / ps, (1 - r(mean)) / (1 - ps))
# summarize sw
# regress wt82_71 qsmk [pweight = sw], vce(robust)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
#
# nh <- read_dta("nhefs10.dta")
# covs <- grep("^(sex|race|age|age_sq|wt71|wt71_sq|smoke.*|education_.*|exercise_.*|active_.*)$",
#              names(nh), value = TRUE)
# ps <- fitted(glm(reformulate(covs, "qsmk"), data = nh, family = binomial))
# nh$sw <- ifelse(nh$qsmk == 1, mean(nh$qsmk) / ps, (1 - mean(nh$qsmk)) / (1 - ps))
# summary(nh$sw)
# feols(wt82_71 ~ qsmk, data = nh, weights = ~sw, vcov = "HC1")
# ```

# %%
# Figure: Difference between quitters and continuing smokers in each baseline covariate, in standard deviations, before and after weighting.
base = ["age", "sex", "race", "education", "wt71", "smokeintensity", "smokeyrs", "exercise", "active"]
w = np.asarray(weights)
q = nh.qsmk.to_numpy() == 1

def std_diff(x, wt):
    spread = np.sqrt((x[q].var(ddof=1) + x[~q].var(ddof=1)) / 2)
    return (np.average(x[q], weights=wt[q]) - np.average(x[~q], weights=wt[~q])) / spread

balance = pd.DataFrame({
    "before": [std_diff(nh[v].to_numpy(float), np.ones(len(nh))) for v in base],
    "after": [std_diff(nh[v].to_numpy(float), w) for v in base],
}, index=base).sort_values("before", key=np.abs)

fig, ax = plt.subplots(figsize=(8, 3.6))
ypos = np.arange(len(balance))
ax.hlines(ypos, balance.before, balance.after, color="#cccccc", lw=1.5, zorder=1)
ax.scatter(balance.before, ypos, color=ORANGE, s=45, zorder=2)
ax.scatter(balance.after, ypos, color=BLUE, s=45, zorder=2)
ax.axvline(0, color=INK, lw=0.8)
ax.text(balance.before.iloc[-1], len(balance) - 0.45, "before weighting", color=ORANGE,
        fontsize=8.5, ha="center")
ax.text(0.012, len(balance) - 0.45, "after", color=BLUE, fontsize=8.5, ha="left")
ax.set_yticks(ypos)
ax.set_yticklabels(balance.index)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, len(balance) - 0.1)
ax.set_xlabel("standardized difference in means, quit minus kept smoking")
fig.tight_layout()
plt.show()
print(balance.abs().max().round(3).to_string())

# %% [markdown]
# ### The reporting checklist

# %%
lines = sp.target_trial_checklist(emulated, fmt="text").splitlines()
print("\n".join(l[:110] for l in lines[3:9] + lines[15:23]))

# %% [markdown]
# ### Clone-censor-weight on the cohort

# %%
long["grace_end"] = (long.month == grace - 1).astype(int)

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    ccw = sp.clone_censor_weight(
        long, id_col="id", time_col="month", treatment_col="on",
        strategies={"start within 6 months": follows_start, "never start": follows_never},
        censor_covariates=["frail", "grace_end"],
    )

cloned = ccw.cloned_data
table = pd.DataFrame({
    "24-month risk, unweighted": {s: risk(g) for s, g in cloned.groupby("_strategy")},
    "weighted": {s: risk(g, "_ipcw") for s, g in cloned.groupby("_strategy")},
})
table.loc["difference"] = table.loc["start within 6 months"] - table.loc["never start"]
table.round(3)

# %% [markdown]
# *Stata:*
#
# ```stata
# use long, clear
# expand 2, generate(arm)
# label define arm 0 "never start" 1 "start within 6 months"
# label values arm arm
#
# * a clone deviates when the patient's behaviour leaves the strategy
# generate byte deviates = cond(arm == 0, on == 1, month >= 5 & on == 0)
# bysort arm id (month): generate byte gone = sum(deviates) > deviates
# drop if gone
# generate byte stays = 1 - deviates
#
# * probability of staying, by frailty; arm 1 can be censored only in month 5
# generate double p_stay = 1
# quietly logit stays i.frail if arm == 0
# predict double p0 if arm == 0, pr
# quietly logit stays i.frail if arm == 1 & month == 5
# predict double p1 if arm == 1 & month == 5, pr
# replace p_stay = p0 if arm == 0
# replace p_stay = p1 if arm == 1 & month == 5
# bysort arm id (month): generate double w = exp(sum(-ln(p_stay)))
# drop if deviates
#
# * monthly hazards and the 24-month risk, plain and weighted
# generate double w_event = w * event
# collapse (mean) h_plain = event (sum) w_event w, by(arm month)
# generate double h_w = w_event / w
# bysort arm (month): generate double risk_plain = 1 - exp(sum(ln(1 - h_plain)))
# bysort arm (month): generate double risk_w = 1 - exp(sum(ln(1 - h_w)))
# list arm risk_plain risk_w if month == 23, noobs
# ```

# %% [markdown]
# *R:*
#
# ```r
# long <- as.data.frame(read_dta("long.dta"))
# long <- long[order(long$id, long$month), ]
#
# arm_risk <- function(deviates, can_leave) {
#   d <- long
#   d$deviates <- deviates(d)
#   # keep a clone up to and including the month it deviates
#   d <- d[ave(d$deviates, d$id, FUN = cumsum) - d$deviates == 0, ]
#   # probability of staying, by frailty, in the months in which a clone can leave
#   at_risk <- can_leave(d)
#   d$p_stay <- 1
#   stay <- glm(1 - deviates ~ factor(frail), data = d[at_risk, ], family = binomial)
#   d$p_stay[at_risk] <- fitted(stay)
#   d$w <- ave(1 / d$p_stay, d$id, FUN = cumprod)
#   d <- d[d$deviates == 0, ]
#   # monthly hazards, then the 24-month risk
#   plain <- tapply(d$event, d$month, mean)
#   weighted <- tapply(d$w * d$event, d$month, sum) / tapply(d$w, d$month, sum)
#   c(plain = 1 - prod(1 - plain), weighted = 1 - prod(1 - weighted))
# }
#
# rbind(
#   "never start" = arm_risk(function(d) as.integer(d$on == 1),
#                            function(d) rep(TRUE, nrow(d))),
#   "start within 6 months" = arm_risk(function(d) as.integer(d$month >= 5 & d$on == 0),
#                                      function(d) d$month == 5))
# ```

# %%
month5 = long[long.month == grace - 1].groupby("frail").on.agg(
    alive="size", on_the_drug="sum", share_staying="mean")
month5["weight"] = 1 / month5.share_staying
month5.round(3)

# %%
# Figure: Share of frail patients among those still followed, by month.
fig, ax = plt.subplots(figsize=(8, 3.6))
colours = {"start within 6 months": BLUE, "never start": ORANGE}
for name, g in cloned.groupby("_strategy"):
    plain = g.groupby("month").frail.mean()
    weighted = (g.frail * g._ipcw).groupby(g.month).sum() / g._ipcw.groupby(g.month).sum()
    ax.plot(plain.index, plain, color=colours[name], lw=1.6, ls="--")
    ax.plot(weighted.index, weighted, color=colours[name], lw=2.4)
    ax.text(23.4, plain.iloc[-1], name + ",\nunweighted", color=colours[name], fontsize=8.5, va="center")
everyone = long.groupby("month").frail.mean()
ax.plot(everyone.index, everyone, color=INK, lw=1.3, ls=":")
ax.text(23.4, everyone.iloc[-1] + 0.005, "both arms, weighted,\nand the whole cohort", color=INK,
        fontsize=8.5, va="center")
ax.set_xlim(0, 30.5)
ax.set_xticks(range(0, 24, 6))
ax.set_ylim(0, 0.95)
ax.set_xlabel("months since discharge")
ax.set_ylabel("share frail")
fig.tight_layout()
plt.show()


# %%
def at_risk(data, consistent, only_month=None):
    """Rows of each clone up to and including its first deviation."""
    deviates = pd.Series(~consistent(data), index=data.index).astype(int)
    before = deviates.groupby(data.id).cumsum() - deviates
    g, ids = data[before == 0], data.id[before == 0].to_numpy()
    month = g.month.to_numpy()
    return dict(id=ids, month=month, frail=g.frail.to_numpy(), event=g.event.to_numpy(),
                stays=1 - deviates[before == 0].to_numpy(),
                modelled=np.ones(len(g), bool) if only_month is None else month == only_month,
                first=np.r_[True, ids[1:] != ids[:-1]])

def weighted_risk(arm, count):
    """24-month risk in one arm when patient i is counted count[i] times."""
    m, k = count[arm["id"]].astype(float), arm["modelled"]
    p_stay = (np.bincount(arm["frail"][k], m[k] * arm["stays"][k], 2)
              / np.bincount(arm["frail"][k], m[k], 2))
    step = np.where(k, -np.log(p_stay[arm["frail"]]), 0.0)
    total = np.cumsum(step)
    offset = np.maximum.accumulate(np.where(arm["first"], total - step, -np.inf))
    w = m * np.exp(total - offset) * arm["stays"]        # running product within a clone
    hazard = (np.bincount(arm["month"], w * arm["event"], months)
              / np.bincount(arm["month"], w, months))
    return 1 - np.prod(1 - hazard)

arms = {"start within 6 months": at_risk(long, follows_start, only_month=grace - 1),
        "never start": at_risk(long, follows_never)}
point = np.array([weighted_risk(a, np.ones(n, int)) for a in arms.values()])

draws = np.random.default_rng(10).multinomial(n, np.full(n, 1 / n), size=500)
boot = np.array([[weighted_risk(a, c) for a in arms.values()] for c in draws])
diff = boot[:, 0] - boot[:, 1]

print(f"by hand: {point[0]:.4f} and {point[1]:.4f}")
print(f"difference {point[0] - point[1]:.3f}, bootstrap SE {diff.std(ddof=1):.3f}, "
      f"95% interval {np.percentile(diff, 2.5):.3f} to {np.percentile(diff, 97.5):.3f}")

# %%
# Figure: The 500 bootstrap estimates of the difference in 24-month risk between the two strategies.
fig, ax = plt.subplots(figsize=(8, 2.8))
ax.hist(diff, bins=30, color=BLUE, alpha=0.75, edgecolor="white", linewidth=0.6)
lo, hi = np.percentile(diff, [2.5, 97.5])
ax.axvline(0, color=INK, lw=1.2)
for edge in (lo, hi):
    ax.axvline(edge, color=MUTED, lw=1, ls="--")
ax.text(0.001, ax.get_ylim()[1] * 0.93, "truth", color=INK, fontsize=8.5)
ax.text(lo - 0.001, ax.get_ylim()[1] * 0.93, "2.5%", color=MUTED, fontsize=8.5, ha="right")
ax.text(hi + 0.001, ax.get_ylim()[1] * 0.93, "97.5%", color=MUTED, fontsize=8.5)
ax.set_xlabel("difference in 24-month risk, start within six months minus never start")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
fig.tight_layout()
plt.show()


# %%
def start_within(g):
    return lambda d: (d["month"].to_numpy() < g - 1) | (d["on"].to_numpy() == 1)

everyone_once = np.ones(n, int)
never_arm = arms["never start"]
grid = []
for g in range(1, 13):
    start_arm = at_risk(long, start_within(g), only_month=g - 1)
    grid.append({
        "grace": g,
        "follow it": (cohort.start < g).mean(),
        "start, unweighted": risk(clone(long, start_within(g))),
        "start, weighted": weighted_risk(start_arm, everyone_once),
        "never, unweighted": risk(clones["never start"]),
        "never, weighted": weighted_risk(never_arm, everyone_once),
    })
grid = pd.DataFrame(grid).set_index("grace")
grid.loc[[1, 3, 6, 12]].round(3)

# %%
question = sp.causal_question(
    "qsmk", "wt82_71", data=nh, design="selection_on_observables",
    covariates=["sex", "race", "age", "wt71", "smokeintensity", "smokeyrs"],
    population="cigarette smokers aged 25 to 74 in 1971",
)
plan = question.identify()
print("estimator:", plan.estimator)
for a in plan.assumptions:
    print(" -", a)

# %% [markdown]
# ## In Stata and in R: splitting the follow-up

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# before = cohort.start.fillna(cohort.fu)              # months off the drug
# on = cohort.start.notna()
# deaths = [cohort.died[~on].sum(), cohort.died[on].sum()]
# months = [before.sum(), (cohort.fu - before).sum()]
# for drug, d, m in zip(("off", "on"), deaths, months):
#     print(f"{drug:<4} {d:,} deaths in {m:,.0f} months, {100 * d / m:.4f} per 100")
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# use cohort, clear
# tabulate ever, summarize(died)
#
# stset fu, failure(died) id(id)
# stsplit post, at(0) after(time = start)
# replace post = post + 1
# replace post = 0 if missing(start)
# strate post, per(100)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(survival)
#
# cohort <- as.data.frame(read_dta("cohort.dta"))
# aggregate(cbind(risk = died) ~ ever, data = cohort, FUN = mean)
#
# # tmerge cuts each record at the month the drug starts
# split <- tmerge(cohort, cohort, id = id, death = event(fu, died), post = tdc(start))
# nrow(split) - nrow(cohort)  # records created
# by_drug <- aggregate(cbind(death, months = tstop - tstart) ~ post, data = split, FUN = sum)
# transform(by_drug, rate_per_100 = 100 * death / months)
# ```

# %% [markdown]
# ## Asking the agent, and where agents go wrong: a protocol written after the results

# %%
answers = pd.DataFrame({
    "treated": [cohort[cohort.ever == 1].died.mean(),
                risk(clones["start within 6 months"]),
                risk(cloned[cloned._strategy == "start within 6 months"], "_ipcw")],
    "untreated": [cohort[cohort.ever == 0].died.mean(),
                  risk(clones["never start"]),
                  risk(cloned[cloned._strategy == "never start"], "_ipcw")],
}, index=["ever against never, from discharge",
          "cloned and censored",
          "cloned, censored and weighted"])
answers["difference"] = answers.treated - answers.untreated
answers.round(3)

# %%
# Figure: The 24-month risk of death under treatment and no treatment in three analyses of the same simulated cohort.
fig, ax = plt.subplots(figsize=(8, 2.6))
for y, (name, row) in enumerate(answers.iloc[::-1].iterrows()):
    ax.plot([row.treated, row.untreated], [y, y], color="#cccccc", lw=2, zorder=1)
    ax.scatter(row.treated, y, color=BLUE, s=55, zorder=2)
    ax.scatter(row.untreated, y, color=ORANGE, s=55, zorder=2)
ax.axvline(truth, color=INK, lw=0.9, ls=":")
ax.text(truth + 0.008, 2.42, "risk if the drug does nothing", fontsize=8.5, color=INK)
top = answers.iloc[0]
ax.text(top.treated, 1.68, "took the drug", color=BLUE, fontsize=8.5, ha="center")
ax.text(top.untreated, 1.68, "did not", color=ORANGE, fontsize=8.5, ha="center")
ax.set_yticks(range(3))
ax.set_yticklabels(answers.index[::-1])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.5, 2.75)
ax.set_xlim(0.2, 0.85)
ax.set_xlabel("24-month risk of death")
fig.tight_layout()
plt.show()

# %%
pick = pd.concat([
    cohort[(cohort.ever == 1) & (cohort.start <= 5)].iloc[[0, 3, 7, 12, 20]],
    cohort[(cohort.ever == 1) & (cohort.start > 5)].iloc[[1, 4, 9, 15, 22]],
    cohort[(cohort.ever == 0) & (cohort.died == 1)].iloc[[0, 2, 5, 8, 11, 14]],
    cohort[(cohort.ever == 0) & (cohort.died == 0)].iloc[[0, 1]],
]).sort_values(["ever", "start", "fu"], ascending=[False, True, False])
both_from_6 = float(alive.died.mean())

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: six patients
#
# Six patients leave hospital on the same day and are followed for 12 months.
# Three start a drug at some point. Times are in months since discharge.
#
# | Patient | Started the drug | Followed until | Died |
# |---|---:|---:|:---:|
# | 1 | month 4 | month 10 | yes |
# | 2 | month 6 | month 12 | no |
# | 3 | month 2 | month 12 | no |
# | 4 | never | month 3 | yes |
# | 5 | never | month 5 | yes |
# | 6 | never | month 12 | no |
#
# \(a\) Compute the 12-month risk of death among patients who ever took the
# drug and among those who never did. (b) How many months of immortal time
# does the ever-treated group hold? (c) Compute deaths per 100 person-months
# twice: once with every month of a drug user counted as treated, and once
# with each month counted by whether the patient was on the drug in it. (d)
# The protocol compares "start within six months" (months 0 to 5) with "never
# start". Patient 4 dies in month 3 without having started. In which arm
# does that death count? What happens to the two clones of patient 2?

# %% [markdown]
# ### By hand: the 100 smokers, with outcomes
#
# Take the 100 smokers of the weighting table in this chapter and add their
# mean weight gain in kilograms.
#
# | | Quit | Kept smoking | Mean gain if quit | Mean gain if not |
# |---|---:|---:|---:|---:|
# | Older | 30 | 30 | 3 | 1 |
# | Younger | 10 | 30 | 6 | 3 |
#
# Assume age is the only confounder. (a) Compute the crude difference in mean
# gain between quitters and continuing smokers. (b) Compute the difference
# with each person counted by one over the probability of the treatment they
# got. (c) Check (b) another way, from the effect within each age group. (d)
# Why is the crude difference smaller than the weighted one, and what does
# that have to do with the NHEFS result moving from 2.5 to 3.4 kg?

# %% [markdown]
# ### Which misalignment?
#
# Each study below compares users and non-users of a drug. For each, say
# whether it has immortal time, prevalent users, selection after time zero,
# or none of the three, and which way the fault is likely to move the result
# for a drug that does nothing. The rows of [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/10-target-trial.html#fig-alignment) are the reference.
#
# \(a\) Everyone in a registry on 1 January is followed from that day. A
# "user" is anyone with at least one prescription during the year.
#
# \(b\) A survey asks women whether they currently take hormone therapy and
# follows them for ten years from the survey date.
#
# \(c\) Patients discharged after a heart attack are grouped by whether a
# prescription was filled on the day of discharge, and all are followed from
# that day.
#
# \(d\) The same as (c), but the analysis file holds only patients who
# attended the clinic visit at 12 months.
#
# \(e\) The same patients again. "To be fair to the drug", the analyst keeps
# only patients alive 90 days after discharge, groups them by whether they
# filled a prescription in those 90 days, and follows them from day 90.

# %% [markdown]
# ### Compute: how much of the 51 points is confounding?
#
# The chapter says of the ever-against-never comparison that part of the gap
# is confounding by frailty and that most of it is something else. Check
# this. Compare the 24-month risk of patients in `cohort` who ever and never
# took the drug within each frailty group, and average the two differences
# over the frailty mix of the cohort. What does the result say to an analyst
# who proposes to fix the comparison by adjusting for more covariates?

# %%
within = cohort.groupby(["frail", "ever"]).died.agg(["size", "mean"]).unstack()
gap_within = within["mean"][1] - within["mean"][0]
mix = cohort.frail.value_counts(normalize=True).sort_index()

print(within.round(3))
print(f"\ncrude difference:        {answers.difference.iloc[0]:.3f}")
print(f"with frailty held fixed: {(gap_within * mix).sum():.3f}")


# %% [markdown]
# ### Compute: move the landmark
#
# The landmark analysis of this chapter used month 6. Repeat it for
# landmarks at months 1, 3, 6, 12 and 18. For each, report how many patients
# are alive, the share of them who are frail, the share who have started the
# drug, the crude difference in risk of death by month 24, the difference
# with frailty held fixed, and the share of the "untreated" group who start
# the drug later. (a) Which of these change with the landmark, and which do
# not? (b) The landmark is a choice. What are you choosing?

# %%
def landmark_at(m):
    a = cohort[cohort.fu > m].assign(by=lambda d: (d.start < m).astype(int))
    r = a.groupby(["frail", "by"]).died.mean().unstack()
    mix = a.frail.value_counts(normalize=True).sort_index()
    return {"alive": len(a), "share frail": a.frail.mean(), "started by then": a.by.mean(),
            "crude difference": a[a.by == 1].died.mean() - a[a.by == 0].died.mean(),
            "frailty held fixed": ((r[1] - r[0]) * mix).sum(),
            "start later": (a[a.by == 0].start >= m).mean()}

pd.DataFrame({m: landmark_at(m) for m in [1, 3, 6, 12, 18]}).T.round(3).rename_axis("landmark")

# %% [markdown]
# ### Compute: the 63 without a weight
#
# The protocol table lists the 63 people with no weight in 1982 as a gap: they
# are dropped for something that happened after time zero. A trial would
# treat them as lost to follow-up. One repair is a second set of weights.
# Fit a model for the probability of being weighed in 1982 given `qsmk` and
# the covariates of the treatment model, on all 1,629 people. Weight each
# person who was weighed by the inverse of that probability, multiplied by
# the overall share weighed so that the weights average about one, and
# multiply these weights by the treatment weights of the chapter. (a) How do
# the 63 differ from the others at baseline? (b) What is the estimate with
# both sets of weights? (c) What do these weights assume, and is there a
# kind of loss they cannot repair?

# %%
full = nhefs.copy()
for v in ["age", "wt71", "smokeintensity", "smokeyrs"]:
    full[v + "_sq"] = full[v] ** 2
for v in ["education", "exercise", "active"]:
    full = pd.concat([full, pd.get_dummies(full[v].astype(int), prefix=v, drop_first=True).astype(int)], axis=1)
full["weighed"] = full.wt82_71.notna().astype(int)
print(full.groupby("weighed")[["age", "wt71", "smokeintensity"]].mean().round(1), "\n")

p_weighed = sp.propensity_score(full, treatment="weighed", covariates=["qsmk"] + covariates)
w_lost = (full.weighed.mean() / p_weighed)[nh.index]
both = sp.target_trial_emulate(protocol, nh, outcome_col="wt82_71", treatment_col="qsmk",
                               weights=np.asarray(weights * w_lost))

print(f"loss weights: mean {w_lost.mean():.3f}, max {w_lost.max():.2f}")
print(f"treatment weights only:     {emulated.estimate:.2f} (SE {emulated.se:.2f})")
print(f"treatment and loss weights: {both.estimate:.2f} (SE {both.se:.2f})")

# %% [markdown]
# ### Simulation: prevalent users
#
# The third row of [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/10-target-trial.html#fig-alignment) was described and not simulated. Build it.
# Forty thousand patients are assigned a drug or not by the toss of a coin at
# month 0, so there is no confounding. Thirty per cent are "prone": they are
# sicker, with a monthly risk of death of 3 per cent against 1 per cent for
# the rest, and the drug harms them, raising their monthly risk to 10 per
# cent during the first year of use. After the first year the drug does
# nothing to anyone. (a) Compute the 24-month risk of death by arm from month
# 0. (b) A researcher has no access to month 0. She enrols everyone alive at
# month 12, records who is on the drug, and follows them for 24 months.
# Compute her two risks. (c) Explain the difference between (a) and (b), and
# say whether adjusting for covariates could remove it.

# %%
rng_pu = np.random.default_rng(1007)
n_pu = 40_000
takes = rng_pu.binomial(1, 0.5, n_pu)                  # the drug, assigned by coin at month 0
prone = rng_pu.binomial(1, 0.3, n_pu)                  # sicker, and harmed by the drug
base = np.where(prone, 0.03, 0.01)                     # monthly risk of death without the drug
first_year = rng_pu.geometric(np.where((takes == 1) & (prone == 1), 0.10, base))
dies_at = np.where(first_year <= 12, first_year, 12 + rng_pu.geometric(base))
pu = pd.DataFrame({"takes": takes, "prone": prone, "dies_at": dies_at})

at_12 = pu[pu.dies_at > 12].assign(dead=lambda d: d.dies_at <= 36)
print(pd.DataFrame({"from month 0": pu.assign(dead=pu.dies_at <= 24).groupby("takes").dead.mean(),
                    "from month 12": at_12.groupby("takes").dead.mean(),
                    "share prone at month 12": at_12.groupby("takes").prone.mean()}).round(3))
print("\n24-month risk from month 12, by proneness:")
print(at_12.groupby(["prone", "takes"]).dead.mean().unstack().round(3))

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent the simulated `cohort` and ask whether the drug
# reduces mortality. It returns this.
#
# > I compared adherent users (patients who started the drug and were still
# > alive a year later) with patients who never started. Users who died
# > within 30 days of starting were excluded, since the drug cannot have had
# > time to act. Follow-up runs from the start of treatment for users and
# > from discharge for non-users. Mortality was far lower among users, and
# > the difference remains large and highly significant after adjustment for
# > frailty. `sp.immortal_time_check` flagged 0 of 6,000 patients, so the
# > analysis is free of immortal time bias. A target trial protocol
# > describing the design is attached.
#
# Find five problems. Then write the instruction you would have given at the
# start to prevent them.
