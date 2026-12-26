# %% [markdown]
# # Chapter 27. Causal Survival Analysis
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Causal Survival Analysis](https://brycewang-stanford.github.io/statspai-book/chapters/27-survival.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/27-survival.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import numpy as np
# import statspai as sp
#
# nh = sp.load_dataset("nhefs")
# nh["months"] = np.where(nh.death == 1, (nh.yrdth - 83) * 12 + nh.modth, 120).astype(int)
# hazard = "qsmk * (time + I(time**2))"
# covariates = ("sex + race + age + I(age**2) + C(education) + smokeintensity"
#               " + I(smokeintensity**2) + smokeyrs + I(smokeyrs**2)"
#               " + C(exercise) + C(active) + wt71 + I(wt71**2)")
# for name, f in [("unadjusted", hazard), ("adjusted", f"{hazard} + {covariates}")]:
#     g = sp.gformula_survival(nh, duration="months", event="death", treat="qsmk", formula=f)
#     print(f"{name:11s}smoke {g.survival[0]:.3f}  quit {g.survival[1]:.3f}  "
#           f"difference {g.estimate:+.3f} ({g.ci[0]:+.3f} to {g.ci[1]:+.3f})")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import patsy
import statsmodels.api as sm
import statsmodels.formula.api as smf
import statspai as sp

warnings.filterwarnings("ignore")
BLUE, ORANGE, INK, MUTED, GREEN = "#257de0", "#f47230", "#1c2333", "#666666", "#2a9d6f"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## The question: does quitting smoking delay death?

# %%
nh = sp.load_dataset("nhefs").copy()
nh["qsmk"] = nh.qsmk.astype(int)
nh["death"] = nh.death.astype(int)
# month of death counted from January 1983; 120 for those alive at the end of 1992
nh["survtime"] = np.where(nh.death == 1, (nh.yrdth - 83) * 12 + nh.modth, 120).astype(int)

nh.groupby("qsmk").agg(people=("death", "size"), deaths=("death", "sum"),
                       died=("death", "mean"), mean_age_1971=("age", "mean")).round(3)

# %% [markdown]
# ### A curve from twelve people

# %%
twelve = pd.DataFrame({
    "person": range(1, 13),
    "month": [3, 5, 8, 8, 11, 14, 17, 20, 22, 24, 24, 24],
    "died":  [1, 0, 1, 1, 0,  1,  1,  0,  1,  0,  0,  0],
})
twelve.T

# %%
rows = []
surv = 1.0
for m in sorted(twelve.month[twelve.died == 1].unique()):
    at_risk = (twelve.month >= m).sum()                      # alive and observed at the start of month m
    deaths = ((twelve.month == m) & (twelve.died == 1)).sum()
    surv *= 1 - deaths / at_risk
    rows.append({"month": m, "at risk": at_risk, "deaths": deaths,
                 "share surviving the month": f"{at_risk - deaths}/{at_risk}",
                 "survival so far": round(surv, 4)})
pd.DataFrame(rows)

# %%
km12 = sp.kaplan_meier(twelve, duration="month", event="died")
km12.survival_table.query("n_event > 0")[["time", "n_risk", "n_event", "survival"]]

# %% [markdown]
# ### Three ways to say the same thing

# %% [markdown]
# ### The curves in the smoking file

# %%
# Figure: Kaplan–Meier survival curves in the NHEFS, by whether the person had quit smoking by 1982.
km = sp.kaplan_meier(nh, duration="survtime", event="death", group="qsmk")
st = km.survival_table

fig, ax = plt.subplots(figsize=(6.6, 3.6))
for a, color, label in [(0, ORANGE, "kept smoking"), (1, BLUE, "quit")]:
    g = st[st.group == a]
    t_ = np.r_[0, g.time, 120]
    ax.step(t_, np.r_[1, g.survival, g.survival.iloc[-1]], where="post", color=color, lw=2)
    ax.fill_between(t_, np.r_[1, g.ci_lower, g.ci_lower.iloc[-1]], np.r_[1, g.ci_upper, g.ci_upper.iloc[-1]],
                    step="post", color=color, alpha=0.12, lw=0)
    ax.text(121, g.survival.iloc[-1], f"{label}\n{g.survival.iloc[-1]:.1%}", color=color, va="center", fontsize=9)
ax.set_xlim(0, 146); ax.set_ylim(0.7, 1.005)
ax.set_xticks(range(0, 121, 24))
ax.yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
ax.set_xlabel("months since January 1983"); ax.set_ylabel("share surviving")
fig.tight_layout()
plt.show()

# %%
lr = sp.logrank_test(nh, duration="survtime", event="death", group="qsmk")
print(f"log-rank chi-squared = {lr['test_statistic']:.2f}, p = {lr['p_value']:.4f}")

# %% [markdown]
# ## The target trial: randomize at time zero and follow everyone to the end

# %% [markdown]
# ## What replaces randomization: exchangeability at baseline and independent censoring

# %% [markdown]
# ### Exchangeability at baseline

# %% [markdown]
# ### Independent censoring

# %%
H0, HR_TRUE, FRAIL, MONTHS = 0.006, 0.6, 1.2, 60

def dropout_trial(seed, n=20_000, gamma=0.0):
    """A randomized trial in which people with a poor prognosis may drop out faster."""
    r = np.random.default_rng(seed)
    a = r.integers(0, 2, n)                       # treatment, by coin toss
    L = r.integers(0, 2, n)                       # 1 = poor prognosis
    T = np.zeros(n, int); died = np.zeros(n, int); left = np.zeros(n, int)
    on = np.ones(n, bool)                         # alive and under observation
    for k in range(1, MONTHS + 1):
        hazard = H0 * np.exp(FRAIL * L) * np.where(a == 1, HR_TRUE, 1.0)
        die = on & (r.random(n) < hazard)
        p_leave = 0.01 * np.exp(gamma * L * (1 - a))
        leave = on & ~die & (r.random(n) < p_leave)
        T[on] = k; died[die] = 1; left[leave] = 1
        on &= ~die & ~leave
    return pd.DataFrame({"id": np.arange(n), "a": a, "L": L, "T": T, "died": died, "left": left})

def true_survival(a, months=MONTHS):
    """Survival in arm a when nobody drops out."""
    k = np.arange(months + 1)
    return np.mean([(1 - H0 * np.exp(FRAIL * L) * (HR_TRUE if a else 1.0)) ** k for L in (0, 1)], axis=0)

print(f"true 60-month survival: control {true_survival(0)[-1]:.3f}, treated {true_survival(1)[-1]:.3f}")


# %%
def km_end(d, **kw):
    t = sp.kaplan_meier(d, event=kw.pop("event", "died"), group="a", **kw).survival_table
    return t.groupby("group").survival.last()

rows = []
for gamma in (0.0, 1.5):
    d = dropout_trial(5, gamma=gamma)
    s = km_end(d, duration="T")
    rows.append({"gamma": gamma, "dropped out": d.left.mean(),
                 "control": s[0], "treated": s[1], "difference": s[1] - s[0]})
tab = pd.DataFrame(rows).round(3)
tab.loc[len(tab)] = ["truth", "", round(true_survival(0)[-1], 3), round(true_survival(1)[-1], 3),
                     round(true_survival(1)[-1] - true_survival(0)[-1], 3)]
tab

# %%
d = dropout_trial(5, gamma=1.5)

# one row per person per month under observation
pm = d.loc[d.index.repeat(d["T"])].copy()
pm["k"] = pm.groupby("id").cumcount() + 1
pm["k0"] = pm.k - 1
last = pm.k == pm["T"]
pm["event"] = (last & (pm.died == 1)).astype(int)
pm["leave"] = (last & (pm.left == 1)).astype(int)

# monthly probability of dropping out, among those who did not die that month
at_risk = pm[pm.event == 0]
p_den = at_risk.groupby(["a", "L"]).leave.mean().rename("p_den")     # given arm and prognosis
p_num = at_risk.groupby("a").leave.mean().rename("p_num")            # given arm only
pm = pm.join(p_den, on=["a", "L"]).join(p_num, on="a")
pm["w"] = ((1 - pm.p_num) / (1 - pm.p_den)).groupby(pm.id).cumprod()
# the weight for month k uses staying through months 1 to k-1
pm["w"] = pm.groupby("id").w.shift(1).fillna(1.0)
p_den.unstack().round(4)

# %%
# Figure: Control-arm survival in the simulated trial with dropout that depends on prognosis.
kmw = sp.kaplan_meier(pm, duration="k", start="k0", event="event", group="a", weights="w").survival_table
kmu = sp.kaplan_meier(d, duration="T", event="died", group="a").survival_table

fig, ax = plt.subplots(figsize=(6.6, 3.5))
for tab_, color, label in [(kmu, ORANGE, "Kaplan–Meier, unweighted"), (kmw, GREEN, "weighted for dropout")]:
    g = tab_[tab_.group == 0]
    ax.step(np.r_[0, g.time, MONTHS], np.r_[1, g.survival, g.survival.iloc[-1]], where="post",
            color=color, lw=2, label=label)
ax.plot(np.arange(MONTHS + 1), true_survival(0), color=INK, ls="--", lw=1.4, label="truth")
ax.set_xlabel("months since randomization"); ax.set_ylabel("share of controls surviving")
ax.yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
ax.legend(frameon=False)
fig.tight_layout()
plt.show()

end = kmw.groupby("group").survival.last()
print(f"weighted, month 60: control {end[0]:.3f}, treated {end[1]:.3f}, difference {end[1] - end[0]:.3f}")
print(f"largest weight: {pm.w.max():.1f}")

# %% [markdown]
# ### When another event comes first

# %%
r = np.random.default_rng(3)
n = 4000
drug = r.integers(0, 2, n)
t_cancer = r.exponential(100, n)                              # the drug does nothing here
t_other = r.exponential(np.where(drug == 1, 120, 60))         # and halves this hazard
first = np.minimum(t_cancer, t_other)
cr = pd.DataFrame({
    "drug": drug,
    "month": np.ceil(np.minimum(first, 120)),
    "cause": np.where(first > 120, 0, np.where(t_cancer < t_other, 1, 2)),   # 0 = alive at month 120
})
pd.crosstab(cr.drug, cr.cause.map({0: "alive", 1: "cancer death", 2: "other death"}), normalize="index").round(3)

# %%
ci = sp.cuminc(cr, duration="month", event="cause", group="drug")
cif = ci.cif_table.query("cause == 1").groupby("group").cif.last()
cancer = cr.assign(cancer=(cr.cause == 1).astype(int))
one_minus_km = 1 - sp.kaplan_meier(cancer, duration="month", event="cancer", group="drug") \
    .survival_table.groupby("group").survival.last()
cs = sp.cox("month ~ drug", data=cancer, event="cancer")

print(pd.DataFrame({"cumulative incidence of cancer death": cif,
                    "1 - Kaplan-Meier, other deaths censored": one_minus_km}).round(3))
print(f"\ncause-specific hazard ratio for cancer death: {np.exp(cs.params['drug']):.3f}")

# %% [markdown]
# ## Doing it by hand: survival curves from a pooled logistic model

# %% [markdown]
# ### One row per person per month

# %%
pm = nh.loc[nh.index.repeat(nh.survtime)].copy()
pm["time"] = pm.groupby("seqn").cumcount()                 # 0 for January 1983, up to 119
pm["event"] = ((pm.time == pm.survtime - 1) & (pm.death == 1)).astype(int)

print(f"{len(pm):,} person-months, {pm.event.sum()} deaths")
pm.loc[pm.seqn == pm.seqn[pm.event == 1].iloc[0], ["seqn", "qsmk", "survtime", "time", "event"]].tail(3)

# %% [markdown]
# ### A model for the hazard

# %%
HAZ = "event ~ qsmk + qsmk:time + qsmk:I(time**2) + time + I(time**2)"
binom = sm.families.Binomial()
fit_raw = smf.glm(HAZ, data=pm, family=binom).fit()

grid = pd.DataFrame({"time": np.tile(np.arange(120), 2), "qsmk": np.repeat([0, 1], 120)})

def curves(fit):
    """Survival after each of the 120 months, for qsmk = 0 and qsmk = 1."""
    h = np.asarray(fit.predict(grid)).reshape(2, 120)
    return np.cumprod(1 - h, axis=1)

S_raw = curves(fit_raw)
print(f"model: {S_raw[0, -1]:.4f} and {S_raw[1, -1]:.4f}")
print("Kaplan-Meier:", st.groupby("group").survival.last().round(4).tolist())

# %%
# Figure: Left: monthly hazards of death in the NHEFS.
h_fit = np.asarray(fit_raw.predict(grid)).reshape(2, 120)
raw = pm.assign(half=pm.time // 6).groupby(["qsmk", "half"]).event.mean().unstack(0)

fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.3))
for a, color in [(0, ORANGE), (1, BLUE)]:
    axes[0].plot(raw.index * 6 + 3, raw[a] * 1000, "o", color=color, ms=3.5, alpha=0.55)
    axes[0].plot(np.arange(120), h_fit[a] * 1000, color=color, lw=2)
    g = st[st.group == a]
    axes[1].step(np.r_[0, g.time, 120], np.r_[1, g.survival, g.survival.iloc[-1]], where="post",
                 color=color, lw=1, alpha=0.6)
    axes[1].plot(np.arange(121), np.r_[1, S_raw[a]], color=color, lw=2,
                 label=["kept smoking", "quit"][a])
axes[0].set_xlabel("month"); axes[0].set_ylabel("deaths per 1,000 person-months")
axes[1].set_xlabel("month"); axes[1].set_ylabel("share surviving")
axes[1].yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
axes[1].legend(frameon=False)
for ax in axes:
    ax.set_xticks(range(0, 121, 24))
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Weighting for who quit

# %%
CONF = ("sex + race + age + I(age**2) + C(education) + smokeintensity + I(smokeintensity**2)"
        " + smokeyrs + I(smokeyrs**2) + C(exercise) + C(active) + wt71 + I(wt71**2)")

ps_fit = smf.glm("qsmk ~ " + CONF, data=nh, family=binom).fit()
ps = ps_fit.predict(nh)
p_quit = nh.qsmk.mean()
nh["sw"] = np.where(nh.qsmk == 1, p_quit / ps, (1 - p_quit) / (1 - ps))
print(nh.sw.describe()[["mean", "min", "max"]].round(3).to_string())

# %%
pm["sw"] = pm.seqn.map(nh.set_index("seqn").sw)
fit_ipw = smf.glm(HAZ, data=pm, family=binom, freq_weights=pm.sw).fit()
S_ipw = curves(fit_ipw)
print(f"if no one had quit:   {S_ipw[0, -1]:.4f}")
print(f"if everyone had quit: {S_ipw[1, -1]:.4f}")
print(f"difference:           {S_ipw[1, -1] - S_ipw[0, -1]:+.4f}")

# %%
# Figure: Survival curves from the pooled logistic model before and after inverse probability weighting.
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.3), sharey=True)
for ax, S, title in [(axes[0], S_raw, "unadjusted"), (axes[1], S_ipw, "weighted for who quit")]:
    for a, color, label in [(0, ORANGE, "no one quits"), (1, BLUE, "everyone quits")]:
        ax.plot(np.arange(121), np.r_[1, S[a]], color=color, lw=2, label=label)
    ax.set_title(f"{title}: {S[0, -1]:.1%} and {S[1, -1]:.1%}", fontsize=9.5, color=INK)
    ax.set_xlabel("month"); ax.set_xticks(range(0, 121, 24))
axes[0].set_ylabel("share surviving")
axes[0].yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
axes[1].legend(frameon=False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Standardizing instead

# %%
fit_std = smf.glm(HAZ + " + " + CONF, data=pm, family=binom).fit()

def standardized(fit, people):
    out = []
    for a in (0, 1):
        g = people.loc[people.index.repeat(120)].assign(qsmk=a, time=np.tile(np.arange(120), len(people)))
        h = np.asarray(fit.predict(g)).reshape(len(people), 120)
        out.append(np.cumprod(1 - h, axis=1).mean(axis=0))      # multiply within person, then average
    return np.array(out)

S_std = standardized(fit_std, nh)
print(f"if no one had quit:   {S_std[0, -1]:.4f}")
print(f"if everyone had quit: {S_std[1, -1]:.4f}")
print(f"difference:           {S_std[1, -1] - S_std[0, -1]:+.4f}")

# %% [markdown]
# ### How uncertain is the difference?

# %%
X_ps = patsy.dmatrix(CONF, nh, return_type="dataframe")
k = np.arange(120)
cell_X = np.column_stack([np.ones(240), np.repeat([0, 1], 120), np.r_[0 * k, k], np.r_[0 * k, k ** 2],
                          np.tile(k, 2), np.tile(k ** 2, 2)])

def ip_survival(idx):
    """IP-weighted survival curves for the people in rows idx; weights re-estimated."""
    a = nh.qsmk.values[idx]; t = nh.survtime.values[idx]; dead = nh.death.values[idx] == 1
    X = X_ps.values[idx]
    p = sm.Logit(a, X).fit(disp=0).predict(X)
    w = np.where(a == 1, a.mean() / p, (1 - a.mean()) / (1 - p))
    deaths, at_risk = [], []
    for arm in (0, 1):
        m = a == arm
        deaths.append(np.bincount(t[m & dead] - 1, weights=w[m & dead], minlength=120))
        ended = np.bincount(t[m] - 1, weights=w[m], minlength=120)      # last month of each person
        at_risk.append(ended[::-1].cumsum()[::-1])                      # weight still alive in month k
    deaths, at_risk = np.concatenate(deaths), np.concatenate(at_risk)
    y = np.r_[np.ones(240), np.zeros(240)]
    fw = np.r_[deaths, at_risk - deaths]
    keep = fw > 0
    f = sm.GLM(y[keep], np.vstack([cell_X, cell_X])[keep], family=binom, freq_weights=fw[keep]).fit()
    return np.cumprod(1 - f.predict(cell_X).reshape(2, 120), axis=1)

check = ip_survival(np.arange(len(nh)))
print(f"collapsed fit: {check[0, -1]:.4f} and {check[1, -1]:.4f}")

r = np.random.default_rng(27)
boot = np.array([ip_survival(r.integers(0, len(nh), len(nh))) for _ in range(500)])
diff = boot[:, 1, :] - boot[:, 0, :]
lo, hi = np.percentile(diff, [2.5, 97.5], axis=0)
print(f"difference at month 120: {S_ipw[1, -1] - S_ipw[0, -1]:+.3f}, 95% interval {lo[-1]:+.3f} to {hi[-1]:+.3f}")

# %%
# Figure: The estimated effect of quitting on survival at each month: the weighted curve for everyone quitting minus the curve for no one quitting, with a 95 per cent...
d_hat = S_ipw[1] - S_ipw[0]
fig, ax = plt.subplots(figsize=(6.4, 3.2))
ax.fill_between(np.arange(1, 121), lo * 100, hi * 100, color=BLUE, alpha=0.15, lw=0)
ax.plot(np.arange(1, 121), d_hat * 100, color=BLUE, lw=2)
ax.axhline(0, color=INK, lw=0.8)
ax.set_xticks(range(0, 121, 24))
ax.set_xlabel("month"); ax.set_ylabel("difference in survival, points")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### Months of life

# %%
def months_lived(S):                    # S holds survival after months 1..120; survival at the start is 1
    return 1 + S[:-1].sum()

for label, S in [("unadjusted", S_raw), ("weighted", S_ipw)]:
    m0, m1 = months_lived(S[0]), months_lived(S[1])
    print(f"{label:>10}: {m0:.1f} months if no one quits, {m1:.1f} if everyone does, difference {m1 - m0:+.1f}")
b = np.array([months_lived(s[1]) - months_lived(s[0]) for s in boot])
print(f"95% bootstrap interval for the weighted difference: {np.percentile(b, 2.5):+.1f} to {np.percentile(b, 97.5):+.1f}")

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.kaplan_meier, sp.cox and sp.ipcw; sts, stcox and stcrreg; survfit, coxph and crr

# %% [markdown]
# ### Curves and the log-rank test

# %%
km = sp.kaplan_meier(nh, duration="survtime", event="death", group="qsmk")
tab = km.survival_table

def at(month):                      # the table has a row at each death; take the last one up to the month
    return tab[tab.time <= month].groupby("group").tail(1).assign(time=month)

print(pd.concat([at(60), at(120)]).sort_values(["group", "time"])
      .loc[:, ["group", "time", "survival", "std_err", "ci_lower", "ci_upper"]].round(4).to_string(index=False))
lr = sp.logrank_test(nh, duration="survtime", event="death", group="qsmk")
print(f"\nlog-rank chi-squared = {lr['test_statistic']:.2f}, p = {lr['p_value']:.4f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# stset survtime, failure(death)
# sts list, by(qsmk) at(60 120)
# sts test qsmk
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(survival)
#
# nh <- as.data.frame(read_dta("nhefs27.dta"))
# km <- survfit(Surv(survtime, death) ~ qsmk, data = nh, conf.type = "log-log")
# summary(km, times = c(60, 120))
# survdiff(Surv(survtime, death) ~ qsmk, data = nh)
# ```

# %% [markdown]
# ### Adjusted survival curves

# %%
HAZ_RHS = "qsmk + qsmk:time + qsmk:I(time**2) + time + I(time**2)"
g_ipw = sp.gformula_survival(nh, duration="survtime", event="death", treat="qsmk",
                             formula=HAZ_RHS, weights="sw")
print(g_ipw.summary())
g_std = sp.gformula_survival(nh, duration="survtime", event="death", treat="qsmk",
                             formula=HAZ_RHS + " + " + CONF)
print(g_std.summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# expand survtime
# bysort seqn: generate time = _n - 1
# generate event = (time == survtime - 1 & death == 1)
# generate timesq = time^2
# logit event i.qsmk i.qsmk#c.time i.qsmk#c.timesq c.time c.timesq ///
#     [pweight = sw], cluster(seqn) nolog
#
# * one grid of 120 months for each arm, then multiply
# keep if seqn == seqn[1]
# expand 2, generate(arm)
# replace qsmk = arm
# predict h, pr
# bysort arm (time): generate surv = exp(sum(ln(1 - h)))
# list arm time surv if inlist(time, 59, 119), noobs sep(2)
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# stteffects ra (sex race age smokeintensity smokeyrs wt71, weibull) (qsmk)
# ```

# %% [markdown]
# *R:*
#
# ```r
# pm <- nh[rep(seq_len(nrow(nh)), nh$survtime), c("seqn", "qsmk", "survtime", "death", "sw")]
# pm$time <- ave(pm$seqn, pm$seqn, FUN = seq_along) - 1
# pm$event <- as.integer(pm$time == pm$survtime - 1 & pm$death == 1)
#
# # quasibinomial: the same estimates as binomial, without a warning about the weights
# haz <- glm(event ~ qsmk * (time + I(time^2)), data = pm, weights = sw, family = quasibinomial)
# round(coef(haz), 7)
#
# curve <- function(arm) {
#   grid <- data.frame(qsmk = arm, time = 0:119)
#   cumprod(1 - predict(haz, grid, type = "response"))[c(60, 120)]
# }
# rbind("others" = curve(0), "quitters" = curve(1))
# ```

# %% [markdown]
# ### Restricted mean survival time

# %%
print(sp.rmst(nh, duration="survtime", event="death", group="qsmk", tau=120).summary())
print()
print(sp.rmst(nh, duration="survtime", event="death", group="qsmk", tau=120, weights="sw").summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# stci, rmean by(qsmk)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(survRM2)
#
# rmst2(nh$survtime, nh$death, nh$qsmk, tau = 120)
# ```

# %% [markdown]
# ### The Cox model

# %%
cox_raw = sp.cox("survtime ~ qsmk", data=nh, event="death")
cox_adj = sp.cox("survtime ~ qsmk + sex + race + age + smokeintensity + smokeyrs + wt71", data=nh, event="death")
cox_ipw = sp.cox("survtime ~ qsmk", data=nh, event="death", weights="sw",
                 ties="breslow", robust="hc0", ssc="stata")

rows = []
for label, c in [("unadjusted", cox_raw), ("covariates in the model", cox_adj), ("IP weighted", cox_ipw)]:
    b, se = c.params["qsmk"], c.std_errors["qsmk"]
    rows.append({"model": label, "hazard ratio": np.exp(b),
                 "low": np.exp(b - 1.96 * se), "high": np.exp(b + 1.96 * se)})
pd.DataFrame(rows).round(3)

# %% [markdown]
# *Stata:*
#
# ```stata
# stcox qsmk, efron
# stcox qsmk sex race age smokeintensity smokeyrs wt71, efron
# stset survtime [pweight = sw], failure(death)
# stcox qsmk
# ```

# %% [markdown]
# *R:*
#
# ```r
# raw <- coxph(Surv(survtime, death) ~ qsmk, data = nh, ties = "efron")
# adj <- coxph(Surv(survtime, death) ~ qsmk + sex + race + age + smokeintensity + smokeyrs + wt71,
#              data = nh, ties = "efron")
# ipw <- coxph(Surv(survtime, death) ~ qsmk, data = nh, weights = sw, robust = TRUE, ties = "breslow")
# t(sapply(list(unadjusted = raw, covariates = adj, weighted = ipw),
#          function(m) summary(m)$conf.int["qsmk", c(1, 3, 4)]))
# ```

# %% [markdown]
# ### Competing events

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# cancer = cr.assign(cancer=(cr.cause == 1).astype(int))
# cox = sp.cox("month ~ drug", data=cancer, event="cancer")
# fine_gray = sp.finegray(cr, duration="month", event="cause", x=["drug"], cause=1)
# print(f"cause-specific hazard ratio  {np.exp(cox.params['drug']):.4f}")
# print(f"subdistribution hazard ratio {fine_gray.shr[0]:.4f}")
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# stset month, failure(cause == 1)
# stcox drug, efron
# stcrreg drug, compete(cause == 2)
# ```

# %% [markdown]
# *R:*
#
# ```r
# cr <- as.data.frame(read_dta("cr27.dta"))
# cause_specific <- coxph(Surv(month, cause == 1) ~ drug, data = cr, ties = "efron")
# summary(cause_specific)$conf.int
#
# library(cmprsk)
# fine_gray <- crr(cr$month, cr$cause, cov1 = cbind(drug = cr$drug), failcode = 1, cencode = 0)
# summary(fine_gray)$conf.int
# ```

# %% [markdown]
# ### What else is there

# %%
X = ["sex", "race", "age", "education", "smokeintensity", "smokeyrs", "exercise", "active", "wt71"]
forest = sp.causal_survival(nh, time="survtime", event="death", treat="qsmk", covariates=X,
                            horizon=120, target="survival_probability", n_estimators=500, random_state=27)
print(forest.summary())


# %% [markdown]
# ## Asking the agent, and where agents go wrong: reading a hazard ratio as a causal effect

# %% [markdown]
# ### It is one number for something that changes

# %%
# Figure: The ratio of the two weighted hazards in the NHEFS at each month, from the pooled logistic model, with a 95 per cent bootstrap band.
def hazards(S):                                    # monthly hazards from a survival curve
    return 1 - S / np.r_[1, S[:-1]]

hr_t = hazards(S_ipw[1]) / hazards(S_ipw[0])
hr_boot = np.array([hazards(s[1]) / hazards(s[0]) for s in boot])
lo_h, hi_h = np.percentile(hr_boot, [2.5, 97.5], axis=0)

fig, ax = plt.subplots(figsize=(6.4, 3.3))
ax.fill_between(np.arange(1, 121), lo_h, hi_h, color=BLUE, alpha=0.15, lw=0)
ax.plot(np.arange(1, 121), hr_t, color=BLUE, lw=2)
ax.axhline(np.exp(cox_ipw.params["qsmk"]), color=INK, ls="--", lw=1)
ax.set_yscale("log"); ax.set_ylim(0.1, 5)
ax.set_yticks([0.2, 0.5, 1, 2, 4]); ax.set_yticklabels(["0.2", "0.5", "1", "2", "4"]); ax.minorticks_off()
ax.set_xticks(range(0, 121, 24))
ax.set_xlabel("month"); ax.set_ylabel("hazard ratio, quit against not")
fig.tight_layout()
plt.show()

# %%
rows = []
for months in (36, 72, 120):
    cut = nh.assign(death=((nh.death == 1) & (nh.survtime <= months)).astype(int),
                    survtime=nh.survtime.clip(upper=months))
    c = sp.cox("survtime ~ qsmk", data=cut, event="death", weights="sw", robust="hc0")
    rows.append({"follow-up, months": months, "deaths": int(cut.death.sum()),
                 "hazard ratio": np.exp(c.params["qsmk"])})
pd.DataFrame(rows).round(2)


# %% [markdown]
# ### It compares people who are no longer comparable

# %% [markdown]
# ### Adding covariates changes its meaning

# %% [markdown]
# ### It has no scale

# %% [markdown]
# ### What to ask for

# %% [markdown]
# ## Against the experimental benchmark: survival curves by arm in a trial, and why hazard ratios carry built-in selection

# %%
def trial(seed, n=20_000, hr=0.5, sigma=1.0, h0=0.004, months=120, stop=None):
    """Randomized trial. Person i has monthly hazard h0 * exp(sigma * u_i), times hr if treated.
    With stop set, treatment acts in months 1..stop only."""
    r = np.random.default_rng(seed)
    a = r.integers(0, 2, n)
    u = r.normal(0, 1, n)                              # frailty, unmeasured
    T = np.full(n, months); died = np.zeros(n, int); alive = np.ones(n, bool)
    for k in range(1, months + 1):
        effect = hr if (stop is None or k <= stop) else 1.0
        h = np.minimum(h0 * np.exp(sigma * u) * np.where(a == 1, effect, 1.0), 1.0)
        die = alive & (r.random(n) < h)
        T[die] = k; died[die] = 1; alive &= ~die
    return pd.DataFrame({"a": a, "u": u, "T": T, "died": died})

# the same world computed exactly, by averaging over the frailty distribution
U_NODES, U_WEIGHTS = np.polynomial.hermite_e.hermegauss(80)
U_WEIGHTS = U_WEIGHTS / U_WEIGHTS.sum()

def exact(hr=0.5, sigma=1.0, h0=0.004, months=120, stop=None):
    out = {}
    k = np.arange(1, months + 1)
    for a in (0, 1):
        effect = np.where(k <= (months if stop is None else stop), hr, 1.0) if a == 1 else np.ones(months)
        h = np.minimum(h0 * np.exp(sigma * U_NODES)[:, None] * effect[None, :], 1.0)   # person type by month
        S = np.cumprod(1 - h, axis=1)
        alive_before = np.c_[np.ones(len(U_NODES)), S[:, :-1]]
        share = U_WEIGHTS @ alive_before
        out[a] = {"survival": U_WEIGHTS @ S,                                 # of everyone randomized
                  "hazard": (U_WEIGHTS @ (alive_before * h)) / share,        # among those still alive
                  "frailty": (U_WEIGHTS @ (alive_before * U_NODES[:, None])) / share}
    return out


# %%
rows = []
for sigma in (0.0, 1.0, 1.5):
    d = trial(11, sigma=sigma)
    truth = exact(sigma=sigma)
    s = sp.kaplan_meier(d, duration="T", event="died", group="a").survival_table.groupby("group").survival.last()
    marginal = sp.cox("T ~ a", data=d, event="died")
    conditional = sp.cox("T ~ a + u", data=d, event="died")
    rows.append({
        "frailty spread": sigma,
        "true survival gain, month 120": truth[1]["survival"][-1] - truth[0]["survival"][-1],
        "Kaplan-Meier": s[1] - s[0],
        "Cox hazard ratio": np.exp(marginal.params["a"]),
        "Cox, frailty in the model": np.exp(conditional.params["a"]),
    })
pd.DataFrame(rows).round(3)

# %% [markdown]
# ### Where the 0.62 comes from

# %%
# Figure: A randomized trial in which treatment halves every person's hazard, computed exactly.
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.3))
months = np.arange(1, 121)
for sigma, style in [(0.0, ":"), (1.0, "--"), (1.5, "-")]:
    e = exact(sigma=sigma)
    axes[0].plot(months, e[1]["hazard"] / e[0]["hazard"], color=INK, ls=style, lw=1.8, label=f"spread {sigma}")
axes[0].set_ylim(0.45, 0.75)
axes[0].set_xlabel("month"); axes[0].set_ylabel("hazard ratio among those alive")
axes[0].legend(frameon=False, fontsize=8.5)
e = exact(sigma=1.5)
for a, color, label in [(0, ORANGE, "control"), (1, BLUE, "treated")]:
    axes[1].plot(months, e[a]["frailty"], color=color, lw=2, label=label)
axes[1].set_xlabel("month"); axes[1].set_ylabel("mean frailty of those alive")
axes[1].legend(frameon=False, fontsize=8.5)
for ax in axes:
    ax.set_xticks(range(0, 121, 24))
fig.tight_layout()
plt.show()

# %% [markdown]
# ### A treatment that harms and then looks protective

# %%
# Figure: A treatment that doubles every person's hazard for 24 months and does nothing afterwards (frailty spread 1.5).
e = exact(hr=2.0, sigma=1.5, stop=24)
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.3))
for a, color, label in [(0, ORANGE, "control"), (1, BLUE, "treated")]:
    axes[0].plot(np.arange(121), np.r_[1, e[a]["survival"]], color=color, lw=2, label=label)
axes[0].yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
axes[0].set_xlabel("month"); axes[0].set_ylabel("share surviving"); axes[0].legend(frameon=False)
ratio = e[1]["hazard"] / e[0]["hazard"]
axes[1].plot(months, ratio, color=INK, lw=2)
axes[1].axhline(1, color=MUTED, lw=0.8)
axes[1].axvline(24.5, color=MUTED, lw=0.8, ls=":")
axes[1].set_xlabel("month"); axes[1].set_ylabel("hazard ratio among those alive")
for ax in axes:
    ax.set_xticks(range(0, 121, 24))
fig.tight_layout()
plt.show()
print(f"hazard ratio in month 25: {ratio[24]:.2f}; in month 120: {ratio[-1]:.2f}")
print(f"survival at month 120: control {e[0]['survival'][-1]:.3f}, treated {e[1]['survival'][-1]:.3f}")

# %% [markdown]
# ### What the benchmark says

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: eight patients
#
# Eight patients are followed for up to 18 months. Their months and what
# happened in them:
#
# | patient | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
# |---|---|---|---|---|---|---|---|---|
# | month | 2 | 4 | 6 | 6 | 9 | 12 | 15 | 18 |
# | died | yes | no | yes | yes | no | yes | no | no |
#
# \(a\) Compute the Kaplan–Meier estimate of survival at 18 months. What do the
# two shortcuts, counting the censored as survivors and dropping them, give?
#
# \(b\) Compute the restricted mean survival time over the 18 months.
#
# \(c\) A corrected record shows that patient 2 died in month 4. Recompute the
# 18-month survival. What had the first calculation assumed about patient 2?

# %%
eight = pd.DataFrame({"month": [2, 4, 6, 6, 9, 12, 15, 18], "died": [1, 0, 1, 1, 0, 1, 0, 0]})
corrected = eight.assign(died=[1, 1, 1, 1, 0, 1, 0, 0])
for name, table in [("as first recorded", eight), ("patient 2 died in month 4", corrected)]:
    s = sp.kaplan_meier(table, duration="month", event="died").survival_table.survival.iloc[-1]
    area = sp.rmst(table, duration="month", event="died", tau=18).table.rmst[0]
    print(f"{name:26s}: survival at 18 months {s:.3f}, restricted mean {area:.1f} months")

# %% [markdown]
# ### By hand: a hazard ratio that drifts in two periods
#
# A trial randomizes 400 patients, 200 to each arm. In each arm 100 are robust
# and 100 are frail, and nobody records which. In each period a robust control
# dies with probability 0.2 and a frail control with probability 0.6. The
# treatment halves both probabilities, for every patient, in every period.
# Work with expected numbers.
#
# \(a\) Compute the hazard in each arm in period 1 and in period 2, and the
# ratio of hazards in each period.
#
# \(b\) What share of the survivors of period 1 are frail in each arm? Use it
# to explain the second ratio.
#
# \(c\) Compute survival after two periods in each arm. Does this comparison
# have the problem of part (b)?
#
# \(d\) Now suppose the treatment acts in period 1 only. Compute the hazard
# ratio in period 2 and say what a report by period would conclude.

# %% [markdown]
# ### Which problem is it?
#
# For each study, say whether the difficulty is one of censoring (and of which
# kind), of a competing event, of time zero, or of the hazard itself, and what
# you would do.
#
# \(a\) A cohort enrols patients from 2015 to 2019 and follows everyone to 31
# December 2020. Nobody is lost. In 2018 the eligibility rules were widened to
# admit patients with milder disease. The analyst writes: "all censoring is
# administrative and therefore independent".
#
# \(b\) In a trial of a demanding exercise programme, participants who feel
# worse stop coming to the clinic and are not seen again.
#
# \(c\) The outcome is a first stroke. Patients who die of other causes before
# any stroke are censored at death, and the paper reports "the ten-year risk
# of stroke" as one minus the Kaplan–Meier estimate.
#
# \(d\) In an insurance database, follow-up starts at diagnosis. Patients are
# classed as treated if they fill a prescription at any time afterwards.
#
# \(e\) A randomized trial follows every patient for ten years or until death.
# The paper reports the hazard ratio for years six to ten as "the effect of
# treatment among long-term survivors".

# %% [markdown]
# ### Compute: the two shortcuts in a trial with dropout
#
# The chapter dismissed two shortcuts on twelve patients: counting the
# censored as survivors, and dropping them. Try them on the simulated trial
# with dropout. For `gamma` of 0 and 1.5, draw `dropout_trial(5, gamma=gamma)`
# and compute the 60-month risk of death in each arm four ways: the truth from
# `true_survival`, one minus Kaplan–Meier, the share who died among patients
# who did not drop out, and the share who died among all patients with the
# lost counted as alive. \(a\) With `gamma = 0` dropout is unrelated to
# prognosis. Are the shortcuts right then? \(b\) With `gamma = 1.5`, compare
# the four estimates of the risk difference between the arms. One shortcut
# comes close to the truth. Should that change your view of it?

# %%
shortcut_rows = []
for gamma in (0.0, 1.5):
    sim = dropout_trial(5, gamma=gamma)
    for a in (0, 1):
        g = sim[sim.a == a]
        km_last = sp.kaplan_meier(g, duration="T", event="died").survival_table.survival.iloc[-1]
        shortcut_rows.append({"gamma": gamma, "arm": ["control", "treated"][a], "lost": g.left.mean(),
                              "truth": 1 - true_survival(a)[-1], "1 - Kaplan-Meier": 1 - km_last,
                              "lost dropped": g[g.left == 0].died.mean(), "lost counted as alive": g.died.mean()})
shortcuts = pd.DataFrame(shortcut_rows).set_index(["gamma", "arm"])
print(shortcuts.round(3).to_string())
print("\nrisk difference, treated minus control")
print((shortcuts.xs("treated", level="arm") - shortcuts.xs("control", level="arm")).drop(columns="lost").round(3).to_string())

# %% [markdown]
# ### Compute: take out the product terms
#
# The pooled logistic model of the chapter has the terms `qsmk:time` and
# `qsmk:I(time**2)`, and the chapter says that without them the model would
# force the two hazards to keep the same ratio. Refit the weighted model
# without them, on the person-month file `pm` with the weights `sw`. \(a\)
# Report the odds ratio for `qsmk`, survival at month 120 under each strategy,
# the largest gap between the two curves, and the difference in months lived
# out of 120, beside the same quantities from `S_ipw`. \(b\) Which number
# from the section on StatsPAI and Stata does the odds ratio reproduce, and
# why? \(c\) The two models agree at month 120. Is the simpler one then a
# safe choice?

# %%
fit_flat = smf.glm("event ~ qsmk + time + I(time**2)", data=pm, family=binom, freq_weights=pm.sw).fit()
S_flat = curves(fit_flat)
print(f"odds ratio for qsmk: {np.exp(fit_flat.params['qsmk']):.3f}")

def describe(S):
    gap = S[1] - S[0]
    worst = np.abs(gap).argmax()
    return {"no one quits, month 120": S[0, -1], "everyone quits, month 120": S[1, -1],
            "largest gap, points": 100 * gap[worst], "in month": worst + 1,
            "months lived, difference": months_lived(S[1]) - months_lived(S[0])}

pd.DataFrame({"with product terms": describe(S_ipw), "without": describe(S_flat)}).round(3)


# %% [markdown]
# ### Simulation: the same treatment, three hazard ratios
#
# A treatment such as surgery raises the risk of death at first and lowers it
# later. Simulate a trial of 20,000 patients over 60 months in which every
# patient has the same monthly hazard, 0.01, and the treatment doubles it in
# months 1 to 12 and halves it from month 13. There is no frailty, so the
# selection of [Exercise](https://brycewang-stanford.github.io/statspai-book/chapters/27-survival.html#exr-surv-hazard-by-hand) plays no part. Run the trial three
# times with `np.random.default_rng(2707)`: with no dropout, and with 3 and 6
# per cent of the patients under observation dropping out each month, at
# random and equally in both arms. \(a\) Dropout here satisfies independent
# censoring. What do you expect it to do to the Kaplan–Meier difference in
# survival at months 12 and 60, and to the Cox hazard ratio? \(b\) Compute
# them. \(c\) Which of the three hazard ratios is "the" hazard ratio of this
# treatment?

# %%
def crossing_trial(seed, n=20_000, dropout=0.0, horizon=60):
    """Everyone has the same hazard. Treatment doubles it for a year and halves it afterwards."""
    rng_x = np.random.default_rng(seed)
    arm = rng_x.integers(0, 2, n)
    t_end, dead, on_study = np.full(n, horizon), np.zeros(n, int), np.ones(n, bool)
    for mth in range(1, horizon + 1):
        h = 0.01 * np.where(arm == 1, 2.0 if mth <= 12 else 0.5, 1.0)
        dies = on_study & (rng_x.random(n) < h)
        leaves = on_study & ~dies & (rng_x.random(n) < dropout)      # the same in both arms, whoever they are
        t_end[dies | leaves] = mth
        dead[dies] = 1
        on_study &= ~dies & ~leaves
    return pd.DataFrame({"arm": arm, "t_end": t_end, "dead": dead})

mths = np.arange(1, 61)
S_cross = {a: np.cumprod(1 - 0.01 * (np.where(mths <= 12, 2.0, 0.5) if a else np.ones(60))) for a in (0, 1)}
km_cross, summary_cross = {}, {}
for name, rate in [("no dropout", 0.0), ("3% drop out each month", 0.03), ("6% drop out each month", 0.06)]:
    x = crossing_trial(2707, dropout=rate)
    km_cross[name] = sp.kaplan_meier(x, duration="t_end", event="dead", group="arm").survival_table
    at_12 = km_cross[name].query("time <= 12").groupby("group").survival.last()
    at_60 = km_cross[name].groupby("group").survival.last()
    summary_cross[name] = {"deaths seen": x.dead.sum(), "of them in year one": (x.t_end[x.dead == 1] <= 12).mean(),
                           "survival difference, month 12": at_12[1] - at_12[0],
                           "survival difference, month 60": at_60[1] - at_60[0],
                           "Cox hazard ratio": np.exp(sp.cox("t_end ~ arm", data=x, event="dead").params["arm"])}
summary_cross["truth"] = {"survival difference, month 12": S_cross[1][11] - S_cross[0][11],
                          "survival difference, month 60": S_cross[1][-1] - S_cross[0][-1]}
pd.DataFrame(summary_cross).T.round(3)

# %%
# Figure: Kaplan–Meier curves in the simulated trial of a treatment that doubles the hazard for a year and halves it afterwards, with no dropout and with 6 per cent of...
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.2), sharey=True)
for ax, name in zip(axes, ["no dropout", "6% drop out each month"]):
    for a, color, label in [(0, ORANGE, "control"), (1, BLUE, "treated")]:
        g = km_cross[name][km_cross[name].group == a]
        ax.step(np.r_[0, g.time], np.r_[1, g.survival], where="post", color=color, lw=1.8, label=label)
        ax.plot(np.r_[0, mths], np.r_[1, S_cross[a]], color=color, ls="--", lw=1)
    ax.set_title(f"{name}: hazard ratio {summary_cross[name]['Cox hazard ratio']:.2f}", fontsize=9.5, color=INK)
    ax.set_xlabel("month"); ax.set_xticks(range(0, 61, 12))
axes[0].set_ylabel("share surviving")
axes[0].yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
axes[0].legend(frameon=False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent a file from a health insurer, with adults
# diagnosed with high cholesterol and followed for up to ten years, and ask
# "do statins prevent cardiovascular death?" It returns this.
#
# > I defined statin users as patients with at least one statin prescription
# > during follow-up, and started follow-up at diagnosis. In a Cox model
# > adjusted for age, sex, diabetes and blood pressure, the hazard ratio for
# > cardiovascular death was 0.71 (95% CI 0.62 to 0.82), so statins lower each
# > patient's risk of cardiovascular death by 29 per cent. Patients who died
# > of other causes (1,340) or left the insurer (2,150) were censored. One
# > minus the Kaplan–Meier estimate gives a ten-year risk of cardiovascular
# > death of 9.8 per cent in users and 13.5 per cent in non-users. The test of
# > proportional hazards does not reject (p = 0.31), so the effect is constant
# > over time. From a Weibull model, median survival is 21.4 years in users.
#
# Find six problems. Then write the instruction that would have prevented
# them.
