# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 17 — Causal Survival Analysis
#
# Hernán and Robins, *Causal Inference: What If*, Programs 17.1–17.5, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch17.do`](stata/ch17.do) runs `chapter17.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Death between 1983
# and 1992 among the NHEFS smokers.
#
# Original code for this chapter:
# [`chapter17.ipynb`](original/python/chapter17.ipynb),
# [`chapter17.R`](original/r/chapter17.R),
# [`chapter17.sas`](original/sas/chapter17.sas) and
# [`chapter17.do`](original/stata/chapter17.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from whatif_data import read_data, boot_samples
from whatiffit import COVARS, COVAR_NAMES, pick, summ

nhefs = read_data()
nhefs["survtime"] = np.where(nhefs.death == 1, (nhefs.yrdth - 83) * 12 + nhefs.modth, 120.0)

# %% [markdown]
# ## Program 17.1 — Kaplan–Meier curves

# %%
for dd in (0, 1):
    for a in (0, 1):
        globals()[f"ex17_1_tab_d{dd}_a{a}"] = float(((nhefs.death == dd) & (nhefs.qsmk == a)).sum())
km = sp.kaplan_meier(nhefs, duration="survtime", event="death", group="qsmk")
table = km.survival_table
for a in (0, 1):
    g = table[table.group.astype(float) == a]
    for t in (24, 48, 72, 96, 120):
        globals()[f"ex17_1_s{a}_t{t}"] = float(g.survival[g.time <= t].iloc[-1])
fig = km.plot()
plt.show()

# %% [markdown]
# ## Program 17.2 — A pooled logistic hazards model
#
# One row per person-month; survival is the product of (1 − hazard).
# ```stata
# logistic event qsmk qsmk#c.time qsmk#c.time#c.time c.time c.time#c.time
# ```

# %%
def person_time(people):
    n = people.survtime.astype(int).to_numpy()
    pt = people.loc[people.index.repeat(n)].copy()
    pt["time"] = np.concatenate([np.arange(k) for k in n]).astype(float)
    pt["event"] = ((pt.time == pt.survtime - 1) & (pt.death == 1)).astype(float)
    return pt.reset_index(drop=True)


def survival(model, people, months=(23, 59, 119)):
    """Average survival at the given months with everyone set to a = 0 and 1."""
    out = {}
    base = people.loc[people.index.repeat(120)].copy()
    base["time"] = np.tile(np.arange(120.0), len(people))
    for a in (0, 1):
        h = np.asarray(model.predict(base.assign(qsmk=float(a))), float).reshape(len(people), 120)
        # predict stores the hazard as float, and so is 1 - hazard
        keep_k = (1 - h.astype("float32")).astype("float32").astype(float)
        s = np.cumprod(keep_k, axis=1)
        for t in months:
            out[a, t] = float(s[:, t].mean())
    return out


hz = ["qsmk", "qsmk:time", "qsmk:I(time ** 2)", "time", "I(time ** 2)"]
hazard = "event ~ qsmk + qsmk:time + qsmk:I(time**2) + time + I(time**2)"
pt = person_time(nhefs)
ex17_2_events = float(pt.event.sum())
ex17_2_persontime = float(len(pt))
m2 = sp.logit(hazard, data=pt)
ex17_2_logit = pick(m2, hz)
s = survival(m2, nhefs.iloc[:1])        # no covariates: one subject suffices
for (a, t), v in s.items():
    globals()[f"ex17_2_s{a}_t{t}"] = v

# %% [markdown]
# ## Program 17.3 — IP weighted hazards

# %%
def ip_weights(people):
    den = np.asarray(sp.logit(f"qsmk ~ {COVARS}", data=people).predict(people), float)
    num = float(people.qsmk.mean())
    return np.where(people.qsmk == 1, num / den, (1 - num) / (1 - den))


def ipw_survival(people, cluster):
    p = people.assign(sw=ip_weights(people))
    rows = person_time(p)
    m = sp.logit(hazard, data=rows, weights="sw", cluster=cluster)
    s = survival(m, p.iloc[:1], months=(119,))
    return m, p, s[0, 119], s[1, 119]


m3, p3, s0, s1 = ipw_survival(nhefs, "seqn")
ex17_3_sw = summ(person_time(p3), ["sw"])
ex17_3_logit = pick(m3, hz)
ex17_3_s0, ex17_3_s1, ex17_3_diff = s0, s1, s1 - s0
print(f"10-year survival: no cessation {s0:.4f}, cessation {s1:.4f}, difference {s1 - s0:.4f}")

# %%
rows = []
for sample in boot_samples("ch17_ipw", nhefs):
    _, _, b0, b1 = ipw_survival(sample, "newseqn")
    rows.append((b0, b1, b1 - b0))
boot = pd.DataFrame(rows, columns=["a0", "a1", "diff"])
for v in boot:
    globals()[f"ex17_3_boot_mean_{v}"] = float(boot[v].mean())
    globals()[f"ex17_3_boot_se_{v}"] = float(boot[v].std(ddof=1))

# %% [markdown]
# ## Program 17.4 — The parametric g-formula for survival

# %%
gf = f"{hazard} + {COVARS}"
pt = person_time(nhefs)
m4 = sp.logit(gf, data=pt, cluster="seqn")
ex17_4_logit = pick(m4, hz + COVAR_NAMES)
s = survival(m4, nhefs, months=(119,))
ex17_4_s0, ex17_4_s1 = s[0, 119], s[1, 119]
ex17_4_diff = ex17_4_s1 - ex17_4_s0
print(f"standardized 10-year survival: {ex17_4_s0:.4f} vs {ex17_4_s1:.4f}")

# %% [markdown]
# The same g-formula in one call, `sp.gformula_survival` (StatsPAI 1.48.0).
# It keeps the hazards in double precision, where the book's `predict`
# stores them as floats, so it is compared with a `predict double` run of
# the same model. Its delta-method standard errors have no counterpart in
# the book (which bootstraps) and are not compared.

# %%
gfs = sp.gformula_survival(nhefs, duration="survtime", event="death", treat="qsmk", formula=gf, id="seqn")
print(gfs)
ex17_4_gf_s0, ex17_4_gf_s1 = gfs.survival[0], gfs.survival[1]
ex17_4_gf_diff = ex17_4_gf_s1 - ex17_4_gf_s0

# %%
# the book's bootstrap program adds smkintensity82_71 to the hazard model
gfb = gf + " + smkintensity82_71"
rows = []
for sample in boot_samples("ch17_gf", nhefs):
    m = sp.logit(gfb, data=person_time(sample))
    s = survival(m, sample, months=(119,))
    rows.append((s[0, 119], s[1, 119], s[1, 119] - s[0, 119]))
boot = pd.DataFrame(rows, columns=["a0", "a1", "diff"])
for v in boot:
    globals()[f"ex17_4_boot_mean_{v}"] = float(boot[v].mean())
    globals()[f"ex17_4_boot_se_{v}"] = float(boot[v].std(ddof=1))

# %% [markdown]
# ## Program 17.5 — A structural nested accelerated failure time model
#
# g-estimation among the subjects who died within 120 months, with `sp.logit`
# for E[A | L] and `sp.snaft` (StatsPAI 1.48.0) for the book's estimating
# function (written in Mata in the book). The function counts which subjects
# are artificially censored, so it is a step function of ψ: `sp.snaft` finds
# every jump, reports the interval where the function is minimal (and its
# midpoint) and the 95% set where it stays below 3.84. The book searches the
# limits on a grid of step 0.0001 from its optimum; that search is repeated
# with `statistic()`, and the exact limits are compared too.

# %%
x5 = ("sex + race + age + I(age**2) + C(education) + smokeintensity + I(smokeintensity**2) + smokeyrs"
      " + I(smokeyrs**2) + C(exercise) + C(active) + wt71 + I(wt71**2)")
q = sp.logit(f"qsmk ~ {x5}", data=nhefs)
dead = nhefs.assign(p_qsmk=np.asarray(q.predict(nhefs), float).astype("float32").astype(float))
dead = dead[(dead.death == 1) & (dead.survtime <= 120)].sort_values("seqn")
ex17_5_n = float(len(dead))
sn = sp.snaft(dead, duration="survtime", event="death", treat="qsmk", horizon=120, propensity="p_qsmk")
print(sn)
eef = sn.statistic
ex17_5_psi = float(sn.psi)
ex17_5_obj = float(sn.objective)
for j, v in enumerate([-0.2, -0.1, -0.05, 0, 0.05, 0.1, 0.2], start=1):
    globals()[f"ex17_5_grid{j}"] = eef(v)
lo = ex17_5_psi
while eef(lo) < 3.84:
    lo -= 0.0001
hi = ex17_5_psi
while eef(hi) < 3.84:
    hi += 0.0001
ex17_5_lo, ex17_5_hi = lo, hi
ex17_5_ci_lo, ex17_5_ci_hi = sn.ci
print(f"psi = {ex17_5_psi:.4f} (95% {lo:.4f} to {hi:.4f}); survival-time ratio exp(-psi) = "
      f"{np.exp(-ex17_5_psi):.4f}")
grid = np.round(np.arange(-0.5, 0.5, 0.0001), 4)
plt.figure(figsize=(7, 3.5))
plt.plot(grid, [eef(v) for v in grid])
plt.axhline(3.84, color="firebrick", lw=0.8)
plt.xlabel("psi")
plt.ylabel("estimating function")
plt.show()

# %%
# psi is not a point here: any value on the flat bottom of the estimating
# function minimises it, so the minimum is what the two programs must share.
PARITY_OBJECTIVE = {"ex17_5_psi": "ex17_5_obj"}
PARITY_NOTES = {
    "ex17_5_psi": "the estimating function is a step function: it equals its minimum 0.0021517 for every "
                  "psi in [-0.051293, -0.042560]; sp.snaft reports the midpoint -0.046926, Stata's optimizer "
                  "stops at -0.045017 inside that interval. The minimum value and the confidence limits agree",
}
