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
# # Chapter 23 — Experiments and Quasi-Experiments
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*, Chapter 23
# (Stock and Watson, Chapter 13): the Tennessee class-size experiment
# (Project STAR), differences-in-differences for the New Jersey minimum
# wage (Card and Krueger, 1994), an event study of police presence and car
# thefts (Di Tella and Schargrodsky, 2004), and a regression discontinuity
# design for Head Start (Ludwig and Miller, 2007), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch23.do`](stata/ch23.do).
#
# Standard errors: `statsmodels`' cluster-robust covariance (as in the book)
# carries Stata's small-sample factor G/(G − 1) · (N − 1)/(N − K). For the
# two-way fixed-effects models the book uses `linearmodels.PanelOLS` with
# `cov_type="clustered"`, which by default applies **no** small-sample
# correction; here they are fitted with `sp.feols` and compared with Stata's
# `reghdfe`, which applies G/(G − 1) · (N − 1)/(N − K) with the fixed effects
# nested in the clusters left out of K. The book's standard errors of those
# models are therefore a little smaller than the ones below.
#
# Original code for this chapter:
# [`Chapter13-Experiments.qmd`](original/Chapter13-Experiments.qmd)
# ([sources and licence](original/README.md)).

# %%
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from dg_data import CACHE, read
from dgfit import Fit, scalars, summ


def rd(res) -> Fit:
    """An ``sp.rdrobust`` result in the layout of ``stata/prd23.ado``:
    conventional estimate (s.e.), robust bias-corrected estimate (robust s.e.),
    bandwidths and effective numbers of observations on each side."""
    mi = res.model_info
    pair = lambda v: (float(v[0]), float(v[1])) if isinstance(v, (tuple, list, np.ndarray)) else (float(v), float(v))
    h_l, h_r = pair(mi["bandwidth_h"])
    b_l, b_r = pair(mi["bandwidth_b"])
    cl, rb = mi["conventional"], mi["robust"]
    names = ["tau_cl", "tau_bc", "h_l", "h_r", "b_l", "b_r", "N_h_l", "N_h_r"]
    b = [cl["estimate"], rb["estimate"], h_l, h_r, b_l, b_r, mi["n_effective_left"], mi["n_effective_right"]]
    se = [cl["se"], rb["se"]] + [0.0] * 6
    return Fit(pd.Series(b, index=names, dtype=float), pd.Series(se, index=names, dtype=float),
               nobs=int(mi["n_left"] + mi["n_right"]))


# %% [markdown]
# ## Experimental estimates of the effect of class size reductions
#
# The outcome is the sum of the reading and mathematics scores; the
# treatment is the class type (`regular` is the base level, then
# `regular+aide` and `small`). Standard errors are clustered by school.

# %%
STAR = read("STAR.csv")
grades = {"K": "k", "1": "1", "2": "2", "3": "3"}
for g, s in grades.items():
    d = STAR[[f"read{s}", f"math{s}", f"star{s}", f"schoolid{s}"]].dropna()
    d["score"] = d[f"read{s}"] + d[f"math{s}"]
    # Stata: regress score aide small, vce(cluster schoolid<s>)
    globals()[f"sec23_1_grade{g}"] = sp.regress(f"score ~ C(star{s})", data=d, cluster=f"schoolid{s}")
print(sp.regtable([sec23_1_gradeK, sec23_1_grade1, sec23_1_grade2, sec23_1_grade3],
                  notes=["Each grade uses the students observed in that grade."], consistency_check=False))

# %% [markdown]
# ### Adding covariates (kindergarten)
#
# Teacher experience, school fixed effects and student characteristics.
# As in the book, `black` and `race` are built from `ethnicity` before the
# missing rows are dropped (a missing ethnicity counts as "other race").

# %%
STAR["black"] = (STAR.ethnicity == "afam").astype(int)
STAR["race"] = (~STAR.ethnicity.isin(["afam", "cauc"])).astype(int)
STAR["boy"] = (STAR.gender == "male").astype(int)
k = STAR[["readk", "mathk", "stark", "schoolidk", "experiencek", "boy", "lunchk", "black", "race"]].dropna().copy()
k["score"] = k.readk + k.mathk
k["lunchfree"] = (k.lunchk == "free").astype(int)  # base level "non-free"

# Stata: regress score aide small [experiencek] [boy lunchfree black race] [i.schoolidk], vce(cluster schoolidk)
sec23_2_m1 = sp.regress("score ~ C(stark)", data=k, cluster="schoolidk")
sec23_2_m2 = sp.regress("score ~ C(stark) + experiencek", data=k, cluster="schoolidk")
sec23_2_m3 = sp.regress("score ~ C(stark) + experiencek + C(schoolidk)", data=k, cluster="schoolidk")
sec23_2_m4 = sp.regress("score ~ C(stark) + experiencek + boy + lunchfree + black + race + C(schoolidk)",
                        data=k, cluster="schoolidk")
print(sp.regtable([sec23_2_m1, sec23_2_m2, sec23_2_m3, sec23_2_m4],
                  keep=["C(stark)[T.regular+aide]", "C(stark)[T.small]", "experiencek", "boy", "lunchfree",
                        "black", "race"]))

# %% [markdown]
# ## Differences-in-differences
#
# The textbook figure of the DiD estimator, from fixed numbers.

# %%
fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter([0, 1], [20, 30], color="steelblue", s=40, label="Control Group")
ax.scatter([0, 1, 1], [40, 50, 80], color="black", s=40, label="Treatment Group")
ax.plot([0, 1], [40, 80], color="black"); ax.plot([0, 1], [20, 30], color="steelblue")
ax.plot([0, 1], [40, 50], color="black", linestyle="--", linewidth=1)
ax.plot([1, 1], [50, 80], color="steelblue", linestyle="--", linewidth=1)
ax.text(1.02, 65, r"$\hat{\beta}^{DiD}$", fontsize=12)
ax.set_xlim(-0.5, 1.5); ax.set_ylim(0, 90); ax.set_xticks([0, 1]); ax.set_xticklabels([r"$t=1$", r"$t=2$"])
ax.set_xlabel("Time period"); ax.set_ylabel("Outcome (Y)"); ax.legend(loc="upper left", frameon=False)
plt.show()

# %% [markdown]
# ### Application: the effect of the minimum wage on employment
#
# Full-time-equivalent employment, the stores observed in both waves
# (state = 1 is New Jersey, time = 1 is after the increase).

# %%
ck = read("CK1994.dta")
ck["fte"] = ck.empft + ck.emppt / 2 + ck.nmgrs
ck = ck.dropna(subset=["fte"])
ck = ck[ck.groupby("store")["store"].transform("count") == 2].copy()

# Stata: summarize fte if state == s & time == t
m = sp.sumstats(ck.assign(cell=ck.state * 2 + ck.time), vars=["fte"], by="cell", stats=["mean"],
                output="dataframe")
print(m)
cell = lambda s, t: float(ck.fte[(ck.state == s) & (ck.time == t)].mean())
n1, n2, p1, p2 = cell(1, 0), cell(1, 1), cell(0, 0), cell(0, 1)
sec23_3_means = scalars(nj_before=n1, nj_after=n2, nj_diff=n2 - n1, pa_before=p1, pa_after=p2,
                        pa_diff=p2 - p1, did=(n2 - n1) - (p2 - p1))
print(pd.DataFrame({"New Jersey": [n1, n2, n2 - n1], "Pennsylvania": [p1, p2, p2 - p1],
                    "Difference": [p1 - n1, p2 - n2, (n2 - n1) - (p2 - p1)]},
                   index=["Before Increase", "After Increase", "Difference"]).round(2))

# %% [markdown]
# The DiD estimator as a regression of the change in employment on the
# treatment indicator (HC1 standard errors), as the pooled regression with
# the interaction (clustered by store) and with store and period fixed
# effects.

# %%
w = ck.sort_values(["store", "time"])
dy = pd.DataFrame({"DeltaY": w.fte[w.time == 1].to_numpy() - w.fte[w.time == 0].to_numpy(),
                   "D": w.state[w.time == 1].to_numpy()})
# Stata: regress DeltaY D, robust
sec23_4_fd = sp.regress("DeltaY ~ D", data=dy, robust="hc1")

ck["D"], ck["Period"] = ck.state, ck.time
ck["DP"] = ck.D * ck.Period
# Stata: regress fte D Period DP, vce(cluster store)
sec23_4_pooled = sp.regress("fte ~ D + Period + DP", data=ck, cluster="store")
# Stata: reghdfe fte DP, absorb(store time) vce(cluster store)
sec23_4_twfe = sp.feols("fte ~ DP | store + time", data=ck, vcov={"CL1": "store"})
print(sp.regtable([sec23_4_fd, sec23_4_pooled, sec23_4_twfe],
                  notes=["Column 1: one row per store (the change); columns 2-3: two rows per store."],
                  consistency_check=False))

# %% [markdown]
# ## Event study: the impact of police presence on car thefts
#
# Blocks with a protected Jewish institution (`D = 1`) received police
# protection after the July 1994 terrorist attack; `Period = 1` from August.

# %%
ds = read("DS2004.dta").rename(columns={"sameblock": "D"})
ds["Period"] = (ds.month > 7).astype(int)
# Stata: summarize thefts D Period, detail
sec23_5_summ = summ(ds, ["thefts", "D", "Period"])

avg = ds.groupby(["month", "D"])["thefts"].mean().unstack()
plt.figure(figsize=(6, 4))
plt.plot(avg.index, avg[0], marker="o", label="D=0"); plt.plot(avg.index, avg[1], marker="o", label="D=1")
plt.axvline(x=8, color="black", linestyle="--", label="$t_0$")
plt.xlabel("Month"); plt.ylabel("Average number of car thefts"); plt.legend(frameon=False)
plt.show()

# %%
ds = ds[ds.month != 7].copy()  # July, the month of the attack, is left out
ds["DP"] = ds.D * ds.Period
# Stata: reghdfe thefts DP, absorb(block month) vce(cluster block)
sec23_6_twfe = sp.feols("thefts ~ DP | block + month", data=ds, vcov={"CL1": "block"})
print(sec23_6_twfe.summary())

# %%
events = {"lead4": 4, "lead3": 5, "lead2": 6, "lead0": 8, "lag1": 9, "lag2": 10, "lag3": 11, "lag4": 12}
for name, month in events.items():
    ds[name] = ((ds.D == 1) & (ds.month == month)).astype(int)
leads_lags = ["lead4", "lead3", "lead0", "lag1", "lag2", "lag3", "lag4"]  # June (lead2) is the base
# Stata: reghdfe thefts lead4 lead3 lead0 lag1 lag2 lag3 lag4, absorb(block month) vce(cluster block)
sec23_7_event_fe = sp.feols(f"thefts ~ {' + '.join(leads_lags)} | block + month", data=ds, vcov={"CL1": "block"})
# Stata: regress thefts lead4 ... lag4 i.month i.block, vce(cluster block)
event_ols = sp.regress(f"thefts ~ {' + '.join(leads_lags)} + C(month) + C(block)", data=ds, cluster="block")
# Compared: the leads, lags and month effects (the block dummies' standard
# errors are numerically zero, one dummy per cluster, in StatsPAI and Stata alike).
keep = leads_lags + [t for t in event_ols.params.index if t.startswith("C(month)")]
sec23_7_event_ols = Fit(event_ols.params[keep], event_ols.std_errors[keep], nobs=int(event_ols.nobs))

theta = event_ols.params[leads_lags].to_numpy()
theta_se = event_ols.std_errors[leads_lags].to_numpy()
theta, theta_se = np.insert(theta, 2, 0.0), np.insert(theta_se, 2, 0.0)
xax = np.arange(-3, 5)
plt.figure(figsize=(6, 4))
plt.errorbar(xax, theta, yerr=1.96 * theta_se, fmt="o-", color="steelblue", capsize=5, label="Estimates")
plt.axvline(x=-1, linestyle="--", color="black"); plt.axhline(y=0, linestyle="--", color="black")
plt.xlabel("Period"); plt.ylabel("ATT estimates"); plt.grid(True); plt.legend()
plt.show()

# %% [markdown]
# ### Differences-in-differences with covariates: normalized differences
#
# Means and variances of the block characteristics by treatment group, and
# the normalized difference (x̄₁ − x̄₀) / √((s₁² + s₀²) / 2), over the rows
# of the panel without July. (`sp.bal_tab` reports a standardized difference
# for binary covariates on √(p(1 − p)), the R `cobalt` convention, which
# differs slightly from the sample variances used here.)

# %%
covariates = ["public", "gasstation", "bank"]
# Stata: summarize <cov> if D == 1 / if D == 0
g = sp.sumstats(ds, vars=covariates, by="D", stats=["mean", "sd"], output="dataframe")
print(g)
bal = {}
for v in covariates:
    mt, mc = ds.loc[ds.D == 1, v].mean(), ds.loc[ds.D == 0, v].mean()
    vt, vc = ds.loc[ds.D == 1, v].var(), ds.loc[ds.D == 0, v].var()
    bal.update({f"mt_{v}": mt, f"mc_{v}": mc, f"vt_{v}": vt, f"vc_{v}": vc, f"nd_{v}": (mt - mc) / np.sqrt((vt + vc) / 2)})
sec23_8_balance = scalars(**bal)
print(pd.DataFrame({v: [bal[f"{s}_{v}"] for s in ("mt", "mc", "vt", "vc", "nd")] for v in covariates},
                   index=["Mean Treated", "Mean Control", "Variance Treated", "Variance Control",
                          "Normalized Difference"]).T.round(3))

# %% [markdown]
# ## Regression discontinuity designs
#
# A hypothetical sharp design (simulated, seed 45 as in the book) with
# separate linear fits on each side of the cutoff W = 2. The draws are
# written to the data cache so that the Stata run uses the same numbers.

# %%
np.random.seed(45)
W = np.random.uniform(0, 4, 100)
y = 0.8 * W - 0.95 * (W >= 2) + np.random.uniform(0, 2, 100)
sim = pd.DataFrame({"W": W, "y": y})
(CACHE / "sim").mkdir(parents=True, exist_ok=True)
sim.to_csv(CACHE / "sim" / "ch23_rd_sim.csv", index=False, float_format="%.17g")
# Stata: regress y W if W < 2 ; regress y W if W >= 2
sec23_9_left = sp.regress("y ~ W", data=sim[sim.W < 2])
sec23_9_right = sp.regress("y ~ W", data=sim[sim.W >= 2])

fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(W, y, color="steelblue", s=20, label="Data")
ax.axvline(x=2, color="black", linestyle="--", linewidth=1.5)
for side, res in ((sim.W < 2, sec23_9_left), (sim.W >= 2, sec23_9_right)):
    ws = np.sort(sim.W[side].to_numpy())
    ax.plot(ws, res.params.iloc[0] + res.params["W"] * ws, color="black", linewidth=1.5)
ax.set_xlabel("W"); ax.set_ylabel("Y")
plt.show()

# %% [markdown]
# ### Application: the effect of an anti-poverty program on child mortality
#
# Ludwig and Miller (2007): Head Start funding was targeted at the 300
# poorest counties, a 1960 poverty rate of 59.1984 % or more. The outcome is
# the mortality rate of children aged 5–9 from causes Head Start could
# affect.

# %%
lm = read("LM2007.dta")
# Stata: summarize mort_age59_related_postHS povrate60, detail
sec23_10_summ = summ(lm, ["mort_age59_related_postHS", "povrate60"])

# Stata: rdrobust mort_age59_related_postHS povrate60, c(59.1984)
rdd = sp.rdrobust(lm, y="mort_age59_related_postHS", x="povrate60", c=59.1984)
sec23_11_rd = rd(rdd)
print(rdd.summary())

# %%
# The book's figure: 20 quantile-spaced bins and a fourth-order global polynomial on each side.
fig, ax = sp.rdplot(lm.dropna(subset=["mort_age59_related_postHS", "povrate60"]),
                    y="mort_age59_related_postHS", x="povrate60", c=59.1984, nbins=20, binselect="qs", p=4,
                    hide_ci=True, figsize=(6, 4), x_label="Poverty Rate", y_label="Mortality Rate")
plt.show()
