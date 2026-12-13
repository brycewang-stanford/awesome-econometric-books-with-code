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
# # Chapter 25 — Synthetic Difference-in-Differences
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 25](https://matheusfacure.github.io/python-causality-handbook/25-Synthetic-Diff-in-Diff.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch25.do`](stata/ch25.do).
#
# California's Proposition 99 again (see Chapter 15). The book builds
# synthetic difference-in-differences (SDID) by hand: unit weights from a
# penalised least-squares fit with an intercept, time weights from another,
# both solved with `cvxpy`, then a weighted difference-in-differences
# regression. `sp.sdid` is the estimator of Arkhangelsky et al. (2021) as
# in R's `synthdid` and Stata's `sdid` (Clarke et al.), which solve the
# same two weight problems by Frank–Wolfe iterations; `method="sc"` and
# `method="did"` give synthetic control and plain DiD in the same frame.
#
# **The book's numbers differ slightly.** The book solves the weight
# problems exactly (`cvxpy`) and computes the penalty from the
# first-differences of the controls' pre-period outcomes, while `synthdid`
# stops Frank–Wolfe at a tolerance and sparsifies the weights; the book
# reports an SDID effect of about −15.6 and an SC effect of about −19.5. The
# StatsPAI results are compared with Stata's `sdid`, which follows
# `synthdid`.
#
# The placebo standard errors are random (placebo states drawn at random)
# and are printed, not compared.
#
# Original code for this chapter:
# [`25-Synthetic-Diff-in-Diff.ipynb`](original/causal-inference-for-the-brave-and-true/25-Synthetic-Diff-in-Diff.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read, save_sim
from fbfit import Fit, scalars

# %%
data = read("smoking.csv")[["state", "year", "cigsale", "california", "after_treatment"]]
data = data.rename(columns={"california": "treated"}).astype({"treated": int, "after_treatment": int,
                                                             "state": int, "year": int})
data["treat"] = data["treated"] * data["after_treatment"]
print(data.query("state == 3 & year >= 1986 & year <= 1990"))
data_piv = data.pivot(index="year", columns="state", values="cigsale")

# %% [markdown]
# ## Difference-in-differences
#
# ```stata
# regress cigsale c.after_treatment##c.treated
# ```

# %%
ex25_1 = sp.regress("cigsale ~ after_treatment * treated", data=data)
print("DiD ATT: ", ex25_1.params["after_treatment:treated"].round(3))

plt.figure(figsize=(10, 5))
plt.plot(data_piv.drop(columns=[3]), color="C1", alpha=0.3)
plt.plot(data_piv.drop(columns=[3]).mean(axis=1), lw=3, color="C1", ls="dashed", label="Control Avg.")
plt.plot(data_piv[3], color="C0", label="California")
plt.vlines(x=1988, ymin=40, ymax=300, linestyle=":", lw=2, label="Proposition 99", color="black")
plt.legend()
plt.ylabel("Cigarette Sales")
plt.title("Non-Parallel Trends")
plt.show()

# %% [markdown]
# The same estimate by the book's two-way demeaning (state mean and year
# mean subtracted, the grand mean left in the intercept).
#
# ```stata
# regress dm_cigsale dm_treat
# ```

# %%
def demean(df, col, by=("state", "year")):
    out = df[col].copy()
    for b in by:
        out = out - df.groupby(b)[col].transform("mean")
    return df.assign(**{col: out})


ex25_2 = sp.regress("cigsale ~ treat", data=data.pipe(demean, "treat").pipe(demean, "cigsale"))
print(ex25_2.summary())

# %% [markdown]
# ## Synthetic control
#
# ```stata
# sdid cigsale state year treat, method(sc) vce(noinference)
# ```

# %%
sc_res = sp.sdid(data, outcome="cigsale", unit="state", time="year", treated_unit=3,
                 treatment_time=1989, method="sc", se_method="noinference")
sc_weights = sc_res.model_info["unit_weights"].set_index("unit")["weight"].rename("sc_w")
sc_weights.index = sc_weights.index.astype(int)
print("SC ATT: ", round(sc_res.estimate, 4))
ex25_3 = scalars(att=sc_res.estimate, **{f"w{u}": w for u, w in sc_weights.items()})

sc = data_piv.drop(columns=[3]).dot(sc_weights)
plt.plot(sc, label="Synthetic Control")
plt.plot(data_piv[3], label="California", color="C1")
plt.hlines(data_piv[3].loc[1989:].mean(), 1988, 2000, color="C1", ls="dashed")
plt.hlines(sc.loc[1989:].mean(), 1988, 2000, color="C0", ls="dashed")
plt.vlines(x=1988, ymin=40, ymax=140, linestyle=":", lw=2, label="Proposition 99", color="black")
plt.title("SC Estimation")
plt.ylabel("Cigarette Sales")
plt.legend()
plt.show()

# %% [markdown]
# Synthetic control as a regression: year-demeaned outcome on the
# year-demeaned treatment, without an intercept, weighted by the SC weights
# (California's weight is the book's `1/38`; `1e-10` is added to every
# weight as in the book).
#
# ```stata
# regress dm_cigsale dm_treat [aweight = w + 1e-10], noconstant
# ```

# %%
data_w = data.join(sc_weights, on="state").fillna({"sc_w": 1 / len(sc_weights)})
data_w = data_w.pipe(demean, "treat", by=("year",)).pipe(demean, "cigsale", by=("year",))
data_w["w"] = data_w["sc_w"] + 1e-10
ex25_4 = sp.regress("cigsale ~ treat - 1", data=data_w, weights="w")
print(ex25_4.summary())

# %% [markdown]
# ## Synthetic difference-in-differences
#
# ```stata
# sdid cigsale state year treat, vce(noinference)
# ```

# %%
sdid = sp.sdid(data, outcome="cigsale", unit="state", time="year", treated_unit=3,
               treatment_time=1989, se_method="noinference")
unit_weights = sdid.model_info["unit_weights"].set_index("unit")["weight"].rename("unit_weights")
unit_weights.index = unit_weights.index.astype(int)
time_weights = sdid.model_info["time_weights"].rename("time_weights")
time_weights.index = time_weights.index.astype(int)
print("SDID ATT:", sdid.estimate)
print(time_weights.round(3).tail())
print(unit_weights.round(3).head())
ex25_5 = scalars(att=sdid.estimate, **{f"w{u}": w for u, w in unit_weights.items()},
                 **{f"l{t}": w for t, w in time_weights.items()})

# %% [markdown]
# The SDID estimate is the interaction of a difference-in-differences
# regression weighted by unit weight × time weight (post-treatment years
# weighted 1/12, California 1), as the book shows.
#
# ```stata
# regress cigsale c.after_treatment##c.treated [aweight = weights + 1e-10]
# ```

# %%
did_data = (data.join(time_weights, on="year").join(unit_weights, on="state")
            .fillna({"time_weights": 1 / data.query("after_treatment == 1")["year"].nunique(),
                     "unit_weights": 1 / data.query("treated == 1")["state"].nunique()}))
did_data["weights"] = (did_data["time_weights"] * did_data["unit_weights"]).round(10) + 1e-10
ex25_6 = sp.regress("cigsale ~ after_treatment * treated", data=did_data, weights="weights")
print(ex25_6.summary())

sc_did = data_piv.drop(columns=[3]).values @ unit_weights.values
fig, ax1 = plt.subplots(figsize=(12, 5))
ax1.plot(data_piv.index, sc_did, label="Synthetic Control (SDID)")
ax1.plot(data_piv.index, data_piv[3], label="California")
ax1.vlines(1989, data_piv[3].min(), sc_did.max(), color="black", ls="dotted", label="Prop. 99")
ax1.legend()
ax2 = ax1.twinx()
ax2.bar(time_weights.index, time_weights, alpha=0.3)
ax2.set_ylim(0, 3)
ax2.set_ylabel("Time Weights")
plt.show()

# %% [markdown]
# ## Effect by year
#
# One SDID per post-treatment year, keeping the pre-treatment years and
# that year.
#
# ```stata
# forvalues y = 1989/2000 {
#     sdid cigsale state year treat if year < 1989 | year == `y', vce(noinference)
# }
# ```

# %%
effects = pd.Series({year: sp.sdid(data.query(f"after_treatment == 0 | year == {year}"), outcome="cigsale",
                                   unit="state", time="year", treated_unit=3, treatment_time=year,
                                   se_method="noinference").estimate
                     for year in range(1989, 2001)})
ex25_7 = scalars(**{f"y{y}": e for y, e in effects.items()})
plt.plot(effects)
plt.ylabel("Effect in Cigarette Sales")
plt.title("SDID Effect Estimate by Year")
plt.show()

# %% [markdown]
# ## Staggered adoption
#
# Three more states (`np.random.seed(1)`), treated from 1993 with an effect
# of −3% a year plus noise, are added as new units (state numbers 100 +
# the state they copy). Stata's `sdid` and `sp.sdid(treat=...)` fit each
# adoption cohort against the never-treated states and average the cohort
# effects with weights proportional to treated units × post-treatment
# years — the book's `assignment_blocks` computation. The simulated panel is
# written to the data cache.
#
# ```stata
# sdid cigsale state year treat, vce(noinference)
# ```

# %%
np.random.seed(1)
n = 3
picked = np.random.choice(data["state"].unique(), n)
print("states copied:", picked)
tr_state = (data[data["state"].isin(picked)]
            .assign(treated=1, state=lambda d: 100 + d["state"],
                    after_treatment=lambda d: (d["year"] > 1992).astype(int)))
tr_state["cigsale"] = np.random.normal(tr_state["cigsale"] - tr_state["cigsale"] * (0.03 * (tr_state["year"] - 1992))
                                       * tr_state["after_treatment"], 1)
new_data = pd.concat([data, tr_state])
new_data["after_treatment"] = np.where(new_data["treated"] == 1, new_data["after_treatment"], 0)
new_data["treat"] = new_data["treated"] * new_data["after_treatment"]
save_sim(new_data[["state", "year", "cigsale", "treat"]], "ch25_staggered.csv")

new_piv = new_data.pivot(index="year", columns="state", values="cigsale")
new_states = [c for c in new_piv.columns if c >= 100]
plt.figure(figsize=(10, 5))
plt.plot(new_piv.drop(columns=[3] + new_states), color="C1", alpha=0.3)
plt.plot(new_piv[3], color="C0", label="California")
plt.plot(new_piv[new_states].mean(axis=1), color="C4", label="New Tr State")
plt.vlines(x=1988, ymin=40, ymax=300, linestyle=":", lw=2, label="Proposition 99", color="black")
plt.vlines(x=1992, ymin=40, ymax=300, linestyle="dashed", lw=2, label="New State Tr.", color="black")
plt.legend()
plt.show()

stag = sp.sdid(new_data, outcome="cigsale", unit="state", time="year", treat="treat",
               se_method="noinference")
print(stag.model_info["tau_by_cohort"])
print("ATT: ", stag.estimate)
ex25_8 = scalars(att=stag.estimate)

# %% [markdown]
# ## Placebo standard errors (not compared)
#
# Placebo inference re-runs the estimator with a randomly chosen control
# state as the treated one; the spread of the placebo effects is the
# standard error. The draws differ between NumPy and Stata.

# %%
sdid_pl = sp.sdid(data, outcome="cigsale", unit="state", time="year", treated_unit=3,
                  treatment_time=1989, se_method="placebo", n_reps=400, seed=0)
sc_pl = sp.sdid(data, outcome="cigsale", unit="state", time="year", treated_unit=3,
                treatment_time=1989, method="sc", se_method="placebo", n_reps=400, seed=0)
for name, r in [("SDID", sdid_pl), ("SC", sc_pl)]:
    print(f"{name}: effect {r.estimate:.3f}, standard error {r.se:.3f}, "
          f"90% CI ({r.estimate - 1.65 * r.se:.2f}, {r.estimate + 1.65 * r.se:.2f})")

ses = pd.Series({year: sp.sdid(data.query(f"after_treatment == 0 | year == {year}"), outcome="cigsale",
                               unit="state", time="year", treated_unit=3, treatment_time=year,
                               se_method="placebo", n_reps=200, seed=0).se
                 for year in range(1989, 2001)})
plt.figure(figsize=(15, 6))
plt.plot(effects, color="C0")
plt.fill_between(effects.index, effects - 1.65 * ses, effects + 1.65 * ses, alpha=0.2, color="C0")
plt.ylabel("Effect in Cigarette Sales")
plt.title("Synthetic DiD 90% Conf. Interval")
plt.show()
