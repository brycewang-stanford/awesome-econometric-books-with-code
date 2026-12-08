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
# # Chapter 5 — Experiments
#
# Matt Taddy, *Business Data Science* (McGraw-Hill, 2019), Chapter 5,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch05.do`](stata/ch05.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | difference in means, `sqrt(sum(var/n))` | `sp.ttest(unequal=True)` | `ttest, by() unequal` |
# | `glm(y ~ ...)` (Gaussian), `vcovCL()`, `vcovHC()` | `sp.regress(cluster=, robust="hc3")` | `regress, vce(cluster)`, `vce(hc3)` |
# | `glm(..., family="binomial")`, `predict()` differences | `sp.logit`, `sp.margins` | `logit`, `margins, dydx()` |
# | two-stage least squares by hand, `AER::ivreg` | `sp.regress` per stage, `sp.ivreg` | `regress`, `ivregress 2sls` |
# | `boot(...)` over households | `sp.bootstrap` (shown, not compared) | – |
# | (not in the book) robust RD estimate | `sp.rdrobust` | `rdrobust` |
#
# **How the numbers compare with the book's.** The data are the book's: the
# Oregon Health Insurance Experiment (12-month survey responders), eBay's
# paid-search experiment and the ad-rank regression discontinuity. The
# estimates are those of the book's R code. The simulation of `endo.R` is
# drawn with NumPy (saved for Stata), so its numbers are not the book's.
# The bootstraps (over households) are shown with their own random draws and
# not compared.
#
# **Not covered:**
#
# * `vcovHC()` on the `ivreg` fit (HC3 for an IV regression): Stata's
#   `ivregress` offers only HC0 (`vce(robust)`), which is compared, as is
#   the book's own sandwich (also HC0);
# * the `loess` curves of the RD figure: StatsPAI has no `loess` (its
#   `sp.lowess` is Stata's running-line smoother, not R's local regression
#   with span 0.75); the figure shows the local-linear fit instead;
# * the causal tree (`causalTree`, in Chapter 9 of the book): StatsPAI has
#   no causal tree;
# * the linear heterogeneous-treatment-effect lasso of `ORhealth.R` is in
#   Chapter 6 (`ch06_controls.py`).
#
# Original code for this chapter: [`ORhealth.R`](original/examples/ORhealth.R),
# [`paidsearch.R`](original/examples/paidsearch.R), [`RD.R`](original/examples/RD.R),
# [`endo.R`](original/examples/endo.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bds_data import ohie, read, save
from bdsfit import Fit, coefs, nums

# %% [markdown]
# ## 5.1 The Oregon Health Insurance Experiment
#
# The lottery selected people (`selected`); enrollment in Medicaid
# (`medicaid`) followed for some. The response is whether the person saw a
# doctor in the 12 months (`doc_any_12m`), from the 12-month mail survey;
# selection is random given the number of household members on the list
# (`numhh`: 1, 2, 3+). Rows: the survey responders with no missing response.

# %%
P, Y, X = ohie()
ycols = list(Y.columns)
OH = pd.concat([P, Y[ycols[1:]]], axis=1)
save(OH, "ohie")
print(OH.shape)
print(pd.crosstab(OH["selected"], OH["numhh"]))

# %% [markdown]
# The difference in means and its standard error
# `sqrt(var1/n1 + var0/n0)`: Welch's two-sample t test. The weighted
# difference uses the survey weights.

# %%
sec5_1_ate = sp.ttest(OH, "doc_any_12m", by="selected", unequal=True, reverse=True)
print(sec5_1_ate)
print("ATE +- 2 se:", sec5_1_ate.estimate + np.array([-2, 2]) * sec5_1_ate.se)
w = OH["weight"]
ybar_w = (w * OH["doc_any_12m"]).groupby(OH["selected"]).sum() / w.groupby(OH["selected"]).sum()
sec5_1_ate_w = ybar_w[1.0] - ybar_w[0.0]
print(f"weighted ATE {sec5_1_ate_w:.4f}")

# %% [markdown]
# All six responses, unweighted: the difference in means and its z
# statistic, with the standard error from people (`gam/gsd`) and from
# households (`gam/gsdhh`, the person-level variances over the number of
# households).

# %%
nhh = OH.groupby("selected")["household_id"].nunique()
rows = {}
for v in ycols:
    t = sp.ttest(OH, v, by="selected", unequal=True, reverse=True)
    var = OH.groupby("selected")[v].var()
    rows[v] = dict(gam=t.estimate, z=t.estimate / t.se, zhh=t.estimate / np.sqrt((var / nhh).sum()))
allresp = pd.DataFrame(rows).T
sec5_1_all = nums(**{f"{k}_{v}": allresp.loc[v, k] for v in ycols for k in ("gam", "z", "zhh")})
print(allresp.round(4))

# %% [markdown]
# Regression adjustment for `numhh`: the plain regression, and the
# regression with `numhh` dummies centred at their means and interacted
# with `selected` (the coefficient on `selected` is then the average
# effect). The household-level version regresses each household's mean
# response on its (first member's) treatment and dummies.

# %%
for k in (2, 3):
    OH[f"x{k}"] = (OH["numhh"] == k) - (OH["numhh"] == k).mean()
sec5_1_lin = sp.regress("doc_any_12m ~ selected + C(numhh)", data=OH)
sec5_1_linadj = sp.regress("doc_any_12m ~ selected * (x2 + x3)", data=OH)
print(sec5_1_linadj.summary())
HH = OH.groupby("household_id", sort=True).agg(yhh=("doc_any_12m", "mean"), selectedhh=("selected", "first"),
                                               x2=("x2", "first"), x3=("x3", "first")).reset_index()
sec5_1_hh = sp.regress("yhh ~ selectedhh * (x2 + x3)", data=HH)
print(sec5_1_hh.params.round(4))

# %% [markdown]
# Bootstrap over households (999 resamples of households, as `boot()` on
# the household list), and the clustered standard error (`vcovCL`, CR1).

# %%
hh_rows = OH.groupby("household_id").indices
hh_ids = np.array(list(hh_rows))
rng = np.random.default_rng(5)
bs = []
with warnings.catch_warnings():
    # resamples without a selected 3+ household drop selected:x3 (R gives NA)
    warnings.simplefilter("ignore", UserWarning)
    for _ in range(999):
        rows = np.concatenate([hh_rows[h] for h in rng.choice(hh_ids, len(hh_ids))])
        bs.append(sp.regress("doc_any_12m ~ selected * (x2 + x3)", data=OH.iloc[rows], coef_only=True)
                  .params["selected"])
print(f"bootstrap sd {np.std(bs, ddof=1):.4f}, 90% interval {np.quantile(bs, [0.05, 0.95]).round(4)}")
sec5_1_cluster = sp.regress("doc_any_12m ~ selected * (x2 + x3)", data=OH, cluster="household_id")
print(f"clustered se {sec5_1_cluster.std_errors['selected']:.5f}")

# %% [markdown]
# Logistic regression with `selected × numhh`: the change in the
# probability of a doctor visit from selection at each household size, and
# its average over the sample distribution of `numhh` (Stata's
# `margins, dydx(selected)`).

# %%
sec5_1_logit = sp.logit(formula="doc_any_12m ~ C(selected) * C(numhh)", data=OH)
pd_at = sp.margins(sec5_1_logit, data=OH, variables=["selected"], at={"numhh": [1, 2, 3]})
pd_avg = sp.margins(sec5_1_logit, data=OH, variables=["selected"])
print(pd_at)
print(pd_avg)
terms = ["numhh1", "numhh2", "numhh3", "avg"]
sec5_1_pdiff = Fit(pd.Series([*pd_at["dy/dx"], pd_avg["dy/dx"].iloc[0]], index=terms),
                   pd.Series([*pd_at["se"], pd_avg["se"].iloc[0]], index=terms))

# %% [markdown]
# ### Instrumental variables: the effect of Medicaid enrollment
#
# Two-stage least squares by hand (`selected` instruments `medicaid`), then
# `sp.ivreg`: classical standard errors (`summary(aeriv)`), the book's
# heteroskedasticity-robust sandwich (HC0), and clustered by household.

# %%
sec5_1_stage1 = sp.regress("medicaid ~ selected + C(numhh)", data=OH)
OH["phat"] = sec5_1_stage1.fitted_values()
sec5_1_stage2 = sp.regress("doc_any_12m ~ phat + C(numhh)", data=OH)
print(sec5_1_stage2.params.round(4))
f_iv = "doc_any_12m ~ C(numhh) + [medicaid ~ selected]"
sec5_1_iv = sp.ivreg(f_iv, data=OH)
sec5_1_iv_hc0 = sp.ivreg(f_iv, data=OH, robust="hc0")
sec5_1_iv_cl = sp.ivreg(f_iv, data=OH, cluster="household_id")
print(pd.DataFrame({"b": sec5_1_iv.params, "se": sec5_1_iv.std_errors, "se_hc0": sec5_1_iv_hc0.std_errors,
                    "se_cl": sec5_1_iv_cl.std_errors}).round(5))
print("2SLS +- 2 se (HC0):", sec5_1_iv_hc0.params["medicaid"] + np.array([-2, 2]) * sec5_1_iv_hc0.std_errors["medicaid"])

# %% [markdown]
# ## 5.2 Paid search advertising at eBay
#
# In 65 of 210 designated market areas (DMAs) eBay turned off its paid
# search advertising after May 22, 2012. Per DMA and period: `d` the
# treatment group, `y` mean log revenue. The difference in differences is
# the coefficient on `d:t`.

# %%
sem = read("paidsearch.csv")
sem["date"] = pd.to_datetime(sem["date"], format="%d-%b-%y")
totalrev = sem.pivot_table(index="date", columns="search stays on", values="revenue", aggfunc="sum")
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
axes[0].semilogy(totalrev.index, totalrev[1], color="black", label="control (search stays on)")
axes[0].semilogy(totalrev.index, totalrev[0], color="red", label="treatment (search goes off)")
axes[0].legend()
axes[1].plot(totalrev.index, np.log(totalrev[1]) - np.log(totalrev[0]), color="green")
for ax in axes:
    ax.axvline(pd.Timestamp("2012-05-22"), ls="--")
plt.show()

sem["d"] = 1 - sem["search stays on"]
sem["ly"] = np.log(sem["revenue"])
semavg = (sem.groupby(["dma", "treatment_period"], sort=True)
          .agg(d=("d", "mean"), y=("ly", "mean")).reset_index().rename(columns={"treatment_period": "t"}))
save(semavg, "semavg")
sec5_2_did = sp.regress("y ~ d * t", data=semavg)
sec5_2_did_cl = sp.regress("y ~ d * t", data=semavg, cluster="dma")
sec5_2_dma = coefs(sp.regress("y ~ C(dma) + t + d:t", data=semavg), ["d:t"])
print(sec5_2_did.summary())
print(f"clustered se {sec5_2_did_cl.std_errors['d:t']:.5f}; with DMA effects {sec5_2_dma.params['d:t']:.5f} "
      f"({sec5_2_dma.std_errors['d:t']:.5f})")

# %% [markdown]
# The same estimate as a comparison of the per-DMA differences (after minus
# before) between treated and control DMAs.

# %%
r = semavg.pivot(index="dma", columns="t", values="y")
diffs = pd.DataFrame({"r": r[1] - r[0], "d": semavg.groupby("dma")["d"].first()})
sec5_2_diffs = sp.ttest(diffs, "r", by="d", unequal=True, reverse=True)
print(sec5_2_diffs)

# %% [markdown]
# ## 5.3 Regression discontinuity: ads in the main slot
#
# `score` is an ad's rank score minus the reserve; an ad with a positive
# score is shown in the main column (`treat`). `y` is its click rate. First
# the difference in means within 5 of the cut-off.

# %%
D = read("RD.csv")
near = D[(D["score"].abs() < 5) & (D["score"] != 0)].assign(above=lambda d: (d["score"] > 0).astype(float))
sec5_3_const = sp.ttest(near, "y", by="above", unequal=True, reverse=True)
print(sec5_3_const)

# %% [markdown]
# Local linear regression in the window `|score| < 3`, with the
# HC3 standard error the book uses (`vcovHC`).

# %%
win = D[(D["score"] > -3) & (D["score"] < 3)]
sec5_3_lin = sp.regress("y ~ treat * score", data=win)
sec5_3_lin_hc3 = sp.regress("y ~ treat * score", data=win, robust="hc3")
print(sec5_3_lin.summary())
ate, seate = sec5_3_lin_hc3.params["treat"], sec5_3_lin_hc3.std_errors["treat"]
print(f"ATE {ate:.5f} +- 2 se: {ate - 2 * seate:.5f} {ate + 2 * seate:.5f}")

# %% [markdown]
# The estimate as the window narrows (50 windows from 0.1 to 5), with HC3
# standard errors.

# %%
hh = np.linspace(0.1, 5, 50)
ateh, seah = [], []
for h in hh:
    f = sp.regress("y ~ treat * score", data=D[D["score"].abs() < h], robust="hc3")
    ateh.append(f.params["treat"])
    seah.append(f.std_errors["treat"])
ateh, seah = np.array(ateh), np.array(seah)
terms = [f"h{i + 1}" for i in range(50)]
sec5_3_windows = Fit(pd.Series(ateh, index=terms), pd.Series(seah, index=terms))
plt.fill_between(hh, ateh - 2 * seah, ateh + 2 * seah, color="lightgray")
plt.plot(hh, ateh, color="blue")
plt.xlabel("window size")
plt.ylabel("ATE estimate")
plt.show()

# %% [markdown]
# Not in the book: the robust bias-corrected local-polynomial estimate
# (Calonico, Cattaneo and Titiunik) with its MSE-optimal bandwidth.

# %%
rd = sp.rdrobust(D, "y", "score", c=0, manipulation_test=False)
print(rd.summary())
sec5_3_rdrobust = nums(conventional=rd.model_info["conventional"]["estimate"], bias_corrected=rd.estimate,
                       se_conventional=rd.model_info["conventional"]["se"], se_robust=rd.se,
                       h=rd.model_info["bandwidth_h"], b=rd.model_info["bandwidth_b"])

# %% [markdown]
# ## 5.4 Instrumental variables: a simulated demand system
#
# `endo.R`: price `p = e + z` is driven by the demand shock `e` and a cost
# shifter `z`; sales `y = 2 + 10 e - 3 p` (floored at zero). OLS of `y` on
# `p` is badly biased, two-stage least squares recovers the slope. The
# draws are NumPy's.

# %%
rng = np.random.default_rng(2019)
e, z = rng.gamma(1, 1, 100), rng.gamma(1, 1, 100)
pobs, pind = e + z, rng.gamma(2, 1, 100)


def yfun(e, p):
    return np.maximum(2 + 10 * e - 3 * p + rng.normal(0, 0.1, len(e)), 0)


yobs, yind = yfun(e, pobs), yfun(e, pind)
endo = pd.DataFrame({"yobs": yobs, "pobs": pobs, "z": z, "yind": yind, "pind": pind})
save(endo, "endo")
sec5_4_ols = sp.regress("yobs ~ pobs", data=endo)
endo["phat"] = sp.regress("pobs ~ z", data=endo).fitted_values()
sec5_4_stage2 = sp.regress("yobs ~ phat", data=endo)
sec5_4_iv = sp.ivreg("yobs ~ [pobs ~ z]", data=endo)
sec5_4_cf = sp.regress("yind ~ pind", data=endo)
print(pd.DataFrame({"OLS": sec5_4_ols.params.values, "2SLS": sec5_4_iv.params.values,
                    "counterfactual": sec5_4_cf.params.values}, index=["intercept", "price"]).round(3))

fig, axes = plt.subplots(1, 2, figsize=(9, 4))
for ax, x, y, title in [(axes[0], pobs, yobs, "observed"), (axes[1], pind, yind, "counterfactual")]:
    ax.scatter(x, y, color="gray", s=12)
    ax.set_xlim(0, 6)
    ax.set_ylim(0, 29)
    ax.set_title(title)
grid = np.linspace(0, 6, 2)
axes[0].plot(grid, sec5_4_ols.params.iloc[0] + sec5_4_ols.params.iloc[1] * grid, color="orange", label="OLS")
axes[0].plot(grid, sec5_4_iv.params.iloc[0] + sec5_4_iv.params.iloc[1] * grid, color="dodgerblue", label="2SLS")
axes[0].legend()
axes[1].plot(grid, sec5_4_cf.params.iloc[0] + sec5_4_cf.params.iloc[1] * grid, color="orange")
plt.show()
