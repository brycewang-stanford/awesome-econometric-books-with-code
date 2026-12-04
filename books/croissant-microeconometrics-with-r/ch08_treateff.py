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
# # Chapter 8 — Treatment effects
#
# Croissant, *Microeconometrics with R* (2025), Chapter 8, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `t.test()` | `sp.ttest` | `ttest` |
# | `chisq.test()` | Pearson statistic from `pd.crosstab` | `tabulate, chi2` |
# | `lm()`, `ivreg::ivreg()` | `sp.regress`, `sp.ivreg` | `regress`, `ivregress 2sls` |
# | `rdrobust()`, `rddensity()` | `sp.rdrobust`, `sp.rddensity` | `rdrobust`, `rddensity` |
# | `micsr::pscore()` (logit) and nearest-neighbour matching by hand | `sp.logit` + numpy | `logit` + Mata |
#
# Not compared: the shares tables, the plots, `MatchIt::matchit()`
# (another matching implementation; the book's own nearest-neighbour
# matching is compared) and the synthetic control for the Basque country
# with `tidysynth` (its optimizer and predictor scaling are specific to
# that package).
#
# Original code for this chapter:
# [`treateff.qmd`](original/chapters/treateff.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mx_data import read_data
from mxfit import Fit, scalars, resid, fitted, dummies

# %% [markdown]
# ## 8.1 Randomized experiments
#
# Village schools in Afghanistan (`afghan_girls`): distance to school by
# group (Welch and pooled $t$ tests, regression), the independence of
# group and ethnicity (Pearson's $\chi^2$), and the effect on girls' test
# scores without and with covariates.

# %%
ag = read_data("afghan_girls")
ag["treat"] = (ag.group == "treatment").astype(float)
tw = sp.ttest(ag, "distance", by="group", unequal=True)
tp = sp.ttest(ag, "distance", by="group")
sec8_1_ttest = scalars(welch=tw.statistic, pooled=tp.statistic)
sec8_1_lm_dist = sp.regress("distance ~ treat", data=ag)
tab = pd.crosstab(ag.group, ag.ethny)
exp_ = np.outer(tab.sum(1), tab.sum(0)) / tab.values.sum()
sec8_1_chisq = scalars(chi2=((tab.values - exp_) ** 2 / exp_).sum())
girls = ag[ag.sex == "girl"].copy()
sec8_1_ttest_girls = scalars(welch=sp.ttest(girls, "test", by="group", unequal=True).statistic)
xs = ["treat"]
for c in ("chagcharan", "head_child"):
    xs += dummies(girls, c)
xs += ["age", "duration"] + dummies(girls, "occup") + ["age_head", "educ", "hsize", "jeribs", "sheeps", "distance"]
xs += dummies(girls, "ethny")
sec8_1_girls = sp.regress("test ~ " + " + ".join(xs), data=girls)
sec8_1_girls.params.head(3)

# %% [markdown]
# Private-school vouchers in Colombia (`paces`): OLS, the effect of the
# voucher on attendance (first stage) and on years of education (reduced
# form), and the IV estimate with covariates.

# %%
pc = read_data("paces")
sec8_1_paces_ols = sp.regress("educyrs ~ privsch", data=pc)
sec8_1_paces_first = sp.regress("privsch ~ voucher", data=pc)
sec8_1_paces_reduced = sp.regress("educyrs ~ voucher", data=pc)
cov = ["pilot", "housvisit"] + dummies(pc, "smpl") + ["phone", "age"] + dummies(pc, "sex") \
    + dummies(pc, "strata") + dummies(pc, "month")
cs = " + ".join(cov)
pcc = pc.dropna(subset=["educyrs", "privsch", "voucher"] + cov)
sec8_1_paces_ols_cov = sp.regress(f"educyrs ~ privsch + {cs}", data=pcc)
sec8_1_paces_iv = sp.ivreg(f"educyrs ~ {cs} + (privsch ~ voucher)", data=pcc)
sec8_1_paces_iv.params["privsch"]

# %% [markdown]
# ## 8.2 Regression discontinuity
#
# Academic probation (`probation`): the cut-off is 1.6 on campus 3 and
# 1.5 elsewhere; students on the "wrong" side of it are dropped. Linear
# and quadratic regressions on both sides, within 1.5 and 0.5 points;
# then `rdrobust` (conventional and robust bias-corrected) and the
# density test.

# %%
pr = read_data("probation")
pr["distcut"] = pr.gpa - np.where(pr.campus.astype(str) == "3", 1.6, 1.5)
pr = pr[((pr.probation == "yes") & (pr.distcut < 0)) | ((pr.probation == "no") & (pr.distcut >= 0))].copy()
pr["prob"] = (pr.probation == "yes").astype(float)
pr["d2"] = pr.distcut**2
pr["d_prob"] = pr.distcut * pr.prob
pr["d2_prob"] = pr.d2 * pr.prob
w15, w05 = pr[pr.distcut.abs() < 1.5], pr[pr.distcut.abs() < 0.5]
sec8_2_lin15 = sp.regress("gpa2 ~ distcut + prob + d_prob", data=w15)
sec8_2_lin05 = sp.regress("gpa2 ~ distcut + prob + d_prob", data=w05)
sec8_2_quad15 = sp.regress("gpa2 ~ distcut + d2 + prob + d_prob + d2_prob", data=w15)
sec8_2_quad05 = sp.regress("gpa2 ~ distcut + d2 + prob + d_prob + d2_prob", data=w05)


def rd_fit(r):
    d = r.detail.set_index("method")
    mi = r.model_info
    return Fit(pd.Series({"conv": d.loc["Conventional", "estimate"], "robust": d.loc["Robust", "estimate"],
                          "h": mi["bandwidth_h"], "b": mi["bandwidth_b"]}),
               pd.Series({"conv": d.loc["Conventional", "se"], "robust": d.loc["Robust", "se"], "h": 0.0, "b": 0.0}))


sec8_2_rdrobust = rd_fit(sp.rdrobust(pr, "gpa2", "distcut", manipulation_test=False))
dens = sp.rddensity(pr, "distcut")
sec8_2_rddensity = scalars(T=dens.estimate, h_l=dens.model_info["bandwidth_left"],
                           h_r=dens.model_info["bandwidth_right"])
sec8_2_rdrobust.params

# %% [markdown]
# A fuzzy design: Ecuador's cash transfer (`bdh`), eligibility when the
# poverty index `selben` is below 0. IV with the slope allowed to differ
# on each side, and the fuzzy `rdrobust` with covariates.

# %%
bdh = read_data("bdh")
bdh["eligible"] = (bdh.selben < 0).astype(float)
bdh["selb_tr"] = bdh.selben * bdh.treated
bdh["selb_el"] = bdh.selben * bdh.eligible
sec8_2_bdh_iv = sp.ivreg("attendmonth ~ selben + (treated + selb_tr ~ eligible + selb_el)", data=bdh)
sec8_2_bdh_rd = rd_fit(sp.rdrobust(bdh, "attendmonth", "selben", fuzzy="treated",
                                   covs=["age", "hsize", "schooling"], manipulation_test=False))
sec8_2_bdh_rd.params

# %% [markdown]
# ## 8.3 Difference in differences
#
# Car thefts in Buenos Aires after the 1994 terrorist attack
# (`car_thefts`): thefts per month by block and period, the DiD
# regression for blocks with a protected building, and the $t$ test on
# the before–after differences. Then music expenditure before and after
# Napster, by internet access, weighted (`napster`).

# %%
ct = read_data("car_thefts")
two = ct.groupby(["block", "period"], observed=True).agg(thefts=("thefts", "sum"), days=("days", "sum"),
                                                        distance=("distance", "first")).reset_index()
two["thefts"] = two.thefts / two.days * 30.5
two["after"] = (two.period == "after").astype(float)
two["same"] = (two.distance == "same").astype(float)
two["after_same"] = two.after * two.same
sec8_3_mean = scalars(mean=two.thefts.mean())
sec8_3_did = sp.regress("thefts ~ after + same + after_same", data=two)
diffs = two.pivot(index="block", columns="period", values="thefts")
diffs["dt"] = diffs["after"] - diffs["before"]
diffs["distance"] = np.where(two.groupby("block").same.first() == 1, "yes", "no")
sec8_3_ttest = scalars(t=sp.ttest(diffs.reset_index(), "dt", by="distance").statistic)

nap = read_data("napster")
nap["after"] = (pd.to_datetime(nap.date) >= "1999-06-01").astype(float)
nap["inet"] = (nap.internet == "yes").astype(float)
nap["after_inet"] = nap.after * nap.inet
sec8_3_napster = sp.regress("expmusic ~ after + inet + after_inet", data=nap, weights="weight")
sec8_3_did.params

# %% [markdown]
# ## 8.4 Matching
#
# Temporary work agencies in Tuscany (`twa`): the logit propensity score
# (`micsr::pscore`), then each treated worker is matched with the control
# with the nearest score (with replacement) and the ATET is the
# difference in the share of permanent jobs. Categories with no
# observation in Tuscany are left out, and the two dummies that are
# collinear with the others (`occup` white-collar and `sector` other,
# which R reports as `NA`) are dropped.

# %%
tu = read_data("twa")
tu = tu[tu.region == "Tuscany"].copy()
tu["perm"] = (tu.outcome == "perm").astype(float)
tu["treat"] = (tu.group == "treated").astype(float)
tu["dist2"] = tu.dist**2
tu["livselfemp"] = ((tu.city == "livorno") & (tu.occup == "selfemp")).astype(float)
X = dummies(tu, "city") + dummies(tu, "sex") + dummies(tu, "marital") + ["age"] + dummies(tu, "loc") \
    + ["children", "educ", "pvoto", "training"] + dummies(tu, "empstat") \
    + dummies(tu, "occup", drop=("occup_whitecol",)) + dummies(tu, "sector", drop=("sector_other",)) \
    + ["wage", "hour", "feduc", "femp", "fbluecol", "dist", "dist2", "livselfemp"]
ps = sp.logit("treat ~ " + " + ".join(X), data=tu)
sec8_4_pscore = ps
tu["ps"] = fitted(ps)
trt, ctl = tu[tu.treat == 1], tu[tu.treat == 0]
cps = ctl.ps.to_numpy()
match = []
for p in trt.ps:
    sup = cps[cps >= p].min() if (cps >= p).any() else 2.0
    inf = cps[cps <= p].max() if (cps <= p).any() else -1.0
    match.append(np.flatnonzero(cps == (inf if (p - inf) < (sup - p) else sup))[0])
mc = ctl.iloc[match]
sec8_4_atet = scalars(treatment=trt.perm.mean(), control=mc.perm.mean(), atet=trt.perm.mean() - mc.perm.mean(),
                      n_ctl=len(set(match)))
za = pd.concat([trt, mc])
sec8_4_matched_lm = sp.regress("perm ~ age + sex_male + treat", data=za)
sec8_4_atet.params
