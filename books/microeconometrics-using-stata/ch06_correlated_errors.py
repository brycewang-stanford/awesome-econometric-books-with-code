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
# # Chapter 6 — Linear Regression with Correlated Errors
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 6,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch06.do`](stata/ch06.do) runs the authors'
# `mus206glscluster.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Left out: the cluster bootstrap (Stata and NumPy resample differently)
# and the cluster-robust standard errors of the three-level `mixed` model
# (`sp.mixed(vce="cluster")` covers two-level models).
#
# Original code for this chapter:
# [`mus206glscluster.do`](original/mus206glscluster.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data, sim_csv
from musfit import Fit

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)

# %% [markdown]
# ## 6.3 — Heteroskedastic errors and feasible GLS (simulated)
#
# u = exp(−1 + 0.2 x2)^½ e. The variance function exp(z'a) is estimated by
# NLS of the squared OLS residuals, then used as weights.
# ```stata
# estat hettest x2 x3, iid
# nl (uhatsq = exp({xb: x2}+{b0}))
# regress y x2 x3 [aweight=1/varu]
# ```

# %%
s = pd.read_csv(sim_csv("ch06_het", 500, {"x2": "normal", "x3": "normal", "e": "normal"}, 10107))
s["x2"], s["x3"], s["e"] = 5 * s.x2, 5 * s.x3, 5 * s.e
s["u"] = np.sqrt(np.exp(-1 + 0.2 * s.x2)) * s.e
s["y"] = 1 + s.x2 + s.x3 + s.u
sec6_3_ols = sp.regress("y ~ x2 + x3", data=s)
sec6_3_robust = sp.regress("y ~ x2 + x3", data=s, robust="hc1")
bp = lambda v: sp.estat(sec6_3_ols, "hettest", variables=v, version="iid", print_results=False)["statistic"]
sec6_3_bp_x2, sec6_3_bp_x3, sec6_3_bp = bp(["x2"]), bp(["x3"]), bp(["x2", "x3"])
s["uhatsq"] = np.asarray(sec6_3_ols.residuals()) ** 2
nlv = sp.nls("uhatsq ~ exp({a}*x2 + {b0})", data=s, start={"a": 0.1, "b0": 1.0})
sec6_3_nl = nlv
s["w"] = 1 / np.asarray(nlv.predict(s))
sec6_3_fgls = sp.regress("y ~ x2 + x3", data=s, weights="w")
sec6_3_fgls_robust = sp.regress("y ~ x2 + x3", data=s, weights="w", robust="hc1")
print(sp.regtable(sec6_3_ols, sec6_3_robust, sec6_3_fgls, sec6_3_fgls_robust,
                  model_labels=["OLS", "OLS robust", "FGLS", "FGLS robust"]))

# %% [markdown]
# ## 6.4 — Cluster-robust standard errors: pharmacy visits in Vietnam
#
# Households are identified by their (unique) household expenditure.
# `loneway` gives the intraclass correlations of the regressor and of the
# residual within communes; their product drives the Moulton inflation.

# %%
v = read_data("mus206vlss")
v = v[~((v.lnhhexp > 2.579681) & (v.lnhhexp < 2.579683))].dropna(subset=["lnhhexp"]).copy()
v["hh"] = v.groupby("lnhhexp").ngroup() + 1.0
f = "pharvis ~ lnhhexp + illness"
sec6_4_ols = sp.regress(f, data=v)
sec6_4_robust = sp.regress(f, data=v, robust="hc1")
sec6_4_cluster_hh = sp.regress(f, data=v, cluster="hh")
sec6_4_cluster_commune = sp.regress(f, data=v, cluster="commune")
lw = lambda d, y: sp.loneway(d, y, "commune").to_dict()["estimates"]["icc"]
sec6_4_rho_x = lw(v, "lnhhexp")
sec6_4_rho_u = lw(v.assign(uhat=f32(sec6_4_ols.residuals())), "uhat")
sec6_4_twoway = sp.regress(f, data=v, cluster=["commune", "illdays"])
sec6_4_twoway_min = sec6_4_twoway   # vcemway's vmcfactor(minimum): G_min/(G_min - 1) on every term
print(sp.regtable(sec6_4_ols, sec6_4_robust, sec6_4_cluster_hh, sec6_4_cluster_commune, sec6_4_twoway,
                  model_labels=["default", "robust", "hh", "commune", "two-way"]))
print(f"intraclass correlations within communes: lnhhexp {sec6_4_rho_x:.3f}, residual {sec6_4_rho_u:.3f}")

# %% [markdown]
# ## 6.5 — Population-averaged, random-effects and fixed-effects estimators
#
# ```stata
# xtreg pharvis lnhhexp illness, pa corr(exchangeable) vce(robust)
# xtreg pharvis lnhhexp illness, re
# xtreg pharvis lnhhexp illness, fe vce(cluster hh)
# ```
# `lnhhexp` does not vary within a household, so the fixed-effects
# estimator drops it.

# %%
sec6_5_pa = sp.gee(f, data=v, id="hh", corstr="exchangeable")
v["person"] = v.groupby("hh").cumcount() + 1.0
sec6_5_re = sp.panel(v, f, entity="hh", time="person", method="re")
sec6_5_re_cluster = sp.panel(v, f, entity="hh", time="person", method="re", cluster="hh")
sec6_5_re_commune = sp.panel(v, f, entity="hh", time="person", method="re", cluster="commune")
sec6_5_fe = sp.panel(v, "pharvis ~ illness", entity="hh", time="person", method="fe")
sec6_5_fe_cluster = sp.panel(v, "pharvis ~ illness", entity="hh", time="person", method="fe", cluster="hh")
sec6_5_fe_commune = sp.panel(v, "pharvis ~ illness", entity="hh", time="person", method="fe", cluster="commune")
for c in ("lnhhexp", "illness"):
    v[f"ave{c}"] = v.groupby("hh")[c].transform("mean")
# lnhhexp is its own household mean, so it is collinear with avelnhhexp: Stata
# omits it; sp.panel(method="re") stops with a rank error, so it is left out here
sec6_5_mundlak = sp.panel(v, "pharvis ~ avelnhhexp + aveillness + illness", entity="hh",
                          time="person", method="re", cluster="hh")
print(sp.regtable(sec6_5_pa, sec6_5_re, sec6_5_fe, model_labels=["PA", "RE", "FE"]))

# %% [markdown]
# ## 6.6 — Mixed (multilevel) models
#
# ```stata
# mixed pharvis lnhhexp illness || hh: , mle
# mixed pharvis lnhhexp illness || hh: illness, mle covar(unstructured)
# mixed pharvis lnhhexp illness || commune: || hh:, mle
# mixed pharvis lnhhexp illness || hh: , mle vce(robust)        // also vce(cluster hh), vce(cluster commune)
# mixed pharvis lnhhexp illness || _all: R.illness || commune: , mle
# ```
# `vce="robust"` clusters on the group, as Stata's `mixed, vce(robust)`
# does. The last model has crossed (non-nested) random intercepts for
# illness and commune: `crossed=True`.

# %%
def mixed_fit(m) -> Fit:
    keys = ["lnhhexp", "illness", "_cons"]
    return Fit(m.params[keys], m.std_errors[keys], nobs=int(m.n_obs))


mx = sp.mixed(v, y="pharvis", x_fixed=["lnhhexp", "illness"], group="hh", method="ml")
sec6_6_mixed, sec6_6_mixed_ll = mixed_fit(mx), mx.log_likelihood
sec6_6_reml = mixed_fit(sp.mixed(v, y="pharvis", x_fixed=["lnhhexp", "illness"], group="hh", method="reml"))
sl = sp.mixed(v, y="pharvis", x_fixed=["lnhhexp", "illness"], group="hh", x_random=["illness"], method="ml")
sec6_6_slope, sec6_6_slope_ll = mixed_fit(sl), sl.log_likelihood
l3 = sp.mixed(v, y="pharvis", x_fixed=["lnhhexp", "illness"], group=["commune", "hh"], method="ml")
sec6_6_3level, sec6_6_3level_ll = mixed_fit(l3), l3.log_likelihood
for tag, kw in [("rob", dict(vce="robust")), ("hh", dict(vce="cluster", cluster="hh")),
                ("comm", dict(vce="cluster", cluster="commune"))]:
    globals()[f"sec6_6_mixed_{tag}"] = mixed_fit(sp.mixed(v, y="pharvis", x_fixed=["lnhhexp", "illness"],
                                                          group="hh", method="ml", **kw))
cr = sp.mixed(v, y="pharvis", x_fixed=["lnhhexp", "illness"], group=["illness", "commune"], method="ml", crossed=True)
sec6_6_crossed, sec6_6_crossed_ll = mixed_fit(cr), cr.log_likelihood
print(mx.summary())

# %% [markdown]
# ## 6.7 — Seemingly unrelated regressions and `suest`
#
# ```stata
# sureg (ldrugexp age age2 actlim totchr medicaid private) (ltotothr age age2 educyr actlim totchr private)
# test age age2
# test [ldrugexp]age [ldrugexp]age2
# test [ldrugexp]private = [ltotothr]private
# constraint 1 [ldrugexp]private = [ltotothr]private
# sureg (...) (...), constraints(1)
# suest DRUG OTHER
# test _b[DRUG_mean:private] = _b[OTHER_mean:private]
# ```
# `sp.test` reads Stata's `[eq]var` names after `sp.sureg`, and
# `sp.sureg(constraints=...)` takes the cross-equation restriction.

# %%
sur = read_data("mus206mepssur")
x1 = ["age", "age2", "actlim", "totchr", "medicaid", "private"]
x2 = ["age", "age2", "educyr", "actlim", "totchr", "private"]
both = sur.dropna(subset=["ldrugexp", "ltotothr"] + sorted(set(x1 + x2)))
sr = sp.sureg({"ldrugexp": ("ldrugexp", x1), "ltotothr": ("ltotothr", x2)}, both)
b, se = np.asarray(sr.params_all), np.asarray(sr.se_all)
sec6_7_sur_drug = Fit(pd.Series(np.r_[b[1:7], b[0]], index=x1 + ["_cons"]),
                      pd.Series(np.r_[se[1:7], se[0]], index=x1 + ["_cons"]), nobs=len(both))
sec6_7_sur_other = Fit(pd.Series(np.r_[b[8:14], b[7]], index=x2 + ["_cons"]),
                       pd.Series(np.r_[se[8:14], se[7]], index=x2 + ["_cons"]), nobs=len(both))
sec6_7_sur_test_both = sp.test(sr, "[ldrugexp]age = 0, [ldrugexp]age2 = 0, [ltotothr]age = 0, [ltotothr]age2 = 0")
sec6_7_sur_test_drug = sp.test(sr, "[ldrugexp]age = 0, [ldrugexp]age2 = 0")
sec6_7_sur_test_private = sp.test(sr, "[ldrugexp]private = [ltotothr]private")
src = sp.sureg({"ldrugexp": ("ldrugexp", x1), "ltotothr": ("ltotothr", x2)}, both,
               constraints=["[ldrugexp]private = [ltotothr]private"])
b, se = np.asarray(src.params_all), np.asarray(src.se_all)
sec6_7_sur_cns_drug = Fit(pd.Series(np.r_[b[1:7], b[0]], index=x1 + ["_cons"]),
                          pd.Series(np.r_[se[1:7], se[0]], index=x1 + ["_cons"]), nobs=len(both))
sec6_7_sur_cns_other = Fit(pd.Series(np.r_[b[8:14], b[7]], index=x2 + ["_cons"]),
                           pd.Series(np.r_[se[8:14], se[7]], index=x2 + ["_cons"]), nobs=len(both))
su = sp.suest(sur, ["ldrugexp ~ " + " + ".join(x1), "ltotothr ~ " + " + ".join(x2)])
sec6_7_suest = su.test_equal("private")["chi2"]
suc = sp.suest(sur, ["ldrugexp ~ " + " + ".join(x1), "ltotothr ~ " + " + ".join(x2)], cluster="age")
sec6_7_suest_cluster = suc.test_equal("private")["chi2"]
print(f"suest test of equal private-insurance effects: chi2 = {sec6_7_suest:.3f} ({sec6_7_suest_cluster:.3f} clustered by age)")

# %% [markdown]
# ## 6.8 — Survey data: hemoglobin in NHANES II
#
# ```stata
# svyset psu [pweight=finalwgt], strata(strata)
# svy: mean hgb
# svy: regress hgb age female
# ```
# The PSUs are numbered within strata (`nest=True`).

# %%
nh = read_data("mus206nhanes")
nh = nh[(nh.age >= 21) & (nh.age <= 65)].copy()
des = sp.survey.svydesign(nh, weights="finalwgt", strata="strata", cluster="psu", nest=True)
sm = sp.survey.svymean("hgb", des)
print(sm)
sec6_8_svymean = float(np.ravel(sm.estimate)[0]) if hasattr(sm, "estimate") else float(sm.params.iloc[0])
sec6_8_svymean_se = float(np.ravel(sm.se)[0]) if hasattr(sm, "se") else float(sm.std_errors.iloc[0])
sec6_8_svyreg = sp.survey.svyglm("hgb ~ age + female", des)
nh["uniqpsu"] = 2 * nh.strata + nh.psu
sec6_8_cluster = sp.regress("hgb ~ age + female", data=nh, weights="finalwgt", weights_as="sampling", cluster="uniqpsu")
sec6_8_ols = sp.regress("hgb ~ age + female", data=nh)

PARITY_NOTES = {
    "sec6_4_twoway": "two-way clustering: vcemway's default gives each of the three terms its own "
                     "G/(G-1); sp.regress uses G_min/(G_min-1) on all of them, which is vcemway's "
                     "vmcfactor(minimum) (sec6_4_twoway_min, identical); sp.regress has no option "
                     "for the per-term factor (sp.suest has cluster_df='per_term')",
}
