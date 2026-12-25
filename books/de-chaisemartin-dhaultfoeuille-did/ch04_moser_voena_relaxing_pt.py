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
# # Moser and Voena (2012): relaxing parallel trends
#
# de Chaisemartin and D'Haultfœuille, *Causal Inference with
# Differences-in-Differences* (Princeton University Press, 2026), Chapter 4
# part of the authors' solution file `Solutions/Moser and Voena 2012/solution.do`
# (SSC package `cc_xd_didtextbook`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# Chapter 3 found pre-trends in the TWEA event study. This chapter relaxes
# parallel trends four ways: conditioning on the subclasses' patents in 1900
# (TWFE and the de Chaisemartin–D'Haultfœuille estimator with
# `trends_nonparam`), interactive fixed effects (`fect`), synthetic control
# and synthetic DID (`sdid_event`), and the Rambachan–Roth relative-magnitude
# bounds (`honestdid`). Bootstrap standard errors are not compared; the point
# estimates are.
#
# Original code for this chapter:
# [`Moser and Voena 2012/solution.do`](original/cc_xd_didtextbook/Solutions/Moser%20and%20Voena%202012/solution.do)
# and [`did_book/chapters/ch04.qmd`](original/did_book/chapters/ch04.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dd_data import read
from ddfit import Fit, coef, dcdh, scalars

mv = read("moser_voena")
pre_vars = [f"reltimeminus{k}" for k in range(1, 19)]
post_vars = [f"reltimeplus{k}" for k in range(1, 22)]

# %% [markdown]
# ## 1. Controlling for patents in 1900
#
# Year effects interacted with the subclass's number of patents in 1900 (13
# values) let the trends differ by baseline patenting.
#
# ```stata
# reghdfe patents reltimeminus* reltimeplus*, absorb(year#patents1900 treatmentgroup) cluster(subclass)
# test reltimeminus1 ... reltimeminus18
# reg patents1900 treatmentgroup if year==1900
# did_multiplegt_dyn patents subclass year twea, effects(21) placebo(18) trends_nonparam(patents1900)
# ```

# %%
mv["year_p1900"] = mv["year"] * 1000 + mv["patents1900"]
es_c = sp.hdfe_ols("patents ~ " + " + ".join(pre_vars + post_vars) + " | year_p1900 + treatmentgroup",
                   data=mv, cluster="subclass")
ex4_1_es_controls = coef(es_c, pre_vars + post_vars)
pt = sp.test(es_c, [f"{v} = 0" for v in pre_vars])
ex4_1_pretest = scalars(F=pt["statistic"], p=pt["pvalue"])
ex4_1_balance = sp.regress("patents1900 ~ treatmentgroup", data=mv[mv["year"] == 1900])
print(pt, ex4_1_balance.params.to_dict())

# %%
dyn = sp.did_multiplegt_dyn(mv, "patents", group="subclass", time="year", treatment="twea",
                            dynamic=20, placebo=18, trends_nonparam=["patents1900"])
ex4_1_dcdh = dcdh(dyn, effects=21, placebos=18)
print(dyn.detail[["horizon", "delta_l", "se"]].round(4).to_string())

# %% [markdown]
# ## 2. Interactive fixed effects
#
# Counterfactual outcomes from a factor model fitted on the untreated
# subclass-years (Liu, Wang and Xu, 2024). The book chooses the number of
# factors by cross-validation (`cv`, two factors) and then reports the
# effects with r = 2.
#
# ```stata
# fect patents, treat(twea) unit(subclass) time(year) method("ife") r(4) tol(1e-4) cv
# fect patents, treat(twea) unit(subclass) time(year) method("ife") r(2) tol(1e-4) se
# ```

# %%
# The EM algorithm converges very slowly here, so the estimate depends on the rule
# that stops it. parity="stata" stops where Stata's fect does at tol(1e-4), after a
# few steps (ATT 0.297). StatsPAI's default rule, R fect's, needs about 2,600
# iterations at the same tolerance and gives 0.131; the problem is not solved there
# either (0.036 after 20,000 iterations at tol 1e-6).
# Stata fect's cross-validation: r = 0..4 (r(4)), 10 folds (kfolds(10)) of 3-period
# blocks (cvnobs(3)), the r with the smallest MSPE. StatsPAI's defaults follow R
# fect instead (rolling holdout, 20 folds, one-standard-error rule), which picks r = 0.
cv = sp.fect(mv, y="patents", treat="twea", unit="subclass", time="year", method="ife",
             cv=True, r_range=(0, 4), k=10, cv_nobs=3, cv_method="block", cv_rule="min",
             tol=1e-4, max_iter=10_000, seed=1, random_state=1)
ex4_2_cv = scalars(r=cv.model_info["r"])
ife = sp.fect(mv, y="patents", treat="twea", unit="subclass", time="year", method="ife", r=2, tol=1e-4,
              max_iter=10_000, parity="stata")
print("converged:", ife.model_info["converged"], "after", ife.model_info["niter"], "iterations")
ex4_2_ife = scalars(ATT=ife.estimate)
att_t = ife.detail.set_index("relative_time")["att"]
# fect numbers the first treated period 1; StatsPAI's relative_time is 0 there
ex4_2_ife_es = scalars(**{f"t{x}": att_t.loc[x - 1] for x in range(1, 22)})
print("factors chosen by CV:", cv.model_info["r"], " ATT with r = 2:", ife.estimate)

# %% [markdown]
# ## 3. Synthetic control, and 4. synthetic DID
#
# All treated subclasses start in 1919, so `sdid_event` reduces to one
# block: unit weights ω on the 6,912 control subclasses (and, for synthetic
# DID, time weights λ on 1900–1918). The effect in year t is
# (Ȳ_treated,t − ω′Y_control,t) − Σ_s λ_s (Ȳ_treated,s − ω′Y_control,s),
# with λ = 0 for synthetic control; the ATT is their average over 1919–1939.
# `sp.sdid` returns the weights and the ATT; the yearly effects are formed
# from the weights below, and their average is checked against `sp.sdid`'s
# ATT.
#
# The 6,912 control subclasses have only 2,259 different patent series up to
# 1918, most of them nearly all zeros. The synthetic-DID iterations meet exact
# ties between subclasses with the same series, and the last digit of a sum
# decides which one receives the weight. The total weight of each set of
# identical series is the same in both programs to 1e-15, but the subclasses
# of a set differ after 1919, so the effects move in the fourth digit; in
# Stata, renumbering the subclasses moves the ATT from .30194 to .30171.
# `ex4_4_sdid_twins` shares each set's weight equally, as the exact minimum of
# the objective does, and is free of this accident.
#
# ```stata
# sdid_event patents subclass year twea, method("sc") brep(200)
# sdid_event patents_demeaned subclass year twea, method("sc") brep(200)
# sdid_event patents subclass year twea, brep(200)
# ```


# %%
def sdid_event(y: str, method: str, twins: bool = False) -> tuple[Fit, Fit]:
    res = sp.sdid(mv, y=y, unit="subclass", time="year", treat="twea", method=method,
                  se_method="noinference")
    w = res.model_info["unit_weights"].iloc[:, 0]
    lam = res.model_info["time_weights"].iloc[:, 0]
    Y = mv.pivot(index="subclass", columns="year", values=y)
    treated = mv.groupby("subclass")["treatmentgroup"].max() == 1
    if twins:  # equal weights for controls with the same outcomes up to 1918
        pre = Y.loc[w.index, :1918]
        w = w.groupby(pre.groupby(list(pre.columns)).ngroup()).transform("mean")
    gap = Y[treated].mean() - Y.loc[w.index].T @ w
    tau = gap.loc[1919:] - (lam @ gap.loc[lam.index] if lam.abs().sum() > 0 else 0.0)
    if not twins:
        assert np.isclose(tau.mean(), res.estimate, rtol=1e-8, atol=1e-10), (tau.mean(), res.estimate)
    att = scalars(ATT=tau.mean() if twins else res.estimate)
    es = scalars(**{f"t{x}": tau.loc[1918 + x] for x in range(1, 22)})
    return att, es


ex4_3_sc, ex4_3_sc_es = sdid_event("patents", "sc")
pre_mean = mv[mv["year"] <= 1918].groupby("subclass")["patents"].mean()
mv["patents_demeaned"] = mv["patents"] - mv["subclass"].map(pre_mean)
ex4_3_sc_demeaned, ex4_3_sc_demeaned_es = sdid_event("patents_demeaned", "sc")
ex4_4_sdid, ex4_4_sdid_es = sdid_event("patents", "sdid")
twin_att, twin_es = sdid_event("patents", "sdid", twins=True)
ex4_4_sdid_twins = scalars(**twin_att.params, **twin_es.params)
print(pd.DataFrame({"SC": ex4_3_sc_es.params, "demeaned SC": ex4_3_sc_demeaned_es.params,
                    "SDID": ex4_4_sdid_es.params}).round(4).T)

# %% [markdown]
# ## 5. Rambachan and Roth: relative magnitudes
#
# The confidence interval for the first effect (1919) when the post-treatment
# violation of parallel trends may be as large as the largest pre-treatment
# one (M̄ = 1). The book adds a zero `reltimeminus0` (1918, the reference
# year) so that the event-study vector runs from −18 to 21; `honestdid`
# receives the 18 pre-trend coefficients, the omitted 1918 coefficient, and
# the 21 effects.
#
# ```stata
# gen reltimeminus0 = 0
# reghdfe patents reltimeminus18 ... reltimeminus1 reltimeminus0 reltimeplus*, absorb(year treatmentgroup) cluster(subclass)
# honestdid, pre(1/19) post(20/40) delta(rm) mvec(1)
# ```

# %%
hd_vars = [f"reltimeminus{k}" for k in range(18, 0, -1)] + post_vars
es_hd = sp.hdfe_ols("patents ~ " + " + ".join(hd_vars) + " | year + treatmentgroup", data=mv, cluster="subclass")
b = es_hd.params[hd_vars].to_numpy()
V = es_hd.cov_params().loc[hd_vars, hd_vars].to_numpy()
honest = sp.honest_did_from_moments(b, V, num_pre_periods=18, e=0, m_grid=[1.0],
                                    method="relative_magnitude")
print(honest)
# honestdid's "Original" row: the usual normal-based 95% interval of the first effect
z = 1.959963984540054
b1, s1 = es_hd.params["reltimeplus1"], es_hd.std_errors["reltimeplus1"]
ex4_5_honest_orig = scalars(lb=b1 - z * s1, ub=b1 + z * s1)
# The M = 1 bounds invert a test over a grid: 1,000 points on 0 +/- 20 sd of the
# first effect (HonestDiD's default for relative magnitudes, in both programs)
ex4_5_rm1_lb = float(honest.iloc[-1]["ci_lower"])
ex4_5_rm1_ub = float(honest.iloc[-1]["ci_upper"])
grid_step = 40 * s1 / 999

# %% [markdown]
# ## The estimators side by side

# %%
fig, ax = plt.subplots(figsize=(8, 4.5))
x = np.arange(1, 22)
ax.plot(x, es_c.params[post_vars], "o-", ms=3, label="TWFE, year × patents 1900")
ax.plot(x, ex4_2_ife_es.params, "o-", ms=3, label="IFE (r = 2)")
ax.plot(x, ex4_3_sc_es.params, "o-", ms=3, label="Synthetic control")
ax.plot(x, ex4_4_sdid_es.params, "o-", ms=3, label="Synthetic DID")
ax.axhline(0, color="grey", lw=0.8)
ax.set_xlabel("Years after TWEA")
ax.set_ylabel("Effect on patents")
ax.legend()
plt.show()

# %%
GRID = ("honestdid's relative-magnitude interval is found on a 1,000-point grid (step 0.0018); the two "
        "end points differ by about one grid step. Stata also passes the zero reltimeminus0 (1918, the "
        "reference year) as a 19th pre-period coefficient with zero variance")
TIES = ("rounding decides ties between control subclasses with identical patents up to 1918 (2,259 series for "
        "6,912 subclasses); the weights agree to 1e-15 for the first 300 iterations, and the total weight of each "
        "set of identical series to the end. Renumbering the subclasses moves Stata's own ATT from .30194 to "
        ".30171 and .30185. ex4_4_sdid_twins compares the part that is determined")
PARITY_NOTES = {"ex4_4_sdid_es": TIES,
                "ex4_4_sdid_twins": "added row, not the book's command: sdid's own weights in each program, shared "
                                    "equally among control subclasses with identical patents up to 1918; the "
                                    "command itself gives an ATT of .30194 (ex4_4_sdid)",
                "ex4_5_rm1_lb": GRID, "ex4_5_rm1_ub": GRID}
PARITY_MC = {"ex4_5_rm1_lb": ("grid", grid_step), "ex4_5_rm1_ub": ("grid", grid_step)}
