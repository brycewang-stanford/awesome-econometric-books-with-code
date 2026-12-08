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
# # Chapter 15 — Matching estimators
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 15 (匹配估计量),
# section 15.6: the effect of the NSW job training programme on 1978
# earnings (Dehejia and Wahba 1999), first in the experimental sample, then
# with the experimental treated units and the CPS comparison group, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch15.do`](stata/ch15.do).
#
# `teffects psmatch (y) (d x), atet nn(k)` is
# `sp.match(..., method="psm", estimand="ATT", n_matches=k,
# se_method="abadie_imbens_2016")`: nearest-neighbour matching on a logit
# propensity score, with replacement and all ties kept, and the
# Abadie–Imbens (2016) standard error that accounts for the estimated score.
#
# Original code for this chapter: [`Chapter_15.do`](original/Chapter_15.do)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import scalars, summ

warnings.filterwarnings("ignore", message="PSM can increase imbalance")
f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)

cov = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]
rhs = " + ".join(cov)
nsw = read_data("nsw_dw")
cps = read_data("cps_controls")


def tab(data, stat="Mean", total=False):
    """``tabstat $cov, by(treat) [stat(mean sd)]``: one row per group (and the total)."""
    t = sp.sumstats(data, vars=cov, by="treat", stats=["mean", "sd"], output="numeric", total=total)
    return t


def group_stat(t, group, stat):
    return scalars(**{v: t.loc[v, (group, stat)] for v in cov})


# %% [markdown]
# ## 15.6 — Experimental data
#
# ```stata
# use nsw_dw.dta, clear
# bysort treat: sum
# global cov age education black hispanic married nodegree re74 re75
# tabstat $cov, by(treat)
# tabstat $cov, by(treat) stat(mean sd) nototal
# logit treat $cov, r nolog
# reg re78 treat, r
# reg re78 treat $cov, r
# ```

# %%
for g in (0, 1):
    globals()[f"sec15_6_sum_t{g}"] = summ(nsw[nsw.treat == g], cov + ["re78"])
t = tab(nsw, total=True)
print(t.round(3))
sec15_6_tab_exp1 = group_stat(t, "Control", "Mean")
sec15_6_tab_exp2 = group_stat(t, "Treated", "Mean")
sec15_6_tab_exp_all = group_stat(t, "Total", "Mean")
sec15_6_tabsd_exp1 = group_stat(t, "Control", "Std. Dev.")
sec15_6_tabsd_exp2 = group_stat(t, "Treated", "Std. Dev.")

sec15_6_logit_exp = sp.logit(f"treat ~ {rhs}", data=nsw, robust="robust")
sec15_6_ols_exp = sp.regress("re78 ~ treat", data=nsw, robust="hc1")
sec15_6_olsx_exp = sp.regress(f"re78 ~ treat + {rhs}", data=nsw, robust="hc1")
print(sec15_6_logit_exp.summary())
print(f"experimental difference in means {sec15_6_ols_exp.params['treat']:.1f}, "
      f"with covariates {sec15_6_olsx_exp.params['treat']:.1f}")

# %% [markdown]
# ## 15.6 — Experimental treated units and the CPS comparison group
#
# ```stata
# drop if treat == 0
# append using cps_controls.dta
# tabstat $cov, by(treat) nototal
# reg re78 treat, r
# reg re78 treat $cov, r
# ```
# With 15,992 CPS workers as controls the raw difference is about −8,500
# dollars, far from the experimental 1,794.

# %%
d = pd.concat([nsw[nsw.treat == 1], cps], ignore_index=True)
t = tab(d)
sec15_6_tab_cps1 = group_stat(t, "Control", "Mean")
sec15_6_tab_cps2 = group_stat(t, "Treated", "Mean")
sec15_6_ols_cps = sp.regress("re78 ~ treat", data=d, robust="hc1")
sec15_6_olsx_cps = sp.regress(f"re78 ~ treat + {rhs}", data=d, robust="hc1")
print(f"CPS controls: difference {sec15_6_ols_cps.params['treat']:.1f}, "
      f"with covariates {sec15_6_olsx_cps.params['treat']:.1f}")

# %% [markdown]
# ## 15.6 — Propensity-score matching for the ATT
#
# ```stata
# teffects psmatch (re78) (treat $cov), atet
# teffects psmatch (re78) (treat $cov), atet nn(4) gen(match)
# predict pscore, ps tlevel(1)
# sum pscore
# dis 0.25*r(sd)
# ```
# `predict pscore` stores the score as a float, hence the `f32` round trip.

# %%
def psm(data, k):
    return sp.match(data, y="re78", treat="treat", covariates=cov, method="psm", n_matches=k,
                    estimand="ATT", se_method="abadie_imbens_2016")


def att(r):
    return scalars(att=r.estimate, se=r.se, N=r.model_info["n_treated"] + r.model_info["n_control"])


m1 = psm(d, 1)
m4 = psm(d, 4)
sec15_6_psm1 = att(m1)
sec15_6_psm4 = att(m4)
md = m4.model_info["matched_data"]
pscore = pd.Series(f32(md["_pscore"]), index=md.index)
ps_sum = sp.sumstats(pd.DataFrame({"pscore": pscore}), vars=["pscore"], output="numeric",
                     stats=["n", "mean", "sd", "min", "max"]).loc["pscore"]
sec15_6_pscore = scalars(mean=ps_sum["Mean"], sd=ps_sum["Std. Dev."], min=ps_sum["Min"],
                         max=ps_sum["Max"], N=ps_sum["N"])
sec15_6_caliper = 0.25 * ps_sum["Std. Dev."]
print(pd.DataFrame({"ATT": [m1.estimate, m4.estimate], "SE": [m1.se, m4.se]},
                   index=["1 neighbour", "4 neighbours"]).round(2))
print(f"caliper = 0.25 sd(pscore) = {sec15_6_caliper:.4f}")

# %% [markdown]
# ## 15.6 — Caliper matching
#
# ```stata
# teffects psmatch (re78) (treat $cov), atet nn(4) caliper(0.0135) osample(outside)
# teffects psmatch (re78) (treat $cov) if outside==0, atet nn(4)
# ```
# Stata stops (r(459)) because 179 observations have fewer than four
# matches within the caliper, flags them in `outside`, and the book reruns
# without them. `sp.match(..., caliper=0.0135)` also stops, with a
# `MethodIncompatibility`, but returns no flag variable (its message counts
# 181 units, since it also counts units with too few same-arm neighbours
# for the variance), so the flag is computed here from the logit score:
# fewer than four opposite-arm scores within 0.0135.

# %%
try:
    sp.match(d, y="re78", treat="treat", covariates=cov, method="psm", n_matches=4,
             estimand="ATT", se_method="abadie_imbens_2016", caliper=0.0135)
    sec15_6_caliper_rc = 0
except sp.exceptions.MethodIncompatibility as e:
    print(str(e).splitlines()[0])
    sec15_6_caliper_rc = 459   # Stata's return code for the same stop

ps = md["_pscore"].to_numpy(float)       # the score in double precision, as teffects uses it
treated = d["treat"].to_numpy() == 1
outside = np.zeros(len(d), bool)
for own, other in ((treated, ~treated), (~treated, treated)):
    pool = np.sort(ps[other])
    n_within = (np.searchsorted(pool, ps[own] + 0.0135, "right")
                - np.searchsorted(pool, ps[own] - 0.0135, "left"))
    outside[own] = n_within < 4
sec15_6_outside = scalars(n=outside.sum())
sec15_6_outside_treated = scalars(n=(outside & treated).sum())
m4c = psm(d[~outside], 4)
sec15_6_psm4_cal = att(m4c)
print(f"{outside.sum()} observations outside the caliper (all controls); "
      f"ATT {m4c.estimate:.1f} ({m4c.se:.1f}) on {(~outside).sum()} observations")

# %% [markdown]
# ## 15.6 — Covariate balance after one-to-four matching
#
# ```stata
# qui teffects psmatch (re78) (treat $cov), atet nn(4)
# tebalance summarize
# ```
# `tebalance summarize` reports standardized differences
# $(\bar x_1 - \bar x_0)/\sqrt{(s_1^2 + s_0^2)/2}$ and variance ratios
# $s_1^2/s_0^2$ in the raw and in the matched sample. The raw columns are
# `sp.balance_diagnostics(...).table["smd_raw"]` and the variance ratio of
# `sp.balance_diagnostics` with all weights 1 (`sp.bal_tab`'s `vr_un` follows
# cobalt and leaves binary covariates out, which `tebalance` does not).
# For the matched sample both use the matching
# weights (`_weight`, each control counted as often as it is used, divided
# by the number of neighbours), but `sp.balance_diagnostics` computes the
# weighted variances with the reliability-weight denominator
# $\sum w - \sum w^2/\sum w$, while Stata treats the matching weights as
# frequency weights ($\sum w - 1$), so the matched columns differ in the
# fourth digit.

# %%
w = md["_weight"].fillna(0).to_numpy(float)
bd = sp.balance_diagnostics(md, treatment="treat", covariates=cov, weights=w).table
bd1 = sp.balance_diagnostics(md, treatment="treat", covariates=cov, weights=np.ones(len(md))).table
vals = {}
for v in cov:
    vals.update({f"sd_raw_{v}": bd.loc[v, "smd_raw"], f"sd_m_{v}": bd.loc[v, "smd_weighted"],
                 f"vr_raw_{v}": bd1.loc[v, "variance_ratio_weighted"],
                 f"vr_m_{v}": bd.loc[v, "variance_ratio_weighted"]})
sec15_6_tebalance = scalars(**vals)
sec15_6_tebalance_size = scalars(n_raw=len(md), n_matched=w.sum(), t_raw=treated.sum(),
                                 t_matched=w[treated].sum())
print(pd.DataFrame({"std diff raw": bd["smd_raw"], "std diff matched": bd["smd_weighted"],
                    "var ratio raw": bd1["variance_ratio_weighted"], "var ratio matched": bd["variance_ratio_weighted"]}
                   ).round(4))

# %% [markdown]
# ## 15.6 — Propensity score of the first match
#
# ```stata
# gen pscore_match = pscore[match1]
# sum pscore pscore_match if treat==1
# ```
# `matched_data["_n1"]` holds the row (`_id`) of a treated unit's match, as
# Stata's `match1`. When a unit has more than four matches (ties at the
# fourth distance) StatsPAI lists only four of them and not in order of
# distance, so for 19 of the 185 trainees `_n1` is not the nearest match.

# %%
by_id = pd.Series(pscore.to_numpy(), index=md["_id"].to_numpy())
pscore_match = by_id.reindex(md.loc[treated, "_n1"].to_numpy()).to_numpy()


def sum5(x):
    s = sp.sumstats(pd.DataFrame({"x": x}), vars=["x"], output="numeric",
                    stats=["n", "mean", "sd", "min", "max"]).loc["x"]
    return scalars(mean=s["Mean"], sd=s["Std. Dev."], min=s["Min"], max=s["Max"], N=s["N"])


sec15_6_pscore_t = sum5(pscore[treated].to_numpy())
sec15_6_pscore_match = sum5(pscore_match)
print(f"mean pscore of the treated {pscore[treated].mean():.4f}, of their first matches "
      f"{np.mean(pscore_match):.4f}")

# %%
PARITY_NOTES = {
    "sec15_6_pscore_match": "StatsPAI issue: for the 19 treated units with tied 4th matches (more than four "
                            "matches), matched_data lists only four of them, _n1.._n4, not in order of distance, "
                            "so _n1 is not always the nearest match (Stata's match1); the matched sets and the "
                            "ATT agree",
    "sec15_6_tebalance": "matched-sample columns: sp.balance_diagnostics uses reliability-weight "
                         "variances (sum w - sum w^2/sum w), tebalance frequency-weight ones (sum w - 1)",
}
