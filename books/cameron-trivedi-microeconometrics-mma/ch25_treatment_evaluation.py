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
# # Chapter 25 — Treatment Evaluation
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 25.8 (`mma25p1treatment.do`, `mma25p2matching.do`,
# `mma25p3extra.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch25.do`](stata/ch25.do).
#
# The NSW job-training experiment (185 treated men) with the PSID
# comparison group (Dehejia and Wahba): regression, difference-in-
# differences, the propensity score and matching estimates of the effect on
# 1978 earnings.
#
# The book's matching estimates use Becker and Ichino's user-written
# `attnd`/`attr`/`atts`/`attk`, which break ties at random and bootstrap
# their standard errors (200 resamples). They are replaced by commands that
# give deterministic numbers in both programs:
# nearest-neighbour matching on the logit score with all ties kept
# (Stata `teffects psmatch`, `sp.match`), and kernel (Gaussian, bandwidth
# 0.06, as `attk`) and radius matching on the common support
# (`psmatch2`, `sp.psmatch2`).
#
# Original code for this chapter:
# [`mma25p1treatment.do`](original/mma25p1treatment.do),
# [`mma25p2matching.do`](original/mma25p2matching.do) and
# [`mma25p3extra.do`](original/mma25p3extra.do)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mmafit import Fit, scalars

warnings.simplefilter("ignore")

d = read("nswpsid.da1", names="TREAT AGE EDUC BLACK HISP MARR RE74 RE75 RE78 U74 U75".split())
d["U74"], d["U75"] = (d.RE74 == 0) * 1.0, (d.RE75 == 0) * 1.0
d["AGESQ"], d["EDUCSQ"] = d.AGE ** 2, d.EDUC ** 2
d["NODEGREE"] = (d.EDUC < 12) * 1.0
d["RE74SQ"], d["RE75SQ"] = d.RE74 ** 2, d.RE75 ** 2
d["U74BLACK"], d["U74HISP"] = d.U74 * d.BLACK, d.U74 * d.HISP
print(d.groupby("TREAT")[["AGE", "EDUC", "NODEGREE", "BLACK", "HISP", "MARR", "U74", "U75", "RE74", "RE75",
                          "RE78"]].mean().round(2).T)

# %% [markdown]
# ## Table 25.4 — regression and difference-in-differences estimates

# %%
XLIST = ["AGE", "AGESQ", "EDUC", "NODEGREE", "BLACK", "HISP", "RE74", "RE75"]
X = " + ".join(XLIST)
sec25_8_treatcontrol = sp.regress("RE78 ~ TREAT", data=d)
sec25_8_treatcontrol_robust = sp.regress("RE78 ~ TREAT", data=d, robust="hc1")
sec25_8_controlfunction = sp.regress(f"RE78 ~ TREAT + {X}", data=d)
sec25_8_controlfunction_robust = sp.regress(f"RE78 ~ TREAT + {X}", data=d, robust="hc1")
for v in XLIST:
    d[f"T{v}"] = d.TREAT * d[v]
sec25_8_interacted = sp.regress(f"RE78 ~ TREAT + {X} + " + " + ".join(f"T{v}" for v in XLIST), data=d)

d["id"] = np.arange(1, len(d) + 1)
lg = pd.concat([d.assign(EARNS=d.RE75, year=1), d.assign(EARNS=d.RE78, year=2)]).sort_values(["id", "year"])
lg["dyear2"] = (lg.year == 2) * 1.0
lg["Tdyear2"] = lg.TREAT * lg.dyear2
lg = lg.reset_index(drop=True)
sec25_8_did = sp.regress("EARNS ~ Tdyear2 + TREAT + dyear2", data=lg)
sec25_8_did_robust = sp.regress("EARNS ~ Tdyear2 + TREAT + dyear2", data=lg, robust="hc1")
sec25_8_did_controls = sp.regress("EARNS ~ Tdyear2 + TREAT + dyear2 + AGE + AGESQ + EDUC + NODEGREE + BLACK + HISP",
                                  data=lg)
sec25_8_beforeafter = sp.regress("EARNS ~ Tdyear2", data=lg[lg.TREAT == 1])
sec25_8_beforeafter_robust = sp.regress("EARNS ~ Tdyear2", data=lg[lg.TREAT == 1], robust="hc1")
print(pd.Series({"treatment-control": sec25_8_treatcontrol.params["TREAT"],
                 "control function": sec25_8_controlfunction.params["TREAT"],
                 "before-after": sec25_8_beforeafter.params["Tdyear2"],
                 "diff-in-diff": sec25_8_did.params["Tdyear2"]}).round(1))

# %% [markdown]
# ## Propensity score, trimming to the overlap, and stratification
#
# Logit of treatment (Dehejia–Wahba 1999 specification); observations
# outside the range of the score in either group are dropped; the
# treatment effect is estimated within ten strata of the score and
# averaged with the numbers treated as weights (strata where the
# regression fails or the effect is zero are skipped, as in the book).

# %%
ZDW99 = ["AGE", "AGESQ", "EDUC", "EDUCSQ", "MARR", "NODEGREE", "BLACK", "HISP", "RE74", "RE75", "RE74SQ",
         "RE75SQ", "U74BLACK"]
sec25_8_pscore_logit = sp.logit("TREAT ~ " + " + ".join(ZDW99), data=d)
d["PSCORE"] = np.asarray(sec25_8_pscore_logit.predict(d))
t, c = d[d.TREAT == 1].PSCORE, d[d.TREAT == 0].PSCORE
lo, hi = max(t.min(), c.min()), min(t.max(), c.max())
dt = d[(d.PSCORE >= lo) & (d.PSCORE <= hi)].copy()
dt["PSCORESQ"] = dt.PSCORE ** 2
sec25_8_trimmed = scalars(n=len(dt), n_treated=dt.TREAT.sum(), mean_pscore=dt.PSCORE.mean())
sec25_8_pscore_reg = sp.regress("RE78 ~ TREAT + PSCORE + PSCORESQ", data=dt)
dt["STRATA"] = np.clip(np.ceil(dt.PSCORE * 10), 1, 10).astype(int)
total = wsum = count = 0
for s in range(1, 11):
    part = dt[dt.STRATA == s]
    try:
        b = sp.regress(f"RE78 ~ TREAT + {X}", data=part).params["TREAT"]
    except Exception:
        b = 0.0
    if not np.isfinite(b) or b == 0:
        continue
    ntr = part.TREAT.sum()
    total, wsum, count = total + b * ntr, wsum + ntr, count + 1
sec25_8_strata_att = scalars(att=total / wsum, n_strata=count)
print("stratified ATT:", round(total / wsum, 1), "from", count, "strata")

# %% [markdown]
# ## Table 25.6 — matching on the propensity score (PSID and CPS comparison groups)

# %%
ZDW02 = ["AGE", "AGESQ", "EDUC", "EDUCSQ", "MARR", "NODEGREE", "BLACK", "HISP", "RE74", "RE75", "RE74SQ", "U74",
         "U75", "U74HISP"]


def matching(prefix, data, y, treat, Z):
    nn = sp.match(data, y=y, treat=treat, covariates=Z, method="nearest", distance="propensity", estimand="ATT",
                  se_method="abadie_imbens_2016", ps_model="logit", ties="all")
    globals()[f"{prefix}_nn"] = Fit(pd.Series({"att": nn.estimate}), pd.Series({"att": nn.se}))
    k = sp.psmatch2(data, treat=treat, covariates=Z, outcome=y, method="kernel", kernel="normal", bwidth=0.06,
                    common_support="minmax")
    globals()[f"{prefix}_kernel"] = scalars(att=k.att)
    for r, lab in ((0.001, "r3"), (0.0001, "r4")):
        rr = sp.psmatch2(data, treat=treat, covariates=Z, outcome=y, method="radius", caliper=r,
                         common_support="minmax")
        globals()[f"{prefix}_radius_{lab}"] = scalars(att=rr.att)


matching("sec25_8_dw02", d, "RE78", "TREAT", ZDW02)
matching("sec25_8_dw02_re75sq", d, "RE78", "TREAT", ZDW02 + ["RE75SQ"])
matching("sec25_8_dw99", d, "RE78", "TREAT", ZDW99)
print(pd.DataFrame({p: [globals()[f"{p}_nn"].params["att"], globals()[f"{p}_kernel"].params["att"],
                        globals()[f"{p}_radius_r3"].params["att"], globals()[f"{p}_radius_r4"].params["att"]]
                    for p in ("sec25_8_dw02", "sec25_8_dw02_re75sq", "sec25_8_dw99")},
                   index=["nearest neighbour", "kernel", "radius 0.001", "radius 0.0001"]).round(1))

# %%
# NSW experimental sample (treated and experimental controls) and the CPS
# comparison group (mma25p3extra.do)
exp = pd.concat([read("nswre74_treated.dta"), read("nswre74_control.dta")], ignore_index=True)
sec25_8_nsw_experiment = sp.regress("re78 ~ treat", data=exp)
cps = read("propensity_cps.dta")
cps["u74"], cps["u75"] = (cps.re74 == 0) * 1.0, (cps.re75 == 0) * 1.0
cps["age2"], cps["age3"], cps["edu2"] = cps.age ** 2, cps.age ** 3, cps.edu ** 2
cps["edure74"] = cps.edu * cps.re74
cps["re742"], cps["re752"], cps["blacku74"] = cps.re74 ** 2, cps.re75 ** 2, cps.black * cps.u74
CPS = {"cpsdw02": "age age2 age3 edu edu2 married nodegree black hisp re74 re75 u74 u75 edure74",
       "cpsdw99": "age age2 edu edu2 nodegree married black hisp re74 re75 u74 u75 edure74 age3",
       "cpsbi02": "age age2 edu edu2 married black hisp re74 re75 re742 re752 blacku74"}
for k, z in CPS.items():
    matching(f"sec25_8_{k}", cps, "re78", "treat", z.split())
print(pd.DataFrame({k: [globals()[f"sec25_8_{k}_nn"].params["att"], globals()[f"sec25_8_{k}_kernel"].params["att"]]
                    for k in CPS}, index=["nearest neighbour", "kernel"]).round(1))

# %%
PARITY_NOTES = {
    "sec25_8_pscore_logit": "Stata run with tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12); at its default "
                            "rule RE75SQ is 1.58078e-10 instead of 1.58042e-10",
    "sec25_8_pscore_reg": "uses the propensity scores of sec25_8_pscore_logit; with Stata's default stopping rule there TREAT is "
                          "301.520 instead of 301.534",
}
