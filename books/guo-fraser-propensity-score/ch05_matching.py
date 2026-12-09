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
# # Chapter 5 — Propensity score matching and related models
#
# Guo and Fraser, *Propensity Score Analysis* (2nd ed., 2015), Section 5.8,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Book (Stata / R) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `logistic d x, coef` | `sp.logit` | `logit` |
# | `tab x d, chi2` | `sp.tab` (chi2 read from its table) | `tab x d, chi2` |
# | `ttest x, by(d)`, `ranksum x, by(d)` | `sp.ttest`, `sp.ranksum` | same |
# | `stset durm, failure(rrpt==1)`; `stci, by(d) p(15)` | `sp.kaplan_meier(...).quantiles([.15])` | `stci if d==g, p(15)` |
# | `sts test d` (log-rank); `sts test d, wilcoxon` | `sp.logrank_test`; `test="wilcoxon"` | same |
# | `psmatch2 d, pscore() caliper() noreplacement descending` | `sp.psmatch2(..., replace=False, descending=True)` | same |
# | `regress y x, robust cluster(c)` | `sp.regress(..., cluster=c)` | same |
# | `xtreg y, i(g) mle` (ICC); `xtmixed y x \|\| g:, ml` | `sp.mixed(..., method="ml")`, `sp.icc` | `xtreg …, mle` `e(rho)`; `mixed …, ml` |
# | `xtmixed y x \|\| _all: R.a \|\| _all: R.b` | `sp.mixed(..., ["a", "b"], crossed=True)` | `mixed …, ml` |
#
# **Not covered.** Some matching runs cannot be reproduced; the book's own
# matched samples are used downstream instead:
#
# - the greedy schemes (`psmatch2 …, caliper() noreplacement descending`) sort
#   the data at random **without a seed**: the book's matches cannot be
#   redrawn. They are rerun below on a random order drawn once in Python and
#   shared with Stata, but the outcome analyses use the book's matched samples;
# - the Mahalanobis schemes 3, 4, 7, 8, 11 and 12 (`psmatch2 …, mahal()`, with
#   replacement): `sp.psmatch2` has no `mahal()` option;
# - the optimal full, variable and pair matching runs in R `optmatch` on a
#   rank-of-score distance: `sp.full_match(min_controls=, max_controls=)` is
#   checked against R, and Stata has no optimal matching command;
# - Schonlau's `boost` (a Windows-only plugin) and the R `gbm`/`twang`
#   scores: the saved scores are used;
# - Guo's `imbalance` (Haviland et al.) and `hodgesl` (Hodges–Lehmann aligned
#   rank test) programs: no StatsPAI function.
#
# Original code for this chapter:
# [`5-8-1`](original/stata/PSA-Chapter5-text-Section-5-8-1.docx),
# [`5-8-2 to 5-8-4`](original/stata/PSA-Chapter5-text-Sections-5-8-2-to-5-8-4.docx),
# [`5-8-5`](original/stata/PSA-Chapter5-text-Section-5-8-5.docx),
# [`5-8-6`](original/stata/PSA-Chapter5-text-Section-5-8-6.docx)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from psa_data import read, path, sort_keys
from gffit import Fit, scalars, merge, ttest_fit, chi2, chi2_fit, renamed

# %% [markdown]
# ## 5.8.1 — Greedy and Mahalanobis matching with a survival outcome
#
# Three logistic propensity score models for caregivers' receipt of
# substance-abuse services (`aodserv`):
#
# ```stata
# use chpt5_1_original
# logistic aodserv married high bahigh poverty2-poverty5 employ open black hispanic natam ///
#     chdage1-chdage3 cgrage1-cgrage3 CRA47A mental arrest PSH17A sexual provide supervis other, coef
# logistic aodserv ... other ra cidi cgneed cwwrep, coef     // model 2
# logistic aodserv ... other ra cidi cgneed, coef            // model 3
# ```

# %%
d1 = read("ch5/chpt5_1_original")
X1 = ("married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam "
      "chdage1 chdage2 chdage3 cgrage1 cgrage2 cgrage3 CRA47A mental arrest PSH17A "
      "sexual provide supervis other").split()
X2 = X1 + ["ra", "cidi", "cgneed", "cwwrep"]
X3 = X1 + ["ra", "cidi", "cgneed"]
logits = {k: sp.logit("aodserv ~ " + " + ".join(x), data=d1) for k, x in (("1", X1), ("2", X2), ("3", X3))}
sec5_8_1_logit1, sec5_8_1_logit2, sec5_8_1_logit3 = logits.values()
print(pd.DataFrame({f"model {k}": r.params for k, r in logits.items()}).round(4))

# %% [markdown]
# Greedy matching on the score `logitk = log((1 − pk)/pk)` within a caliper,
# without replacement, treated cases taken in descending order of the score
# (schemes 1, 2, 5, 6, 9 and 10):
#
# ```stata
# use chpt5_1
# drop if p1==.
# gen logit1=log((1-p1)/p1)
# generate x=uniform()
# sort x
# psmatch2 aodserv, pscore(logit1) caliper(.31062825) noreplacement descending
# sort _id
# g match=id[_n1]
# g treat=id if _nn==1
# ```
#
# The book sorts at random without a seed, so its pairs cannot be redrawn.
# Here the random order is drawn once in Python (`psa_data.sort_keys`, one
# order per scheme) and Stata sorts by the same keys. Each result holds the
# number of pairs `n` and, for each matched treated case (`t<row>`, its row
# in `chpt5_1`), the row of its control: any different pair shows as a
# difference of at least 1/2758.

# %%
def greedy(data, keys, k, treat, ps, caliper):
    """``psmatch2 treat, pscore(ps) caliper() noreplacement descending`` after sorting by ``keys[k]``."""
    s = data.assign(_row=np.arange(1, len(data) + 1), _key=keys[k].to_numpy())
    s = s[s[ps].notna()].sort_values("_key").reset_index(drop=True)
    r = sp.psmatch2(s, treat=treat, pscore=ps, caliper=caliper, replace=False, descending=True)
    m = r.data
    row = dict(zip(m["_id"], m["_row"]))
    pairs = m[m["_nn"] == 1]
    return scalars(n=len(pairs), **{f"t{int(t)}": row[c] for t, c in zip(pairs["_row"], pairs["_n1"])})


c1 = read("ch5/chpt5_1")
for j in (1, 2, 3):
    c1[f"logit{j}"] = np.log((1 - c1[f"p{j}"]) / c1[f"p{j}"])
K51 = sort_keys("ch5_1")
SCHEMES = {1: ("logit1", .31062825), 2: ("logit1", .1), 5: ("logit2", .4897675), 6: ("logit2", .1),
           9: ("logit3", .4010275), 10: ("logit3", .1)}
for k, (ps, cal) in SCHEMES.items():
    globals()[f"sec5_8_1_cal_s{k}"] = greedy(c1, K51, f"k{k}", "aodserv", ps, cal)
print({k: int(globals()[f"sec5_8_1_cal_s{k}"].params["n"]) for k in SCHEMES})

# %% [markdown]
# Covariate balance before matching (`tab x aodserv if p1 != ., chi2 row`
# for 17 categorical covariates), on the authors' `chpt5_1` with the fitted
# `p1`:

# %%
c1 = c1[c1.p1.notna()]
PRE = ("married educ pov employ open race chdage cgage CRA47A mental arrest PSH17A maltx "
       "ra cidi cgneed cwwrep").split()
sec5_8_1_bal_pre = chi2_fit(c1, PRE, "aodserv")
print(sec5_8_1_bal_pre)

# %% [markdown]
# The book's own twelve matched samples (greedy within calipers, Mahalanobis
# with and without the score) cannot be redrawn (see above). Its matched survival
# samples `svl_1` … `svl_12` are used: the same 30 χ² balance tests on each
# (the book runs them on the matched samples `post1` … `post12` before the
# survival outcome is merged; those files are not distributed), and then the
# 15th percentile of time to maltreatment re-report by group (`stci, by(aodserv) p(15)`;
# `p(10)` for schemes 4, 11 and 12) and the log-rank test.

# %%
POST = X2
sec5_8_1_bal_svl = merge(*[chi2_fit((s := read(f"ch5/svl_{k}"))[s.p1.notna()], POST, "aodserv", f"_s{k}")
                           for k in range(1, 13)])
b = sec5_8_1_bal_svl.params.copy()
b.index = pd.MultiIndex.from_tuples([tuple(k[5:].rsplit("_s", 1)) for k in b.index])
print(b.unstack()[[str(k) for k in range(1, 13)]].round(2).to_string())


# %%
def km(name, p):
    s = read(f"ch5/{name}")
    q = sp.kaplan_meier(s, "durm", "rrpt", group="aodserv").quantiles([p])
    q = q.set_index(q["group"].astype(float))["time"]
    lr = sp.logrank_test(s, "durm", "rrpt", "aodserv")
    return scalars(q0=q[0.0], q1=q[1.0], logrank=lr["test_statistic"])


P10 = {4, 11, 12}
sec5_8_1_km_all = km("svl_all", 0.15)
km_fits = {k: km(f"svl_{k}", 0.10 if k in P10 else 0.15) for k in range(1, 13)}
for k, f in km_fits.items():
    globals()[f"sec5_8_1_km_s{k}"] = f
print(pd.DataFrame({"all": sec5_8_1_km_all.params, **{f"s{k}": f.params for k, f in km_fits.items()}}).T.round(4))

# %% [markdown]
# The book also runs the Gehan–Breslow–Wilcoxon test on each sample
# (`sts test aodserv, wilcoxon`):

# %%
sec5_8_1_gehan = scalars(**{s: sp.logrank_test(read(f"ch5/svl_{s}"), "durm", "rrpt", "aodserv",
                                               test="wilcoxon")["test_statistic"]
                            for s in ["all"] + [str(k) for k in range(1, 13)]})
print(sec5_8_1_gehan.params.round(4))

# %% [markdown]
# ## 5.8.2 — Optimal matching: data and unadjusted comparisons
#
# Children's use of welfare (`kuse`) and their academic achievement
# (`lwss97`). Balance before matching by rank-sum and t tests, and the
# outcome comparison without any bias correction:
#
# ```stata
# use chpt5_2_original
# tab kuse puse, cell chi2
# ranksum mratio96, by(kuse)     // ... 6 covariates
# ttest mratio96, by(kuse)       // ... 6 covariates and lwss97
# regress lwss97 male black age97 pcged97 mratio96 pcg_adc kuse, robust cluster(pcg_id)
# ```

# %%
d2 = read("ch5/chpt5_2_original")
COV2 = ["mratio96", "pcged97", "pcg_adc", "black", "age97", "male"]
sec5_8_2_tab = scalars(chi2=chi2(d2, "kuse", "puse"))
sec5_8_2_ranksum = scalars(**{f"z_{v}": sp.ranksum(d2, v, "kuse").statistic for v in COV2})
sec5_8_2_ttest = merge(*[ttest_fit(sp.ttest(d2, v, by="kuse"), f"_{v}") for v in COV2 + ["lwss97"]])
sec5_8_2_ols = sp.regress("lwss97 ~ male + black + age97 + pcged97 + mratio96 + pcg_adc + kuse",
                          data=d2, cluster="pcg_id")
print(sec5_8_2_tab, sec5_8_2_ranksum, sec5_8_2_ttest, sec5_8_2_ols.params, sep="\n\n")

# %% [markdown]
# Boosted propensity scores and the R `optmatch` runs (full matching,
# variable matching with four control ranges, pair matching) are not rerun;
# the matched sets are in `chpt5_2` (`fm vm1 … vm4 pm`). The matched-set
# structure of each design:

# %%
m2 = read("ch5/chpt5_2")
for v in ["fm", "vm1", "vm2", "vm3", "vm4", "pm"]:
    s = m2[m2[v] != "NA"]
    print(f"{v}: {s[v].nunique()} sets, {len(s)} children matched")

# %% [markdown]
# ## 5.8.4 — Regression of difference scores after pair matching
#
# Each treated child is paired with one control (`pm`); the regression uses
# the within-pair differences of the outcome and covariates. Stata's merge
# keeps the control's (master) `pcg_id` for clustering.
#
# ```stata
# ... (split by kuse, rename, merge pm)
# gen y=y1-y0   // and the five covariate differences
# regress y male black age97 pcged97 mratio96, robust cluster(pcg_id)
# ```

# %%
DIFF = ["lwss97", "male", "black", "age97", "pcged97", "mratio96"]


def pair_diff(data, d, s, cols, keep):
    """Treated-minus-control differences within pairs ``s`` (Stata: master = controls)."""
    data = data[data[s] != "NA"]
    c = data[data[d] == 0][[s] + cols + keep]
    t = data[data[d] == 1][[s] + cols]
    p = c.merge(t, on=s, suffixes=("0", "1"))
    out = pd.DataFrame({v: p[f"{v}1"] - p[f"{v}0"] for v in cols})
    for k in keep:
        out[k] = p[k].to_numpy()
    return out


pd4 = pair_diff(m2, "kuse", "pm", DIFF, ["pcg_id"]).rename(columns={"lwss97": "y"})
sec5_8_4_diffreg = sp.regress("y ~ male + black + age97 + pcged97 + mratio96", data=pd4, cluster="pcg_id")
print(sec5_8_4_diffreg.summary())

# %% [markdown]
# ## 5.8.5 — Multilevel data: propensity scores, balance, ICC and outcome models
#
# Two outcomes from a school-based intervention (`intschb`): prosocial
# behaviour (`cccpros57`) and relational aggression (`cccragg24`). For each,
# a single-level score model and a school-level model (one row per school),
# balance tests before matching and on the book's two matched samples
# (single-level and school-level scores: `post1`/`post2` for `cccpros57`,
# `post3`/`post4` for `cccragg24`), the ICCs, and three random-intercept
# outcome models.
#
# ```stata
# logistic intschb agey female black hisp pcedu incpovlr pcempf fatherr AYP05Cs pmin05s
# (one row per schbl) logistic intschb AYP05Cs pmin05s
# ttest agey, by(intschb) ... tab female intschb, chi2 row ...
# xtreg y, i(schbl) mle          // and i(mset) on the matched samples
# xtmixed y intschb agey ... pmin05s || schbl:, cov(un) ml variance
# ```
#
# The greedy matching itself (`set seed 1000`, a random sort, then
# `psmatch2 intschb, pscore(ps_sgl) caliper(.08528376) noreplacement
# descending`, and the same with `ps_sch`) is rerun on a random order drawn
# in Python and shared with Stata (the book's seed sets one order for both
# scores; so does `sort_keys`); as in 5.8.1 each result lists the control
# matched to each treated case. The balance and outcome analyses use the
# book's matched samples `post1` … `post4`.

# %%
XS = "agey female black hisp pcedu incpovlr pcempf fatherr AYP05Cs pmin05s".split()
TT = ["agey", "pcedu", "incpovlr", "AYP05Cs", "pmin05s"]
CH = ["female", "black", "hisp", "pcempf", "fatherr"]


def balance(s, tag):
    return merge(*[ttest_fit(sp.ttest(s, v, by="intschb"), f"_{v}{tag}") for v in TT],
                 chi2_fit(s[s.ps_sgl.notna()], CH, "intschb", tag))


def icc(s, y, g):
    return sp.icc(sp.mixed(s, y, [], g, method="ml")).estimate


def mixed(s, y):
    m = sp.mixed(s, y, ["intschb"] + XS, "schbl", method="ml")
    vc = m.variance_components
    return merge(renamed(m), scalars(var_cons=vc["var(_cons)"], var_e=vc["var(Residual)"]))


# The ICC across matched sets is on the zero boundary in one sample per outcome
# (the book's comment: "ICC=0"); these two are kept apart (see PARITY_NOTES).
zero = {"pros": "b", "ragg": "a"}
CAL585 = {"pros": (.08528376, .05649421), "ragg": (.07356514, .06009162)}
PARITY_NOTES = {}

for y, tag, posts in (("cccpros57", "pros", ("post1", "post2")), ("cccragg24", "ragg", ("post3", "post4"))):
    o = read(f"ch5/{y}")
    pa, pb = (read(f"ch5/{p}") for p in posts)
    sch = o.sort_values("schbl").drop_duplicates("schbl")
    out = {
        "logit_sgl": sp.logit("intschb ~ " + " + ".join(XS), data=o),
        "logit_sch": sp.logit("intschb ~ AYP05Cs + pmin05s", data=sch),
        "psm_sgl": greedy(o, sort_keys(f"ch5_{tag}"), "k", "intschb", "ps_sgl", CAL585[tag][0]),
        "psm_sch": greedy(o, sort_keys(f"ch5_{tag}"), "k", "intschb", "ps_sch", CAL585[tag][1]),
        "bal_pre": balance(o, ""),
        "bal_post": merge(balance(pa, "_a"), balance(pb, "_b")),
        "icc": scalars(orig=icc(o, y, "schbl"), a_schbl=icc(pa, y, "schbl"), b_schbl=icc(pb, y, "schbl"),
                       **{f"{s}_mset": icc(p, y, "mset") for s, p in (("a", pa), ("b", pb)) if s != zero[tag]}),
        "icc0": scalars(**{f"{zero[tag]}_mset": icc({"a": pa, "b": pb}[zero[tag]], y, "mset")}),
        "mixed_orig": mixed(o, y),
        "mixed_a": mixed(pa, y),
        "mixed_b": mixed(pb, y),
    }
    for k, v in out.items():
        globals()[f"sec5_8_5_{k}_{tag}"] = v
    print(f"--- {y}\nICC:\n{out['icc']}\n")
    print(pd.DataFrame({k: out[k].params for k in ("mixed_orig", "mixed_a", "mixed_b")}).round(4))

# %% [markdown]
# Cross-classified random effects: children are nested in schools and in
# matched sets, but the two are crossed. The book fits it on `post1`
# (`cccpros57`) and `post4` (`cccragg24`):
#
# ```stata
# xtmixed cccpros57 intschb agey female black hisp pcedu incpovlr pcempf ///
#     fatherr AYP05Cs pmin05s || _all: R.schbl || _all: R.mset, mle emonly emiterate(30000)
# ```
#
# The book stops after EM iterations (`emonly`); here both sides maximise the
# likelihood (`mixed …, ml`).

# %%
def crossed(s, y):
    m = sp.mixed(s, y, ["intschb"] + XS, ["schbl", "mset"], crossed=True, method="ml")
    vc = m.variance_components
    return merge(renamed(m), scalars(var_schbl=vc["var(_cons|schbl)"], var_mset=vc["var(_cons|mset)"],
                                     var_e=vc["var(Residual)"]))


sec5_8_5_ccrem_pros = crossed(read("ch5/post1"), "cccpros57")
sec5_8_5_ccrem_ragg = crossed(read("ch5/post4"), "cccragg24")
print(pd.DataFrame({"pros": sec5_8_5_ccrem_pros.params, "ragg": sec5_8_5_ccrem_ragg.params}).round(4))

# %% [markdown]
# ## 5.8.6 — Pair matching on boosted scores (R `gbm` and Stata `boost`)
#
# The pairs from R `pairmatch` on the `gbm` score (`gbm_pm`) and on the
# Stata `boost` score (`boost_pm`) are read from the book's files; the
# outcome is the change in academic competence (`icsacach`), clustered by
# the control's school:
#
# ```stata
# regress y age fmale blck whit hisp pcedu ipovl pcemft fthr, robust cluster(schbl)
# ```

# %%
g = read("ch5/g3aca1_")
for name in ("gbm_pm", "boost_pm"):
    s = pd.read_csv(path(f"ch5/{name}"), header=None, names=["id", name], dtype={name: str})
    g = g.merge(s, on="id", how="left")
D6 = ["icsacach", "ageyc", "fmale", "blck", "whit", "hisp", "pcedu", "ipovl", "pcemft", "fthr"]
f6 = "y ~ age + fmale + blck + whit + hisp + pcedu + ipovl + pcemft + fthr"
for name, key in (("gbm_pm", "gbm"), ("boost_pm", "boost")):
    p6 = pair_diff(g, "intbl", name, D6, ["schbl"]).rename(columns={"icsacach": "y", "ageyc": "age"})
    globals()[f"sec5_8_6_diffreg_{key}"] = sp.regress(f6, data=p6, cluster="schbl")
print(pd.DataFrame({"gbm": sec5_8_6_diffreg_gbm.params, "boost": sec5_8_6_diffreg_boost.params}).round(4))
