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
# # Chapter 12 — Selection on observables: do Catholic high schools raise achievement?
#
# Murnane and Willett, *Methods Matter* (2011), Chapter 12, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). NELS:88 data on
# 5,671 students, 592 of whom attended a Catholic high school. The chapter
# compares twelfth-grade mathematics scores (`math12`) of Catholic and public
# school students after removing the observed differences in family income
# (`faminc8`) and eighth-grade achievement (`math8`): first by stratifying on
# income and on prior achievement, then by regression, then with a propensity
# score (Becker and Ichino's `pscore`, stratification `atts`, nearest-neighbour
# matching `attnd`) and with inverse-probability weights. The Stata reference
# run is [`stata/ch12.do`](stata/ch12.do).
#
# | Stata (UCLA page) | StatsPAI |
# |---|---|
# | `summarize x, detail`; `table`, `tabstat` | `sp.sumstats` (`mwfit.detail`); pandas `groupby` (`mwfit.by_stats`) |
# | `tab faminc8 catholic, chi2` | `sp.tab(d, "faminc8", "catholic", output="dataframe").attrs["test"]` |
# | `egen catfaminc8 = cut(faminc8), at(1,9,11,13) icodes` | `pd.cut(..., right=False, labels=False)` |
# | `by catfaminc8: ttest math12, by(catholic)` | `sp.ttest(d_k, "math12", by="catholic")` |
# | `regress math12 catholic i.catfaminc8##i.catmath8` | `sp.regress("math12 ~ catholic + C(catfaminc8)*C(catmath8)", d)` |
# | `logit catholic inc8 math8 mathfam` | `sp.logit("catholic ~ inc8 + math8 + mathfam", d)` |
# | `pscore catholic ..., logit pscore(p) blockid(b) numblo(5)` | `sp.pscore(d, "catholic", [...], ps_model="logit", n_blocks=5)` |
# | `atts math12 catholic, pscore(p) blockid(b)` | `sp.match(d, y="math12", treat="catholic", covariates=[...], method="stratify", strata="block")` |
# | `atts ..., bootstrap` | `sp.match(...)` on the same 50 resamples, standard deviation of the 50 estimates |
# | `attnd math12 catholic, pscore(p) comsup` | `sp.psmatch2(d, treat="catholic", outcome="math12", pscore="pscore", common_support="treated", ties=True)` |
# | `regress math12 catholic [aw=pscorewgt]` | `sp.regress("math12 ~ catholic", d, weights="pscorewgt")` |
#
# **How the numbers compare with the page.** Every number of the page is
# reproduced, with two kinds of exceptions. (1) The bootstrap standard errors
# of `atts` (0.314 and 0.381 on the page) come from Stata's random numbers.
# Here the 50 resamples are drawn once with NumPy (seeds 53156 and 7492, the
# page's) and written to the data cache (`mwm_data.boot_counts`); Stata runs
# `atts` on exactly these resamples, so the two bootstrap standard errors are
# compared exactly (0.373 and 0.324 with these draws). (2) The page's `attnd`
# says "random draw version": it picks at random between an equally good
# forward and backward match. There is no such tie in these data, so its
# result does not depend on the seed (0.921, s.e. 0.537, as on the page).
# Generated variables are stored as Stata `float`s on both sides (`f32`).
#
# **Not covered.** The graphs (scatter plots, fitted lines, histograms,
# kernel densities); the listing of the matched pairs (`pickdat3`); the
# per-cell t tests of the twelve income × prior-achievement cells, whose
# differences are the slopes of the per-cell regressions compared in Example
# 12.3 (Stata prints no standard error for the cell with one Catholic student).
#
# Original code for this chapter: [`ch12.txt`](original/stata/ch12.txt)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from mwfit import by_stats, detail, f32, order, scalars, summ, ttest_fit
from mwm_data import boot_counts, read

warnings.filterwarnings("ignore", category=UserWarning)
d = read("ch12_catholic")

# %% [markdown]
# ## Example 12.1 — The outcome and family income, by school type
# Stata: `summarize math12 catholic, detail`; `table catholic, contents(mean math12 sd math12 freq)`;
# `summarize faminc8, detail`; `by catholic: summarize faminc8, detail`; `tab faminc8 catholic, chi2`

# %%
ex12_1_sum_math12 = scalars(**detail(d, "math12"))
ex12_1_sum_catholic = scalars(**detail(d, "catholic"))
ex12_1_table = by_stats(d, "math12", "catholic")
ex12_1_faminc = scalars(**detail(d, "faminc8"))
ex12_1_faminc0 = scalars(**detail(d[d.catholic == 0], "faminc8"))
ex12_1_faminc1 = scalars(**detail(d[d.catholic == 1], "faminc8"))
t = sp.tab(d, "faminc8", "catholic", output="dataframe")
ex12_1_tab = scalars(chi2=t.attrs["test"]["chi2"], p=t.attrs["test"]["pvalue"])
print(t)

# %% [markdown]
# ## Example 12.2 — Stratifying on family income
# Stata: `egen catfaminc8 = cut(faminc8), at(1,9,11,13) icodes`; `tabstat faminc8, by(catfaminc8) statistics(var)`;
# `table catfaminc8 catholic, contents(mean faminc8)`; `by catfaminc8: ttest faminc8, by(catholic)`;
# `table catfaminc8 catholic, contents(mean math12)`; `by catfaminc8: ttest math12, by(catholic)`;
# `regress math12 catholic`; `by catfaminc8: regress math12 catholic`
#
# Within each of the three income strata the Catholic–public gap in
# `math12` is smaller than the overall gap of 3.89.

# %%
d["catfaminc8"] = pd.cut(d["faminc8"], [1, 9, 11, 13], right=False, labels=False)
ex12_2_var = by_stats(d, "faminc8", "catfaminc8", stats=("N", "Var"))
ex12_2_inc = by_stats(d, "faminc8", ["catfaminc8", "catholic"], stats=("N", "mean"))
ex12_2_math = by_stats(d, "math12", ["catfaminc8", "catholic"], stats=("N", "mean"))
for k in range(3):
    dk = d[d.catfaminc8 == k]
    globals()[f"ex12_2_ttest_inc{k}"] = ttest_fit(sp.ttest(dk, "faminc8", by="catholic"))
    globals()[f"ex12_2_ttest_math{k}"] = ttest_fit(sp.ttest(dk, "math12", by="catholic"))
    globals()[f"ex12_2_ols{k}"] = sp.regress("math12 ~ catholic", data=dk)
ex12_2_ols = sp.regress("math12 ~ catholic", data=d)
print(pd.DataFrame({k: (globals()[f"ex12_2_ols{k}"].params["catholic"],
                        globals()[f"ex12_2_ols{k}"].std_errors["catholic"]) for k in range(3)},
                   index=["gap", "se"]))

# %% [markdown]
# ## Example 12.3 — Stratifying on eighth-grade achievement, and on both
# Stata: `summarize math8, detail`; `corr math8 catholic`; `ttest math8, by(catholic)`;
# `egen catmath8 = cut(math8), at(30,38,44,51,80) icodes`; `table catmath8 catholic, contents(mean math8 sd math8 freq)`;
# `by catmath8: ttest math8, by(catholic)`; `table catmath8 catholic, contents(mean math12 freq) by(catfaminc8)`;
# `statsby diff=_b[catholic] n=e(N), by(catfaminc8 catmath8): regress math12 catholic`

# %%
ex12_3_sum_math8 = scalars(**detail(d, "math8"))
ex12_3_corr = d[["math8", "catholic"]].astype(float).corr().iloc[0, 1]
ex12_3_ttest = ttest_fit(sp.ttest(d, "math8", by="catholic"))
d["catmath8"] = pd.cut(d["math8"], [30, 38, 44, 51, 80], right=False, labels=False)
ex12_3_math8 = by_stats(d, "math8", ["catmath8", "catholic"])
for k in range(4):
    globals()[f"ex12_3_ttest_m{k}"] = ttest_fit(sp.ttest(d[d.catmath8 == k], "math8", by="catholic"))
ex12_3_cells = by_stats(d, "math12", ["catfaminc8", "catmath8"], stats=("N", "mean"))
ex12_3_cells_cath = by_stats(d[d.catholic == 1], "math12", ["catfaminc8", "catmath8"], stats=("N", "mean"))
slopes = []
for i in range(3):
    for j in range(4):
        m = sp.regress("math12 ~ catholic", data=d[(d.catfaminc8 == i) & (d.catmath8 == j)])
        globals()[f"ex12_3_slope_{i}_{j}"] = m
        slopes.append((i, j, m.nobs, m.params["catholic"]))
print(pd.DataFrame(slopes, columns=["catfaminc8", "catmath8", "n", "diff"]).to_string(index=False))

# %% [markdown]
# ## Example 12.4 — One regression with the twelve cells
# Stata: `regress math12 catholic i.catfaminc8##i.catmath8`;
# `regress math12 catholic ibn.catfaminc8#ibn.catmath8, noconstant`
#
# The coefficient of `catholic` (1.42) is the gap within cells. The
# formula parser lists the factor terms before `catholic` and the
# interactions in another order than Stata; `order` puts them in Stata's.

# %%
m = sp.regress("math12 ~ catholic + C(catfaminc8)*C(catmath8)", data=d)
fi, ma = "C(catfaminc8)[T.{}]", "C(catmath8)[T.{}]"
ex12_4_cells = order(m, ["catholic"] + [fi.format(i) for i in (1, 2)] + [ma.format(j) for j in (1, 2, 3)]
                     + [f"{fi.format(i)}:{ma.format(j)}" for i in (1, 2) for j in (1, 2, 3)])
d["cell"] = (d["catfaminc8"] * 4 + d["catmath8"]).astype(int)
m = sp.regress("math12 ~ 0 + catholic + C(cell)", data=d)
ex12_4_cells_nocons = order(m, ["catholic"] + [f"C(cell)[{c}]" for c in range(12)])
print(ex12_4_cells.params.round(4))

# %% [markdown]
# ## Example 12.5 — Regression with income in dollars and its interaction with achievement
# Stata: `recode faminc8 (1=0) (2=.5) (3=2) (4=4) (5=6.25) (6=8.75) (7=12.5) (8=17.5) (9=22.5) (10=30) (11=42.5) (12=62.5), gen(inc8)`;
# `gen mathfam = math8*inc8`; `regress math12 inc8 math8 mathfam catholic`

# %%
mid = {1: 0, 2: .5, 3: 2, 4: 4, 5: 6.25, 6: 8.75, 7: 12.5, 8: 17.5, 9: 22.5, 10: 30, 11: 42.5, 12: 62.5}
d["inc8"] = f32(d["faminc8"].map(mid))
d["mathfam"] = f32(d["math8"] * d["inc8"])
d["inc8sq"] = f32(d["inc8"] * d["inc8"])
ex12_5_ols = sp.regress("math12 ~ inc8 + math8 + mathfam + catholic", data=d)
print(ex12_5_ols.summary())

# %% [markdown]
# ## Example 12.6 — Logit models of attending a Catholic school; the propensity score
# Stata: `logit catholic inc8 math8 mathfam`; `gen inc8sq = inc8*inc8`;
# `logit catholic inc8 math8 mathfam inc8sq`; `predict p`; `summarize p, detail`; `by catholic: summarize p, detail`

# %%
ex12_6_logit_a = sp.logit("catholic ~ inc8 + math8 + mathfam", data=d)
ex12_6_logit_b = sp.logit("catholic ~ inc8 + math8 + mathfam + inc8sq", data=d)
print(ex12_6_logit_b.summary())
d["p"] = f32(ex12_6_logit_b.predict(d))  # predict p: a float
ex12_6_p = scalars(**detail(d, "p"))
ex12_6_p0 = scalars(**detail(d[d.catholic == 0], "p"))
ex12_6_p1 = scalars(**detail(d[d.catholic == 1], "p"))


# %% [markdown]
# ## Example 12.7 — Becker and Ichino's propensity-score blocks
# Stata: `pscore catholic inc8 math8 mathfam, logit pscore(p) blockid(b) numblo(5)`
#
# Four blocks; `inc8` and `mathfam` are not balanced in the top block, so the
# routine asks for a different specification.

# %%
def blocks(res):
    """pscore's table of blocks: the treated and control counts of each block."""
    t = res.blocks
    out = {"n_blocks": res.n_blocks}
    for _, r in t.iterrows():
        out[f"n0_{int(r.block)}"] = r.n_control
        out[f"n1_{int(r.block)}"] = r.n_treated
    return scalars(**out)


ps5 = sp.pscore(d, "catholic", ["inc8", "math8", "mathfam"], ps_model="logit", n_blocks=5)
print(ps5.blocks, ps5.unbalanced, sep="\n")
ex12_7_pscore_5 = blocks(ps5)

# %% [markdown]
# ## Example 12.8 — Adding income squared: six balanced blocks
# Stata: `pscore catholic inc8 inc8sq math8 mathfam, logit pscore(p) blockid(b) numblo(5)`;
# `table b catholic, contents(freq mean p mean inc8 mean math8 mean math12)`

# %%
ps5sq = sp.pscore(d, "catholic", ["inc8", "inc8sq", "math8", "mathfam"], ps_model="logit", n_blocks=5)
print(ps5sq.blocks)
ex12_8_pscore_5sq = blocks(ps5sq)
d5 = ps5sq.assign(d)
for v in ("pscore", "inc8", "math8", "math12"):
    globals()[f"ex12_8_table_{v}"] = by_stats(d5, v, ["block", "catholic"], stats=("N", "mean"))

# %% [markdown]
# ## Example 12.9 — Math achievement by school type within each block
# Stata: `by b: ttest math12, by(catholic)`

# %%
for k in range(1, ps5sq.n_blocks + 1):
    globals()[f"ex12_9_ttest_b{k}"] = ttest_fit(sp.ttest(d5[d5.block == k], "math12", by="catholic"))


# %% [markdown]
# ## Example 12.10 — The stratification estimate of the effect on the treated
# Stata: `set seed 53156`; `atts math12 catholic, pscore(p) blockid(b) bootstrap`
#
# The average over blocks of the Catholic–public difference, weighted by the
# number of Catholic students: 1.727 (analytic s.e. 0.347). The bootstrap
# repeats it on 50 resamples with the blocks held fixed.

# %%
def atts(data):
    return sp.match(data, y="math12", treat="catholic", covariates=["pscore"], method="stratify",
                    strata="block")


def atts_boot(data, seed):
    """Standard deviation of the stratification ATT over the 50 shared resamples."""
    counts = boot_counts(seed=seed)
    est = []
    for _, c in counts.groupby("rep"):
        rs = data.set_index("id").loc[np.repeat(c["id"].to_numpy(), c["count"].to_numpy())].reset_index()
        est.append(float(atts(rs).params.iloc[0]))
    return float(np.std(est, ddof=1))


ex12_10_atts = atts(d5)
print(ex12_10_atts.params, ex12_10_atts.std_errors)
ex12_10_atts_bs = atts_boot(d5, 53156)
print("bootstrap s.e.:", ex12_10_atts_bs)

# %% [markdown]
# ## Example 12.11 — The block slopes, block fixed effects and the score as a covariate
# Stata: `statsby _b[catholic] e(N), by(b): regress math12 catholic`; `regress math12 catholic i.b`;
# `regress math12 catholic ibn.b, noconstant`; `regress math12 catholic p`

# %%
def block_fits(data, prefix, nb):
    data = data.assign(block=data["block"].astype(int))
    for k in range(1, nb + 1):
        globals()[f"{prefix}_slope_b{k}"] = sp.regress("math12 ~ catholic", data=data[data.block == k])
    m = sp.regress("math12 ~ catholic + C(block)", data=data)
    globals()[f"{prefix}_fe"] = order(m, ["catholic"] + [f"C(block)[T.{k}]" for k in range(2, nb + 1)])
    m = sp.regress("math12 ~ 0 + catholic + C(block)", data=data)
    globals()[f"{prefix}_fe_nocons"] = order(m, ["catholic"] + [f"C(block)[{k}]" for k in range(1, nb + 1)])
    # pscore(p) stores the score as a double: it enters as it is
    globals()[f"{prefix}_p"] = sp.regress("math12 ~ catholic + pscore", data=data)


block_fits(d5, "ex12_11", ps5sq.n_blocks)
print(ex12_11_fe.params["catholic"], ex12_11_p.params["catholic"])

# %% [markdown]
# ## Example 12.12 — A richer propensity-score model
# Stata: `pscore catholic inc8 inc8sq math8 mathfam fhowfar mhowfar fight8 nohw8 disrupt8 riskdrop8, logit pscore(p) blockid(b) numblo(10)`;
# `summarize p, detail`; `by catholic: summarize p, detail`; `table b catholic, contents(freq mean p mean math12)`;
# `by b: ttest math12, by(catholic)`

# %%
cov10 = ["inc8", "inc8sq", "math8", "mathfam", "fhowfar", "mhowfar", "fight8", "nohw8", "disrupt8", "riskdrop8"]
ps10 = sp.pscore(d, "catholic", cov10, ps_model="logit", n_blocks=10)
print(ps10.coefficients, ps10.blocks, sep="\n")
ex12_12_logit = sp.logit("catholic ~ " + " + ".join(cov10), data=d)
ex12_12_pscore_10 = blocks(ps10)
d10 = ps10.assign(d)
ex12_12_p = scalars(**detail(d10, "pscore"))
ex12_12_p0 = scalars(**detail(d10[d10.catholic == 0], "pscore"))
ex12_12_p1 = scalars(**detail(d10[d10.catholic == 1], "pscore"))
ex12_12_table_p = by_stats(d10, "pscore", ["block", "catholic"], stats=("N", "mean"))
ex12_12_table_math12 = by_stats(d10, "math12", ["block", "catholic"], stats=("N", "mean"))
for k in range(1, ps10.n_blocks + 1):
    globals()[f"ex12_12_ttest_b{k}"] = ttest_fit(sp.ttest(d10[d10.block == k], "math12", by="catholic"))

# %% [markdown]
# ## Example 12.13 — Stratification estimate with the richer score
# Stata: `set seed 7492`; `atts math12 catholic, pscore(p) blockid(b) bootstrap`; the block regressions of 12.11

# %%
ex12_13_atts = atts(d10)
ex12_13_atts_bs = atts_boot(d10, 7492)
print(ex12_13_atts.params, ex12_13_atts.std_errors, ex12_13_atts_bs)
block_fits(d10, "ex12_13", ps10.n_blocks)

# %% [markdown]
# ## Example 12.14 — Nearest-neighbour matching on the score
# Stata: `attnd math12 catholic, pscore(p) comsup`
#
# Each Catholic student is matched with the public-school student whose score
# is nearest; controls with the same score share the match. Controls outside
# the range of the treated scores are dropped first (common support
# [0.00999, 0.24626]). ATT 0.921 (s.e. 0.537), 553 distinct controls.

# %%
nn = sp.psmatch2(d10, treat="catholic", outcome="math12", pscore="pscore", common_support="treated", ties=True)
print(nn.summary())
ex12_14_attnd = scalars(att=nn.att, se=nn.se)

# %% [markdown]
# ## Example 12.15 — Inverse-probability weighting
# Stata: `gen pscorewgt = 1/p`; `replace pscorewgt = 1/(1-p) if catholic==0`; `gen pmath12 = pscorewgt*math12`;
# `total pmath12 if catholic==0` (and the other three totals); `summarize math12 if catholic==0 [aw=pscorewgt]`;
# `regress math12 catholic [aw=pscorewgt]`; `regress wmath12 w wcatholic, noconstant`
#
# Weighting every student by the inverse probability of the school type they
# attended estimates the average effect in the whole population: 1.471.

# %%
d10["pscorewgt"] = f32(np.where(d10["catholic"] == 1, 1 / d10["pscore"], 1 / (1 - d10["pscore"])))
d10["pmath12"] = f32(d10["pscorewgt"] * d10["math12"])
tot = d10.groupby("catholic")[["pmath12", "pscorewgt"]].sum()
ex12_15_totals = scalars(pmath12_0=tot.loc[0, "pmath12"], pmath12_1=tot.loc[1, "pmath12"],
                         w_0=tot.loc[0, "pscorewgt"], w_1=tot.loc[1, "pscorewgt"])
ex12_15_mean0 = summ(d10[d10.catholic == 0], ["math12"], weights=d10.loc[d10.catholic == 0, "pscorewgt"])
ex12_15_mean1 = summ(d10[d10.catholic == 1], ["math12"], weights=d10.loc[d10.catholic == 1, "pscorewgt"])
ex12_15_ate = (tot.loc[1, "pmath12"] / tot.loc[1, "pscorewgt"]) - (tot.loc[0, "pmath12"] / tot.loc[0, "pscorewgt"])
ex12_15_wls = sp.regress("math12 ~ catholic", data=d10, weights="pscorewgt")
print(ex12_15_wls.summary())
d10["w"] = f32(np.sqrt(d10["pscorewgt"]))
d10["wmath12"] = f32(d10["w"] * d10["math12"])
d10["wcatholic"] = f32(d10["w"] * d10["catholic"])
ex12_15_transformed = sp.regress("wmath12 ~ 0 + w + wcatholic", data=d10)

# %% [markdown]
# The same estimate from StatsPAI's IPW estimator with the score given
# (normalised weights): `sp.ipw(..., propensity="pscore", estimand="ATE")`.

# %%
ipw = sp.ipw(d10, y="math12", treat="catholic", covariates=cov10, estimand="ATE", propensity="pscore",
             normalize=True, n_bootstrap=50, seed=1)
ex12_15_ipw = float(ipw.estimate)
print("IPW ATE:", ex12_15_ipw)
