# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 6 — Binary outcomes: interpretation
#
# Long and Freese (2014), `rm3ch6-binary-interp.do`, redone with StatsPAI.
# Stata reference run: [`stata/ch06.do`](stata/ch06.do).
#
# SPost's `mchange`, `mtable` and `mgen` are front ends to `margins`. Here
# every prediction comes from `sp.predictions` (at chosen rows of covariate
# values, with delta-method standard errors), `sp.margins_at` and
# `sp.avg_comparisons`; differences between predictions, with their
# standard errors, from `sp.hypotheses` on the prediction table, which
# carries the joint covariance.
#
# Factor variables are entered as numeric indicators (`a2`, `a3` for
# `i.agecat`), so that they can be held at their means, as `atmeans` does.
#
# Original code for this chapter:
# [`rm3ch6-binary-interp.do`](original/rm3ch6-binary-interp.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats

import lf_data
from lffit import Fit, at_means, mg, order, scalars

lfp = lf_data.load("binlfp4")
lfp["a2"] = (lfp["agecat"] == 2).astype(float)
lfp["a3"] = (lfp["agecat"] == 3).astype(float)
XB = ["k5", "k618", "a2", "a3", "wc", "hc", "lwg", "inc"]
FB = "lfp ~ " + " + ".join(XB)
base = sp.logit(FB, data=lfp)
est = lfp.loc[base.sample_index]
MEANS = est[XB].mean()
SD = est[XB].std()


def rows(*specs, means=MEANS):
    """One row per spec: the regressors at ``means``, the spec's values put in."""
    return pd.DataFrame([{**means.to_dict(), **s} for s in specs])


def pred(model, specs, **kw):
    """Predictions at rows of covariate values (``margins, at() atmeans``)."""
    return sp.predictions(model, newdata=rows(*specs, **kw))


def fit(est_se):
    """A Fit from (estimate, se) pairs, terms m1, m2, ..."""
    idx = [f"m{j}" for j in range(1, len(est_se) + 1)]
    return Fit(pd.Series([e for e, _ in est_se], index=idx), pd.Series([s for _, s in est_se], index=idx))


def pfit(table):
    """Predictions in row order."""
    return fit(list(zip(table["estimate"], table["std_error"])))


def diffs(table, pairs):
    """Differences b_j - b_i of rows in a prediction table: (estimate, se)."""
    h = sp.hypotheses(table, [f"b{j} - b{i} = 0" for i, j in pairs])
    return list(zip(h["estimate"], h["std_error"]))


def change(model, spec, var, lo, hi, **kw):
    """Discrete change in Pr(y) as ``var`` goes from lo to hi, the others at ``spec``."""
    return diffs(pred(model, [{**spec, var: lo}, {**spec, var: hi}], **kw), [(1, 2)])[0]


def mem(model, var, spec=None, **kw):
    """Marginal effect at the means (``Marginal`` row of ``mchange, atmeans``):
    the derivative of Pr(y) in ``var``, computed by ``sp.margins`` on the
    row of means."""
    r = sp.margins(model, rows(spec or {}, **kw), variables=[var]).iloc[0]
    return r["dy/dx"], r["se"]


def ame(model, var, amount, newdata=None):
    """Average discrete change (``mchange``): an amount or a (from, to) pair."""
    r = sp.avg_comparisons(model, {var: amount}, newdata=newdata).iloc[0]
    return r["estimate"], r["std_error"]


# %% [markdown]
# ## 6.1 Odds ratios and standardized coefficients
#
# `pwcompare agecat, effects eform`: every pairwise contrast of the age
# groups, as a coefficient difference (exponentiate for odds ratios).

# %%
pw = [(base.params["a2"], base.std_errors["a2"]), (base.params["a3"], base.std_errors["a3"])]
l32 = sp.lincom(base, "a3 - a2")
pw.append((l32["estimate"], l32["se"]))
sec6_1_pw_agecat = fit(pw)
pd.DataFrame({"b": sec6_1_pw_agecat.params, "exp(b)": np.exp(sec6_1_pw_agecat.params)},
             ).set_axis(["40-49 vs 30-39", "50+ vs 30-39", "50+ vs 40-49"])

# %% [markdown]
# `listcoef, reverse`: factor changes in the odds of being out of the labor
# force, `exp(-b)` and `exp(-b·SD(x))`. `listcoef, std`: the latent-variable
# standardization, with `SD(y*)² = var(xb) + π²/3` for the logit and
# `var(xb) + 1` for the probit.

# %%
b = base.params[XB]
sec6_1_or_rev = fit([(v, 0) for v in np.exp(-b)])
sec6_1_or_rev_sdx = fit([(v, 0) for v in np.exp(-b * SD)])


def bstd(model, verr):
    b = model.params[XB]
    xb = model.predict(data=est, pred_type="link")
    sdy = np.sqrt(np.var(xb, ddof=1) + verr)
    return b / sdy, b * SD / sdy, sdy


bsy, bsxy, sdy_l = bstd(base, np.pi ** 2 / 3)
sec6_1_logit_bstdy = fit([(v, 0) for v in bsy])
sec6_1_logit_bstdxy = fit([(v, 0) for v in bsxy])
probit = sp.probit(FB, data=lfp)
bsy, bsxy, sdy_p = bstd(probit, 1.0)
sec6_1_probit_bstdy = fit([(v, 0) for v in bsy])
sec6_1_probit_bstdxy = fit([(v, 0) for v in bsxy])
print(f"latent SD: logit {sdy_l:.4f}, probit {sdy_p:.4f}")
pd.DataFrame({"b": b, "exp(-b)": np.exp(-b), "bStdY": sec6_1_logit_bstdy.params.to_numpy(),
              "bStdXY": sec6_1_logit_bstdxy.params.to_numpy(), "SDofX": SD}).round(3)

# %% [markdown]
# ## 6.2 Marginal effects
#
# Average discrete changes (`mchange`, uncentered: from the observed value
# to the observed value plus the amount, averaged over the sample).
# `amount(range)` goes from the minimum to the maximum; `trim(5)` from the
# 5th to the 95th percentile (Stata's `centile`: NumPy `method="weibull"`).

# %%
rng = lambda v: (float(est[v].min()), float(est[v].max()))
sec6_2_range_k = fit([ame(base, "k5", rng("k5")), ame(base, "k618", rng("k618"))])
trim = {v: tuple(float(q) for q in np.percentile(est[v], [5, 95], method="weibull")) for v in ("inc", "lwg")}
sec6_2_range_trim5 = fit([ame(base, v, trim[v]) for v in ("inc", "lwg")])
avg_at = lambda v, x: float(sp.margins_at(base, lfp, at={v: [x]}, vcov=False)["margin"].iloc[0])
sec6_2_range_trim5_from = fit([(avg_at(v, trim[v][0]), 0) for v in ("inc", "lwg")])
sec6_2_range_trim5_to = fit([(avg_at(v, trim[v][1]), 0) for v in ("inc", "lwg")])
sec6_2_hcwc = fit([ame(base, v, (0.0, 1.0)) for v in ("hc", "wc")])
sec6_2_hcwc_from = fit([(avg_at(v, 0), 0) for v in ("hc", "wc")])
print(trim)
pd.DataFrame({"change": sec6_2_range_trim5.params, "from": sec6_2_range_trim5_from.params,
              "to": sec6_2_range_trim5_to.params}, ).set_axis(["inc 5%-95%", "lwg 5%-95%"])

# %% [markdown]
# `mchange k5 if wc == 1, amount(one)`: the average change over the women
# who went to college.

# %%
sec6_2_k5_wc1 = fit([ame(base, "k5", 1.0, newdata=est[est["wc"] == 1])])
sec6_2_k5_wc1.params

# %% [markdown]
# `mchange, atmeans`: changes at the means. `+1` and `+SD` go from the mean
# to the mean plus the amount; `Marginal` is the derivative at the means;
# factor contrasts hold the other variables at their means.

# %%
def at_means_rows(model, var):
    m, s = MEANS[var], SD[var]
    return [change(model, {}, var, m, m + 1), change(model, {}, var, m, m + s), mem(model, var)]


AGE = [{"a2": 0, "a3": 0}, {"a2": 1, "a3": 0}, {"a2": 0, "a3": 1}]
age = diffs(pred(base, AGE), [(1, 2), (1, 3), (2, 3)])
sec6_2_atmeans = fit(at_means_rows(base, "k5") + at_means_rows(base, "k618") + age
                     + [change(base, {}, "wc", 0, 1), change(base, {}, "hc", 0, 1)]
                     + at_means_rows(base, "lwg") + at_means_rows(base, "inc"))
labels = [f"{v} {a}" for v in ("k5", "k618") for a in ("+1", "+SD", "Marginal")] + \
    ["40-49 vs 30-39", "50+ vs 30-39", "50+ vs 40-49", "wc", "hc"] + \
    [f"{v} {a}" for v in ("lwg", "inc") for a in ("+1", "+SD", "Marginal")]
pd.DataFrame({"change": sec6_2_atmeans.params.to_numpy(), "se": sec6_2_atmeans.std_errors.to_numpy()},
             index=labels).round(4)

# %%
m = MEANS["k5"]
sec6_2_k5_at = fit([change(base, {"wc": 1, "hc": 1}, "k5", m, m + 1)])
sec6_2_inc_delta = fit([change(base, {"k5": 2, "wc": 0, "hc": 0}, "inc", 0, 5)])
sec6_2_inc_atmeans = fit(at_means_rows(base, "inc"))
pd.concat([sec6_2_k5_at.params, sec6_2_inc_delta.params, sec6_2_inc_atmeans.params],
          keys=["k5 +1, wc=hc=1", "inc 0 to 5", "inc at means"])

# %% [markdown]
# Income entered as a quadratic: `logit lfp c.inc c.inc#c.inc lwg ...`.
# A change in income moves both terms; `I(inc ** 2)` is computed from the
# changed income, and at the means it is the square of the mean income, as
# in Stata's `margins`.

# %%
XQ = ["inc", "I(inc ** 2)", "lwg", "k5", "k618", "a2", "a3", "wc", "hc"]
quad = sp.logit("lfp ~ " + " + ".join(XQ), data=lfp)
sec6_2_quad = order(quad, XQ)
sec6_2_quad_sd = fit([change(quad, {}, v, MEANS[v], MEANS[v] + SD[v]) for v in ("inc", "lwg")])
sec6_2_quad_sd.params

# %% [markdown]
# ## 6.3 The distribution of marginal effects
#
# Each woman's marginal effect of income, `p(1 - p) b_inc` in the logit and
# `φ(xb) b_inc` in the probit, and each woman's discrete change for
# attending college.

# %%
pr = base.predict(data=est)
mcinc = pd.Series(pr * (1 - pr) * base.params["inc"])
sec6_3_mcinc = scalars(mean=mcinc.mean(), sd=mcinc.std(), min=mcinc.min(), max=mcinc.max())
pbtmcinc = stats.norm.pdf(probit.predict(data=est, pred_type="link")) * probit.params["inc"]
sec6_3_corr = float(np.corrcoef(pbtmcinc, mcinc)[0, 1])
dc_wc = pd.Series(base.predict(data=est.assign(wc=1)) - base.predict(data=est.assign(wc=0)))
sec6_3_dc_wc = scalars(mean=dc_wc.mean(), sd=dc_wc.std(), min=dc_wc.min(), max=dc_wc.max())
sec6_3_ame_wc = fit([ame(base, "wc", (0.0, 1.0))])

import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 2, figsize=(9, 3))
axes[0].hist(mcinc, bins=25, weights=np.full(len(mcinc), 1 / len(mcinc)), color="0.7", edgecolor="0.4")
axes[0].set_xlabel("Marginal change of income")
axes[1].hist(dc_wc, bins=25, weights=np.full(len(dc_wc), 1 / len(dc_wc)), color="0.7", edgecolor="0.4")
axes[1].set_xlabel("Discrete change of wife attending college")
axes[0].set_ylabel("Fraction")
plt.show()

# %% [markdown]
# `margins, at(k5=0) at(k5=3)` (as observed) and their difference;
# `margins, at() at(inc=gen(inc+1))`, the average prediction before and
# after adding $1,000 to every family's income.

# %%
k03 = sp.margins_at(base, lfp, at={"k5": [0, 3]}, contrast="first")
sec6_3_k5_03 = mg(sp.margins_at(base, lfp, at={"k5": [0, 3]}).reset_index(drop=True))
sec6_3_k5_03_diff = Fit(pd.Series({"est": k03["contrast"].iloc[0]}), pd.Series({"est": k03["se"].iloc[0]}))
p0 = sp.avg_predictions(base)
p1 = sp.avg_predictions(base, newdata=est.assign(inc=est["inc"] + 1))
sec6_3_inc_gen = fit([(p0["estimate"].iloc[0], p0["std_error"].iloc[0]),
                      (p1["estimate"].iloc[0], p1["std_error"].iloc[0])])
d = ame(base, "inc", 1.0)
sec6_3_inc_gen_diff = Fit(pd.Series({"est": d[0]}), pd.Series({"est": d[1]}))
pd.DataFrame({"k5=0 / 3": sec6_3_k5_03.params.to_numpy(), "inc / inc+1": sec6_3_inc_gen.params.to_numpy()})

# %% [markdown]
# ## 6.4 Ideal types
#
# Four kinds of women: a young woman without college and two young
# children in a low-income family (every value given), and three with
# college educated spouses whose wage and income are held at the means of
# the whole sample — or, next, at the means of the women like them in the
# data (local means).

# %%
T1 = {"a2": 0, "a3": 0, "k5": 2, "k618": 0, "inc": 10, "lwg": .75, "hc": 0, "wc": 0}
T2 = {"a2": 0, "a3": 0, "k5": 2, "k618": 0, "wc": 1, "hc": 1}
T3 = {"a2": 1, "a3": 0, "k5": 0, "k618": 2, "wc": 1, "hc": 1}
T4 = {"a2": 0, "a3": 1, "k5": 0, "k618": 0, "wc": 1, "hc": 1}
for j, t in enumerate([T1, T2, T3, T4], 1):
    globals()[f"sec6_4_type{j}"] = pfit(pred(base, [t]))
sel = {
    2: (est["agecat"] == 1) & (est["k5"] == 2) & (est["k618"] == 0) & (est["wc"] == 1) & (est["hc"] == 1),
    3: (est["agecat"] == 2) & (est["k5"] == 0) & (est["k618"] == 2) & (est["wc"] == 1) & (est["hc"] == 1),
    4: (est["agecat"] == 3) & (est["k5"] == 0) & (est["k618"] == 0) & (est["wc"] == 1) & (est["hc"] == 1),
}
LOCAL = {j: est.loc[s, XB].mean() for j, s in sel.items()}
for j in (2, 3, 4):
    globals()[f"sec6_4_local{j}"] = pfit(pred(base, [{}], means=LOCAL[j]))
pd.DataFrame({"global means": [sec6_4_type1.params.iloc[0], sec6_4_type2.params.iloc[0],
                               sec6_4_type3.params.iloc[0], sec6_4_type4.params.iloc[0]],
              "local means": [sec6_4_type1.params.iloc[0], sec6_4_local2.params.iloc[0],
                              sec6_4_local3.params.iloc[0], sec6_4_local4.params.iloc[0]]},
             index=["Young low SES young kids", "Young college young kids",
                    "Midage college with teens", "Older college with adult kids"]).round(3)

# %% [markdown]
# Tests of the differences between ideal types: `mtable, post` then
# `mlincom 1 - 2`. The prediction table from `sp.predictions` carries the
# joint covariance, so `sp.hypotheses` tests contrasts of its rows.

# %%
T2fix = {**T2, "lwg": 1.62, "inc": 16.64}
sec6_4_diff12_fixed = Fit(*[pd.Series({"est": v}) for v in diffs(pred(base, [T1, T2fix]), [(2, 1)])[0]])
types = pred(base, [T1, LOCAL[2].to_dict(), LOCAL[3].to_dict(), LOCAL[4].to_dict()])
sec6_4_types = pfit(types)
for j, (e, s) in zip((2, 3, 4), diffs(types, [(2, 1), (3, 1), (4, 1)])):
    globals()[f"sec6_4_diff1{j}"] = Fit(pd.Series({"est": e}), pd.Series({"est": s}))
pd.DataFrame({"difference": [sec6_4_diff12.params["est"], sec6_4_diff13.params["est"], sec6_4_diff14.params["est"]],
              "se": [sec6_4_diff12.std_errors["est"], sec6_4_diff13.std_errors["est"], sec6_4_diff14.std_errors["est"]]},
             index=["1 - 2", "1 - 3", "1 - 4"]).round(4)

# %% [markdown]
# Marginal effects for each ideal type: the change for attending college
# and for one more young child (`mchange wc k5, atmeans amount(one) at()`).

# %%
me = {}
for name, spec in zip(["YngLow", "YngCol", "MidCol", "OldCol"],
                      [T1, LOCAL[2].to_dict(), LOCAL[3].to_dict(), LOCAL[4].to_dict()]):
    r = [change(base, spec, "wc", 0, 1), change(base, spec, "k5", spec["k5"], spec["k5"] + 1)]
    globals()[f"sec6_4_mchange_{name}"] = fit(r)
    me[name] = [r[0][0], r[1][0]]
pd.DataFrame(me, index=["wc: college vs no", "k5: +1"]).round(2)

# %% [markdown]
# ## 6.5 Tables of predictions
#
# Predictions by attending college and the number of young children, all
# other variables at their means; the discrete change for college at each
# number of children, at the means of the whole sample, of the women aged
# 30–39 (`if agecat == 1`), and of the women with each number of children
# (`over(k5)`, local means).

# %%
# Stata lists the combinations in the order of the variables in the model:
# k5 (entered first) varies slowest.
grid = [{"k5": k, "wc": w} for k in range(4) for w in (0, 1)]
sec6_5_wc_k5 = pfit(pred(base, grid))
sec6_5_dc_k5 = fit([change(base, {"k5": k}, "wc", 0, 1) for k in range(4)])
young = est[est["agecat"] == 1][XB].mean()
sec6_5_dc_k5_young = fit([change(base, {"k5": k}, "wc", 0, 1, means=young) for k in range(4)])
sec6_5_dc_overk5 = fit([change(base, {}, "wc", 0, 1, means=est[est["k5"] == k][XB].mean()) for k in range(4)])
pd.DataFrame({"NoCol": sec6_5_wc_k5.params.iloc[::2].to_numpy(), "College": sec6_5_wc_k5.params.iloc[1::2].to_numpy(),
              "Change": sec6_5_dc_k5.params.to_numpy(), "Change (30-39)": sec6_5_dc_k5_young.params.to_numpy(),
              "Change (local k5)": sec6_5_dc_overk5.params.to_numpy()},
             index=pd.Index(range(4), name="k5")).round(3)

# %% [markdown]
# Second differences: `logit lfp ... wc##hc`; the average effect of the
# wife attending college when the husband did and did not
# (`sp.avg_comparisons(..., by="hc")`), and the test that the two are equal.

# %%
XW = ["k5", "k618", "a2", "a3", "wc", "hc", "wc:hc", "lwg", "inc"]
wchc = sp.logit("lfp ~ k5 + k618 + a2 + a3 + wc * hc + lwg + inc", data=lfp)
sec6_5_wchc = order(wchc, XW)
byhc = sp.avg_comparisons(wchc, {"wc": (0, 1)}, by="hc")
sec6_5_dc_wc_byhc = pfit(byhc)
h = sp.hypotheses(byhc, "b1 - b2 = 0")
sec6_5_second_diff = Fit(pd.Series({"est": h["estimate"].iloc[0]}), pd.Series({"est": h["std_error"].iloc[0]}))
byhc[["hc", "estimate", "std_error", "p_value"]]

# %% [markdown]
# ## 6.6 Graphs
#
# The predictions behind the plots: by income for women who did and did not
# attend college, the discrete change for college over income, the
# quadratic-income model, and local means by $10,000 of income.

# %%
INC = list(range(0, 101, 5))
grid = [{"wc": w, "inc": i} for w in (0, 1) for i in INC]   # wc precedes inc in the model
tab = pred(base, grid)
sec6_6_inc_wc = pfit(tab)
sec6_6_dc_wc_inc = fit(diffs(tab, [(j + 1, j + 1 + len(INC)) for j in range(len(INC))]))
XQB = ["k5", "k618", "a2", "a3", "wc", "hc", "lwg", "inc", "I(inc ** 2)"]
quadb = sp.logit("lfp ~ " + " + ".join(XQB), data=lfp)
sec6_6_quad_inc = pfit(pred(quadb, [{"inc": i} for i in range(0, 101, 10)]))
inc10k = np.trunc(est["inc"] / 10)
local = pd.concat([pred(base, [{}], means=est.loc[inc10k == g, XB].mean()) for g in sorted(inc10k.unique())])
sec6_6_local_inc10k = pfit(local)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
p = tab["estimate"].to_numpy().reshape(2, -1).T
axes[0].plot(INC, p[:, 0], "k--", label="No college")
axes[0].plot(INC, p[:, 1], "k-", label="College")
lin = pred(base, [{"inc": i} for i in range(0, 101, 10)])["estimate"]
axes[0].plot(range(0, 101, 10), lin, color="0.6", label="Linear (all)")
axes[0].plot(range(0, 101, 10), sec6_6_quad_inc.params, color="0.6", ls=":", label="Quadratic (all)")
axes[0].set_xlabel("Family income excluding wife's")
axes[0].set_ylabel("Pr(in labor force)")
axes[0].legend(frameon=False, fontsize=8)
dc = sec6_6_dc_wc_inc.params.to_numpy()
ci = 1.96 * sec6_6_dc_wc_inc.std_errors.to_numpy()
axes[1].fill_between(INC, dc - ci, dc + ci, color="0.85")
axes[1].plot(INC, dc, "k-")
axes[1].axhline(0, color="k", lw=0.5)
axes[1].set_xlabel("Family income excluding wife's")
axes[1].set_ylabel("Effect of college on Pr(LFP)")
plt.tight_layout()
plt.show()
