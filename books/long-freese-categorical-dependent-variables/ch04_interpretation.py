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
# # Chapter 4 — Methods of interpretation
#
# Long and Freese (2014), `rm3ch4-interp.do`, redone with StatsPAI. Stata
# reference run: [`stata/ch04.do`](stata/ch04.do).
#
# The book's tools map onto StatsPAI as follows:
#
# | Stata / SPost | StatsPAI |
# |---|---|
# | `margins` (as observed) | `sp.margins_at(fit, data, at=...)`, `sp.avg_predictions(fit)` |
# | `margins, atmeans` | `sp.margins_at` on a one-row data set of the sample means (`at_means` in `lffit.py`) |
# | `margins, dydx(*)` | `sp.margins(fit, data)` |
# | `mchange` (+1, +SD, range) | `sp.avg_comparisons(fit, {x: amount})` |
# | `mchange` (factor contrasts) | `sp.margins_at(..., contrast="first"/"adjacent")` |
# | `mtable`, `mgen` | `sp.margins_at` |
# | `lincom` after `margins, post` | `sp.margins_at(..., contrast="first")` |
#
# For `atmeans`, factor variables are entered as numeric indicator columns
# (`a2`, `a3` for `i.agecat`): the mean of an indicator is the share that
# Stata's `atmeans` uses, and the coefficients are those of `C(agecat)`.
#
# Original code for this chapter:
# [`rm3ch4-interp.do`](original/rm3ch4-interp.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import lf_data
from lffit import Fit, at_means, cuts, main_eq, mg, order, ordered, scalars

lfp = lf_data.load("binlfp4")
lfp["a2"] = (lfp["agecat"] == 2).astype(float)
lfp["a3"] = (lfp["agecat"] == 3).astype(float)
XB = ["k5", "k618", "a2", "a3", "wc", "hc", "lwg", "inc"]   # i.agecat i.wc i.hc
FB = "lfp ~ " + " + ".join(XB)


def by_rows(table, col="margin"):
    """``mg`` on a margins table whose rows are already in Stata's order."""
    return mg(table.reset_index(drop=True), col)


# %% [markdown]
# ## 4.3 Predictions for each observation

# %%
base = sp.logit(FB, data=lfp)
prob = pd.Series(base.predict(data=lfp))
sec4_3_prob = scalars(mean=prob.mean(), sd=prob.std(), min=prob.min(), max=prob.max())
prob.describe()

# %% [markdown]
# ## 4.4 Predictions at specified values
#
# `margins` averages the prediction over the sample (as observed);
# `margins, atmeans` predicts at the means.

# %%
sec4_4_asobs = by_rows(sp.avg_predictions(base).rename(columns={"estimate": "margin", "std_error": "se"}))
sec4_4_atmeans = by_rows(at_means(base, lfp, XB))
young = {"k5": 1, "k618": 1, "a2": 0, "a3": 0, "wc": 0, "hc": 0}
sec4_4_at_all = by_rows(at_means(base, lfp, XB, at={**young, "lwg": 1, "inc": 20}))
sec4_4_at_means = by_rows(at_means(base, lfp, XB, at=young))
sec4_4_at_values = by_rows(at_means(base, lfp, XB, at={**young, "lwg": 1.097, "inc": 20.13}))
sec4_4_at_mean_kw = by_rows(at_means(base, lfp, XB, at=young))
est = lfp.loc[base.sample_index]
sec4_4_at_median = by_rows(at_means(base, lfp, XB, at={**young, "inc": float(est["inc"].median())}))
fixed = {k: [v] for k, v in {**young, "lwg": 1.097}.items()}
sec4_4_at_asobs_inc = by_rows(sp.margins_at(base, lfp, at=fixed))
sec4_4_at_asobserved = sec4_4_at_asobs_inc
pd.concat([sec4_4_atmeans.params, sec4_4_at_all.params, sec4_4_at_median.params,
           sec4_4_at_asobs_inc.params], keys=["atmeans", "young, inc=20", "median inc", "inc as observed"])

# %% [markdown]
# The same "as observed" prediction by changing the data and predicting
# for every woman (Stata: `replace ...`, `predict`).

# %%
rep = lfp.copy()
for k, v in {**young, "lwg": 1}.items():
    rep[k] = v
p = pd.Series(base.predict(data=rep))
sec4_4_replace = scalars(mean=p.mean(), sd=p.std(), min=p.min(), max=p.max())

# %% [markdown]
# ### Several predictions at once
#
# `logit lfp k5 k618 age i.wc i.hc lwg inc`, then `at(wc=(0 1))`,
# `at(age=(30(10)60))` and the combinations of the two. Stata lists the
# combinations with the variable entered first in the model (age) varying slowest;
# `sp.margins_at` varies the first key of `at` slowest, so age is listed first.

# %%
XA = ["k5", "k618", "age", "wc", "hc", "lwg", "inc"]
agem = sp.logit("lfp ~ " + " + ".join(XA), data=lfp)
sec4_4_age_model = agem
sec4_4_wc01 = by_rows(at_means(agem, lfp, XA, at={"wc": [0, 1]}))
sec4_4_age = by_rows(at_means(agem, lfp, XA, at={"age": [30, 40, 50, 60]}))
sec4_4_age_wc = by_rows(at_means(agem, lfp, XA, at={"age": [30, 40, 50, 60], "wc": [0, 1]}))
sec4_4_wc_age = by_rows(at_means(agem, lfp, XA, at={"wc": [0, 1], "age": [30, 40, 50, 60]}))
at_means(agem, lfp, XA, at={"age": [30, 40, 50, 60], "wc": [0, 1]})

# %% [markdown]
# ### Predictions for groups
#
# `margins wc, atmeans` holds the other variables at the means of the whole
# sample; `margins, over(wc) atmeans` and `margins if wc==0, atmeans` use
# the means within each group.

# %%
XG = ["k5", "age", "wc", "hc"]
grp = sp.logit("lfp ~ " + " + ".join(XG), data=lfp)
sec4_4_groups_model = grp
sec4_4_g_at = by_rows(at_means(grp, lfp, XG, at={"wc": [0, 1]}))
gest = lfp.loc[grp.sample_index]
sec4_4_g_if0 = by_rows(at_means(grp, lfp, XG, sample=gest[gest["wc"] == 0]))
sec4_4_g_if1 = by_rows(at_means(grp, lfp, XG, sample=gest[gest["wc"] == 1]))
sec4_4_g_over = Fit(pd.Series([sec4_4_g_if0.params.iloc[0], sec4_4_g_if1.params.iloc[0]], index=["m1", "m2"]),
                    pd.Series([sec4_4_g_if0.std_errors.iloc[0], sec4_4_g_if1.std_errors.iloc[0]], index=["m1", "m2"]))
pd.DataFrame({"at(wc)": sec4_4_g_at.params.values, "over(wc)": sec4_4_g_over.params.values}, index=["wc=0", "wc=1"])

# %% [markdown]
# ### Non-default predictions
#
# After the ordered logit, the average probability of the second category,
# one minus that of the first, and the difference between the first and the
# fourth (Stata `margins, predict(outcome(2))`, `expression(...)`).
# `sp.margins` reports every category with its standard error; for the
# difference of two categories the standard error needs their covariance,
# which `sp.margins` does not return, so it is computed here from the
# delta method with a numerical gradient of `sp.margins` in the
# coefficients.

# %%
gss = lf_data.load("gssclass4")
for k, v in {"y2": ("year", 2), "y3": ("year", 3), "e2": ("educ", 2), "e3": ("educ", 3)}.items():
    gss[k] = (gss[v[0]] == v[1]).astype(float)
XO = ["female", "white", "y2", "y3", "e2", "e3", "age", "income"]
olog = sp.ologit("class ~ " + " + ".join(XO), data=gss)
sec4_4_ologit = main_eq(olog)
sec4_4_ologit_cuts = cuts(olog)
pr = sp.margins_at(olog, gss, at={}).rename(columns={"margin": "estimate", "se": "std_error"})
pr

# %%
def ol_avg(model, b=None):
    """Average predicted probabilities of the ordered logit, by category."""
    if b is not None:
        b0 = model.params.copy()
        model.params[:] = b
    try:
        t = sp.margins_at(model, gss, at={}, vcov=False).rename(columns={"margin": "estimate"})
    finally:
        if b is not None:
            model.params[:] = b0.to_numpy()
    return t["estimate"].to_numpy()


def delta_se(model, fun, eps=1e-6):
    b0 = model.params.to_numpy().copy()
    g = []
    for j in range(len(b0)):
        h = eps * max(1, abs(b0[j]))
        up, dn = b0.copy(), b0.copy()
        up[j] += h
        dn[j] -= h
        g.append((fun(ol_avg(model, up)) - fun(ol_avg(model, dn))) / (2 * h))
    g = np.array(g)
    V = model.vcov().to_numpy()
    return float(np.sqrt(g @ V @ g))


p_ol = ol_avg(olog)
sec4_4_ol_pr2 = Fit(pd.Series({"m1": pr["estimate"].iloc[1]}), pd.Series({"m1": pr["std_error"].iloc[1]}))
sec4_4_ol_1m = Fit(pd.Series({"m1": 1 - pr["estimate"].iloc[0]}), pd.Series({"m1": pr["std_error"].iloc[0]}))
sec4_4_ol_d14 = Fit(pd.Series({"m1": p_ol[0] - p_ol[3]}),
                    pd.Series({"m1": delta_se(olog, lambda p: p[0] - p[3])}))
avgp = sp.avg_predictions(agem)
sec4_4_expr_1mp = Fit(pd.Series({"m1": 1 - avgp["estimate"].iloc[0]}), pd.Series({"m1": avgp["std_error"].iloc[0]}))
sec4_4_expr_half = Fit(pd.Series({"m1": avgp["estimate"].iloc[0] - 0.5}), pd.Series({"m1": avgp["std_error"].iloc[0]}))

# %% [markdown]
# ### Tables of predictions (`mtable`)

# %%
sec4_4_mtable_wchc = by_rows(at_means(base, lfp, XB, at={"wc": [0, 1], "hc": [0, 1]}))
sec4_4_mtable_k = by_rows(at_means(base, lfp, XB, at={"k5": 0, "k618": 0, "wc": [0, 1]}))
olt = at_means(olog, gss, XO, at={"female": [0, 1], "white": [0, 1]})
olt = olt.sort_values(["outcome", "female", "white"], kind="stable")   # Stata: outcome, then _at
sec4_4_mtable_ol = by_rows(olt)
sec4_4_mtable_k5 = by_rows(sp.margins_at(base, lfp, at={"k5": [0, 1, 2, 3]}))
sec4_4_mtable_k5_means = by_rows(at_means(base, lfp, XB, at={"k5": [0, 1, 2, 3]}))
olt.pivot_table(index=["female", "white"], columns="outcome", values="margin").round(3)

# %% [markdown]
# ## 4.5 Marginal effects
#
# `margins, dydx(*)` after `logit lfp k5 i.agecat i.wc inc`: derivatives
# for the continuous variables and discrete changes for the factor
# variables.

# %%
X5 = ["k5", "C(agecat)", "C(wc)", "inc"]
m5 = sp.logit("lfp ~ " + " + ".join(X5), data=lfp)
sec4_5_model = ordered(m5, *X5)
me = sp.margins(m5, lfp).set_index("variable").loc[["k5", "2.agecat", "3.agecat", "1.wc", "inc"]]
sec4_5_dydx = by_rows(me, "dy/dx")
sec4_5_dydx_wc = by_rows(me.loc[["1.wc"]], "dy/dx")
sec4_5_wc10 = by_rows(sp.margins_at(m5, lfp, at={"wc": [1, 0]}))
c = sp.margins_at(m5, lfp, at={"wc": [0, 1]}, contrast="first")
sec4_5_lincom = Fit(pd.Series({"est": c["contrast"].iloc[0]}), pd.Series({"est": c["se"].iloc[0]}))
me

# %% [markdown]
# ### `mchange`: average discrete changes
#
# SPost's `mchange` reports, for a continuous variable, the average change
# in the probability when it rises by 1 and by a standard deviation from
# each woman's own value, and the average marginal effect; for a factor
# variable, every pair of categories. `sp.avg_comparisons` computes the
# first two, `sp.margins` the third and `sp.margins_at(..., contrast=...)`
# the contrasts.

# %%
fc = sp.logit("lfp ~ k5 + k618 + C(agecat) + C(wc) + C(hc) + lwg + inc", data=lfp)
est = lfp.loc[fc.sample_index]


def ame_rows(model, data, var, amounts):
    """mchange rows for a continuous variable: (estimate, se) per amount."""
    x = data.loc[model.sample_index, var].astype(float)
    out = []
    for a in amounts:
        if a == "marginal":
            r = sp.margins(model, data, variables=[var]).iloc[0]
            out.append((r["dy/dx"], r["se"]))
            continue
        spec = {"one": 1.0, "sd": float(x.std()), "range": (float(x.min()), float(x.max())),
                "0to1": (0.0, 1.0)}.get(a, a)
        r = sp.avg_comparisons(model, {var: spec}).iloc[0]
        out.append((r["estimate"], r["std_error"]))
    return out


def factor_rows(model, data, var, levels):
    """mchange rows for a factor: every pair, as Stata lists them."""
    first = sp.margins_at(model, data, at={var: list(levels)}, contrast="first")
    out = []
    for j in range(1, len(levels)):
        out.append((first["contrast"].iloc[j - 1], first["se"].iloc[j - 1]))
        for i in range(1, j):
            pair = sp.margins_at(model, data, at={var: [levels[i], levels[j]]}, contrast="first")
            out.append((pair["contrast"].iloc[0], pair["se"].iloc[0]))
    return out


def fit_rows(rows):
    idx = [f"m{j}" for j in range(1, len(rows) + 1)]
    return Fit(pd.Series([r[0] for r in rows], index=idx), pd.Series([r[1] for r in rows], index=idx))


std = ["one", "sd", "marginal"]
rows = (ame_rows(fc, lfp, "k5", std) + ame_rows(fc, lfp, "k618", std)
        + factor_rows(fc, lfp, "agecat", [1, 2, 3]) + factor_rows(fc, lfp, "wc", [0, 1])
        + factor_rows(fc, lfp, "hc", [0, 1]) + ame_rows(fc, lfp, "lwg", std) + ame_rows(fc, lfp, "inc", std))
sec4_5_mchange = fit_rows(rows)
sec4_5_mchange.params.round(4).to_list()

# %% [markdown]
# `amount(range) trim(25)`: from the 25th to the 75th percentile of income
# (as Stata's `centile` interpolates them, between the order statistics at
# rank (n + 1) p), `amount(sd) delta(5)` (an increase of 5, which replaces
# the standard deviation) and `amount(all)`.

# %%
q25, q75 = np.percentile(est["inc"].astype(float), [25, 75], method="weibull")
sec4_5_mchange_trim = fit_rows(ame_rows(fc, lfp, "inc", [(float(q25), float(q75))]))
lo = sp.margins_at(fc, lfp, at={"inc": [float(q25)]})
sec4_5_mchange_trim_from = Fit(pd.Series({"m1": lo["margin"].iloc[0]}), pd.Series({"m1": 0.0}))
sec4_5_mchange_sd = fit_rows(ame_rows(fc, lfp, "inc", [5.0]))
sec4_5_mchange_all = fit_rows(ame_rows(fc, lfp, "inc", ["0to1", "one", "sd", "range", "marginal"]))
avg = float(sp.avg_predictions(fc)["estimate"].iloc[0])
inc = est["inc"].astype(float)
starts = [sp.margins_at(fc, lfp, at={"inc": [0.0]})["margin"].iloc[0], avg, avg,
          sp.margins_at(fc, lfp, at={"inc": [float(inc.min())]})["margin"].iloc[0]]
sec4_5_mchange_all_from = Fit(pd.Series(starts, index=["m1", "m2", "m3", "m4"]), pd.Series(0.0, index=["m1", "m2", "m3", "m4"]))
sec4_5_mchange_wc = fit_rows(factor_rows(fc, lfp, "wc", [0, 1]))
sec4_5_mchange_all.params

# %% [markdown]
# ## 4.6 Plotting predictions
#
# The numbers behind the book's graphs: predictions over age for women who
# did and did not attend college, over income (`mgen`), over income by age
# group, and the four probabilities of the ordered logit over age.

# %%
sec4_6_age_wc = by_rows(at_means(agem, lfp, XA, at={"age": list(range(20, 81, 10)), "wc": [0, 1]}))
grid = list(range(0, 101, 10))
sec4_6_mgen_inc = by_rows(at_means(base, lfp, XB, at={"inc": grid}))
ages = {1: {"a2": 0, "a3": 0}, 2: {"a2": 1, "a3": 0}, 3: {"a2": 0, "a3": 1}}
plot = {}
for a, fixed in ages.items():
    t = at_means(base, lfp, XB, at={**fixed, "inc": grid})
    globals()[f"sec4_6_mgen_age{a}"] = by_rows(t)
    plot[a] = t["margin"].to_numpy()
ol_age = at_means(olog, gss, XO, at={"age": list(range(20, 81, 10))}).sort_values(["outcome", "age"], kind="stable")
sec4_6_ol_age = by_rows(ol_age)

import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(6, 4))
for a, lab in zip(plot, ["30-39", "40-49", "50+"]):
    ax.plot(grid, plot[a], marker="o", label=lab)
ax.set_xlabel("Income")
ax.set_ylabel("Pr(in labor force)")
ax.legend(title="Age")
plt.show()

# %% [markdown]
# ## 4.7 Interpretation of parameters: `listcoef`
#
# After `regress`, the coefficients standardized on x, on y and on both,
# from the StatsPAI estimates and the standard deviations of the estimation
# sample; after `logit`, the factor and percent changes in the odds for a
# unit and a standard-deviation change.

# %%
sci = lf_data.load("science4")
XS = ["C(female)", "C(phdclass)", "mentcit3yr", "fellow", "pub1", "cit1"]
reg = sp.regress("job ~ " + " + ".join(XS), data=sci)
sec4_7_regress = ordered(reg, *XS)
s_est = sci.loc[reg.sample_index]
xcols = pd.DataFrame({"1.female": s_est["female"], "2.phdclass": s_est["phdclass"] == 2,
                      "3.phdclass": s_est["phdclass"] == 3, "4.phdclass": s_est["phdclass"] == 4,
                      "mentcit3yr": s_est["mentcit3yr"], "fellow": s_est["fellow"],
                      "pub1": s_est["pub1"], "cit1": s_est["cit1"]}).astype(float)
b = sec4_7_regress.params.drop("Intercept").to_numpy()
sdx = xcols.std().to_numpy()
sdy = float(s_est["job"].std())
idx = [f"m{j}" for j in range(1, 9)]
z = pd.Series(0.0, index=idx)
sec4_7_bstdx = Fit(pd.Series(b * sdx, index=idx), z)
sec4_7_bstdy = Fit(pd.Series(b / sdy, index=idx), z)
sec4_7_bstdxy = Fit(pd.Series(b * sdx / sdy, index=idx), z)
sec4_7_sdx = Fit(pd.Series(sdx, index=idx), z)
pd.DataFrame({"b": b, "bStdX": b * sdx, "bStdY": b / sdy, "bStdXY": b * sdx / sdy, "SDofX": sdx}, index=xcols.columns).round(4)

# %%
bl = order(base, XB).params.drop("Intercept").to_numpy()
sdl = lfp.loc[base.sample_index, XB].astype(float).std().to_numpy()
sec4_7_or = Fit(pd.Series(np.exp(bl), index=idx), z)
sec4_7_or_sdx = Fit(pd.Series(np.exp(bl * sdl), index=idx), z)
sec4_7_pct = Fit(pd.Series(100 * (np.exp(bl) - 1), index=idx), z)
sec4_7_pct_sdx = Fit(pd.Series(100 * (np.exp(bl * sdl) - 1), index=idx), z)
pd.DataFrame({"b": bl, "e^b": np.exp(bl), "e^bStdX": np.exp(bl * sdl), "%": 100 * (np.exp(bl) - 1)}, index=XB).round(4)
