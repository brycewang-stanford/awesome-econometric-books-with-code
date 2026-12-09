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
# # Gentzkow, Shapiro and Sinkinson (2011): heterogeneity-robust DID in a general design
#
# de Chaisemartin and D'Haultfœuille, *Causal Inference with
# Differences-in-Differences* (Princeton University Press, 2026), Chapter 8
# part of the authors' solution file `Solutions/Gentzkow et al 2011/solution.do`
# (SSC package `cc_xd_didtextbook`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# The number of daily newspapers in a county changes several times and by
# different amounts. The chapter estimates a distributed-lag TWFE regression
# and decomposes it, then the event-study effects of de Chaisemartin and
# D'Haultfœuille (2024), non-normalized and normalized, by treatment path, and
# with the same switchers at every horizon. It ends with the estimators that
# assume lagged treatments do not matter (`did_multiplegt_stat`) and with the
# "binarize and staggerize" shortcut.
#
# Original code for this chapter:
# [`gentzkow et al 2011/solution.do`](original/cc_xd_didtextbook/Solutions/gentzkow%20et%20al%202011/solution.do)
# and [`did_book/chapters/ch08.qmd`](original/did_book/chapters/ch08.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dd_data import read
from ddfit import Fit, coef, dcdh, scalars, twfw

gk = read("gentzkow")
# Stata compares numbers with missing as +infinity: counties whose newspapers
# never change (first_change missing) count as "before the first change".
never = gk["first_change"].isna()
before_first = never | (gk["year"] < gk["first_change"])

# %% [markdown]
# ## 1. Distributed-lag TWFE regression
#
# ```stata
# areg prestout i.year numdailies lag_numdailies, absorb(cnty90) cluster(cnty90)
# twowayfeweights prestout cnty90 year numdailies, other_treatments(lag_numdailies) type(feTR)
# twowayfeweights prestout cnty90 year lag_numdailies, other_treatments(numdailies) type(feTR)
# ```

# %%
dl = sp.hdfe_ols("prestout ~ numdailies + lag_numdailies | cnty90 + year", data=gk, cluster="cnty90",
                 absorb_dof="areg", drop_singletons=False)
ex8_1_dl = coef(dl, ["numdailies", "lag_numdailies"])
w_cur = sp.twowayfeweights(gk, "prestout", "cnty90", "year", "numdailies", type="feTR",
                           other_treatments=["lag_numdailies"])
ex8_1_weights_current = twfw(w_cur)
w_lag = sp.twowayfeweights(gk, "prestout", "cnty90", "year", "lag_numdailies", type="feTR",
                           other_treatments=["numdailies"])
ex8_1_weights_lag = twfw(w_lag)
print(dl.params[["numdailies", "lag_numdailies"]])
print(ex8_1_weights_current.params)

# %% [markdown]
# ## 2. Non-normalized event-study effects
#
# Effect ℓ compares the turnout change of counties whose newspapers first
# changed ℓ − 1 elections earlier with that of counties with the same initial
# number of newspapers that have not changed yet. `effects_equal(all)` tests
# that the four effects are equal.
#
# ```stata
# did_multiplegt_dyn prestout cnty90 year numdailies, effects(4) placebo(4) effects_equal(all)
# ```

# %%
dyn = sp.did_multiplegt_dyn(gk, "prestout", group="cnty90", time="year", treatment="numdailies",
                            dynamic=3, placebo=4, effects_equal=True)
ex8_2_dcdh = dcdh(dyn, effects=4, placebos=4)
mi = dyn.model_info
ex8_2_tests = scalars(p_joint_placebo=mi["joint_placebo_test"]["pvalue"],
                      p_equal_effects=mi["effects_equal_test"]["pvalue"])
print(dyn.detail[["horizon", "delta_l", "se"]].round(4).to_string())

# %% [markdown]
# The same estimator with outcome −Y before the first change (and 0 after)
# estimates the switchers' average outcome without the change.
#
# ```stata
# gen ytilde=-prestout*(year<first_change)
# did_multiplegt_dyn ytilde cnty90 year numdailies, effects(4)
# ```

# %%
gk["ytilde"] = -gk["prestout"] * before_first
yt = sp.did_multiplegt_dyn(gk, "ytilde", group="cnty90", time="year", treatment="numdailies", dynamic=3)
ex8_2_ytilde = dcdh(yt, effects=4, placebos=0)
print(yt.detail[["horizon", "delta_l", "se"]].round(4).to_string())

# %% [markdown]
# ## 3. Treatment paths
#
# `design(0.8, console)` lists the treatment paths behind each effect;
# `by_path(3)` estimates the effects separately for the three most common
# paths. Stata keeps the last one displayed, (0, 1, 2), in `e()`; StatsPAI
# returns all three.
#
# ```stata
# did_multiplegt_dyn prestout cnty90 year numdailies, effects(2) design(0.8,console)
# did_multiplegt_dyn prestout cnty90 year numdailies, effects(2) by_path(3)
# ```

# %%
paths = sp.did_multiplegt_dyn(gk, "prestout", group="cnty90", time="year", treatment="numdailies",
                              dynamic=1, by_path=3)
for p in paths.model_info["by_path"]:
    print(p["path"], p["n_switchers"], p["event_study"][["att", "se"]].round(4).to_numpy().ravel(),
          round(p["estimate"], 4))
p012 = next(p for p in paths.model_info["by_path"] if tuple(p["path"]) == (0, 1, 2))
es012 = p012["event_study"].set_index("relative_time")
ex8_3_path_012 = Fit(pd.Series([es012.loc[0, "att"], es012.loc[1, "att"], p012["estimate"]],
                               index=["Effect_1", "Effect_2", "Av_tot_eff"]),
                     pd.Series([es012.loc[0, "se"], es012.loc[1, "se"], p012["se"]],
                               index=["Effect_1", "Effect_2", "Av_tot_eff"]))
ex8_3_path_012_n = scalars(switchers1=es012.loc[0, "n_switchers"], switchers2=es012.loc[1, "n_switchers"])

# %% [markdown]
# ## 4. Normalized event-study effects
#
# Dividing effect ℓ by the switchers' average cumulative treatment change
# gives a weighted average of the effects of the current treatment and of its
# ℓ − 1 lags; `normalized_weights` reports those weights.
#
# ```stata
# did_multiplegt_dyn prestout cnty90 year numdailies, effects(4) placebo(4) normalized normalized_weights effects_equal(all)
# ```

# %%
nrm = sp.did_multiplegt_dyn(gk, "prestout", group="cnty90", time="year", treatment="numdailies",
                            dynamic=3, placebo=4, normalized=True, normalized_weights=True, effects_equal=True)
ex8_4_normalized = dcdh(nrm, effects=4, placebos=4)
ex8_4_tests = scalars(p_joint_placebo=nrm.model_info["joint_placebo_test"]["pvalue"],
                      p_equal_effects=nrm.model_info["effects_equal_test"]["pvalue"])
print(nrm.detail[["horizon", "delta_l", "se"]].round(4).to_string())
print(nrm.model_info["normalized_weights"])

# %% [markdown]
# ## 5. Does the lagged number of newspapers affect turnout?
#
# Among counties whose treatment does not change again after the first change,
# effects 1 and 2 with the same switchers differ only through the lagged
# treatment.
#
# ```stata
# did_multiplegt_dyn prestout cnty90 year numdailies if year<first_change|same_treat_after_first_change==1, ///
#     effects(2) effects_equal(all) same_switchers
# ```

# %%
sub = gk[before_first | (gk["same_treat_after_first_change"] == 1)]
same = sp.did_multiplegt_dyn(sub, "prestout", group="cnty90", time="year", treatment="numdailies",
                             dynamic=1, effects_equal=True, same_switchers=True)
ex8_5_same = dcdh(same, effects=2, placebos=0)
ex8_5_tests = scalars(p_equal_effects=same.model_info["effects_equal_test"]["pvalue"])
print(same.detail[["horizon", "delta_l", "se"]].round(4).to_string())

# %% [markdown]
# ## 6. Estimators that assume lagged treatments do not matter
#
# `did_multiplegt_stat` (de Chaisemartin, D'Haultfœuille, Pasquier, Sow and
# Vazquez-Bare, 2022) estimates average slopes (AS, WAS) between consecutive
# periods, with exact matching on the baseline treatment:
# `sp.did_multiplegt_stat(..., exact_match=True)`. Each switcher's outcome
# change is compared with the mean change of the stayers that had the same
# treatment in the previous period. Stata fits that mean by regressing the
# stayers' outcome changes on a polynomial in the previous treatment whose
# degree is the number of its distinct values (up to 18, in a treatment
# that reaches 45 newspapers). The regression is numerically singular,
# `regress` omits some powers, and from 1888 on the fitted values are no
# longer the cell means; StatsPAI uses the cell means. The two frequency
# tables show how often the lagged treatment is nonzero when the treatment
# changes.
#
# ```stata
# did_multiplegt_stat prestout cnty90 year numdailies, placebo(1) exact_match
# tab lag_numdailies if year==first_change
# tab lag_numdailies if changedailies!=0&changedailies!=.&year!=1868
# ```


# %%
def counts(s: pd.Series) -> Fit:
    vc = s.value_counts().sort_index()
    return scalars(**{f"n{int(k)}": v for k, v in vc.items()})


def stat(res) -> Fit:
    """AS, WAS and their first placebos, in the order of Stata's e(b)."""
    d = res.detail[res.detail["level"] == "aggregate"].set_index(["estimator", "placebo"])
    keys = [("AS", 0, "AS"), ("WAS", 0, "WAS"), ("AS", 1, "PlaceboAS"), ("WAS", 1, "PlaceboWAS")]
    return Fit(pd.Series({n: float(d.loc[(e, p), "estimate"]) for e, p, n in keys}),
               pd.Series({n: float(d.loc[(e, p), "se"]) for e, p, n in keys}))


stat_res = sp.did_multiplegt_stat(gk, "prestout", "cnty90", "year", "numdailies", placebo=1, exact_match=True)
ex8_6_stat = stat(stat_res)
print(stat_res.detail[stat_res.detail["level"] == "aggregate"][["estimator", "placebo", "estimate", "se",
                                                                 "n_switchers", "n_stayers"]].to_string())
ex8_6_tab_first = counts(gk.loc[gk["year"] == gk["first_change"], "lag_numdailies"])
chg = gk["changedailies"].notna() & (gk["changedailies"] != 0) & (gk["year"] != 1868)
ex8_6_tab_changes = counts(gk.loc[chg, "lag_numdailies"])
print(ex8_6_tab_first.params.to_dict())

# %% [markdown]
# ## 7. Binarizing and staggerizing
#
# Replace the treatment by an indicator for having had a first change: a
# binary staggered design to which the Chapter 6 estimators apply.
#
# ```stata
# gen bin_stag=(year>=first_change)
# gen bin_stag_fd=(year==first_change)
# areg prestout i.year bin_stag, absorb(cnty90) cluster(cnty90)
# twowayfeweights prestout cnty90 year bin_stag, type(feTR)
# areg changeprestout bin_stag_fd, absorb(year) cluster(cnty90)
# did_multiplegt_stat prestout cnty90 year bin_stag, placebo(1) exact_match
# ```

# %%
gk["bin_stag"] = (~never & (gk["year"] >= gk["first_change"])).astype(float)
gk["bin_stag_fd"] = (gk["year"] == gk["first_change"]).astype(float)
bin_twfe = sp.hdfe_ols("prestout ~ bin_stag | cnty90 + year", data=gk, cluster="cnty90",
                       absorb_dof="areg", drop_singletons=False)
ex8_7_bin_twfe = coef(bin_twfe, ["bin_stag"])
ex8_7_bin_weights = twfw(sp.twowayfeweights(gk, "prestout", "cnty90", "year", "bin_stag", type="feTR"))
bin_fd = sp.hdfe_ols("changeprestout ~ bin_stag_fd | year", data=gk, cluster="cnty90",
                     absorb_dof="areg", drop_singletons=False)
ex8_7_bin_fd = coef(bin_fd, ["bin_stag_fd"])
print(bin_twfe.params["bin_stag"], bin_fd.params["bin_stag_fd"])
ex8_7_bin_stat = stat(sp.did_multiplegt_stat(gk, "prestout", "cnty90", "year", "bin_stag", placebo=1,
                                             exact_match=True))
print(ex8_7_bin_stat.params.round(6).to_dict())

# %% [markdown]
# ## Non-normalized and normalized event studies

# %%
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, res, title in [(axes[0], dyn, "Non-normalized"), (axes[1], nrm, "Normalized")]:
    d = res.detail.sort_values("horizon")
    x = np.where(d["horizon"] >= 0, d["horizon"] + 1, d["horizon"])
    ax.errorbar(x, d["delta_l"], yerr=1.96 * d["se"], fmt="o-", ms=3, capsize=2)
    ax.axhline(0, color="grey", lw=0.8)
    ax.set_title(title)
    ax.set_xlabel("Relative time to the first change")
plt.show()

# %%
LATE = ("the panel is unbalanced; on counties observed in every election (balanced subpanel) both programs agree exactly, but with the counties that enter the panel after 1868 StatsPAI counts 3 more switchers at effects 1-3 (1122/1057/988 vs 1119/1054/984; Effect_4 and placebos 2-4 agree): a StatsPAI difference in who counts as a switcher among late-entering groups (problem report)")
PARITY_NOTES = {
    "ex8_2_dcdh": LATE,
    "ex8_2_tests": "p-values of the joint placebo and equal-effects tests; " + LATE,
    "ex8_2_ytilde": LATE,
    "ex8_4_normalized": LATE,
    "ex8_4_tests": "p-values of the joint placebo and equal-effects tests; " + LATE,
    "ex8_6_stat": ("the stayers' mean outcome change at each previous treatment level: StatsPAI takes the cell "
                   "mean; Stata regresses on a polynomial of degree 13-18 in the previous treatment (up to 45), "
                   "`regress` omits near-collinear powers, and from 1888 on the fitted values are not the cell "
                   "means (1888: AS 0.003831 with cell means, 0.003791 Stata). Same switchers and stayers in "
                   "every period; the placebos agree to 1e-7 in absolute terms; the binary treatment of ex8_7_bin_stat agrees "
                   "exactly (problem report: a Stata problem)"),
}
