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
# # Chapter 5 — Matching and Subclassification
#
# Scott Cunningham, *Causal Inference: The Mixtape* (2021), Chapter 5, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch05.do`](stata/ch05.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`cem.do`](original/Do/cem.do),
# [`dw.do`](original/Do/dw.do), [`ipw.do`](original/Do/ipw.do),
# [`nsw_experimental.do`](original/Do/nsw_experimental.do),
# [`nsw_pscore.do`](original/Do/nsw_pscore.do),
# [`teffects_ipw.do`](original/Do/teffects_ipw.do),
# [`teffects_nn.do`](original/Do/teffects_nn.do),
# [`titanic.do`](original/Do/titanic.do),
# [`titanic_subclassification.do`](original/Do/titanic_subclassification.do),
# [`training_bias_reduction.do`](original/Do/training_bias_reduction.do) and
# [`training_example.do`](original/Do/training_example.do)
# ([sources and licence](original/README.md)). The R and Python versions have
# the same names in [`R/`](original/R/) and [`python/`](original/python/).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mixtape_data import read_data

# %% [markdown]
# ## 5.1 — Titanic: first class and survival, by subclassification
#
# Stata (`titanic.do`, `titanic_subclassification.do`): the simple difference in
# survival between first class and the rest, then the same difference within
# four age × sex strata, averaged with the strata shares of the comparison
# group.

# %%
titanic = read_data("titanic.dta")
titanic["female"] = (titanic["sex"] == 0).astype(int)
titanic["s"] = np.select(
    [(titanic.female == 1) & (titanic.age == 1), (titanic.female == 1) & (titanic.age == 0),
     (titanic.female == 0) & (titanic.age == 1), (titanic.female == 0) & (titanic.age == 0)],
    [1, 2, 3, 4])
titanic["d"] = (titanic["class"] == 1).astype(int)

ex5_1_sdo = titanic.loc[titanic.d == 1, "survived"].mean() - titanic.loc[titanic.d == 0, "survived"].mean()

by_stratum = titanic.groupby(["s", "d"])["survived"].mean().unstack("d")
diff = by_stratum[1] - by_stratum[0]
weights = titanic.loc[titanic.d == 0, "s"].value_counts(normalize=True).sort_index()
ex5_1_wate = float((diff * weights).sum())
print(pd.DataFrame({"difference": diff, "weight": weights}))
print(f"simple difference: {ex5_1_sdo:.4f}   weighted by strata: {ex5_1_wate:.4f}")

# %% [markdown]
# Adjusting for age and sex roughly halves the raw gap: much of first class's
# advantage came from carrying more women and children.
#
# ## 5.2 — Matching on age (training example)
#
# Stata (`training_example.do`): mean earnings of the trainees, of all
# non-trainees, and of the non-trainees matched to them on age. The file is
# laid out like a spreadsheet (`earnings_treat` is stored as text, and the last
# rows hold summary lines), so the unit rows are kept first.

# %%
train = read_data("training_example.dta")
y_treat = pd.to_numeric(train.loc[train.unit_treat.notna(), "earnings_treat"])
y_control = train.loc[train.unit_control.notna(), "earnings_control"]
y_matched = train.loc[train.unit_matched.notna(), "earnings_matched"]
ex5_2_sdo = y_treat.mean() - y_control.mean()
ex5_2_att = y_treat.mean() - y_matched.mean()
print(f"simple difference {ex5_2_sdo:.2f};  matched on age {ex5_2_att:.2f}")

# %% [markdown]
# ## 5.3 — Bias adjustment of a matching estimator
#
# Stata (`training_bias_reduction.do`): `reg Y X`, whose fitted values
# $\hat\mu^0(X)$ remove the part of each matched difference due to the
# remaining gap in $X$.

# %%
bias = read_data("training_bias_reduction.dta")
ex5_3_bias_reg = sp.regress("Y ~ X", data=bias)
bias["muhat"] = ex5_3_bias_reg.fitted_values()
print(ex5_3_bias_reg.summary())
print(bias)

# %% [markdown]
# ## 5.4 — The NSW experiment
#
# Stata (`nsw_experimental.do`): the experimental difference in 1978 earnings,
# \$1,794.

# %%
nsw = read_data("nsw_mixtape.dta")
ex5_4_ate = nsw.loc[nsw.treat == 1, "re78"].mean() - nsw.loc[nsw.treat == 0, "re78"].mean()
print(f"experimental ATE: {ex5_4_ate:.2f}")

# %% [markdown]
# ## 5.5 — The propensity score: NSW trainees against CPS controls
#
# Stata (`nsw_pscore.do`): keep the trainees, append the CPS comparison group
# of Dehejia and Wahba (2002), and fit a logit for treatment.

# %%
cps_sample = pd.concat([nsw[nsw.treat == 1], read_data("cps_mixtape.dta")], ignore_index=True)
cps_sample["agesq"] = cps_sample.age ** 2
cps_sample["agecube"] = cps_sample.age ** 3
cps_sample["edusq"] = cps_sample.educ ** 2
cps_sample["u74"] = (cps_sample.re74 == 0).astype(float)
cps_sample["u75"] = (cps_sample.re75 == 0).astype(float)
cps_sample["interaction1"] = cps_sample.educ * cps_sample.re74

covariates = ["age", "agesq", "agecube", "educ", "edusq", "marr", "nodegree", "black", "hisp",
              "re74", "re75", "u74", "u75", "interaction1"]
ex5_5_logit = sp.logit("treat ~ " + " + ".join(covariates), data=cps_sample)
cps_sample["pscore"] = ex5_5_logit.predict(cps_sample)
print(ex5_5_logit.summary())

ex5_5_ps_treat = cps_sample.loc[cps_sample.treat == 1, "pscore"].mean()
ex5_5_ps_control = cps_sample.loc[cps_sample.treat == 0, "pscore"].mean()
print(f"mean propensity score: trainees {ex5_5_ps_treat:.4f}, CPS controls {ex5_5_ps_control:.4f}")

# %% [markdown]
# The two groups barely overlap: most CPS workers have a score near zero.
#
# ## 5.6 — Inverse probability weighting
#
# Stata (`ipw.do`): the Horvitz–Thompson difference, with and without
# normalised (Hájek) weights, on all observations and after dropping scores
# outside $(0.1, 0.9)$. As in the book, the estimand is the ATE and the score
# is the one fitted on the full sample.
#
# `sp.ipw(..., propensity="pscore")` takes that fitted score as given
# (`normalize=False` is Horvitz–Thompson); `n_bootstrap=0` skips the standard
# error, which the book does not compute here.

# %%
def ipw_ate(data, normalize):
    return sp.ipw(data, y="re78", treat="treat", covariates=covariates, estimand="ATE",
                  propensity="pscore", normalize=normalize, n_bootstrap=0).estimate


trimmed = cps_sample[(cps_sample.pscore > 0.1) & (cps_sample.pscore < 0.9)].copy()
ex5_6_ht = ipw_ate(cps_sample, normalize=False)
ex5_6_norm = ipw_ate(cps_sample, normalize=True)
ex5_6_ht_trim = ipw_ate(trimmed, normalize=False)
ex5_6_norm_trim = ipw_ate(trimmed, normalize=True)
print(pd.DataFrame({"Horvitz-Thompson": [ex5_6_ht, ex5_6_ht_trim],
                    "normalised": [ex5_6_norm, ex5_6_norm_trim]},
                   index=["all observations", "0.1 < p < 0.9"]).round(2))

# %% [markdown]
# Without trimming, a handful of controls with scores near one dominate and the
# estimate is badly negative; on the region of common support it is close to
# the experimental benchmark.
#
# ## 5.7 — Weighting for the ATT
#
# Stata (`dw.do`): $\widehat{ATT} = \frac{1}{N_1}\sum_i y_i \frac{D_i - \hat p_i}{1 - \hat p_i}$.

# %%
ps = cps_sample["pscore"]
ex5_7_att = float((cps_sample.re78 * (cps_sample.treat - ps) / (1 - ps)).sum() / cps_sample.treat.sum())
print(f"ATT by weighting: {ex5_7_att:.2f}")

# %% [markdown]
# ## 5.8 — `teffects ipw` on the trimmed sample
#
# Stata (`teffects_ipw.do`):
# ```stata
# gen re78_scaled = re78/10000
# drop if pscore <= 0.1
# drop if pscore >= 0.9
# teffects ipw (re78_scaled) (treat age agesq ... interaction1, logit), atet
# ```
# `teffects` refits the logit on the trimmed sample and reports the
# M-estimation standard error: `se_method="sandwich"`.

# %%
trimmed["re78_scaled"] = trimmed.re78 / 10_000
ipw_att = sp.ipw(trimmed, y="re78_scaled", treat="treat", covariates=covariates,
                 estimand="ATT", se_method="sandwich")
ex5_8_att, ex5_8_att_se, ex5_8_n = ipw_att.estimate, ipw_att.se, len(trimmed)
print(ipw_att.summary())

# %% [markdown]
# ## 5.9 — Nearest-neighbour matching on the propensity score
#
# Stata (`teffects_nn.do`, `dw.do`):
# ```stata
# teffects psmatch (re78) (treat age agesq ... interaction1, logit), atet nn(5)
# teffects psmatch (re78) (treat age agesq ... interaction1, logit), atet nn(3)
# ```
# `teffects psmatch` matches with replacement, keeps ties and reports the
# Abadie–Imbens (2016) standard error, which accounts for the estimated score.

# %%
def psmatch(k):
    return sp.match(cps_sample, y="re78", treat="treat", covariates=covariates, method="psm",
                    n_matches=k, estimand="ATT", se_method="abadie_imbens_2016")


nn5, nn3 = psmatch(5), psmatch(3)
ex5_9_att_nn5, ex5_9_att_nn5_se = nn5.estimate, nn5.se
ex5_9_att_nn3, ex5_9_att_nn3_se = nn3.estimate, nn3.se
print(pd.DataFrame({"ATT": [ex5_9_att_nn5, ex5_9_att_nn3], "SE": [ex5_9_att_nn5_se, ex5_9_att_nn3_se]},
                   index=["5 neighbours", "3 neighbours"]).round(2))

# %% [markdown]
# ## 5.10 — Coarsened exact matching
#
# Stata (`cem.do`):
# ```stata
# cem age (10 20 30 40 60) age agesq agecube educ ... interaction1, treatment(treat)
# reg re78 treat [iweight=cem_weights], robust
# ```
# The book coarsens `age` twice: once at the cut points 10, 20, 30, 40 and 60,
# once with the default (Sturges) bins. A copy of `age` carries the cut
# points, since `n_bins` names each column once.

# %%
cps_sample["age_cut"] = cps_sample["age"]
cem = sp.match(cps_sample, y="re78", treat="treat", covariates=["age_cut"] + covariates,
               method="cem", n_bins={"age_cut": [10, 20, 30, 40, 60]})
matched = cem.model_info["matched_data"]
matched = matched[matched["_weight"] > 0]
ex5_10_cem = sp.regress("re78 ~ treat", data=matched, weights="_weight",
                        weights_as="sampling", robust="hc1")
print(f"CEM ATT {cem.estimate:.2f} on {cem.model_info['n_matched_treated']} matched trainees")
print(ex5_10_cem.summary())
