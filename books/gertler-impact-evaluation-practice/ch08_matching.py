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
# # Chapter 8 — Matching
#
# Gertler et al., *Impact Evaluation in Practice* (2nd ed., 2016), Chapter 8
# (tables 8.1–8.3; Example 13 of the technical companion and the matched
# difference-in-differences), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# Enrolled households (from all villages) are matched to non-enrolled ones
# with a similar propensity score, estimated by a probit on baseline
# characteristics. The data are reshaped to one row per household.
#
# | Book's code | StatsPAI | Stata |
# |---|---|---|
# | `probit enrolled $X` | `sp.probit("enrolled ~ ...", w)` | same |
# | `psmatch2 enrolled $X, out(health_expenditures1)` | `sp.psmatch2(w, treat="enrolled", covariates=X, outcome=..., ps_model="probit")` | `probit` + `psmatch2 enrolled, pscore(ps) out(...)` |
# | `bootstrap r(att): psmatch2 ...` | `sp.psmatch2` on the same 50 resamples | the same resamples, read from CSV |
# | `reg y enrolled [fweight=_weight]` | `sp.regress` on rows repeated `_weight` times | same |
# | `pstest $X, both` | `result.pstest()` | `pstest` (per-variable numbers by its formulas) |
# | `matchit(..., distance = "probit")` (R) | `sp.match(..., replace=False, m_order="largest", ps_model="probit")` | the same greedy rule in Mata |
# | `lm_robust(..., weights=, clusters=)` (R) | `sp.regress(..., cluster=..., vce="cr2")` | `regress ..., vce(hc2 clustvar)` |
#
# **The propensity score must be the same number on both sides.** Nearest-
# neighbour matching picks, for each enrolled household, the control with
# the closest score; two controls at distances that differ by 3e-8 are
# decided by the eighth digit of the score. Stata's `probit` stops with
# its default tolerances when the scores still differ from the maximum's by
# 1e-7, and that changes two of the 2,964 matches: the book's do-file,
# which lets `psmatch2` fit the probit, gives an ATT of −9.969, the matching
# on the converged probit −9.955. The reference run therefore fits the
# probit to convergence (`tolerance(1e-14)`) and passes the score to
# `psmatch2` with `pscore()`. StatsPAI's probit is converged by default.
#
# **Random numbers.** The do-file sorts the households in a random order
# (`set seed 100`, `runiform()`) before `psmatch2`, which breaks ties in
# the score by that order, and bootstraps the ATT with 50 replications.
# Both are drawn here in NumPy with fixed seeds (`iepfit.py`); the Stata
# run reads the same draws (`python iep_data.py` writes them).
#
# **The do-file stops early.** Line 190 of the do-file is a stray `xxxx;`,
# so a batch run ends before the matched difference-in-differences. The
# reference run leaves the line out.
#
# **Not covered.** The kernel densities of the score (figures).
#
# Original code for this chapter:
# [`3. IEP Technical Companion Do File.do`, lines 144–208](original/stata/3.%20IEP%20Technical%20Companion%20Do%20File.do#L144-L208),
# [`07_matching.R`](original/r/07_matching.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from iepfit import CONTROLS, RHS, Fit, boot_draws, first_appearance, hisp, match_order, scalars, wide

warnings.filterwarnings("ignore", category=UserWarning)
d = hisp()
w = wide(d)
print(w.shape, "households;", int(w.health_expenditures0.isna().sum()), "without a baseline row")

# %% [markdown]
# ## Example 13 — Table 8.1: the propensity score
#
# ```stata
# probit enrolled age_hh age_sp educ_hh educ_sp female_hh indigenous hhsize dirtfloor bathroom land hospital_distance
# ```
#
# The R walk-through also fits a limited set, `enrolled ~ age_hh_0 + educ_hh_0`.

# %%
ex8_1_ps = sp.probit(f"enrolled ~ {RHS}", w)
ex8_1_ps_limited = sp.probit("enrolled ~ age_hh + educ_hh", w)
print(ex8_1_ps.summary())

# %% [markdown]
# Older and better-educated households, and those with a bathroom or more
# land, are less likely to enroll; larger and indigenous households, those
# with a dirt floor and those farther from a hospital more likely.
#
# ## Example 13 — Nearest-neighbour matching (with replacement)
#
# ```stata
# set seed 100
# generate u=runiform()
# sort u
# psmatch2 enrolled age_hh ... hospital_distance, out(health_expenditures1)
# ```

# %%
wu = match_order(w)
# the household without a baseline row has no covariates and is not matched;
# it is dropped here because result.pstest() fails on a frame that keeps it
# (see the problem report); the matches are the same either way
m = sp.psmatch2(wu[wu.age_hh.notna()].reset_index(drop=True), treat="enrolled", covariates=CONTROLS,
                outcome="health_expenditures1", ps_model="probit")
ex8_2_att = Fit(pd.Series({"att": m.att}), pd.Series({"att": float(m.result.se)}))
print(ex8_2_att)

# %% [markdown]
# Matching gives an effect of −9.95 dollars with `psmatch2`'s analytical
# standard error (0.264), which ignores that the score is estimated.
#
# ## Standard error by bootstrap
#
# ```stata
# set seed 100
# bootstrap r(att) : psmatch2 enrolled age_hh ... hospital_distance, out(health_expenditures1)
# ```
#
# Each of the 50 replications redraws the households, refits the probit and
# rematches.

# %%
draws = boot_draws(len(wu))
boot_att = np.array([
    sp.psmatch2(wu.iloc[idx].reset_index(drop=True), treat="enrolled", covariates=CONTROLS,
                outcome="health_expenditures1", ps_model="probit").att
    for idx in draws
])
ex8_2_att_boot = float(boot_att.std(ddof=1))
print(f"bootstrap SE of the ATT: {ex8_2_att_boot:.4f} ({len(boot_att)} replications)")

# %% [markdown]
# ## Standard error by regression on the matched sample
#
# ```stata
# reg health_expenditures1 enrolled [fweight=_weight]
# ```
#
# `sp.regress` takes analytic weights only in StatsPAI 1.47.0 (frequency
# weights come with `weights_as="frequency"` in the next release); a
# frequency weight is the same as repeating each row `_weight` times.

# %%
md = m.matched_data
matched = md[md["_weight"].notna()]
rep = matched.loc[matched.index.repeat(matched["_weight"].astype(int))]
ex8_2_att_reg = sp.regress("health_expenditures1 ~ enrolled", rep)
print(ex8_2_att_reg.params.to_dict(), ex8_2_att_reg.std_errors.to_dict(), ex8_2_att_reg.nobs)

# %% [markdown]
# ## Balance after matching (`pstest`)
#
# ```stata
# pstest age_hh ... hospital_distance, both
# ```
#
# `result.pstest()` reproduces Stata's table: the mean of the matched
# controls, the standardized bias (in percent) before and after matching,
# both over the *unmatched* standard deviations, the variance ratio after
# matching, and Rubin's B and R. (`result.balance()` is StatsPAI's own
# table, which standardizes the matched difference by the matched sample's
# standard deviations: −0.41% instead of −0.37% for `age_hh`.)

# %%
ps_test = m.pstest()
tab, summ = ps_test.table, ps_test.summary_stats
ex8_6_bal = scalars(**{f"{v}_{k}": tab.loc[v, c] for v in CONTROLS
                       for k, c in [("mc", "mean_control_matched"), ("bias_u", "pct_bias_unmatched"),
                                    ("bias_m", "pct_bias_matched"), ("vr_m", "variance_ratio_matched")]})
ex8_6_rubin = scalars(B_u=summ["unmatched"]["rubin_b"], R_u=summ["unmatched"]["rubin_r"],
                      B_m=summ["matched"]["rubin_b"], R_m=summ["matched"]["rubin_r"])
print(tab[["mean_treated_matched", "mean_control_matched", "pct_bias_unmatched", "pct_bias_matched"]].round(3))
print(ex8_6_rubin)

# %% [markdown]
# ## Matched difference-in-differences
#
# ```stata
# sort _id
# gen health_exp_match0 = health_expenditures0[_n1]
# gen health_exp_match1 = health_expenditures1[_n1]
# gen matchedDD=(health_expenditures1-health_expenditures0)-(health_exp_match1-health_exp_match0) if enrolled==1
# summ matchedDD
# gen diff=health_expenditures1-health_expenditures0
# gen matched=_weight>=1 & _weight~=.& enrolled==0
# drop if matched==0&enrolled==0
# reg diff enrolled [fweight=_weight]
# ```

# %%
by_id = md.set_index("_id")
tr = md[(md.enrolled == 1) & md["_n1"].notna()]
match_change = (by_id.loc[tr["_n1"], "health_expenditures1"].to_numpy()
                - by_id.loc[tr["_n1"], "health_expenditures0"].to_numpy())
ex8_3_mdd = float(((tr.health_expenditures1 - tr.health_expenditures0).to_numpy() - match_change).mean())
dd = md.assign(diff=md.health_expenditures1 - md.health_expenditures0)
keep = (dd.enrolled == 1) | ((dd["_weight"] >= 1) & dd["_weight"].notna())
dd = dd[keep & dd["_weight"].notna() & dd["diff"].notna()]
ex8_3_reg = sp.regress("diff ~ enrolled", dd.loc[dd.index.repeat(dd["_weight"].astype(int))])
print(f"matched DiD: {ex8_3_mdd:.4f}; regression {ex8_3_reg.params['enrolled']:.4f} ({ex8_3_reg.std_errors['enrolled']:.4f})")

# %% [markdown]
# Matching on the baseline characteristics and then differencing out the
# baseline expenditures gives −9.41 (standard error 0.19 from the weighted
# regression), against −9.95 for matching alone. The bootstrap standard
# error of the matching estimate above is 0.227.

# %% [markdown]
# ## Tables 8.2–8.3 of the R walk-through — MatchIt 1:1 without replacement
#
# ```r
# psm_ur <- matchit(enrolled ~ age_hh_0 + educ_hh_0 + age_sp_0 + ..., data = df_w, distance = "probit")
# lm_robust(health_expenditures_1 ~ enrolled, data = match.data(psm_ur),
#           clusters = locality_identifier, weights = weights)
# ```
#
# MatchIt's default greedy matching takes the treated households from the
# largest score down, each to the nearest unused control, ties to the
# earlier row. `sp.match(..., replace=False, m_order="largest")` does the
# same; the Stata reference runs that rule in Mata on Stata's own probit
# score. Rows are in the order R's `pivot_wider` leaves them (households in
# the order they first appear in the data), so ties are broken alike.
#
# Compared with MatchIt 4.7.2 itself, the matched sets share 5,923 of 5,928
# households (full set) and 5,731 (limited set): R's `glm` stops its probit
# when the scores still differ from the maximum's by about 1e-6, which
# moves near-ties, and the limited set has many exactly tied scores that
# MatchIt breaks in its own way. The numbers below are therefore those of
# the greedy rule on converged scores, not MatchIt's printed ones
# (−11.156 and −10.001 in Table 8.2).

# %%
wr = first_appearance(d).to_frame().merge(w, on="household_identifier", how="left")
wr = wr[wr.health_expenditures0.notna()].reset_index(drop=True)
sets = {"r": ["age_hh", "educ_hh"],
        "ur": ["age_hh", "educ_hh", "age_sp", "educ_sp", "female_hh", "indigenous", "hhsize",
               "dirtfloor", "bathroom", "land", "hospital_distance"]}
matched_ids = {}
for name, cov in sets.items():
    mi = sp.match(wr, y="health_expenditures1", treat="enrolled", covariates=cov, method="nearest",
                  replace=False, m_order="largest", ps_model="probit", ties="first")
    mdi = mi.matched_data
    matched_ids[name] = mdi.loc[mdi["_weight"].notna(), "household_identifier"]
    print(name, len(matched_ids[name]), "matched households")

ex8_4_r = sp.regress("health_expenditures1 ~ enrolled", wr[wr.household_identifier.isin(matched_ids["r"])],
                     cluster="locality_identifier", vce="cr2")
ex8_4_ur = sp.regress("health_expenditures1 ~ enrolled", wr[wr.household_identifier.isin(matched_ids["ur"])],
                      cluster="locality_identifier", vce="cr2")
print(ex8_4_r.params["enrolled"], ex8_4_ur.params["enrolled"])

# %% [markdown]
# ## Table 8.3 of the R walk-through — DiD on the matched households
#
# ```r
# lm_robust(health_expenditures ~ enrolled * round, data = df_long_match_ur,
#           weights = weights, clusters = locality_identifier)
# ```
#
# Without replacement every matching weight is 1.

# %%
long = d.assign(enrolled_x_round=d.enrolled * d["round"])
ex8_5_r = sp.regress("health_expenditures ~ enrolled + round + enrolled_x_round",
                     long[long.household_identifier.isin(matched_ids["r"])],
                     cluster="locality_identifier", vce="cr2")
ex8_5_ur = sp.regress("health_expenditures ~ enrolled + round + enrolled_x_round",
                      long[long.household_identifier.isin(matched_ids["ur"])],
                      cluster="locality_identifier", vce="cr2")
print(ex8_5_r.params["enrolled_x_round"], ex8_5_ur.params["enrolled_x_round"])
