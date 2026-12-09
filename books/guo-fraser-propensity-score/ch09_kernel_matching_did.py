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
# # Chapter 9 — Propensity score analysis with nonparametric regression
#
# Guo and Fraser, *Propensity Score Analysis* (2nd ed., 2015), Section 9.4:
# local linear regression matching on difference scores (a
# difference-in-differences design) and on one-point data, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | Book (Stata) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `logistic d x…` + `predict p`; `g logit=log((1-p)/p)` | `sp.logit`, fitted probabilities | same |
# | `psmatch2 d, outcome(y) pscore(logit) llr [bw(h)]` | `sp.psmatch2(df, treat=d, outcome=y, pscore="logit", method="llr", bwidth=h, llr_stata_compat=True)` | same |
# | `psmatch2 …, llr trim(k)` | `sp.psmatch2(..., trim=k)` | same |
# | `bs "psmatch2 …" "r(att)"` (50 replications) | `sp.psmatch2` on 50 shared resamples, standard deviation of the 50 ATTs | `psmatch2` on the same resamples |
#
# **What `psmatch2, llr` computes.** With its default Epanechnikov kernel
# psmatch2 does not run local linear regression matching: it smooths the
# controls' outcome with `lpoly, deg(1)` at every propensity score and then
# runs nearest-neighbour matching on the smoothed outcomes. `sp.psmatch2`
# reproduces that with `llr_stata_compat=True`; the default bandwidth is
# 0.06 on both sides.
#
# **Missing smoothed outcomes.** When a control has no other control within
# the kernel window, `lpoly` cannot fit a line there and the smoothed outcome
# is missing; psmatch2 then leaves out the treated matched to that control,
# and so does `sp.psmatch2`: the ATTs agree at every bandwidth. In a
# bootstrap resample a control can be drawn several times, so the window
# may hold one control on several rows at the same score. psmatch2's
# `lpoly` then returns that control's outcome; `sp.psmatch2` treats the
# window as empty and leaves the treated case out. Some resamples therefore
# give a different ATT, and the bootstrap standard errors differ at
# bandwidths .01, .05 and .06 (see the notes on StatsPAI).
#
# **The score.** The authors match on `log((1 − p)/p)`, the logit with the
# sign reversed; nearest-neighbour distances are the same, and the
# bandwidths apply to this scale.
#
# **Bootstrap.** The book's `bs` draws 50 resamples with Stata's random
# numbers. Here the 50 resamples are drawn once in NumPy (`boot_counts` in
# `psa_data.py`) and both sides recompute the ATT on the same resamples, so
# the bootstrap standard errors are comparable but differ from the book's.
#
# Original code for this chapter:
# [`9-4-1`](original/stata/PSA-Chapter9-text-Section-9-4-1.docx),
# [`9-4-2`](original/stata/PSA-Chapter9-text-Section-9-4-2.docx)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from psa_data import read, boot_counts
from gffit import Fit

def llr_att(df, treat, y, bw, trim=None):
    r = sp.psmatch2(df, treat=treat, outcome=y, pscore="logit", method="llr", bwidth=bw,
                    llr_stata_compat=True, trim=trim)
    return float(r.att)

def llr_table(df, treat, outcomes, bw, counts, trim=None):
    """ATT of each outcome and its bootstrap SE over the shared resamples."""
    att, se = {}, {}
    for y in outcomes:
        att[y] = llr_att(df, treat, y, bw, trim)
        reps = [llr_att(df.iloc[np.repeat(np.arange(len(df)), counts[c].to_numpy())], treat, y, bw, trim)
                for c in counts.columns]
        se[y] = float(np.std(reps, ddof=1))
    return Fit(pd.Series(att), pd.Series(se))

# %% [markdown]
# ## 9.4.1 — Difference-in-differences: change in child behaviour (NSCAW, Table 9.2)
#
# ```stata
# use ch9data1
# logistic aodserv married high bahigh poverty2-poverty5 employ open black hispanic natam ///
#     chdage2 chdage3 cgrage1-cgrage3 cra47a mental arrest psh17a sexual provide supervis ///
#     other ra cidi cgneed
# predict p
# g logit=log((1-p)/p)
# g extern=bc3_ept-pbc_ept
# g intern=bc3_ipt-pbc_ipt
# g total=bc3_tpt-pbc_tpt
# psmatch2 aodserv, outcome(extern) pscore(logit) llr
# bs "psmatch2 aodserv, outcome(extern) pscore(logit) llr" "r(att)"
# ```

# %%
d = read("ch9/ch9data1")
PS = ("married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam "
      "chdage2 chdage3 cgrage1 cgrage2 cgrage3 cra47a mental arrest psh17a sexual provide supervis "
      "other ra cidi cgneed").split()
sec9_4_1_logit = sp.logit("aodserv ~ " + " + ".join(PS), data=d)
p = np.asarray(sec9_4_1_logit.fitted_values())
d["logit"] = np.log((1 - p) / p)
d["extern"] = d.bc3_ept - d.pbc_ept
d["intern"] = d.bc3_ipt - d.pbc_ipt
d["total"] = d.bc3_tpt - d.pbc_tpt
B1 = boot_counts("ch9_1")
OUTS = ["extern", "intern", "total"]
sec9_4_1_bw06 = llr_table(d, "aodserv", OUTS, 0.06, B1)
sec9_4_1_bw01 = llr_table(d, "aodserv", OUTS, 0.01, B1)
sec9_4_1_bw05 = llr_table(d, "aodserv", OUTS, 0.05, B1)
sec9_4_1_bw8 = llr_table(d, "aodserv", OUTS, 0.8, B1)
print(pd.DataFrame({f"bw {b}": f.params for b, f in
                    [(.06, sec9_4_1_bw06), (.01, sec9_4_1_bw01), (.05, sec9_4_1_bw05), (.8, sec9_4_1_bw8)]}))

# %% [markdown]
# Table 9.2 also trims the treated cases with the lowest density of the
# score among the controls (2%, 5% and 10%):
#
# ```stata
# psmatch2 aodserv, outcome(extern) pscore(logit) llr trim(2)
# bs "psmatch2 aodserv, outcome(extern) pscore(logit) llr trim(2)" "r(att)"
# ```

# %%
for k in (2, 5, 10):
    globals()[f"sec9_4_1_trim{k}"] = llr_table(d, "aodserv", OUTS, 0.06, B1, trim=k)
print(pd.DataFrame({f"trim {k}": globals()[f"sec9_4_1_trim{k}"].params for k in (2, 5, 10)}))

SE_NOTE = ("the ATT matches; the bootstrap SE differs: in some resamples the kernel window of a treated "
           "case holds one control drawn several times (rows at the same score); psmatch2's lpoly returns "
           "that control's outcome, sp.psmatch2(llr_stata_compat=True) leaves the treated case out, so "
           "those resamples give another ATT")
PARITY_NOTES = {
    "sec9_4_1_bw01": "StatsPAI problem: " + SE_NOTE,
    "sec9_4_1_bw05": "StatsPAI problem: as for bw .01",
    "sec9_4_1_bw06": "StatsPAI problem: as for bw .01",
    "sec9_4_1_trim2": "StatsPAI problem: as for bw .01 (bandwidth .06)",
    "sec9_4_1_trim5": "StatsPAI problem: as for bw .01 (bandwidth .06)",
    "sec9_4_1_trim10": "StatsPAI problem: as for bw .01 (bandwidth .06)",
    "sec9_4_2_llr": "StatsPAI problem: as in 9.4.1 (" + SE_NOTE + "; resample 50: -8.657 against -11.303)",
}

# %% [markdown]
# ## 9.4.2 — One-point data: passage comprehension (PSID-CDS, Table 9.3)
#
# ```stata
# use cds_pcss97
# logistic kuse male black age97 pcged97 mratio96 pcg_adc
# predict p
# g logit=log((1-p)/p)
# psmatch2 kuse, outcome(pcss97) pscore(logit) llr
# bs "psmatch2 kuse, outcome(pcss97) pscore(logit) llr" "r(att)"
# ```

# %%
c = read("ch9/cds_pcss97")
sec9_4_2_logit = sp.logit("kuse ~ male + black + age97 + pcged97 + mratio96 + pcg_adc", data=c)
p = np.asarray(sec9_4_2_logit.fitted_values())
c["logit"] = np.log((1 - p) / p)
sec9_4_2_llr = llr_table(c, "kuse", ["pcss97"], 0.06, boot_counts("ch9_2"))
print(sec9_4_2_llr)
