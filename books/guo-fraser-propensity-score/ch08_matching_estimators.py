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
# # Chapter 8 — Matching estimators
#
# Guo and Fraser, *Propensity Score Analysis* (2nd ed., 2015), Section 8.4,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | Book (Stata) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `estat hettest x` | `sp.estat(fit, "hettest", variables=[x], version="normal")` | `estat hettest x` |
# | `nnmatch y d x, m(4) tc(ate) population bias(bias) robust(4)` | `sp.match(df, y, d, x, method="nnmatch", estimand="ATE", n_matches=4, bias_adjust=True, vce="robust", vce_nn=4, metric="ivariance")` | `nnmatch` (st0072), the book's own command |
# | `nnmatch …, tc(atc)` | ATT of the reversed treatment `1 − d`, sign changed | `nnmatch …, tc(atc)` |
# | 50 imputations, `nnmatch` per file, Rubin's rules (`post_match_agg345`) | `sp.mi_estimate` over the 50 files | `teffects nnmatch …, atet` per file, the authors' pooling |
#
# **Sample and population standard errors.** Abadie and Imbens' `nnmatch`
# reports, by default, the standard error of the *sample* average effect
# (SATE, SATT, SATC), and with `population` that of the population average
# effect (PATE, …); the point estimate is the same. `sp.match` (like Stata's
# `teffects nnmatch`) gives only the population standard error. The book's
# sample standard errors are therefore not reproduced; their point
# estimates are compared.
#
# **ATC.** `sp.match(method="nnmatch")` accepts only `ATT` and `ATE`. The
# average effect on the controls is the ATT of the reversed treatment with
# the sign changed (same matches, same bias correction, same variance).
#
# Original code for this chapter:
# [`8-4-1`](original/stata/PSA-Chapter8-text-Section-8-4-1.docx),
# [`8-4-2`](original/stata/PSA-Chapter8-text-Section-8-4-2.docx); R versions
# [`11_Section8.4.1.Rmd`](original/r/11_Section8.4.1.Rmd),
# [`12_Section8.4.2.Rmd`](original/r/12_Section8.4.2.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from psa_data import read
from gffit import Fit, scalars, effect, mi_pool

# %% [markdown]
# ## 8.4.1 — Caregivers' substance abuse and children's passage comprehension (PSID-CDS)
#
# ```stata
# use cds_pcss97
# regress pcss97 kuse male black age97 pcged97 mratio96 pcg_adc
# estat hettest kuse
# ...
# ```

# %%
d = read("ch8/cds_pcss97")
X = "male black age97 pcged97 mratio96 pcg_adc".split()
sec8_4_1_ols = sp.regress("pcss97 ~ kuse + " + " + ".join(X), data=d)
sec8_4_1_hettest = scalars(**{f"chi2_{v}": sp.estat(sec8_4_1_ols, "hettest", variables=[v], version="normal",
                                                     print_results=False)["statistic"]
                              for v in ["kuse"] + X})
print(sec8_4_1_hettest)

# %% [markdown]
# Matching estimators with four matches, the bias correction and the robust
# variance with four matches:
#
# ```stata
# nnmatch pcss97 kuse male black age97 pcged97 mratio96 pcg_adc, m(4) tc(ate) bias(bias) robust(4)
# nnmatch pcss97 kuse male black age97 pcged97 mratio96 pcg_adc, m(4) tc(ate) population bias(bias) robust(4)
# ...  tc(att) ...  tc(atc) ...
# ```

# %%
nn = dict(covariates=X, method="nnmatch", n_matches=4, bias_adjust=True, vce="robust", vce_nn=4, metric="ivariance")
pate = sp.match(d, y="pcss97", treat="kuse", estimand="ATE", **nn)
patt = sp.match(d, y="pcss97", treat="kuse", estimand="ATT", **nn)
dc = d.assign(kuse_c=1 - d.kuse)
patc_rev = sp.match(dc, y="pcss97", treat="kuse_c", estimand="ATT", **nn)
sec8_4_1_pate = effect(pate, "PATE")
sec8_4_1_patt = effect(patt, "PATT")
sec8_4_1_patc = Fit(pd.Series({"PATC": -patc_rev.estimate}), pd.Series({"PATC": patc_rev.se}), int(patc_rev.nobs))
# the sample estimands: the same point estimates
sec8_4_1_sate = float(pate.estimate)
sec8_4_1_satt = float(patt.estimate)
sec8_4_1_satc = float(-patc_rev.estimate)
print(sec8_4_1_pate, sec8_4_1_patt, sec8_4_1_patc, sep="\n")

# %% [markdown]
# ## 8.4.2 — Efficacy subset analysis with 50 imputed data sets (Table 8.7)
#
# Seven change scores of an intervention study (fourth and fifth grade),
# each imputed 50 times: `g4aca1` … `g5scom50`, 700 files. For each outcome
# the book matches (1) all treated against controls (`intbl`), (2) the
# children with an adequate dose (`mcmin` 240–379 minutes) and (3) a high
# dose (≥ 380 minutes) against the controls, with `nnmatch …, m(4) tc(att)
# bias(bias) robust(4)` in every file, and combines the 50 estimates by
# Rubin's rules (program `post_match_agg345`). The covariates depend on the
# outcome. As in Stata, a missing `mcmin` counts as larger than any number.
#
# The book's standard errors are the sample ones (see above); here both
# sides use the population standard error, so the pooled standard errors
# differ from the book's Table 8.7 while the pooled effects agree. Three
# high-dose designs differ from Stata by up to 2%: there some covariates are
# exactly collinear and the two programs resolve the bias-adjustment
# regression differently (see the notes on StatsPAI).

# %%
BASE = "ageyc fmale blck whit hisp pcedu ipovl pcemft fthr tchange".split()
OUT = {"aca": ("icsacach", "dicsagg2 dicsint2 dccereg2 dccscom2 dccpros2 draggr2"),
       "agg": ("icsaggch", "dicsaca2 dicsint2 dccpros2"),
       "emrg": ("cceregch", "dicsaca2 dicsint2"),
       "int": ("icsintch", "dicsagg2 dicsaca2 dccereg2 dccscom2 dccpros2 draggr2"),
       "pros": ("ccprosch", "dicsagg2 dicsaca2 dicsint2"),
       "ragg": ("raggrch", "dicsaca2 dicsint2"),
       "scom": ("ccscomch", "dicsaca2 dicsint2")}

def dosage(f, comp):
    m = f["mcmin"].fillna(np.inf)                 # Stata: missing > any number
    if comp == "adq":
        return np.where(m >= 380, np.nan, ((m >= 240) & (m < 380)).astype(float))
    if comp == "hi":
        return np.where((m > 0) & (m < 380), np.nan, (m >= 380).astype(float))
    return f["intbl"].astype(float)

q, s, n = {}, {}, {}
for g in ("g4", "g5"):
    for fam, (y, extra) in OUT.items():
        files = [read(f"ch8/{g}{fam}{i}") for i in range(1, 51)]
        for comp in ("tot", "adq", "hi"):
            data = [f.assign(treat=dosage(f, comp)) for f in files]
            r = mi_pool(data, sp.match, y=y, treat="treat", covariates=BASE + extra.split(), method="nnmatch",
                        estimand="ATT", n_matches=4, bias_adjust=True, vce="robust", vce_nn=4, metric="ivariance")
            key = f"{comp}_{g}{fam}"
            q[key], s[key] = float(r.params.iloc[0]), float(r.std_errors.iloc[0])
            n[key] = np.mean([len(x[[y, "treat"] + BASE + extra.split()].dropna()) for x in data])
sec8_4_2_mi_nn = Fit(pd.Series(q), pd.Series(s))
sec8_4_2_n = scalars(**{f"n_{k}": v for k, v in n.items()})
PARITY_NOTES = {
    "sec8_4_2_mi_nn": "39 of 42 pooled effects agree to 1e-14. The three high-dose designs hi_g4int (2.0%), "
                      "hi_g4aca (0.5%) and hi_g5int (0.02%) differ in every imputation. In the g4 high-dose "
                      "samples dccereg2, dccscom2 and dccpros2 are exactly collinear among the treated (rank 16 "
                      "of 17); StatsPAI's bias-adjustment regression takes np.linalg.lstsq's minimum-norm "
                      "solution without dropping a covariate, Stata omits one (suspected cause)",
}
print(pd.DataFrame({"effect": q, "se": s, "average N": n}).round(4))
