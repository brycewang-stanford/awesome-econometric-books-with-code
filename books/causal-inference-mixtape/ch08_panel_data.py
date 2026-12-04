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
# # Chapter 8 — Panel Data
#
# Scott Cunningham, *Causal Inference: The Mixtape* (2021), Chapter 8, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch08.do`](stata/ch08.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# ## 8.1 — Sex workers' earnings and unprotected sex (Cunningham and Kendall)
#
# Each provider is observed in four sessions. Pooled OLS compares providers;
# fixed effects compare sessions of the same provider, so anything constant
# about her (age, race, schooling) drops out.
#
# Stata (`sasp.do`; its loops lack their braces, restored in the do-file):
# ```stata
# tsset id session
# foreach x of varlist lnw age asq ... massage_cl { drop if `x'==. }
# bysort id: gen s=_N
# keep if s==4
# foreach x of varlist lnw age ... massage_cl { egen mean_`x'=mean(`x'), by(id)
#                                              gen demean_`x'=`x' - mean_`x' }
# xi: reg lnw age asq ... massage_cl, robust
# xi: xtreg lnw age asq ... massage_cl, fe i(id) robust
# reg demean_lnw demean_age ... demean_massage_cl, robust cluster(id)
# ```
#
# Original code for this chapter: [`sasp.do`](original/Do/sasp.do)
# ([sources and licence](original/README.md)). The R and Python versions have
# the same names in [`R/`](original/R/) and [`python/`](original/python/).

# %%
from types import SimpleNamespace

import statspai as sp
from mixtape_data import read_data

sasp = read_data("sasp_panel.dta")
rhs = ["age", "asq", "bmi", "hispanic", "black", "other", "asian", "schooling", "cohab",
       "married", "divorced", "separated", "age_cl", "unsafe", "llength", "reg", "asq_cl",
       "appearance_cl", "provider_second", "asian_cl", "black_cl", "hispanic_cl",
       "othrace_cl", "hot", "massage_cl"]
used = ["lnw"] + rhs

# Like the book: drop sessions with a missing value, then keep providers seen four times.
sasp = sasp.dropna(subset=used)
sasp = sasp[sasp.groupby("id")["id"].transform("size") == 4].copy()
for x in used:
    sasp[f"demean_{x}"] = sasp[x] - sasp.groupby("id")[x].transform("mean")

ex8_1_pooled = sp.regress("lnw ~ " + " + ".join(rhs), data=sasp, robust="hc1")
ex8_1_fe = sp.panel(sasp, "lnw ~ " + " + ".join(rhs), entity="id", time="session",
                    method="fe", cluster="id")
demeaned = sp.regress("demean_lnw ~ " + " + ".join(f"demean_{x}" for x in rhs),
                      data=sasp, cluster="id")

# For the parity check: the intercept of the demeaned regression is zero by
# construction (about 4e-9 in both programs, rounding noise of different
# sizes), so only the slopes and their standard errors are compared.
ex8_1_demeaned = SimpleNamespace(params=demeaned.params.drop("Intercept"),
                                 std_errors=demeaned.std_errors.drop("Intercept"),
                                 nobs=demeaned.nobs)
PARITY_NOTES = {"ex8_1_demeaned": "slopes only: the intercept is zero by construction "
                                  "(3.4e-9 StatsPAI vs 3.8e-9 Stata, float rounding noise)"}

print(sp.regtable(ex8_1_pooled, ex8_1_fe, demeaned,
                  model_labels=["Pooled OLS", "Fixed effects", "Demeaned OLS"],
                  keep=["unsafe", "demean_unsafe", "llength", "demean_llength"]))

# %% [markdown]
# The provider-specific traits (age, race, schooling, marital status) are
# constant within a provider, so fixed effects cannot estimate them; Stata and
# StatsPAI both drop them. Demeaning by hand gives the fixed-effects
# coefficients exactly.
