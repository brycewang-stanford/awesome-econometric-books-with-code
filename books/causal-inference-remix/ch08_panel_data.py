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
# Scott Cunningham, *Causal Inference: The Remix* (2026;
# [online](https://mixtape.scunning.com/08-Panel_Data.html)),
# Chapter 8, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch08.do`](stata/ch08.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (Stata) | StatsPAI | Stata reference |
# |---|---|---|
# | `reg y x, robust` | `sp.regress(..., robust="hc1")` | same |
# | `xtreg y x, fe i(id) robust` | `sp.panel(..., method="fe", cluster="id")` | same |
# | demeaned `reg ..., robust cluster(id)` | `sp.regress(..., cluster="id")` | same |
#
# The code of this chapter is the same as in the 1st edition
# ([`causal-inference-mixtape`](../causal-inference-mixtape/ch08_panel_data.py)).
#
# Original code for this chapter:
# [`08-Panel_Data.do`](original/08-Panel_Data.do)
# and [`.R`](original/08-Panel_Data.R)
# ([sources and licence](original/README.md)).

# %% [markdown]
# ## 8.1 — Sex work and risky sex (`sasp.do`)
#
# Cunningham and Kendall's survey of online sex workers: each provider reports
# up to four sessions. Does a session without a condom pay more? Pooled OLS
# compares providers with each other; fixed effects compare a provider's
# sessions with each other, removing her unobserved traits.

# %%
from rmxfit import Fit
import statspai as sp
from rmx_data import read

sasp = read("sasp_panel.dta")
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

sec8_1_pooled = sp.regress("lnw ~ " + " + ".join(rhs), data=sasp, robust="hc1")
sec8_1_fe = sp.panel(sasp, "lnw ~ " + " + ".join(rhs), entity="id", time="session",
                     method="fe", cluster="id")
demeaned = sp.regress("demean_lnw ~ " + " + ".join(f"demean_{x}" for x in rhs),
                      data=sasp, cluster="id")

# The intercept of the demeaned regression is zero by construction (about 4e-9
# in both programs, rounding noise of different sizes): only the slopes are compared.
sec8_1_demeaned = Fit(demeaned.params.drop("Intercept"), demeaned.std_errors.drop("Intercept"),
                      int(demeaned.nobs))
PARITY_NOTES = {"sec8_1_demeaned": "slopes only: the intercept is zero by construction "
                                   "(float rounding noise of different sizes)"}

print(sp.regtable(sec8_1_pooled, sec8_1_fe, demeaned,
                  model_labels=["Pooled OLS", "Fixed effects", "Demeaned OLS"],
                  keep=["unsafe", "demean_unsafe", "llength", "demean_llength"]))

# %% [markdown]
# The provider-specific traits (age, race, schooling, marital status) are
# constant within a provider, so fixed effects cannot estimate them; Stata and
# StatsPAI both drop them. Demeaning by hand gives the fixed-effects
# coefficients exactly; the standard errors differ from `xtreg, fe` only by
# the degrees-of-freedom correction for the absorbed provider means.
