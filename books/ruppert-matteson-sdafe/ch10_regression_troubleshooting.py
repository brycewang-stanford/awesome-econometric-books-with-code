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
# # Chapter 10 — Regression: troubleshooting
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 10
# (`regression-troubleshooting.R`), with StatsPAI. Stata reference:
# [`stata/ch10.do`](stata/ch10.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm` | `sp.regress` | `regress` |
# | `hatvalues`, `rstudent`, `cooks.distance` | `sp.estat(fit, "leverage")` | `predict, leverage` / `rstudent` / `cooksd` |
#
# Each diagnostic is summarised by its largest value and where it occurs
# (1-based row of the estimation sample).
#
# **Data.** The book's script reads `WeekIntAllData.txt`, which is not in
# the book's data archive; the weekly interest rates of `WeekInt.txt`
# (Chapter 9) are used instead.
#
# **Not covered.** The simulated data sets (R's random numbers), `loess`
# smooths and the plots.
#
# Original code for this chapter:
# [`regression-troubleshooting.R`](original/regression-troubleshooting.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame
from sdfit import scalars


def influence(fit):
    """Largest leverage, |studentized residual| and Cook's D, with their rows."""
    e = sp.estat(fit, "leverage", print_results=False)
    out = {}
    for k, v in (("lev", e["leverage"]), ("rstu", np.abs(e["rstudent"])), ("cook", e["cooks_d"])):
        v = np.asarray(v, float)
        out[f"max_{k}"], out[f"at_{k}"] = v.max(), v.argmax() + 1
    return scalars(**out)


# %% [markdown]
# ## Weekly interest rates: AAA changes on 10- and 30-year Treasury changes

# %%
w = frame("WeekInt")
d = w[["cm10", "aaa", "cm30", "ff"]].diff().dropna().add_suffix("_dif")
ex10_1_aaa = sp.regress("aaa_dif ~ cm10_dif + cm30_dif", d)
ex10_1_infl = influence(ex10_1_aaa)
ex10_1_aaa.summary(), ex10_1_infl

# %% [markdown]
# ## Wages (CPS1988): wage and log wage on education, experience and ethnicity
#
# R's `ethnicity` factor enters as the dummy `afam` (African American;
# Caucasian the baseline). The log-wage model of the text adds a quadratic
# in experience (raw powers instead of R's orthogonal `poly`, which
# changes those coefficients but not the fit).

# %%
cps = frame("CPS1988")
cps["afam"] = (cps.ethnicity == "afam").astype(float)
cps["lwage"] = np.log(cps.wage)
cps["exper2"] = cps.experience ** 2
ex10_2_cps = sp.regress("wage ~ education + experience + afam", cps)
ex10_2_infl = influence(ex10_2_cps)
ex10_3_cpslog = sp.regress("lwage ~ education + experience + exper2 + afam", cps)
ex10_3_infl = influence(ex10_3_cpslog)
ex10_2_cps.summary(), ex10_2_infl, ex10_3_cpslog.summary(), ex10_3_infl
