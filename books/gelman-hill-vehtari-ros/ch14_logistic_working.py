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
# # Chapter 14 — Working with logistic regression
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 14,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch14.do`](stata/ch14.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(switch ~ dist100 + arsenic + dist100:arsenic, family=binomial)` | `sp.logit` | `logit switch dist100 arsenic c.dist100#c.arsenic` |
# | centred inputs `c_dist100`, `c_arsenic`, `c_educ4` | pandas, `sp.logit` | `summarize`, `generate`, `logit` |
# | `log_arsenic` | `np.log` | `ln()` |
#
# **How the book's numbers compare.** Maximum likelihood versions of the
# book's `stan_glm` logistic fits (fit_4 to fit_8a), as in Chapter 13.
#
# **Not covered:** average predictive comparisons computed from posterior
# draws, binned residual plots, LOO comparisons (`loo`: no counterpart),
# the rodents exercise (no data in the repository) and the 1964 NES fit with
# complete separation (`glm` diverges; Stata and StatsPAI drop the
# perfectly predicting variable, so the three fits are not the same model).
#
# Original code for this chapter:
# [`arsenic_logistic_building.Rmd`](original/Arsenic/arsenic_logistic_building.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

from ros_data import read

wells = read("wells")
wells["log_arsenic"] = np.log(wells["arsenic"])
for v in ("dist100", "arsenic", "educ4", "log_arsenic"):
    wells[f"c_{v}"] = wells[v] - wells[v].mean()

# %% [markdown]
# Interaction of distance and arsenic, raw and centred (fit_4, fit_5).

# %%
sec14_1_wells_inter = sp.logit("switch ~ dist100 + arsenic + dist100:arsenic", data=wells)
sec14_2_wells_centred = sp.logit("switch ~ c_dist100 + c_arsenic + c_dist100:c_arsenic", data=wells)
sec14_2_wells_centred.summary()

# %% [markdown]
# Adding education and community association (fit_6, fit_7), and the
# centred interactions with education (fit_8).

# %%
sec14_3_wells_educ_assoc = sp.logit("switch ~ dist100 + arsenic + educ4 + assoc", data=wells)
sec14_4_wells_educ = sp.logit("switch ~ dist100 + arsenic + educ4", data=wells)
sec14_5_wells_educ_inter = sp.logit("switch ~ c_dist100 + c_arsenic + c_educ4 + c_dist100:c_educ4"
                                    " + c_arsenic:c_educ4", data=wells)
sec14_5_wells_educ_inter.summary()

# %% [markdown]
# Log arsenic (fit_3a, fit_4a, fit_8a).

# %%
sec14_6_wells_log = sp.logit("switch ~ dist100 + log_arsenic", data=wells)
sec14_7_wells_log_inter = sp.logit("switch ~ dist100 + log_arsenic + dist100:log_arsenic", data=wells)
sec14_8_wells_log_educ = sp.logit("switch ~ c_dist100 + c_log_arsenic + c_educ4 + c_dist100:c_educ4"
                                  " + c_log_arsenic:c_educ4", data=wells)
sec14_8_wells_log_educ.summary()
