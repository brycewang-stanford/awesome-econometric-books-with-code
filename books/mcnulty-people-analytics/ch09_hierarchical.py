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
# # Chapter 9 — Modeling explicit and latent hierarchy in data
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 9, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# Data: `speed_dating` (8,378 speed dates by 551 people, `iid`). R's
# `glm` and `glmer` drop rows with a missing model variable, which
# leaves 7,789 dates by 541 people.
#
# | Book's code (R) | StatsPAI | Stata |
# |---|---|---|
# | `glm(dec ~ agediff + samerace + attr + intel + prob, binomial)` | `sp.logit(...)` | `logit dec agediff samerace attr intel prob` |
# | `lme4::glmer(dec ~ ... + (1 \| iid), binomial)` (Laplace) | `sp.melogit(d, "dec", [...], group="iid", nAGQ=1)` | `melogit dec ... \|\| iid:, intmethod(laplace)` |
#
# | `lavaan::cfa(measurement_model, data = politics_survey)`, `fitmeasures()` | `sp.path_analysis(model, data)` (lavaan syntax), `.fit` | `sem (Pol -> Pol1 Pol2 Pol3) ...`, `estat gof, stats(all)` |
# | `lavaan::sem(full_sem, data = politics_survey)` | `sp.path_analysis(full_sem, data)` | `sem (...) (Overall <- Pol ... Eco)` |
#
# The latent-variable models are maximum likelihood with the first
# loading of each factor fixed at 1, in lavaan, StatsPAI and Stata alike.
# The `pymer4` Python aside fits the same random-intercept model as
# `glmer`.
#
# Original code for this chapter:
# [`hierarchical_data.qmd`, lines 70–505](original/hierarchical_data.qmd#L70-L505)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd

import statspai as sp
from hrpa_data import read
from mpfit import Fit, scalars, table

x = ["agediff", "samerace", "attr", "intel", "prob"]
speed_dating = read("speed_dating").dropna(subset=["dec"] + x).reset_index(drop=True)
print(len(speed_dating), speed_dating.iid.nunique())


def mixed(res):
    """Fixed effects and the random-intercept variance of an `sp.melogit` result."""
    print(res.summary())
    fixed = Fit(res.params.rename({"_cons": "Intercept"}), res.bse.rename({"_cons": "Intercept"}), res.n_obs)
    var = table({"var_iid": res.variance_components["var(_cons)"]},
                {"var_iid": res.variance_components_se["var(_cons)"]})
    return fixed, var


# %% [markdown]
# ## A logistic model that ignores the people
#
# ```r
# model <- glm(dec ~ agediff + samerace + attr + intel + prob, data = speed_dating, family = "binomial")
# ```

# %%
ex9_1 = sp.logit("dec ~ agediff + samerace + attr + intel + prob", data=speed_dating)
print(ex9_1.summary())

# %% [markdown]
# ## A random intercept for each person
#
# ```r
# iid_intercept_model <- lme4::glmer(dec ~ agediff + samerace + attr + intel + prob + (1 | iid),
#                                    data = speed_dating, family = "binomial")
# ```
#
# `glmer` uses the Laplace approximation (`nAGQ = 1`), as does
# `sp.melogit(nAGQ=1)` and Stata's `intmethod(laplace)`.

# %%
ex9_2, ex9_2_var = mixed(sp.melogit(speed_dating, "dec", x, group="iid", nAGQ=1))
ex9_2_var

# %% [markdown]
# ## The same two models on three people
#
# ```r
# model <- glm(dec ~ attr + prob, data = speed_dating |> filter(iid %in% c(252, 254, 256)),
#              family = "binomial")
# iid_intercept_model <- lme4::glmer(dec ~ attr + prob + (1 | iid), data = ..., family = "binomial")
# ```

# %%
three = speed_dating[speed_dating.iid.isin([252, 254, 256])].reset_index(drop=True)
ex9_3 = sp.logit("dec ~ attr + prob", data=three)
ex9_3_mixed, ex9_3_mixed_var = mixed(sp.melogit(three, "dec", ["attr", "prob"], group="iid", nAGQ=1))
print(ex9_3.params, ex9_3_mixed, ex9_3_mixed_var, sep="\n")

# %% [markdown]
# ## Confirmatory factor analysis of the politics survey
#
# ```r
# measurement_model <- "
# Pol =~ Pol1 + Pol2 + Pol3
# Hab =~ Hab1 + Hab2 + Hab3
# Loc =~ Loc1 + Loc2 + Loc3
# Env =~ Env1 + Env2
# Int =~ Int1 + Int2
# Pers =~ Pers1 + Pers2 + Pers3
# Nat =~ Nat1 + Nat2 + Nat3
# Eco =~ Eco1 + Eco2
# "
# cfa_model <- lavaan::cfa(model = measurement_model, data = politics_survey)
# lavaan::fitmeasures(cfa_model)[c("cfi", "tli", "rmsea", "srmr")]
# ```
#
# Each example holds the χ² test against the saturated model and the
# four fit indices the book reads. lavaan divides the RMSEA by N, Stata by
# N − 1, so Stata's is larger by √(N/(N − 1)) = 1.000237;
# `rmsea_divisor="n-1"` gives Stata's (the default is lavaan's).

# %%
politics_survey = read("politics_survey")


def fit_measures(res):
    f = res.fit
    return scalars(chisq=f["chisq"], df=f["df"], cfi=f["cfi"], tli=f["tli"], rmsea=f["rmsea"], srmr=f["srmr"])


measurement_model = """
Pol =~ Pol1 + Pol2 + Pol3
Hab =~ Hab1 + Hab2 + Hab3
Loc =~ Loc1 + Loc2 + Loc3
Env =~ Env1 + Env2
Int =~ Int1 + Int2
Pers =~ Pers1 + Pers2 + Pers3
Nat =~ Nat1 + Nat2 + Nat3
Eco =~ Eco1 + Eco2
"""
ex9_4 = fit_measures(sp.path_analysis(measurement_model, data=politics_survey, rmsea_divisor="n-1"))
ex9_4

# %% [markdown]
# ## The revised measurement model, without four weak items
#
# ```r
# meas_mod_revised <- "Pol =~ Pol1 + Pol2; Hab =~ Hab1 + Hab2 + Hab3; Loc =~ Loc2 + Loc3; ..."
# cfa_meas_mod_rev <- lavaan::cfa(model = meas_mod_revised, data = politics_survey)
# ```

# %%
revised = """
Pol =~ Pol1 + Pol2
Hab =~ Hab1 + Hab2 + Hab3
Loc =~ Loc2 + Loc3
Env =~ Env1 + Env2
Int =~ Int1 + Int2
Pers =~ Pers2 + Pers3
Nat =~ Nat1 + Nat2
Eco =~ Eco1 + Eco2
"""
ex9_5 = fit_measures(sp.path_analysis(revised, data=politics_survey, rmsea_divisor="n-1"))
ex9_5

# %% [markdown]
# ## The full structural equation model
#
# ```r
# full_sem <- "<revised measurement model>
# Overall ~ Pol + Hab + Loc + Env + Int + Pers + Nat + Eco"
# full_model <- lavaan::sem(model = full_sem, data = politics_survey)
# lavaan::summary(full_model, standardized = TRUE)
# ```
#
# `ex9_6` holds the fit measures and `ex9_6_paths` the eight structural
# coefficients with their standard errors, from the expected information
# matrix as in lavaan (`vce(eim)` in Stata).

# %%
full = sp.path_analysis(revised + "Overall ~ Pol + Hab + Loc + Env + Int + Pers + Nat + Eco", data=politics_survey,
                        rmsea_divisor="n-1")
ex9_6 = fit_measures(full)
p = full.params
p = p[(p.lhs == "Overall") & (p.op == "~")].set_index("rhs")
print(p.round(4).to_string())
ex9_6_paths = table(p["est"].to_dict(), p["se"].to_dict())
ex9_6_paths

# %%
PARITY_NOTES = {
    "ex9_6": "Stata's sem run with ltolerance(1e-15) tolerance(1e-12) nrtolerance(1e-12)",
    "ex9_6_paths": "Stata's sem run with ltolerance(1e-15) tolerance(1e-12) nrtolerance(1e-12); with ltolerance(1e-12) "
                   "tolerance(1e-10) nrtolerance(1e-7) the Eco path is 0.00175946 instead of 0.00175925",
}
