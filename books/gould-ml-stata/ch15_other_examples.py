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
# # Other examples — Cox model, random-effects regression and SUR
#
# Pitblado, Poi and Gould, *Maximum Likelihood Estimation with Stata*
# (5th ed., 2024), the closing chapter of worked examples, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch15.do`](stata/ch15.do), which runs the book's
# estimation commands `mycox`, `myrereg` and `mysureg` (each a `d0`, `d2` or
# `lf0` likelihood evaluator wrapped in an ado-file) and checks each against
# Stata's built-in command.
#
# | Book (Stata) | Built-in Stata | StatsPAI |
# |---|---|---|
# | `mycox studytime i.drug age, failure(died)` | `stcox i.drug age, breslow nohr` | `sp.cox(..., ties="breslow", hazard_ratio=False)` |
# | `myrereg lnC lnQ lnPF lf, panel(i)` | `xtreg lnC lnQ lnPF lf, mle` | `sp.panel(..., method="mle")` |
# | `mysureg (iGM fGM cGM) ... (iUS fUS cUS)` | `sureg (...), isure` | `sp.sureg({...}, method="iterative")` |
#
# **Cox ties.** `mycox2_d0` is the Breslow partial likelihood; `sp.cox`
# defaults to Efron's, so `ties="breslow"` is set.
#
# **Random-effects variance components.** `myrereg` estimates ln σᵤ and
# ln σₑ; the do-file exports σᵤ and σₑ, which `sp.panel(method="mle")`
# reports in `model_info`.
#
# **SUR by maximum likelihood.** `mysureg` maximises the multivariate normal
# likelihood; at its maximum the coefficients and Σ (divisor N = 20) are
# those of iterated FGLS (`sureg, isure`, `sp.sureg(method="iterative")`),
# which the do-file checks to 1e-5. The standard errors are not:
# `mysureg` reports the observed information of the full likelihood, in
# which β and Σ are not orthogonal away from their expectation, while
# `sureg, isure` and `sp.sureg` report the GLS variance
# (X′(Σ̂⁻¹ ⊗ I)X)⁻¹ at the final Σ̂ (they agree with each other; `mysureg`'s
# are up to 21% larger here, e.g. 0.0210 against 0.0202 for fGM). The
# comparison is therefore with `sureg, isure`: the five equations'
# coefficients, and six elements of Σ (no standard errors for Σ).
#
# **Which variables** (the airline cost function; all five Grunfeld firms)
# follow the data sets the book ships for these examples, Greene's tables
# F7.1 and F13.1; the book's text, not its files, names the exact calls.
#
# **Not covered.** The heteroskedastic random-effects variant
# (`myrereghet_d0`): StatsPAI's random-effects ML has no model for the
# variance. The survey-data chapter (`svy:` with these commands): the
# book's files have no survey data set for it.
#
# Original code:
# [`mycox.ado`](original/mycox.ado), [`mycox2_d0.ado`](original/mycox2_d0.ado),
# [`myrereg.ado`](original/myrereg.ado), [`myrereg2_d2.ado`](original/myrereg2_d2.ado),
# [`mysureg.ado`](original/mysureg.ado), [`mysureg_lf0.ado`](original/mysureg_lf0.ado),
# [`mysuregc_d2.ado`](original/mysuregc_d2.ado)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from ml5_data import read
from mlfit import scalars, table

# %% [markdown]
# ## The Cox proportional hazards model
#
# ```stata
# mycox studytime i.drug age, failure(died)
# ```

# %%
cancer = read("cancer")
cancer["drug2"] = (cancer["drug"] == 2).astype(float)
cancer["drug3"] = (cancer["drug"] == 3).astype(float)
ex15_1_cox = sp.cox("studytime ~ drug2 + drug3 + age", data=cancer, event="died",
                    ties="breslow", hazard_ratio=False)
print(ex15_1_cox.summary())

# %% [markdown]
# ## Random-effects linear regression by maximum likelihood
#
# ```stata
# use tablef7-1
# myrereg lnC lnQ lnPF lf, panel(i)
# ```

# %%
air = read("tablef7-1")
ex15_2_rereg = sp.panel(air, "lnC ~ lnQ + lnPF + lf", entity="i", time="t", method="mle")
ex15_2_sigma_u = ex15_2_rereg.model_info["sigma_u"]
ex15_2_sigma_e = ex15_2_rereg.model_info["sigma_e"]
print(ex15_2_rereg.summary())
print(f"sigma_u = {ex15_2_sigma_u:.6f}, sigma_e = {ex15_2_sigma_e:.6f}")

# %% [markdown]
# ## Seemingly unrelated regression by maximum likelihood
#
# ```stata
# use tablef13-1wide
# mysureg (iGM fGM cGM) (iCH fCH cCH) (iGE fGE cGE) (iWE fWE cWE) (iUS fUS cUS)
# sureg (iGM fGM cGM) (iCH fCH cCH) (iGE fGE cGE) (iWE fWE cWE) (iUS fUS cUS), isure
# ```

# %%
grunfeld = read("tablef13-1wide")
firms = ["GM", "CH", "GE", "WE", "US"]
sur = sp.sureg({f: (f"i{f}", [f"f{f}", f"c{f}"]) for f in firms}, data=grunfeld,
               method="iterative", tol=1e-12, maxiter=1000)
print(sur.summary())


def stata_name(term: str) -> str:
    firm, var = term.split(":")
    if var in ("Intercept", "const"):  # StatsPAI 1.48.0 calls the constant Intercept
        var = "_cons"
    return f"i{firm}_{var}"


ex15_3_sureg = table({stata_name(k): v for k, v in sur.params.items()},
                     {stata_name(k): v for k, v in sur.std_errors.items()}, nobs=sur.n_obs)
S = np.asarray(sur.sigma)
ex15_3_sigma = scalars(s11=S[0, 0], s21=S[1, 0], s22=S[1, 1], s33=S[2, 2], s54=S[4, 3], s55=S[4, 4])
print(ex15_3_sigma)
