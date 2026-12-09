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
# # Chapter 7 — Estimation of a dynamic model
#
# Croissant and Millo, *Panel Data Econometrics with R*, Chapter 7, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch07.do`](stata/ch07.do). Code from `?DemocracyIncome`
# and `?DemocracyIncome25`: does income cause democracy (Acemoglu et al.)?
# 211 countries, eleven five-year periods 1950–2004; the estimation sample
# is `sample == 1`.
#
# | R (`plm`) | StatsPAI | Stata |
# |---|---|---|
# | `plm(effect = "time")`, `"twoways"` | `sp.feols("y ~ x \| year")`, `"\| country + year"` | `areg`, `xtreg ... i.year, fe` |
# | `plm(diff(y) ~ lag(diff(y)) ... \| lag(y, 2) ..., model = "pooling")` | `sp.iv` | `ivregress 2sls, small` |
# | `pgmm(..., model = "onestep"/"twosteps")` | `sp.xtabond(time_dummies=True, twostep=)` | `xtabond2 ..., noleveleq robust [twostep]` |
# | `pgmm(..., transformation = "ld")` | `sp.xtabond(method="system")` | `xtabond2 ..., robust twostep` |
# | `vcov(diff2)`, `vcovHC(diff2)` | `robust=False`, `True` (Windmeijer) | without / with `robust` |
# | `mtest(order = 2)`, `sargan()` | `model_info["ar2_z"]`, `["hansen_stat"]` | `e(ar2)`, `e(hansen)` |
#
# **Two versions of the GMM models.** `pgmm` instruments the lagged income
# with the single column `lag(income, 2)` (an "IV-style" instrument), and it
# takes the lags from the whole panel before keeping `sample == 1`, so the
# instruments reach into periods outside the estimation sample. The main
# models below are simpler: lagged income is an endogenous regressor with
# `income` lagged twice as a GMM-style instrument (one column per period,
# `xtabond2 ..., gmm(income, lag(2 2))`), on the `sample == 1` rows only.
# Stata runs the same models, so the comparison is exact; they are not the
# book's (0.505 and −0.090 for the one-step difference GMM). The book's
# difference GMM is fitted as well, with `sp.xtabond(iv_instruments=,
# instrumented=, sample=)`; see Example 7-5.
#
# Original code for this chapter: [`Ch7.R`](original/Codes/Ch7.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data
from cmfit import Fit, scalars, subset

di = read_data("DemocracyIncome")
di["t"] = di.year.rank(method="dense").astype(int)        # "1950-1954" ... -> 1 ... 11
di["cid"] = di.country.astype("category").cat.codes + 1
di = di.sort_values(["cid", "t"]).reset_index(drop=True)
g = di.groupby("cid")
di["Ldem"], di["Linc"] = g.democracy.shift(1), g.income.shift(1)
di["L2dem"], di["L2inc"] = g.democracy.shift(2), g.income.shift(2)
di["ddem"] = di.democracy - di.Ldem
di["Lddem"], di["Ldinc"] = di.Ldem - di.L2dem, di.Linc - di.L2inc
est = di[di["sample"] == 1].copy()


def gmm(r, k=2, n=None):
    """The first k coefficients of an sp.xtabond fit (lagged democracy, lagged income)."""
    d = r.detail.iloc[:k]
    names = ["Ldem", "Linc"][:k]
    return Fit(pd.Series(d.coefficient.to_numpy(), index=names),
               pd.Series(d.se.to_numpy(), index=names), r.model_info["n_obs"] if n is None else n)


def tests(r):
    mi = r.model_info
    return scalars(ar2=mi["ar2_z"], hansen=mi["hansen_stat"], hansen_df=mi["hansen_df"])

# %% [markdown]
# ## Examples 7-2 and 7-3 — OLS with time effects and the within estimator
#
# Lags taken from the whole panel, then the `sample == 1` rows (as `plm`
# does): these are the book's numbers.

# %%
ex7_2_time = sp.feols("democracy ~ Ldem + Linc | t", data=est)
ex7_3_twoways = sp.feols("democracy ~ Ldem + Linc | cid + t", data=est, fixef_rm="none")  # keep singletons, as plm
print(pd.DataFrame({"time": ex7_2_time.params, "twoways": ex7_3_twoways.params}))

# %% [markdown]
# ## Example 7-4 — Anderson and Hsiao
#
# The first-differenced equation with time dummies, the lagged differences
# instrumented by the levels lagged twice. The book writes the full set of
# period dummies without an intercept (`year - 1`), as here; the do-file
# writes the same model with an intercept and one dummy less.

# %%
ah = sp.iv("ddem ~ C(t) - 1 + (Lddem + Ldinc ~ L2dem + L2inc)", data=est)
ex7_4_ahsiao = subset(ah, ["Lddem", "Ldinc"], ah.nobs)
print(ex7_4_ahsiao.params, ex7_4_ahsiao.std_errors)

# %% [markdown]
# ## Examples 7-5, 7-8, 7-9, 7-10 — Difference GMM
#
# One-step and two-step; Windmeijer-corrected and conventional two-step
# standard errors; the Arellano–Bond test for second-order autocorrelation
# and the Hansen test of the overidentifying restrictions.

# %%
d1 = est[["cid", "t", "democracy", "income"]]
KW = dict(y="democracy", id="cid", time="t", time_dummies=True,
          endogenous=["L.income"], endogenous_lags=(2, 2))
diff1 = sp.xtabond(d1, **KW)
diff2 = sp.xtabond(d1, twostep=True, **KW)
diff2_conv = sp.xtabond(d1, twostep=True, robust=False, **KW)
ex7_5_diff1 = gmm(diff1)
ex7_5_diff2 = gmm(diff2)
ex7_8_diff2_conventional = gmm(diff2_conv)
ex7_10_diff2_tests = tests(diff2)
print(pd.DataFrame({"onestep": ex7_5_diff1.params, "twostep": ex7_5_diff2.params,
                    "se_windmeijer": ex7_5_diff2.std_errors,
                    "se_conventional": ex7_8_diff2_conventional.std_errors}))
print(ex7_10_diff2_tests.params)

# %% [markdown]
# The book's model: `lag(income, 2)` as one IV-style instrument
# (`iv_instruments=["L2.income"]`, with `L.income` instrumented by it
# alone) and the lags taken from the whole panel (`sample="sample"`).
# `xtabond2 ... if sample == 1, iv(L2.income)` drops an equation whose
# instrument is unobserved (`iv_missing="drop"`, compared); `pgmm` sets the
# instrument to zero and keeps it (`iv_missing="zero"`), which gives the
# book's 0.505 and −0.090 and has no Stata counterpart (printed only).

# %%
dfull = di[["cid", "t", "democracy", "income", "sample"]]
KWB = dict(y="democracy", id="cid", time="t", time_dummies=True, instrumented=["L.income"],
           iv_instruments=["L2.income"], sample="sample")
book1 = sp.xtabond(dfull, **KWB)
book2 = sp.xtabond(dfull, twostep=True, **KWB)
ex7_5_pgmm_diff1 = gmm(book1)
ex7_5_pgmm_diff2 = gmm(book2)
ex7_10_pgmm_diff2_tests = tests(book2)
pgmm1 = sp.xtabond(dfull, iv_missing="zero", **KWB)
pgmm2 = sp.xtabond(dfull, twostep=True, iv_missing="zero", **KWB)
print(pd.DataFrame({"onestep (xtabond2)": ex7_5_pgmm_diff1.params, "twostep (xtabond2)": ex7_5_pgmm_diff2.params,
                    "onestep (pgmm)": gmm(pgmm1).params, "twostep (pgmm)": gmm(pgmm2).params}))

# %% [markdown]
# ## Example 7-7 — System GMM
#
# Two-step system GMM on the whole panel (the book's `sys2` has no subset).
#
# The period dummies of `sp.xtabond(time_dummies=True)` are those of
# periods 3 to 10 as regressors and 3 to 11 as instruments: it leaves out
# period 2, whose differenced equation the lags remove, and with the
# constant one more. In system GMM period 2 still has level equations, and
# `xtabond2 ... yr*, iv(yr*)` keeps its dummy (and drops another one), a
# different model (0.5999 and 0.1115 instead of 0.6142 and 0.1005). The
# do-file states StatsPAI's set explicitly.

# %%
# sp.xtabond's default keeps the first level-period dummy, as xtabond2 does;
# time_dummy_rule="xtdpd" keeps the set the do-file states.
sys2 = sp.xtabond(di[["cid", "t", "democracy", "income"]], method="system", twostep=True,
                  time_dummy_rule="xtdpd", **KW)
ex7_7_sys2 = gmm(sys2, n=sys2.model_info["n_obs_level"])
ex7_9_sys2_tests = tests(sys2)
print(ex7_7_sys2.params, ex7_9_sys2_tests.params, sep="\n")

# %% [markdown]
# ## Examples 7-6 and 7-9 — Every 25 years: instrument proliferation
#
# Five periods, 25 countries. Two-step difference GMM with all lags of
# democracy and income as instruments, with lags 2 to 4 only, and with the
# instruments collapsed; the Hansen test of each.
#
# With all lags there are 35 moment conditions for 25 countries, with lags
# 2 to 4 still 29: the clustered moment covariance that two-step GMM
# inverts has rank at most 25, so it is singular. `pgmm` and `xtabond2`
# invert it anyway (a generalized inverse); `sp.xtabond` refuses
# (`IdentificationFailure`) and recommends the one-step estimator, which is
# what is compared for those two, in both programs. The collapsed set is
# small enough for the two-step estimator. (The book's `subset = sample == 1`
# refers to a variable `DemocracyIncome25` does not have; the whole panel
# is used.)

# %%
d25 = read_data("DemocracyIncome25")
d25["t"] = d25.year.rank(method="dense").astype(int)
d25["cid"] = d25.country.astype("category").cat.codes + 1
K25 = dict(y="democracy", id="cid", time="t", time_dummies=True, endogenous=["L.income"])
try:
    sp.xtabond(d25, endogenous_lags=(2, None), twostep=True, **K25)
except Exception as err:
    print(type(err).__name__, str(err)[:200])
f_all = sp.xtabond(d25, endogenous_lags=(2, None), **K25)
f_lim = sp.xtabond(d25, gmm_lags=(2, 4), endogenous_lags=(2, 4), **K25)
f_coll = sp.xtabond(d25, endogenous_lags=(2, None), collapse=True, twostep=True, **K25)
ex7_6_diff25 = gmm(f_all)
ex7_6_diff25lim = gmm(f_lim)
ex7_6_diff25coll = gmm(f_coll)
ex7_9_hansen25 = scalars(all=f_all.model_info["hansen_stat"], lim=f_lim.model_info["hansen_stat"],
                         coll=f_coll.model_info["hansen_stat"])
print(pd.DataFrame({"all": ex7_6_diff25.params, "lim": ex7_6_diff25lim.params,
                    "coll": ex7_6_diff25coll.params}), ex7_9_hansen25.params, sep="\n")
