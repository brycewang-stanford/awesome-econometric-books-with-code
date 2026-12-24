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
# # Chapter 5 — Analysis of non-Gaussian time series
#
# Tsay and Chen, *Nonlinear Time Series Analysis* (2018), Chapter 5
# (`rcommands_ch5.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `garchFit(~garch(1,1), data=spy)` (fGarch) | `sp.garch(100*spy)` | `arch y, arch(1) garch(1)` |
# | `garchFit(..., cond.dist="std")` | `sp.garch(100*spy, dist="t")` | `arch y, arch(1) garch(1) distribution(t)` |
# | `ugarchfit(eGARCH)` (rugarch) | `sp.garch(100*spy, model="egarch")` | `arch y, earch(1) egarch(1)` |
#
# The returns are multiplied by 100 (percent): with returns of order 1e-2
# the variance intercept is of order 1e-6 and both optimisers lose
# accuracy. The estimates scale back exactly (mu by 1/100, omega by
# 1/10000); the log likelihood shifts by n log 100.
#
# **How the numbers compare with the book's.** The posted `SPY0717.txt`
# is not quite the series the book used: fGarch on it gives mu = 6.04e-4
# where the book reports 6.842e-4; the other estimates are close to the
# book's. The book's EGARCH uses rugarch's form with a skew-t distribution;
# the EGARCH here is Stata's form (Nelson's, with the |z| - E|z| term) with
# normal errors, which StatsPAI and Stata share.
#
# **Not covered.** The GLARMA negative-binomial model of the `Asthma` data
# (an R data set; no GLARMA in StatsPAI or Stata); the autoregressive
# conditional mean (ACM) models of trade counts (`ACMx`, no counterpart);
# the skew-t GARCH, its leverage form (fGarch `leverage=T`) and rugarch's
# skew-t EGARCH: StatsPAI 1.48.0 fits them (`sp.garch(dist="skewt")`,
# `model="aparch"`), but Stata's `arch` has no skewed t distribution, so
# there is no reference; the functional time series of electricity demand
# (`fds`, an R data set). Plots.
#
# Original code for this chapter:
# [`rcommands_ch5.txt`](original/rcommands_ch5.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from nts_data import read
from ntsfit import arch_fit

y = 100 * read("SPY0717").rtn.to_numpy()

PARITY_NOTES = {
    "ex5_4_egarch": "Stata's iterations stop at log likelihood -3599.9331795; StatsPAI reaches -3599.9331788, "
                    "which Stata's own likelihood gives at StatsPAI's estimates, so the estimates differ by up "
                    "to 1.8e-3 (variance constant .001819 against .001822). The standard errors of mu and of "
                    "the variance constant differ by up to 18% (StatsPAI .0155 and .0035, Stata .0190 and "
                    ".0040; Stata at StatsPAI's estimates .0182 and .0039): the |z| term puts kinks in the "
                    "likelihood near mu. Stata's numerical Hessian steps across them, so it depends on the step; "
                    "StatsPAI differentiates with the sign of each shock held fixed (hessian='numeric', a central "
                    "difference with a small step, gives the same .0155)",
}

# %% [markdown]
# ## 5.4 GARCH(1,1) with normal errors
#
# ```r
# m1 <- garchFit(~garch(1,1), data=spy, trace=F)
# ```

# %%
g1 = sp.garch(y, vce="oim")
ex5_4_garch_norm = arch_fit(g1)
ex5_4_garch_norm_ll = float(g1.log_likelihood)
print(ex5_4_garch_norm, ex5_4_garch_norm_ll, sep="\n")

# %% [markdown]
# ## 5.4 GARCH(1,1) with Student-t errors
#
# ```r
# m2 <- garchFit(~garch(1,1), data=spy, cond.dist="std", trace=F)
# ```

# %%
g2 = sp.garch(y, dist="t", vce="oim")
ex5_4_garch_t = arch_fit(g2)
ex5_4_garch_t_ll = float(g2.log_likelihood)
print(ex5_4_garch_t, ex5_4_garch_t_ll, sep="\n")

# %% [markdown]
# ## 5.4 EGARCH(1,1)
#
# ```r
# spec4 <- ugarchspec(variance.model=list(model="eGARCH"), ...)
# m6 <- ugarchfit(data=spy, spec=spec4)
# ```

# %%
g3 = sp.garch(y, model="egarch", vce="oim")
ex5_4_egarch = arch_fit(g3)
ex5_4_egarch_ll = float(g3.log_likelihood)
print(ex5_4_egarch, ex5_4_egarch_ll, sep="\n")
