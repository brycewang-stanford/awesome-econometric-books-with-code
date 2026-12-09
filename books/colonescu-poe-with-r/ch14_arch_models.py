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
# # Chapter 14 — Time-Varying Volatility and ARCH Models
#
# Colonescu, *Principles of Econometrics with R*, Chapter 14, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch14.do`](stata/ch14.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `FinTS::ArchTest(r, lags=1)` | `sp.estat(ols, "archlm", lags=1)` | `estat archlm` |
# | `tseries::garch(r, c(0, 1))` (no mean) | `sp.garch(r, p=0, q=1, mean=False, vce="opg")` | `arch r, arch(1) noconstant` |
# | `rugarch` sGARCH(1,1) | `sp.garch(r, p=1, q=1, vce="opg")` | `arch r, arch(1) garch(1)` |
#
# The packages start the variance recursion differently (`tseries`
# from the sample mean of the squares, `rugarch` from the unconditional
# variance for the first observations, Stata from `mean(ε²)` before the
# sample), so the book's estimates differ from these in the third
# digit; StatsPAI follows Stata (`presample="stata"`, the default; `"rugarch"`
# is also available).
#
# **What is not compared.** The book fits the GARCH models with Student-t
# errors (`distribution.model="std"`). For these returns the degrees of
# freedom run off to infinity: `rugarch` stops at its bound of 100,
# StatsPAI at about 3 million, and Stata's `arch, distribution(t)` does
# not converge. The Gaussian GARCH(1,1), the limit of that model, is
# compared instead. The threshold GARCH (`fGARCH`/`TGARCH`, Zakoian's
# model for the conditional standard deviation; `sp.garch(model="tgarch")`)
# and the APARCH-in-mean model (`sp.garch(model="aparch", in_mean=True)`)
# are fitted but not compared either: their t degrees of freedom run off
# too, and Stata has no reference. Its power-ARCH models (`arch, aparch()
# pgarch()`, with the power held at 1 for Zakoian's model) report a log
# likelihood that is not the sum of the normal log densities at their own
# predicted variances (−731.3154 against −731.3582 for the Gaussian
# TGARCH, whose maximum in `sp.garch` is −731.3579).
#
# Stata's `arch` stops short of the maximum with its default tolerances;
# the do-file sets `ltolerance(1e-12) nrtolerance(1e-12)`.
#
# Original code for this chapter:
# [`ch14_time-varying-volatility-and-arch-models.R`](original/ch14_time-varying-volatility-and-arch-models.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from rp_data import read_data
from rpfit import Fit, scalars

byd = read_data("byd")
r = byd.r.to_numpy()

# %% [markdown]
# ## 14.1 The ARCH model
#
# The mean equation `r ~ 1`, the regression of the squared residuals on
# their lag, the LM statistic `(T - q) R²` and its critical value, and
# `ArchTest`.

# %%
sec14_1_mean = sp.regress("r ~ 1", data=byd)
e2 = pd.DataFrame({"ehatsq": np.asarray(sec14_1_mean.residuals()) ** 2})
e2["L1"] = e2.ehatsq.shift(1)
sec14_1_arch = sp.regress("ehatsq ~ L1", data=e2)
sec14_1_lm = scalars(LM=(len(byd) - 1) * sec14_1_arch.r2, Chicr=stats.chi2.ppf(0.95, 1))
sec14_1_archtest = sp.estat(sec14_1_mean, "archlm", lags=1, print_results=False)
print(sec14_1_lm.params, sec14_1_archtest["statistic"])

# %% [markdown]
# The ARCH(1) model without a mean, `garch(rTS, c(0, 1))`.

# %%
a1 = sp.garch(r, p=0, q=1, mean=False, vce="opg")
sec14_1_garch01 = Fit(pd.Series({"alpha1": a1.params["alpha[1]"], "omega": a1.params["omega"]}),
                      pd.Series({"alpha1": a1.std_errors["alpha[1]"], "omega": a1.std_errors["omega"]}))
sec14_1_garch01_ll = a1.log_likelihood
print(a1.summary())

# %% [markdown]
# ## 14.2 The GARCH model
#
# GARCH(1,1) with a constant mean (Gaussian errors; see above).

# %%
g = sp.garch(r, p=1, q=1, vce="opg")
names = {"mu": "mu", "alpha[1]": "alpha1", "beta[1]": "beta1", "omega": "omega"}
sec14_2_garch = Fit(pd.Series({v: g.params[k] for k, v in names.items()}),
                    pd.Series({v: g.std_errors[k] for k, v in names.items()}))
sec14_2_garch_ll = g.log_likelihood
print(g.summary())

# %% [markdown]
# For reference, the book's Student-t version (not compared with Stata):

# %%
garch_t = sp.garch(r, p=1, q=1, dist="t", vce="opg")
print(garch_t.params)

# %% [markdown]
# The book's threshold GARCH and APARCH-in-mean models, both with Student-t
# errors (shown, not compared; see the top of the chapter). `presample=
# "rugarch"` starts the recursion as rugarch does; `in_mean=True` puts the
# conditional variance in the mean (`archm=TRUE, archpow=2`).
#
# ```r
# garchMod <- ugarchspec(variance.model=list(model="fGARCH", garchOrder=c(1,1), submodel="TGARCH"),
#            mean.model=list(armaOrder=c(0,0)), distribution.model="std")
# garchMod <- ugarchspec(variance.model=list(model="fGARCH", garchOrder=c(1,1), submodel="APARCH"),
#            mean.model=list(armaOrder=c(0,0), include.mean=TRUE, archm=TRUE, archpow=2),
#            distribution.model="std")
# ```

# %%
tgarch_t = sp.garch(r, model="tgarch", dist="t", vce="oim", presample="rugarch")
print(tgarch_t.params)
aparchm_t = sp.garch(r, model="aparch", in_mean=True, dist="t", vce="oim", presample="rugarch")
print(aparchm_t.params)
