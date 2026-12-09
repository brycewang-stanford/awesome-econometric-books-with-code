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
# # Chapter 6 — Serial correlation: forward exchange rates as optimal predictors
#
# Hayashi, *Econometrics* (2000), Section 6.8 (weekly spot and 30-day
# forward rates of the yen, the Deutsche mark and the pound against the
# dollar, January 1975 – December 1989), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R (hayashir vignette) / Stata | StatsPAI |
# |---|---|
# | `Acf(x, lag.max = 40)` / `corrgram x, lags(40)` | `sp.corrgram(x, lags=40)` |
# | `newey y x, lag(4)` | `sp.regress("y ~ x", robust="hac", hac_lags=4, hac_small=True)` |
# | `linearHypothesis(m, c(...), vcov = ...)` / `test (_cons = 0) (x = 1)` | `sp.test(m, ["Intercept = 0", "x = 1"])` |
# | truncated-kernel $\hat S$ with 4 lags (Mata) | `sp.regress(..., robust="hac", hac_kernel="truncated", hac_lags=4)` |
#
# **Variables.** $s$, $f$ and $s30$ are 100 times the logs of the spot
# rate, the 30-day forward rate and the spot rate 30 days later (so the
# differences are in percent). Under the null the forecast error
# $s30 - f$ of weekly data on a 30-day horizon is MA(4), so Hayashi
# estimates $S$ with the truncated kernel and 4 lags: StatsPAI 1.48.0's
# `sp.regress(robust="hac", hac_kernel="truncated", hac_lags=4)` (no
# small-sample factor). The Bartlett (Newey–West) standard errors are shown
# for all three currencies as well.
#
# The vignette's `vcovHAC(m, lag = 4, prewhite = FALSE)` ignores `lag`
# (it is not an argument of `vcovHAC`) and uses the quadratic-spectral
# kernel with Andrews' bandwidth; StatsPAI 1.48.0 has it as
# `sp.regress(robust="hac", hac_kernel="qs", hac_bandwidth="andrews",
# hac_small=True)` (`sec6_8_vig_qs`; Stata: `qshac.ado`, Mata). The
# vignette's plain OLS regression in levels is kept as `sec6_8_vig`.
# The plots (Figures 6.1, 6.3–6.5) are not compared.
#
# Original code for this chapter:
# [`chapter-06.Rmd`](original/vignettes/chapter-06.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

from hy_data import read
from hyfit import acf_q, summ


def prep(name):
    x = read(name)
    x["s"] = 100 * np.log(x["spot_rate"])
    x["f"] = 100 * np.log(x["forward_30"])
    x["s30"] = 100 * np.log(x["spot_30"])
    x["err"] = x["s30"] - x["f"]
    x["ds"] = x["s30"] - x["s"]
    x["fp"] = x["f"] - x["s"]
    return x


yen, dm, pound = prep("yen"), prep("dm"), prep("pound")

# %% [markdown]
# ## The forecast error $s30 - f$, the realized change and the forward premium
# Stata: `summarize err ds fp`

# %%
sec6_8_summ_yen = summ(yen, ["err", "ds", "fp"])
sec6_8_summ_dm = summ(dm, ["err", "ds", "fp"])
sec6_8_summ_pound = summ(pound, ["err", "ds", "fp"])
sec6_8_summ_yen

# %% [markdown]
# ## Figure 6.2 — correlogram of $s30 - f$, yen/dollar
# The autocorrelations die out after lag 4, as the MA(4) structure implies.
# Stata: `corrgram err, lags(40)`

# %%
sec6_8_acf = acf_q(yen["err"], 40, q=False)
sec6_8_acf.params.head(8)

# %% [markdown]
# ## Table 6.2 — regression tests of market efficiency
# $s30 - s = \beta_0 + \beta_1 (f - s) + \varepsilon$, Newey–West standard
# errors with 4 lags, and the Wald test of $\beta_0 = 0, \beta_1 = 1$.
# Stata: `tsset week`; `newey ds fp, lag(4)`; `test (_cons = 0) (fp = 1)`

# %%
fits, walds = {}, {}
for name, x in (("yen", yen), ("dm", dm), ("pound", pound)):
    fits[name] = sp.regress("ds ~ fp", data=x, robust="hac", hac_lags=4, hac_small=True)
    walds[name] = sp.test(fits[name], ["Intercept = 0", "fp = 1"])
sec6_8_yen, sec6_8_dm, sec6_8_pound = fits["yen"], fits["dm"], fits["pound"]
sec6_8_yen_wald, sec6_8_dm_wald, sec6_8_pound_wald = walds["yen"], walds["dm"], walds["pound"]
print(sec6_8_yen.summary())

# %% [markdown]
# ## Hayashi's estimator: the truncated kernel with 4 lags
# $\widehat{\operatorname{Var}}(\hat\beta) = S_{xx}^{-1} \hat S S_{xx}^{-1}/n$ with
# $\hat S = \hat\Gamma_0 + \sum_{j=1}^{4} (\hat\Gamma_j + \hat\Gamma_j')$,
# $\hat\Gamma_j = \frac1n \sum_t g_t g_{t-j}'$, $g_t = x_t e_t$.
# Stata: Mata, the same formula

# %%
def truncated(x):
    return sp.regress("ds ~ fp", data=x, robust="hac", hac_kernel="truncated", hac_lags=4)


sec6_8_yen_trunc = truncated(yen)
sec6_8_dm_trunc = truncated(dm)
sec6_8_pound_trunc = truncated(pound)
sec6_8_yen_trunc

# %% [markdown]
# ## The vignette's regression in levels (yen)
# Stata: `regress dlev flev`

# %%
yen["dlev"] = yen["spot_30"] - yen["spot_rate"]
yen["flev"] = yen["forward_30"] - yen["spot_rate"]
sec6_8_vig = sp.regress("dlev ~ flev", data=yen)

# %% [markdown]
# The vignette's `coeftest(m, vcov = vcovHAC(m, lag = 4, prewhite = FALSE))`:
# the quadratic-spectral kernel with Andrews' AR(1) bandwidth and the factor
# n/(n − k).
# Stata: `regress dlev flev`, then `qshac` (Mata)

# %%
sec6_8_vig_qs = sp.regress("dlev ~ flev", data=yen, robust="hac", hac_kernel="qs",
                           hac_bandwidth="andrews", hac_small=True)
sec6_8_vig_qs.std_errors
