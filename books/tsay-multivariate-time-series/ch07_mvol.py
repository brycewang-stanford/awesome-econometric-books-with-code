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
# # Chapter 7 — Multivariate volatility models
#
# Tsay, *Multivariate Time Series Analysis with R and Financial Applications*
# (Wiley, 2014), Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# the R session `rcommands_ch7.txt`. Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# | MTS (R) | StatsPAI | Stata |
# |---|---|---|
# | `MarchTest(at)`: Q(m) of $e_t = a_t'\hat\Sigma^{-1}a_t - k$ | `sp.march_test(at, lags=10)` | Mata for $e_t$, `wntestq e, lags(10)` |
# | `MarchTest(at)`: rank-based test, $Q_k(m)$ of $a_t^2$, robust $Q_k(m)$ | `sp.march_test(at, lags=10)` | Mata (`stata/pmq.ado`): MTS's formulas |
# | `VAR(rtn, 1)` | `sp.var(rtn, lags=1, se_df="r")` | `var ..., lags(1) dfk` |
# | `dccPre(rtn, include.mean=T, p=0)` | `sp.garch(x - mean, mean=False)` | `arch x, noconstant arch(1) garch(1)` |
#
# **How the book's numbers compare.** The four `MarchTest` statistics and
# the VAR(1) are the book's. Stata has no multivariate ARCH test; the
# do-file computes MTS's formulas in Mata on Stata's data and residuals. `dccPre` fits each GARCH(1,1) with fGarch's `garchFit`; on
# these monthly series its estimates agree with `sp.garch` and Stata's `arch`
# to the digits the book prints (IBM: ω 0.000419, α 0.126739, β 0.788307),
# and the standard errors to two or three digits.
#
# **Not covered.** StatsPAI 1.48.0 has no multivariate volatility model:
# `EWMAvol`, `BEKK11`, `MCholV`, the DCC models
# of `dccFit` (Tse–Tsui and Engle; Stata's `mgarch dcc` is a joint ML fit,
# not the book's two-step estimator), `gogarch`, `mtCopula`, `comVol` and the
# model checks `MCHdiag`. The first lines of the session test simulated noise
# (`rnorm`) and are not reproduced.
#
# Original code for this chapter: [`rcommands_ch7.txt`](original/rcommands_ch7.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mts_data import read
from mtsfit import arch_fit, eq_fit, march_q, march_rest

pd.set_option("display.width", 160)

# %% [markdown]
# ## 7.1 — Testing for conditional heteroscedasticity
#
# ```r
# rtn=log(da[,2:3]+1); at=scale(rtn,scale=F); MarchTest(at)
# ```
#
# ```stata
# pmarch ex7_1_march_ibmsp 10 ibm sp     // stata/pmarch.ado: e_t in Mata, wntestq
# pmq ex7_1_march4_ibmsp 10 0 ibm sp, march   // the demeaned returns; stata/pmq.ado
# ```
#
# Book: Q(10) = 38.06663, p-value 3.695e-05; rank-based 108.3798; $Q_k(m)$
# 109.4194 (p 2.277e-08); robust 118.7134 (p 9.894e-10).

# %%
ibmsp = np.log(read("m-ibmsp-6111")[["ibm", "sp"]] + 1)
at = ibmsp - ibmsp.mean()
ex7_1_march_ibmsp = march_q(at, 10)
ex7_1_march4_ibmsp = march_rest(at, 10)
print(sp.march_test(at, lags=10))

# %% [markdown]
# ## 7.2 — VAR(1) of the decile returns and the test on its residuals
#
# ```r
# rtn=log(da[,2:4]+1); m1=VAR(rtn,1); MarchTest(m1$residuals)
# ```
#
# ```stata
# var dec1 dec2 dec5, lags(1) dfk
# ```
#
# Book: constants 0.006376978, 0.007034631, 0.007342962 (s.e. 0.001759562,
# 0.001950008, 0.002237004); `MarchTest` of the residuals: Q(10) 244.7878,
# rank-based 215.215, $Q_k(m)$ 176.9811, robust 155.2633.

# %%
dec = np.log(read("m-dec125910-6111")[["dec1", "dec2", "dec5"]] + 1)
v = sp.var(dec, list(dec.columns), lags=1, se_df="r")
for e in dec.columns:
    globals()[f"ex7_2_var1_{e}"] = eq_fit(v, e)
print(ex7_2_var1_dec1)
ex7_2_march = march_q(v.residuals, 10)
ex7_2_march4 = march_rest(v.residuals, 10)
print(sp.march_test(v.residuals, lags=10))

# %% [markdown]
# ## 7.6 — The first step of the DCC models
#
# ```r
# rtn=log(da[,2:4]+1)    # IBM, S&P, KO
# m1=dccPre(rtn,include.mean=T,p=0)
# ```
#
# ```stata
# arch ibm, noconstant arch(1) garch(1) $tight    // on the demeaned series
# ```
#
# Book (ω, α₁, β₁): IBM 0.000419, 0.126739, 0.788307; S&P 9e-05, 0.127725,
# 0.836053; KO 0.000256, 0.098705, 0.830358.

# %%
r3 = np.log(read("m-ibmspko-6111")[["ibm", "sp", "ko"]] + 1)
for c in r3.columns:
    g = sp.garch((r3[c] - r3[c].mean()).to_numpy(), mean=False, vce="oim")
    globals()[f"ex7_6_dccpre_{c}"] = arch_fit(g)
    print(c, globals()[f"ex7_6_dccpre_{c}"].params.round(6).to_dict())
