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
# # Chapter 3 — Vector autoregressive moving-average time series
#
# Tsay, *Multivariate Time Series Analysis with R and Financial Applications*
# (Wiley, 2014), Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# the parts of the R session `rcommands_ch3.txt` that StatsPAI can compute,
# cross-correlation matrices and the VAR fits that the chapter uses as
# benchmarks for its VARMA models. Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# | MTS (R) | StatsPAI | Stata |
# |---|---|---|
# | `ccm(rtn, lag=6)` | `sp.xcorr(x, y, lags=6)` for each pair | `xcorr x y, lags(6) generate()` |
# | `VARorder(z, maxp=9)` | `sp.varsoc(z, maxlag=9)` | `varsoc ..., maxlag(9)` |
# | `VAR(zt, 3)` | `sp.var(zt, lags=3, se_df="r")` | `var ..., lags(1/3) dfk` |
# | `refVAR(m1, thres=1)` | `sp.var(zt, lags=3, constraints={...: 0})` | `constraint`; `var ..., constraints()` |
#
# **How the book's numbers compare.** `ccm` prints
# $\hat\rho_{ij}(\ell) = \operatorname{corr}(z_{it}, z_{j,t-\ell})$ with the
# divisor $T$, as `sp.xcorr(z_i, z_j)` at lag $+\ell$ and Stata's `xcorr`.
# The `VARorder` tables are rebuilt from the log likelihoods of
# `sp.varsoc` (see Chapter 2: common sample, full length in the penalty);
# they reproduce the book's AIC, BIC and HQ. `VAR` standard errors use the
# least-squares divisor (`se_df="r"`, Stata `dfk`), as in the book
# (PCE equation constant 0.4003634, s.e. 0.04660595). The refined VARs
# (`refVAR`) keep the book's zeros; `refVAR` re-estimates each equation by
# least squares, StatsPAI and Stata fit the constrained system by iterated
# SUR (maximum likelihood), so they are close to the book's numbers, not
# equal.
#
# **Not covered.** Everything about VMA and VARMA models: `VMAorder`, `VMA`,
# `VMAe` (conditional and exact likelihood), `VARMAsim`, `VARMAcov`,
# `Eccm`, `VARMA`, `refVARMA`. StatsPAI 1.48.0 has no VMA or VARMA
# estimator (`sp.var_autocov` covers only VAR models). The `mq` checks of
# the VARMA residuals go with the VARMA fits, and the plots are not
# reproduced either.
#
# Original code for this chapter: [`rcommands_ch3.txt`](original/rcommands_ch3.txt)
# (lines 1–48, 431–508, 750–876, 1337–1422)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mts_data import read
from mtsfit import eq_fit, mts_order, mts_order_fit, scalars, varsoc_fit

pd.set_option("display.width", 160)


def ccm_fit(z: pd.DataFrame, lags: int):
    """Cross-correlations of every ordered pair (i, j), lags -L..L, as
    ``sp.xcorr(z_i, z_j)`` (terms ``<i>_<j>_m<l>`` / ``_p<l>``)."""
    out = {}
    cols = list(z.columns)
    for a in range(len(cols)):
        for b in range(a, len(cols)):
            t = sp.xcorr(z[cols[a]], z[cols[b]], lags=lags).table
            for lag, r in t["xcorr"].items():
                out[f"{cols[a]}_{cols[b]}_{'m' if lag < 0 else 'p'}{abs(lag)}"] = r
    return scalars(**out)


# %% [markdown]
# ## 3.1 — Cross-correlation matrices of decile returns
#
# ```r
# x=log(da[,2:6]+1)*100; rtn=cbind(x$dec5,x$dec8); ccm(rtn,lag=6)
# ```
#
# Book: lag-0 correlation 0.964; at lag 1 all four cross-correlations are
# significantly positive.

# %%
dec = read("m-dec15678-6111")
rtn = pd.DataFrame({"d5": np.log(dec.dec5 + 1) * 100, "d8": np.log(dec.dec8 + 1) * 100})
ex3_1_ccm = ccm_fit(rtn, 6)
lag1 = pd.DataFrame([[ex3_1_ccm.params["d5_d5_p1"], ex3_1_ccm.params["d5_d8_p1"]],
                     [ex3_1_ccm.params["d5_d8_m1"], ex3_1_ccm.params["d8_d8_p1"]]], index=["d5", "d8"], columns=["d5", "d8"])
print(rtn.cov().round(1), lag1.round(3), sep="\n")

# %% [markdown]
# ## 3.1 — IBM and Coca-Cola monthly log returns
#
# ```r
# lrtn=log(da[,2:3]+1)*100; ccm(lrtn)       # lags 1-12
# ```

# %%
ibmko = read("m-ibmko-0111")
lrtn = np.log(ibmko[["ibm", "ko"]] + 1) * 100
ex3_1_ibmko = ccm_fit(lrtn, 12)
print(lrtn.cov().round(2), lrtn.corr().round(3), sep="\n")

# %% [markdown]
# ## 3.6 — U.S. hog data: VAR order
#
# ```r
# da=read.table("ushog.txt",header=T); VARorder(da,maxp=9)
# ```
#
# ```stata
# varsoc hogsup hogpri cornsup cornpri wages, maxlag(9)
# ```
#
# Book: AIC selects 9, BIC and HQ select 2 (AIC −28.9922 at $p = 1$).

# %%
hog = read("ushog")
soc = sp.varsoc(hog, list(hog.columns), maxlag=9)
ex3_4_hog_varsoc = varsoc_fit(soc)
ex3_4_hog_mts = mts_order_fit(soc, 5, len(hog))
print(mts_order(soc, 5, len(hog)).round(4))

# %% [markdown]
# ## 3.15 — Growth of personal consumption and disposable income
#
# ```r
# zt=diffM(log(cbind(da1$pce,da2$dspi)))*100; VARorder(zt); m1=VAR(zt,3)
# ```
#
# ```stata
# varsoc pceg dspig, maxlag(13)
# var pceg dspig, lags(1/3) dfk
# ```

# %%
pce, dspi = read("m-pce"), read("m-dspi")
zt = pd.DataFrame({"pceg": np.log(pce.pce).diff() * 100, "dspig": np.log(dspi.dspi).diff() * 100}).dropna().reset_index(drop=True)
soc = sp.varsoc(zt, ["pceg", "dspig"], maxlag=13)
ex3_5_pce_varsoc = varsoc_fit(soc)
ex3_5_pce_mts = mts_order_fit(soc, 2, len(zt))
v3 = sp.var(zt, ["pceg", "dspig"], lags=3, se_df="r")
for e in ["pceg", "dspig"]:
    globals()[f"ex3_5_pce_var_{e}"] = eq_fit(v3, e)
print(mts_order(soc, 2, len(zt)).round(4).head(5))
print(ex3_5_pce_var_pceg)
print(v3.sigma_u.round(6))

# %% [markdown]
# ## 3.15 — The refined VAR(3)
#
# ```r
# m1a=refVAR(m1,thres=1)
# ```
#
# ```stata
# constraint define 1 [pceg]L2.pceg = 0
# var pceg dspig, lags(1/3) constraints(1)
# ```
#
# The book's refined model drops one coefficient, pceg on its own second
# lag. Book: constants 0.4026613 (s.e. 0.04297581) and 0.3960725
# (0.05873444); pceg on $L_1$ pceg −0.154 (0.0404).

# %%
r3 = sp.var(zt, ["pceg", "dspig"], lags=3, constraints={"pceg:L2.pceg": 0.0})
for e in ["pceg", "dspig"]:
    globals()[f"ex3_6_pce_refvar_{e}"] = eq_fit(r3, e)
print(ex3_6_pce_refvar_pceg)

# %% [markdown]
# ## 3.16 — Housing starts and the 30-year mortgage rate
#
# ```r
# dzt=diffM(da[,3:4]); dzt[,1]=dzt[,1]/1000; VARorder(dzt); m1=VAR(dzt,4)
# ```
#
# ```stata
# varsoc hs mort, maxlag(13)
# var hs mort, lags(1/4) dfk
# ```

# %%
hs = read("m-hsmort7112")
dzt = hs[["hs", "mort"]].diff().dropna().reset_index(drop=True)
dzt["hs"] = dzt["hs"] / 1000
soc = sp.varsoc(dzt, ["hs", "mort"], maxlag=13)
ex3_8_hs_varsoc = varsoc_fit(soc)
ex3_8_hs_mts = mts_order_fit(soc, 2, len(dzt))
v4 = sp.var(dzt, ["hs", "mort"], lags=4, se_df="r")
for e in ["hs", "mort"]:
    globals()[f"ex3_8_hs_var_{e}"] = eq_fit(v4, e)
print(mts_order(soc, 2, len(dzt)).round(4).head(6))
print(ex3_8_hs_var_hs)

# %% [markdown]
# ## 3.16 — The refined VAR(4)
#
# ```r
# m1a=refVAR(m1,thres=1)
# ```
#
# ```stata
# constraint define 1 [mort]_cons = 0       // ... the book's four zeros
# var hs mort, lags(1/4) constraints(1/4)
# ```
#
# The book's zeros: the mortgage-rate constant, both equations on $L_3$ hs,
# and mort on $L_4$ hs. Book: hs constant −0.005936 (s.e. 0.004772), hs on
# $L_1$ hs −0.429 (0.045).

# %%
zeros = ["mort:_cons", "hs:L3.hs", "mort:L3.hs", "mort:L4.hs"]
r4 = sp.var(dzt, ["hs", "mort"], lags=4, constraints={n: 0.0 for n in zeros})
for e in ["hs", "mort"]:
    globals()[f"ex3_9_hs_refvar_{e}"] = eq_fit(r4, e)
print(ex3_9_hs_refvar_hs)
