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
# # Chapter 5 — Unit-root nonstationary processes
#
# Tsay, *Multivariate Time Series Analysis with R and Financial Applications*
# (Wiley, 2014), Chapter 5, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# the R session `rcommands_ch5.txt` — unit-root tests on U.S. GDP,
# cointegration of the Moody's Aaa and Baa bond yields, and the four-variable
# macro system (real GNP, 3-month bill, M1, 10-year bond). Stata reference:
# [`stata/ch05.do`](stata/ch05.do).
#
# | R (MTS, fUnitRoots, urca) | StatsPAI | Stata |
# |---|---|---|
# | `adfTest(x, lags=3, type="nc"/"c"/"ct")` | `sp.unitroot(x, test="adf", trend="n"/"c"/"ct", lags=3)` | `dfuller x, [noconstant\|trend] lags(3)` |
# | `urppTest(x)` (urca `ur.pp`, Z-alpha, short lags) | `sp.unitroot(x, test="pp", trend="c", lags=5)` | `pperron x, lags(5)` |
# | `VARorder(bnd)` | `sp.varsoc(bnd, maxlag=13)` | `varsoc aaa baa, maxlag(13)` |
# | `ca.jo(bnd, K=2, ecdet="none")` | `sp.johansen(bnd, lags=1, trend="c", test="trace"/"maxeig")` | `vecrank aaa baa, lags(2) max` |
# | `ca.jo(zt, K=5, ecdet="const")` | `sp.johansen(zt, lags=4, trend="rc")` | `vecrank ..., lags(5) trend(rconstant) max` |
# | `ECMvar1(bnd, 3, wt)` (known cointegrating vector) | `sp.regress` per equation | `regress` per equation |
# | `ECMvar(bnd, 3, beta, include.const=F)` | `sp.vec(bnd, lags=2, rank=1, trend="n")` | `vec aaa baa, lags(3) rank(1) trend(none)` |
#
# **How the book's numbers compare.** The ADF statistics are the book's
# (GDP: 5.5707, −2.0176, −1.625). urca's Z-alpha (−0.7218) uses a slightly
# different long-run variance than Stata's Z(rho) (−0.7216); the lag
# truncation is urca's `"short"` rule, $\lfloor 4 (n/100)^{1/4}\rfloor = 5$.
# The Johansen statistics, eigenvalues, normalised cointegrating vector
# (Aaa − 0.8857 Baa) and loadings (−0.04697, 0.04047) are the book's.
# `ECMvar1` estimates the error-correction model by least squares given the
# cointegrating series $w_t$, on data built its own way: the first difference
# is padded with a zero, the sample starts at $t = p$ (one row earlier than
# the usual sample, with that zero as a lagged difference) and, without a
# constant, $w_t$ is demeaned. The same data are built here (`mts_ecm_data`)
# and in Stata, so the coefficients are the book's; the book's standard errors
# divide the residual sum of squares by $T$, `sp.regress` and `regress` by
# $T - k$. `ECMvar` estimates
# $\beta$ and the ECM jointly by nonlinear least squares from a starting
# $\beta$ (−0.8865), so the book's numbers are close to, but not equal to,
# the Johansen ML estimates of `sp.vec` and Stata's `vec` (−0.8857).
# `VARorderI` of the macro system conditions every order on its own sample
# start, so its table differs from `VARorder`'s, which is what `varsoc`
# reproduces.
#
# **Not covered.** The VMA(1) of S&P 500 and VIX log changes (`VMA`,
# `refVMA`: no VMA estimator in StatsPAI), the refined ECM fits
# `refECMvar1` (no constrained least squares across a system), `VARorderI`'s
# M statistics, and the plots (`pacf`).
#
# Original code for this chapter: [`rcommands_ch5.txt`](original/rcommands_ch5.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mts_data import read
from mtsfit import johansen_fit, mts_ecm_data, mts_order, mts_order_fit, scalars, varsoc_fit, vec_beta, vec_eq

pd.set_option("display.width", 160)


def adf(x, trend, lags):
    """Stata's dfuller reports no MacKinnon p-value without a constant."""
    r = sp.unitroot(x, test="adf", trend=trend, lags=lags)
    return scalars(Zt=r.statistic, N=r.n_obs, **({} if trend == "n" else {"p": r.pvalue}))


# %% [markdown]
# ## 5.1 — Unit-root tests on U.S. log GDP
#
# ```r
# adfTest(gdp,lags=3); adfTest(gdp,lags=3,type="c"); adfTest(gdp,lags=3,type="ct")
# urppTest(gdp)
# ```
#
# ```stata
# dfuller gdp, noconstant lags(3)
# dfuller gdp, lags(3)
# dfuller gdp, trend lags(3)
# pperron gdp, lags(5)
# ```

# %%
gdp = read("q-ungdp-4812").gdp
ex5_1_adf_nc = adf(gdp, "n", 3)
ex5_1_adf_c = adf(gdp, "c", 3)
ex5_1_adf_ct = adf(gdp, "ct", 3)
pp = sp.unitroot(gdp, test="pp", trend="c", lags=5)
ex5_1_pp = scalars(Zrho=pp.z_rho, Zt=pp.statistic, p=pp.pvalue)
print(pd.DataFrame({k: v.params for k, v in {"nc": ex5_1_adf_nc, "c": ex5_1_adf_c, "ct": ex5_1_adf_ct, "pp": ex5_1_pp}.items()}))

# %% [markdown]
# ## 5.5 — Moody's Aaa and Baa yields: order and unit roots
#
# ```r
# bnd=da[,4:5]; m1=VARorder(bnd)
# adfTest(bnd[,1],lags=3,type="c"); adfTest(bnd[,2],lags=2,type="c")
# ```

# %%
b = read("m-bnd")
bnd = pd.DataFrame({"aaa": b.V4, "baa": b.V5})
soc = sp.varsoc(bnd, ["aaa", "baa"], maxlag=13)
ex5_5_bnd_varsoc = varsoc_fit(soc)
ex5_5_bnd_mts = mts_order_fit(soc, 2, len(bnd))
ex5_5_adf_aaa = adf(bnd.aaa, "c", 3)
ex5_5_adf_baa = adf(bnd.baa, "c", 2)
print(mts_order(soc, 2, len(bnd)).round(4).head(5))

# %% [markdown]
# ## 5.5 — Johansen tests
#
# ```r
# m2=ca.jo(bnd,K=2,ecdet=c("none"))                       # lambda max
# m4=ca.jo(bnd,K=2,ecdet=c("none"),type=c("trace"),spec=c("transitory"))
# ```
#
# ```stata
# vecrank aaa baa, lags(2) max
# vec aaa baa, lags(2) rank(1)
# ```
#
# Book: eigenvalues 0.05477, 0.00467; maximum-eigenvalue statistics 34.19,
# 2.84; trace 37.03, 2.84; $\beta = (1, -0.8856789)$; loadings −0.04697,
# 0.04047. The cointegrating vector and loadings are those of the rank-one
# VECM.

# %%
ex5_5_cajo = johansen_fit(sp.johansen(bnd, ["aaa", "baa"], lags=1, trend="c", test="trace"),
                          sp.johansen(bnd, ["aaa", "baa"], lags=1, trend="c", test="maxeig"))
vb = sp.vec(bnd, ["aaa", "baa"], lags=1, rank=1, trend="c")
ex5_5_vec_D_aaa = vec_eq(vb, "D_aaa")
ex5_5_vec_D_baa = vec_eq(vb, "D_baa")
ex5_5_vec_beta = vec_beta(vb)
print(ex5_5_cajo)
print(vb.beta, ex5_5_vec_D_aaa, sep="\n")

# %% [markdown]
# ## 5.5 — The spread and the ECM with a known cointegrating vector
#
# ```r
# wt=bnd[,1]-0.886*bnd[,2]; adfTest(wt,lags=3,type="c")
# m1=ECMvar1(bnd,3,wt)
# ```
#
# ```stata
# gen double w = aaa - 0.886*baa
# dfuller w, lags(3)
# * MTS's data: D.aaa with a zero in the first row, w demeaned, t >= 3
# regress daaa L.wd L(1/2).daaa L(1/2).dbaa if t >= 3, noconstant
# ```
#
# Book: ADF −4.6054; $\alpha = (-0.000976, 0.0636)$, AR(1) of the Aaa
# equation 0.452, −0.00144.

# %%
bnd["w"] = bnd.aaa - 0.886 * bnd.baa
ex5_5_adf_w = adf(bnd.w, "c", 3)
ecm = mts_ecm_data(bnd[["aaa", "baa"]], 3, bnd[["w"]], const=False)
rhs = "L_w + L1D_aaa + L2D_aaa + L1D_baa + L2D_baa - 1"
ex5_5_ecm1_aaa = sp.regress(f"D_aaa ~ {rhs}", data=ecm)
ex5_5_ecm1_baa = sp.regress(f"D_baa ~ {rhs}", data=ecm)
print(ex5_5_adf_w)
print(pd.DataFrame({"aaa": ex5_5_ecm1_aaa.params, "baa": ex5_5_ecm1_baa.params}).round(5))

# %% [markdown]
# ## 5.5 — Joint estimation of the cointegrating vector and the ECM
#
# ```r
# m3=ECMvar(bnd,3,beta,include.const=F)
# ```
#
# ```stata
# vec aaa baa, lags(3) rank(1) trend(none)
# ```
#
# Johansen ML (here and in Stata) against MTS's nonlinear least squares in
# the book: $\hat\beta$ −0.8865 (s.e. 0.0055) in the book.

# %%
vn = sp.vec(bnd, ["aaa", "baa"], lags=2, rank=1, trend="n")
ex5_5_ecmvar_D_aaa = vec_eq(vn, "D_aaa")
ex5_5_ecmvar_D_baa = vec_eq(vn, "D_baa")
ex5_5_ecmvar_beta = vec_beta(vn)
print(vn.beta, vn.beta_se, sep="\n")

# %% [markdown]
# ## 5.6 — Four U.S. macro series
#
# ```r
# zt=cbind(log(da$rgnp),da$tb3m,log(da$m1sk),da$gs10); m1=VARorderI(zt)
# m2=ca.jo(zt,K=5,ecdet=c("none"),spec=c("transitory"))
# m2=ca.jo(zt,K=5,ecdet=c("const"),spec=c("transitory"))
# ```
#
# ```stata
# varsoc rgnp tb3m lnm1 gs10, maxlag(13)
# vecrank rgnp tb3m lnm1 gs10, lags(5) max
# vecrank rgnp tb3m lnm1 gs10, lags(5) trend(rconstant) max
# ```
#
# Book (`ecdet="none"`): eigenvalues 0.1614, 0.0512, 0.0364, 0.0132,
# maximum-eigenvalue statistics 36.80, 10.99, 7.74, 2.79; (`ecdet="const"`):
# 0.1922, 0.1357, 0.0400, 0.0201, trace 87.87, 43.26, 12.79, 4.25.

# %%
m = read("q-4macro")
Z4 = ["rgnp", "tb3m", "lnm1", "gs10"]
zt = pd.DataFrame({"rgnp": np.log(m.rgnp), "tb3m": m.tb3m, "lnm1": np.log(m.m1sk), "gs10": m.gs10})
soc = sp.varsoc(zt, Z4, maxlag=13)
ex5_6_macro_varsoc = varsoc_fit(soc)
ex5_6_cajo_c = johansen_fit(sp.johansen(zt, Z4, lags=4, trend="c", test="trace"),
                            sp.johansen(zt, Z4, lags=4, trend="c", test="maxeig"))
ex5_6_cajo_rc = johansen_fit(sp.johansen(zt, Z4, lags=4, trend="rc", test="trace"),
                             sp.johansen(zt, Z4, lags=4, trend="rc", test="maxeig"))
print(ex5_6_cajo_rc)

# %% [markdown]
# ## 5.6 — The two cointegrating series and the ECM
#
# ```r
# w1t=zt[,1]-0.282*zt[,2]-0.792*zt[,3]+0.313*zt[,4]
# w2t=zt[,1]-0.78*zt[,2]-0.673*zt[,3]+0.773*zt[,4]
# adfTest(w1t,lags=6,type="c"); adfTest(w2t,lags=6,type="c")
# m3=ECMvar1(zt,6,wt,include.const=T)
# ```
#
# Book: ADF −3.8739 and −4.3688; $\alpha$ of the GNP equation 0.00974,
# −0.000622.

# %%
zt["w1"] = zt.rgnp - 0.282 * zt.tb3m - 0.792 * zt.lnm1 + 0.313 * zt.gs10
zt["w2"] = zt.rgnp - 0.78 * zt.tb3m - 0.673 * zt.lnm1 + 0.773 * zt.gs10
ex5_6_adf_w1 = adf(zt.w1, "c", 6)
ex5_6_adf_w2 = adf(zt.w2, "c", 6)
ecm = mts_ecm_data(zt[Z4], 6, zt[["w1", "w2"]], const=True)
rhs = " + ".join(["L_w1", "L_w2"] + [f"L{l}D_{x}" for x in Z4 for l in range(1, 6)])
for x in Z4:
    globals()[f"ex5_6_ecm1_{x}"] = sp.regress(f"D_{x} ~ {rhs}", data=ecm)
print(pd.DataFrame({x: globals()[f"ex5_6_ecm1_{x}"].params for x in Z4}).head(4).round(5))
