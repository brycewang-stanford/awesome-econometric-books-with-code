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
# # Chapter 6 — Factor models and selected topics
#
# Tsay, *Multivariate Time Series Analysis with R and Financial Applications*
# (Wiley, 2014), Chapter 6, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# the R session `rcommands_ch6.txt`. Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# | MTS (R) | StatsPAI | Stata |
# |---|---|---|
# | `princomp(x)` | `sp.pca(x, covariance=True)` | `pca ..., covariance` |
# | `VAR(x, p)`; `VARX(zt, 2, xt, 1)` | `sp.var(x, lags=p, exog=[...])` | `var ..., lags(1/p) exog(...)` |
# | `VARorder(x)` | `sp.varsoc(x, maxlag=13)` | `varsoc ..., maxlag(13)` |
# | `Mlm(zt, xt)` | `sp.regress` per equation | `regress` per equation |
# | `factanal(x, 3, rotation="none")` | `sp.factor(x, method="ml", n_factors=3)` (`order="stata"` for Stata's column order) | `factor ..., ml factors(3)` |
# | `SWfore(y, x, 350, m)` | `sp.pca` + `sp.regress` | `pca` + `regress` |
#
# **How the book's numbers compare.** `princomp` divides the covariance
# matrix by $n$, `pca` and `sp.pca` by $n - 1$: the proportions of variance
# and the eigenvectors are the same, the eigenvalues differ by the factor
# $n/(n-1)$. Eigenvectors are defined up to sign; each column is exported with
# the sign that makes its largest element positive. `VARorder`'s criteria are
# rebuilt from `varsoc`'s log likelihoods as in Chapter 2 (`*_mts`).
#
# **Not covered.** The seasonal VARMA models of Section 6.1 (`sVARMA`,
# `refsVARMA`): StatsPAI has no VARMA. `VARXorder`'s joint grid over the
# orders $(p, m)$ of the VARX model (StatsPAI has no VARX order selection;
# `varsoc` with fixed exogenous terms is not the same table). `REGts` and
# `refREGts` (regression with VAR errors, joint ML: no StatsPAI function), `Vmiss`/`Vpmiss` (VAR
# missing-value estimation), `hfactor` (constrained and hierarchical factor
# models), `apca` (asymptotic principal components), the classification of
# `mbcluster.r` (MCMC) and the plots.
#
# Original code for this chapter: [`rcommands_ch6.txt`](original/rcommands_ch6.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mts_data import read
from mtsfit import eq_fit, matrix_fit, mts_order, mts_order_fit, pca_fit, scalars, sign_fix, varsoc_fit

pd.set_option("display.width", 160)

# %% [markdown]
# ## 6.2 — Principal components of the durable-goods series
#
# ```r
# dur=da[,3:6]/1000; V0=princomp(dur)
# m1=VAR(dur,1); V1=princomp(m1$residuals)
# m2=VAR(dur,2); V2=princomp(m2$residuals)
# ```
#
# ```stata
# pca newor totinv unfill vship, covariance
# var newor totinv unfill vship, lags(1)
# predict r_newor, residuals equation(newor)     // ... for each equation
# pca r_newor r_totinv r_unfill r_vship, covariance
# ```
#
# Book: proportions 0.97205, 0.02361, 0.00396, 0.00039 (levels), and the
# eigenvector of the smallest component $(-0.61, -0.13, 0.01, 0.79)$ up to
# sign; the residual PCA of the VAR(1) shows the same near-cointegrating
# vector $h = (1, 0, -1, -1)'$.

# %%
D = ["newor", "totinv", "unfill", "vship"]
dur = read("m-amdur")[D] / 1000
p0 = sp.pca(dur, covariance=True)
ex6_2_pca = pca_fit(p0)
print(p0.eigenvalues.round(5))
print(p0.loadings.round(3))

# %%
for p in (1, 2):
    v = sp.var(dur, D, lags=p)
    for e in D:
        globals()[f"ex6_2_var{p}_{e}"] = eq_fit(v, e)
    r = sp.pca(v.residuals, covariance=True)
    globals()[f"ex6_2_pca_res{p}"] = pca_fit(r)
    print(f"VAR({p}) residuals:\n", r.eigenvalues.round(5), "\n", r.loadings.round(3))

# %% [markdown]
# ## 6.3 — VARX model of gasoline and heating-oil prices
#
# ```r
# zt=yt[,1:2]; xt=yt[,3:4]; VARorder(zt); m1=VARX(zt,2,xt,1)
# ```
#
# ```stata
# varsoc Greg hoil, maxlag(13)
# var Greg hoil, lags(1/2) exog(oilp gasp L.oilp L.gasp)
# ```
#
# `VARX(zt, 2, xt, 1)` regresses $z_t$ on a constant, $z_{t-1}, z_{t-2}$,
# $x_t$ and $x_{t-1}$ from $t = 3$; its standard errors use the divisor $T$,
# as Stata's `var`. Book: constants 0.1817 (s.e. 0.0295) and −0.017;
# Greg on its first lag 1.041 (0.059).

# %%
gas = read("m-gasoil")
Z, X = ["Greg", "hoil"], ["oilp", "gasp"]
soc = sp.varsoc(gas, Z, maxlag=13)
ex6_3_varsoc = varsoc_fit(soc)
ex6_3_mts = mts_order_fit(soc, 2, len(gas))
print(mts_order(soc, 2, len(gas)).round(4))

# %%
gas[["oilp_L1", "gasp_L1"]] = gas[X].shift(1)
XL = ["oilp", "oilp_L1", "gasp", "gasp_L1"]  # the order of Stata's e(b)
vx = sp.var(gas.fillna({"oilp_L1": 0.0, "gasp_L1": 0.0}), Z, lags=2, exog=XL)
for e in Z:
    globals()[f"ex6_3_varx_{e}"] = eq_fit(vx, e, exog=XL)
print(ex6_3_varx_Greg)
print(vx.sigma_u.round(5))

# %% [markdown]
# The lagged exogenous columns are missing in the first row only, which the
# VAR(2) uses as a presample value; filling them with zero keeps the book's
# (and Stata's) sample, $t = 3, \dots, 226$.
#
# ## 6.3 — The refined VARX model
#
# ```r
# m1a=refVARX(m1,thres=1)
# ```
#
# ```stata
# constraint define 1 [hoil]_cons = 0         // ... the book's five zeros
# var Greg hoil, lags(1/2) exog(oilp gasp L.oilp L.gasp) constraints(1/5)
# ```
#
# The book's zeros: the heating-oil constant, hoil on $L_1$ Greg, Greg on
# $L_2$ hoil and hoil on both second lags. `refVARX` re-estimates each
# equation by least squares; StatsPAI and Stata fit the constrained system by
# iterated SUR, so the estimates are close to the book's (Greg constant
# 0.1828, s.e. 0.028; Greg on $L_2$ Greg −0.327), not equal.

# %%
zeros = ["hoil:_cons", "hoil:L1.Greg", "Greg:L2.hoil", "hoil:L2.Greg", "hoil:L2.hoil"]
rvx = sp.var(gas.fillna({"oilp_L1": 0.0, "gasp_L1": 0.0}), Z, lags=2, exog=XL,
             constraints={n: 0.0 for n in zeros})
for e in Z:
    globals()[f"ex6_3_refvarx_{e}"] = eq_fit(rvx, e, exog=XL)
print(ex6_3_refvarx_Greg)

# %% [markdown]
# ## 6.4 — Multivariate linear regression
#
# ```r
# m1=Mlm(zt,xt); VARorder(m1$residuals)
# ```
#
# ```stata
# regress Greg oilp gasp      // and hoil
# predict e_Greg, residuals
# varsoc e_Greg e_hoil, maxlag(13)
# ```
#
# Book: Greg = 0.62686 + 0.02864 oilp − 0.00675 gasp (s.e. 0.022768,
# 0.000424, 0.005222); `VARorder` of the residuals selects 2 by AIC, BIC and
# HQ (AIC −10.1920 at lag 2).

# %%
res = {}
for e in Z:
    m = sp.regress(f"{e} ~ oilp + gasp", data=gas)
    globals()[f"ex6_4_mlm_{e}"] = m
    res[e] = gas[e] - m.params["Intercept"] - gas[X] @ m.params[X]
print(ex6_4_mlm_Greg.params.round(5))
res = pd.DataFrame(res)
soc = sp.varsoc(res, Z, maxlag=13)
ex6_4_res_varsoc = varsoc_fit(soc)
ex6_4_res_mts = mts_order_fit(soc, 2, len(res))
print(mts_order(soc, 2, len(res)).round(4))

# %% [markdown]
# ## 6.5 — VAR(3) of the log GDP levels
#
# ```r
# gdp=log(da[,3:5]); VARorder(gdp); m1=VAR(gdp,3)
# ```
#
# ```stata
# varsoc uk ca us, maxlag(13)
# var uk ca us, lags(1/3)
# ```

# %%
K = ["uk", "ca", "us"]
gdp = np.log(read("q-gdp-ukcaus")[K])
soc = sp.varsoc(gdp, K, maxlag=13)
ex6_5_varsoc = varsoc_fit(soc)
ex6_5_mts = mts_order_fit(soc, 3, len(gdp))
print(mts_order(soc, 3, len(gdp)).round(4))
v3 = sp.var(gdp, K, lags=3)
for e in K:
    globals()[f"ex6_5_var3_{e}"] = eq_fit(v3, e)
print(ex6_5_var3_uk)

# %% [markdown]
# ## 6.6 — Principal components and factor analysis of ten stocks
#
# ```r
# rtn=log(da[,2:11]+1); rtns=scale(rtn,center=F); m1=princomp(rtns)
# m2=factanal(rtns,3,scores="regression",rotation="none")
# ```
#
# ```stata
# pca TXN-GS, covariance
# factor TXN-GS, ml factors(3)
# ```
#
# `scale(center=F)` divides each series by its root mean square with divisor
# $n - 1$. Book: proportions 0.46259, 0.16827, 0.09321, …; uniquenesses
# 0.299 (TXN), 0.496, 0.272, 0.331, 0.501, 0.533, 0.430, 0.547, 0.352, 0.096
# (GS); first loadings 0.714, 0.579, …

# %%
st = read("m-tenstocks")
S = list(st.columns[1:11])
rtn = np.log(st[S] + 1)
rtns = rtn / np.sqrt((rtn ** 2).sum() / (len(rtn) - 1))
p6 = sp.pca(rtns, covariance=True)
ex6_6_pca = pca_fit(p6)
print(p6.eigenvalues.round(5))

# %%
fa = sp.factor(rtns, method="ml", n_factors=3)
ex6_6_factanal = scalars(**{f"psi_{s}": fa.uniqueness[s] for s in S})
print(pd.concat([fa.uniqueness.rename("uniqueness"), fa.loadings], axis=1).round(3))

# %% [markdown]
# The uniquenesses are Stata's and the book's. By default `sp.factor`
# orders the factors by their sums of squared loadings (4.061, 1.228,
# 0.854), R's and the book's order, printed above. Stata's `factor, ml`
# orders them by the eigenvalues of $\Psi^{-1/2} R\, \Psi^{-1/2}$, which
# here puts the third column second; `order="stata"` gives that order, and
# those loadings are compared with Stata's (signs fixed as in the PCA).

# %%
fa_st = sp.factor(rtns, method="ml", n_factors=3, order="stata")
ex6_6_loadings = matrix_fit(sign_fix(fa_st.loadings.to_numpy()))
print(fa_st.loadings.round(3))

# %% [markdown]
# ## 6.7 — Diffusion-index forecasts
#
# ```r
# drate=diffM(da); y=drate[5:415,1]
# x=cbind(drate[4:414,],drate[3:413,],drate[2:412,],drate[1:411,])
# SWfore(y,x,350,m)    # m = 10, 20, 30, 50, 200
# ```
#
# `SWfore` standardizes $x$ with the means and standard deviations of the
# first 350 rows, takes the first $m$ principal components of their
# correlation matrix, regresses $y$ on them over the first 350 rows and
# reports the mean squared error of the 61 out-of-sample forecasts. Stata
# does the same with `pca ... in 1/350, components(m)`, `predict, score` and
# `regress`. Book: 0.01510996, 0.01274754, 0.01136177, 0.01044645,
# 0.02750807.

# %%
un = read("m-unempstatesAdj")
drate = un.diff().iloc[1:].to_numpy()
y = drate[4:415, 0]
x = np.hstack([drate[4 - l:415 - l] for l in range(1, 5)])
orig = 350
x1 = (x - x[:orig].mean(0)) / x[:orig].std(0, ddof=1)
cols = [f"x{j}" for j in range(x.shape[1])]
pz = sp.pca(pd.DataFrame(x1[:orig], columns=cols), covariance=True)
mse = {}
for m in (10, 20, 30, 50, 200):
    F = x1 @ np.asarray(pz.loadings, dtype=float)[:, :m]
    d = pd.DataFrame(F, columns=[f"f{j}" for j in range(m)]).assign(y=y)
    fit = sp.regress("y ~ " + " + ".join(d.columns[:m]), data=d.iloc[:orig])
    yhat = fit.params["Intercept"] + F[orig:] @ fit.params[d.columns[:m]].to_numpy()
    mse[f"mse_{m}"] = np.mean((y[orig:] - yhat) ** 2)
ex6_7_swfore = scalars(**mse)
print(ex6_7_swfore)
