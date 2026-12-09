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
# # Chapter 2 — Stationary vector autoregressive time series
#
# Tsay, *Multivariate Time Series Analysis with R and Financial Applications*
# (Wiley, 2014), Chapter 2, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# the R session `rcommands_ch2.txt` on the quarterly real GDP growth of the
# UK, Canada and the US, $z_t = 100\,\Delta \ln \text{GDP}_t$ (125
# quarters, 1980Q2–2011Q2). Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# | MTS (R) | StatsPAI | Stata |
# |---|---|---|
# | VAR by least squares "by hand" (divisor $T-(kp+1)$) | `sp.var(z, lags=2, se_df="r")` | `var uk ca us, lags(1/2) dfk` |
# | `VAR(z, 2)` | `sp.var(z, lags=2)` | `var uk ca us, lags(1/2)` |
# | `VARorder(z/100)` | `sp.varsoc(z/100, maxlag=13)` | `varsoc uk ca us, maxlag(13)` |
# | `VARpred(m1, 8)` | `.forecast(8, param_uncertainty=True)` | `fcast compute f_, step(8)` |
# | `VARirf(Phi, Sig)` | `sp.irf(v, 12, orthogonal=True/False, ci="asymptotic")` | `irf create`; `irf table oirf irf` |
# | `FEVdec(Phi, NULL, Sig, lag=5)` | `.fevd(5)` | `irf table fevd` |
# | $\Gamma_\ell$ of a VAR(1) from $\Phi$ and $\Sigma$ | `sp.var_autocov(phi, sigma, lags=2)` | Mata: $\operatorname{vec}(\Gamma_0) = (I - \Phi\otimes\Phi)^{-1}\operatorname{vec}(\Sigma)$ |
# | `mq(resi, adj=18)` | `sp.mq(v.residuals, lags=24, adj=18)` | Mata on `predict, residuals` (`stata/pmq.ado`) |
# | `VARchi(z, p=2, thres=)` | `sp.test(ls, [...])` on the coefficients with small $t$ ratios | `test` after `var, dfk` |
# | `refVAR(m1, thres=1.96)` | `sp.var(z, lags=2, constraints={...: 0})` | `constraint`; `var ..., constraints()` |
#
# **How the book's numbers compare.** MTS prints the coefficient standard
# errors of `VAR` with the least-squares divisor $T - (kp+1) = 116$ and the
# residual covariance with the ML divisor $T = 123$: the first are Stata's
# `var, dfk` (`se_df="r"`), the second Stata's default `var`. MTS's
# information criteria are $\ln|\tilde\Sigma| + $ penalty without the
# likelihood constants; Stata's `varsoc` reports $-2\ell/T + $ penalty. The
# two are linked exactly: `VARorder` takes $\tilde\Sigma_p$ on the common
# sample of 112 quarters (as `varsoc`) but puts $T = 125$, the full length,
# into the penalty; `sec2_5_mts` rebuilds the book's table from the log
# likelihoods. `VARpred`'s "standard errors" ignore parameter uncertainty and
# its "root mean square errors" include it; Stata's `fcast compute` includes
# it. The book's impulse responses and variance decomposition (Figures
# 2.6–2.9, `FEVdec`) are those of the *refined* model `refVAR` (Section
# 2.8 below); here they are those of the unrestricted VAR(2). `refVAR` fits each equation by least squares on its
# remaining regressors; `sp.var(constraints=)` and Stata's
# `var, constraints()` fit the system by iterated SUR (maximum likelihood),
# so the refined estimates are close to the book's, not equal.
#
# **Not covered.** `BVAR` with MTS's conjugate prior (precision $C$,
# $V_0$): `sp.bvar(prior="conjugate")` has a closed-form normal–Wishart
# posterior, but Stata has no closed-form BVAR and its `bayes: var` priors
# are parameterised differently, so there is no reference for the book's
# prior. `MTSdiag` (its residual cross-correlation plots; its Q(m) is `mq`
# above). Plots are not reproduced.
#
# Original code for this chapter: [`rcommands_ch2.txt`](original/rcommands_ch2.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mts_data import read
from mtsfit import Fit, eq_fit, mts_order, mts_order_fit, scalars, varsoc_fit

pd.set_option("display.width", 160)
K = ["uk", "ca", "us"]
gdp = read("q-gdp-ukcaus")
z = (np.log(gdp[K]).diff() * 100).dropna().reset_index(drop=True)
print(z.shape)

# %% [markdown]
# ## 2.1 — Theoretical moments of a VAR(1)
#
# ```r
# phi1=matrix(c(.2,-.6,.3,1.1),2,2); sig=matrix(c(1,0.8,0.8,2),2,2)
# gam0=solve(diag(4)-kronecker(phi1,phi1))%*%c(sig); g1=phi1%*%g0; g2=phi1%*%g1
# ```
#
# `sp.var_autocov` solves the Lyapunov equation of the companion form; the
# do-file computes $\operatorname{vec}(\Gamma_0) = (I - \Phi\otimes\Phi)^{-1}\operatorname{vec}(\Sigma)$,
# $\Gamma_\ell = \Phi\,\Gamma_{\ell-1}$ in Mata, as the book does in R.
# Book: $\Gamma_0 = [2.289, 3.511; 3.511, 8.622]$,
# $\Gamma_1 = [1.511, 3.289; 2.489, 7.378]$, eigenvalues 0.8 and 0.5.

# %%
phi1 = np.array([[0.2, 0.3], [-0.6, 1.1]])
sig = np.array([[1.0, 0.8], [0.8, 2.0]])
gam = sp.var_autocov(phi1, sig, lags=2)
ex2_1_gamma = scalars(**{f"g{l}_r{i + 1}c{j + 1}": gam[l].iloc[i, j] for l in range(3) for i in range(2) for j in range(2)})
d = np.diag(1 / np.sqrt(np.diag(gam[0])))
print(np.linalg.eigvals(phi1), gam[0], gam[1], gam[2], d @ gam[0].to_numpy() @ d, sep="\n")

# %% [markdown]
# ## 2.3 — VAR(2) by least squares
#
# ```r
# X=cbind(rep(1,123),z[2:124,],z[1:123,]); bhat=solve(t(X)%*%X)%*%t(X)%*%Z
# Sig=t(A)%*%A/(125-(3+1)*2-1); COV=kronecker(Sig,XPXinv)
# m1=VAR(z,2)
# ```
#
# ```stata
# var uk ca us, lags(1/2) dfk     // the book's standard errors
# var uk ca us, lags(1/2)         // Stata's default (ML divisor)
# ```
#
# Coefficients are identical either way; `se_df="r"` divides the residual
# sums of squares by $T - 7 = 116$ as the book's hand computation does
# (uk constant 0.12582, s.e. 0.07266 in the book).

# %%
ls = sp.var(z, K, lags=2, se_df="r")
for e in K:
    globals()[f"ex2_3_ls_{e}"] = eq_fit(ls, e)
v = sp.var(z, K, lags=2)
for e in K:
    globals()[f"ex2_3_var_{e}"] = eq_fit(v, e)
print(ex2_3_ls_uk)
print(v.sigma_u.round(6))

# %% [markdown]
# The residual covariance (ML divisor, the book's "Residuals cov-mtx"),
# $\ln|\hat\Sigma|$ and the book's criteria
# $\text{AIC} = \ln|\hat\Sigma| + 2pk^2/T$,
# $\text{BIC} = \ln|\hat\Sigma| + pk^2\ln T/T$,
# $\text{HQ} = \ln|\hat\Sigma| + 2pk^2\ln\ln T/T$ (book: det 0.02258974,
# AIC −3.502259, BIC −3.094982, HQ −3.336804), and Stata's `e(ll)`, `e(aic)`,
# `e(sbic)`, `e(hqic)`.

# %%
T, k, p = v.n_obs, len(K), 2
lndet = np.log(v.det_sigma)
ex2_3_stats = scalars(
    **{f"sig_{a}_{b}": v.sigma_u.loc[a, b] for i, a in enumerate(K) for b in K[i:]},
    detsig=v.det_sigma, mts_aic=lndet + 2 * p * k * k / T, mts_bic=lndet + p * k * k * np.log(T) / T,
    mts_hq=lndet + 2 * p * k * k * np.log(np.log(T)) / T,
    ll=v.log_likelihood, aic=v.aic, sbic=v.bic, hqic=v.hqic)
print(ex2_3_stats)

# %% [markdown]
# ## 2.5 — Order selection
#
# ```r
# z1=z/100; m2=VARorder(z1)
# ```
#
# ```stata
# varsoc uk ca us, maxlag(13)        // on z/100
# ```

# %%
z1 = z / 100
soc = sp.varsoc(z1, K, maxlag=13)
ex2_5_varsoc = varsoc_fit(soc)
print(soc.round(4))

# %% [markdown]
# The book's `VARorder` table from the same log likelihoods:
# $\ln|\tilde\Sigma_p| = -2\ell_p/T_c - k(1 + \ln 2\pi)$ on the common sample
# of $T_c = 112$ quarters, with the full length $T = 125$ in the penalty.
# Book: AIC −30.9560, −31.8830, −31.9643, …; BIC selects 1, AIC 2.

# %%
mts = mts_order(soc, k, len(z1))
sec2_5_mts = mts_order_fit(soc, k, len(z1))
print(mts.round(4))

# %% [markdown]
# ## 2.7 — Multivariate Ljung–Box statistics of the VAR(2) residuals
#
# ```r
# resi=m1$residuals; mq(resi,adj=18)
# ```
#
# ```stata
# var uk ca us, lags(1/2)
# predict double r_uk, residuals equation(uk)        // ... for each equation
# pmq ex2_7_mq 24 18 r_uk r_ca r_us                  // stata/pmq.ado: mq's formula in Mata
# ```
#
# $Q_k(m) = T^2 \sum_{\ell=1}^m \operatorname{tr}(\hat\Gamma_\ell'\hat\Gamma_0^{-1}\hat\Gamma_\ell\hat\Gamma_0^{-1})/(T-\ell)$
# with MTS's cross-covariances, referred to $\chi^2(9m - 18)$; as in `mq`,
# the p-value is given only where the degrees of freedom exceed 8. Stata has
# no multivariate portmanteau test, so the do-file computes the same formula
# in Mata on Stata's residuals. Book: Q(1) 0.816, Q(3) 16.665 (p 0.05),
# Q(24) 202.141 (p 0.41).

# %%
q = sp.mq(v.residuals, lags=24, adj=18)
ex2_7_mq = scalars(**{f"Q{m}": q.loc[m, "Q"] for m in q.index},
                   **{f"p{m}": q.loc[m, "p"] for m in q.index if q.loc[m, "df"] > 8})
print(q.round(4))

# %% [markdown]
# ## 2.8 — Joint test of the coefficients with small $t$ ratios
#
# ```r
# m3=VARchi(z,p=2); m3=VARchi(z,p=2,thres=1.96)
# ```
#
# ```stata
# var uk ca us, lags(1/2) dfk
# test [uk]L.ca = 0                                 // ... accumulate every |t| < 1.645
# ```
#
# `VARchi` takes the least-squares fit (divisor $T - (kp+1)$, `se_df="r"`,
# Stata's `dfk`) and tests jointly that every coefficient with $|t|$ below
# the threshold is zero. Book: 8 coefficients, $\chi^2$ = 15.16379
# (p 0.05604) at 1.645; 10 coefficients, 31.68739 (p 0.000451) at 1.96.

# %%
out = {}
for tag, thres in (("1645", 1.645), ("196", 1.96)):
    small = [n for n, tv in ls.tvalues.items() if abs(tv) < thres]
    w = sp.test(ls, [f"{n} = 0" for n in small])
    out.update({f"chi2_{tag}": w["statistic"], f"df_{tag}": len(small), f"p_{tag}": w["pvalue"]})
ex2_8_varchi = scalars(**out)
print(ex2_8_varchi)

# %% [markdown]
# ## 2.8 — The refined VAR(2)
#
# ```r
# m2=refVAR(m1,thres=1.96)
# ```
#
# ```stata
# constraint define 1 [uk]L.us = 0                  // ... the book's nine zeros
# var uk ca us, lags(1/2) constraints(1/9)
# ```
#
# The zeros are those of the book's refined model (uk: $L_1$ us and all of
# $L_2$; ca: the constant, $L_2$ ca and $L_2$ us; us: $L_2$ ca and $L_2$ us).
# `refVAR` re-estimates each equation by least squares; StatsPAI and Stata
# fit the constrained system by iterated SUR. Book: uk constant 0.1628
# (s.e. 0.0681), uk on $L_1$ uk 0.467, us on $L_2$ uk −0.301.

# %%
zeros = ["uk:L1.us", "uk:L2.uk", "uk:L2.ca", "uk:L2.us", "ca:_cons", "ca:L2.ca", "ca:L2.us",
         "us:L2.ca", "us:L2.us"]
rv = sp.var(z, K, lags=2, constraints={n: 0.0 for n in zeros})
for e in K:
    globals()[f"ex2_8_refvar_{e}"] = eq_fit(rv, e)
ex2_8_refvar_stats = scalars(**{f"sig_{a}_{b}": rv.sigma_u.loc[a, b] for i, a in enumerate(K) for b in K[i:]},
                             ll=rv.log_likelihood)
print(pd.concat([rv.params, rv.std_errors], axis=1, keys=["coef", "se"]).round(4))
print(rv.sigma_u.round(6))

# %% [markdown]
# ## 2.10 — Forecasts
#
# ```r
# VARpred(m1,8)
# ```
#
# ```stata
# quietly var uk ca us, lags(1/2)
# fcast compute f_, step(8)
# ```
#
# The point forecasts are the book's (uk: 0.3129, 0.2647, …). The
# standard errors that ignore parameter uncertainty are the book's
# "Standard Errors of predictions" (0.5315, 0.5804, …); Stata's (and
# `param_uncertainty=True`) add the estimation error.

# %%
fc0 = v.forecast(8)
fc = v.forecast(8, param_uncertainty=True)
ex2_10_fcast = scalars(**{f"{e}_{h}": fc.loc[h, e] for e in K for h in range(1, 9)})
ex2_10_fcast_se = scalars(**{f"{e}_{h}": fc.loc[h, f"{e}_se"] for e in K for h in range(1, 9)})
print(pd.concat({"forecast": fc[K], "se (book)": fc0[[f"{e}_se" for e in K]],
                 "se (Stata)": fc[[f"{e}_se" for e in K]]}, axis=1).round(4))

# %% [markdown]
# ## 2.11 — Impulse response functions
#
# ```r
# VARirf(Phi,Sig); VARirf(Phi,Sig,orth=F)     # of the refined model
# ```
#
# ```stata
# irf create var2, set(ch02_irf) step(12)
# irf table oirf irf                          // with asymptotic standard errors
# ```


# %%
def irf_fits(v, tag, orthogonal, steps=12):
    r = sp.irf(v, steps, orthogonal=orthogonal, ci="asymptotic")
    for key, path in r["irf"].items():
        imp, resp = [s.strip() for s in key.split("->")]
        idx = [f"s{h}" for h in range(0, steps + 1)]
        globals()[f"ex2_11_{tag}_{imp}_{resp}"] = Fit(pd.Series(path, index=idx), pd.Series(r["se"][key], index=idx))


irf_fits(v, "oirf", True)
irf_fits(v, "irf", False)
print(ex2_11_oirf_uk_ca)

# %% [markdown]
# ## 2.12 — Forecast error variance decomposition
#
# ```r
# FEVdec(Phi,Theta,Sig,lag=5)                 # of the refined model
# ```
#
# ```stata
# irf table fevd
# ```
#
# Share of the forecast-error variance of the response due to the
# (Cholesky) shock, horizons 1 to 6.

# %%
f = v.fevd(6)
f = f[f.period >= 1]
ex2_12_fevd = scalars(**{f"{r.shock}_{r.response}_{r.period}": r.fevd for r in f.itertuples()})
print(f.pivot_table(index=["response", "period"], columns="shock", values="fevd").round(4))
