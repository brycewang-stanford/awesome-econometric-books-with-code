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
# # Chapter 8 — Instrumental-variables estimators
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Chapter 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The author's do-file is [`original/ch8.do`](original/ch8.do); the Stata
# reference run is [`stata/ch08.do`](stata/ch08.do). Results are numbered
# `ex8_1`, `ex8_2`, ... in the order of the do-file.
#
# The chapter uses `ivregress` and the user-written `ivreg2`, `ivreg2h` and
# `ivhettest`. `sp.iv` covers 2SLS and two-step GMM with classical and
# robust variances (and a HAC weight matrix for GMM), the Sargan, Basmann
# and Hansen J tests, the Kleibergen–Paap and Cragg–Donald statistics, the
# Anderson–Rubin test and the Durbin endogeneity test; `sp.c_statistic`
# (`orthog()`), `sp.iv_redundancy` (`redundant()`), `sp.cumby_huizinga`
# (`actest`) and `sp.pagan_hall` (`ivhettest`) take a 2SLS fit. Two things
# are written out in NumPy in [`bm_iv.py`](bm_iv.py) with `ivreg2`'s
# formulas: the large-sample HAC variance of 2SLS (`ivreg2, robust bw()`)
# and the Pagan–Hall test on the residuals of two-step GMM, which is where
# the book runs `ivhettest`.
#
# `ivreg2` reports large-sample statistics (no `N-K`, HC0, z); in StatsPAI
# that is `small=False`.

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bm_data import read, webuse
from bmfit import Fit, ordered, scalars, summ
import bm_iv

g = read("griliches")
YEARS = [f"_Iyear_{y}" for y in (67, 68, 69, 70, 71, 73)]   # i.year (1966 is the base)
EXOG = ["s", "expr", "tenure", "rns", "smsa"]
ORDER = ["iq", "s", "expr", "tenure", "rns", "smsa", "C(year)"]
ex8_1 = summ(g, ["lw", "s", "expr", "tenure", "rns", "smsa", "iq", "med", "kww", "age", "mrt"])

# %% [markdown]
# ## 2SLS and the test of overidentifying restrictions

# %%
# Stata: ivregress 2sls lw s expr tenure rns smsa i.year (iq = med kww age mrt), first
f4 = "lw ~ (iq ~ med + kww + age + mrt) + s + expr + tenure + rns + smsa + C(year)"
iv4 = sp.iv(f4, data=g, small=False)
print(iv4.summary())
ex8_2 = ordered(iv4, *ORDER)
# Stata: estat overid
dg = iv4.diagnostics
ex8_2_overid = scalars(sargan=dg["Sargan statistic"], basmann=dg["Basmann chi2"], df=dg["Sargan df"])
# the first stage
ex8_2_first = ordered(sp.regress("iq ~ s + expr + tenure + rns + smsa + C(year) + med + kww + age + mrt",
                                 data=g), "s", "expr", "tenure", "rns", "smsa", "C(year)", "med", "kww",
                      "age", "mrt")

# %%
# Stata: ivreg2 lw s expr tenure rns smsa i.year (iq = med kww age mrt), gmm2s robust
gmm4 = sp.iv(f4, data=g, method="gmm", robust="hc1", gmm_vcov="efficient", small=False)
ex8_3 = ordered(gmm4, *ORDER)
d = gmm4.diagnostics
ex8_3_stats = scalars(j=d["Hansen J statistic"], jdf=d["Hansen J df"], idstat=d["KP rk LM"],
                      widstat=d["KP rk Wald F"], cdf=d["First-stage F, non-robust (iq)"])
print(pd.Series(d).loc[["Hansen J statistic", "KP rk LM", "KP rk Wald F"]])

# %% [markdown]
# ## GMM with a HAC weight matrix
#
# `ivreg2 cinf (unem = l(2/3).unem), bw(3) gmm2s robust`: two-step GMM whose
# weight matrix is the Bartlett-kernel long-run covariance with bandwidth 3
# (two lags): `sp.iv(method="gmm", wmatrix="hac", hac_lags=2)` with the
# efficient-GMM variance. The autocovariances run over the rows in their
# order, so the data are sorted by year and the rows the lags leave empty
# are dropped first.

# %%
ph = read("phillips").sort_values("year").reset_index(drop=True)
ex8_4 = summ(ph[ph["cinf"].notna()], ["cinf", "unem"])
ph["L2_unem"], ph["L3_unem"] = ph["unem"].shift(2), ph["unem"].shift(3)
phs = ph.dropna(subset=["cinf", "unem", "L2_unem", "L3_unem"])
hac = sp.iv("cinf ~ (unem ~ L2_unem + L3_unem)", data=phs, method="gmm", wmatrix="hac", hac_lags=2,
            gmm_vcov="efficient", small=False)
ex8_5 = hac
ex8_5_stats = scalars(j=hac.diagnostics["Hansen J statistic"], jdf=hac.diagnostics["Hansen J df"])
print(hac.summary())

# %% [markdown]
# ## Testing a subset of the overidentifying restrictions: the C statistic
#
# `orthog(s)` asks whether `s` is a valid instrument: the J statistic of the
# full model minus the J of the model in which `s` is not used as an
# instrument (it stays a regressor), with the restricted model's moment
# covariance taken from the full one. `sp.c_statistic` takes the robust
# 2SLS fit: after efficient GMM, `ivreg2`'s C uses the same 2SLS-residual
# moment covariance.

# %%
iv4r = sp.iv(f4, data=g, robust="hc1", small=False)
# Stata: ivreg2 ..., gmm2s robust orthog(s)
ex8_6 = ex8_3
c = sp.c_statistic(iv4r, "s")
ex8_6_c = scalars(cstat=c["statistic"], cstatdf=c["df"], j=c["j_full"])
# Stata: ivreg2 ..., gmm2s robust orthog(age mrt)
ex8_7 = ex8_3
c2 = sp.c_statistic(iv4r, ["age", "mrt"])
ex8_7_c = scalars(cstat=c2["statistic"], cstatdf=c2["df"], j=c2["j_full"])
print("C(s) =", c["statistic"], " C(age mrt) =", c2["statistic"])

# %%
# Stata: ivreg2 lw s expr tenure rns smsa i.year (iq = med kww), gmm2s robust
f2 = "lw ~ (iq ~ med + kww) + s + expr + tenure + rns + smsa + C(year)"
gmm2 = sp.iv(f2, data=g, method="gmm", robust="hc1", gmm_vcov="efficient", small=False)
ex8_8 = ordered(gmm2, *ORDER)
ex8_8_stats = scalars(j=gmm2.diagnostics["Hansen J statistic"], jdf=gmm2.diagnostics["Hansen J df"])

# %% [markdown]
# **The Pagan–Hall test** (`ivhettest`) of heteroskedasticity after IV,
# first with the levels of the instruments as indicator variables, then
# with the fitted value and its square.
#
# With `i.year` in the model, `ivhettest, fitsq` lines up the coefficient
# vector (which includes the zero of the base year) with the list of
# regressors (which does not), so from 1967 on each year dummy is multiplied
# by the coefficient of the year before. The do-file also runs it with the
# year dummies `_Iyear_*` of the data set, which gives the statistics
# computed here.
#
# The book runs `ivhettest` after two-step GMM, so the statistics use the
# GMM residuals. `sp.pagan_hall` takes a 2SLS fit (its residuals), so here
# they are computed in [`bm_iv.py`](bm_iv.py) on the GMM fit.

# %%
yy, XX, ZZ, nn, _ = bm_iv.design(g, "lw", EXOG + YEARS, ["iq"], ["med", "kww"])
fit2 = bm_iv.fit(yy, XX, ZZ, nn, robust=True, gmm2s=True)
Xhat = ZZ @ np.linalg.lstsq(ZZ, XX, rcond=None)[0]
# Stata: ivhettest, all
ph_lev = bm_iv.pagan_hall(fit2.resid, XX, Xhat, ZZ[:, :-1])
ex8_9 = scalars(**ph_lev)
# Stata: ivhettest, fitsq all
yhat = Xhat @ fit2.params.to_numpy()
ph_fit = bm_iv.pagan_hall(fit2.resid, XX, Xhat, np.c_[yhat, yhat ** 2])
ex8_10 = scalars(**ph_fit)
ex8_10_dummies = scalars(**ph_fit)
print(pd.DataFrame([ph_lev, ph_fit], index=["levels of IVs", "fitted value & square"]))

# %% [markdown]
# ## 2SLS with HAC standard errors
#
# `ivreg2 investment (income = L(1/2).income), robust bw(5)`: 2SLS with
# large-sample HAC standard errors (Bartlett, bandwidth 5), computed in
# `bm_iv.fit`; `sp.iv` offers a HAC weight matrix for GMM, not this
# variance for 2SLS. The book follows it with `actest, lags(8)`, the
# Cumby–Huizinga test that the error is not autocorrelated at lags 1–8,
# under conditional homoskedasticity: `sp.cumby_huizinga(q=0, s=8,
# vce="iid")` on the 2SLS fit. Its second call, `actest, lags(8) robust
# bw(4) kernel(bartlett)`, uses a HAC long-run covariance that
# `sp.cumby_huizinga` does not offer, and is not covered.

# %%
lu = webuse("lutkepohl").sort_values("qtr").reset_index(drop=True)
lu["L1_income"], lu["L2_income"] = lu["income"].shift(1), lu["income"].shift(2)
y, X, Z, names, _ = bm_iv.design(lu, "investment", [], ["income"], ["L1_income", "L2_income"])
hac2 = bm_iv.fit(y, X, Z, names, robust=True, bw=5)
ex8_11 = hac2
ex8_11_stats = scalars(j=hac2.j, jdf=hac2.jdf)
print(pd.DataFrame({"b": hac2.params, "se": hac2.std_errors}))
# Stata: actest, lags(8)
lus = lu.dropna(subset=["investment", "income", "L1_income", "L2_income"])
iv11 = sp.iv("investment ~ (income ~ L1_income + L2_income)", data=lus, robust="hc1", small=False)
ac = sp.cumby_huizinga(iv11, q=0, s=8, vce="iid")
ex8_11_ac = scalars(chi2=ac["statistic"], df=ac["df"])
print(ac["statistic"], ac["pvalue"])

# %% [markdown]
# ## Weak instruments

# %%
# Stata: ivreg2 lw s expr tenure rns smsa i.year (iq = age mrt), ffirst
fw = "lw ~ (iq ~ age + mrt) + s + expr + tenure + rns + smsa + C(year)"
weak = sp.iv(fw, data=g, small=False)
ex8_12 = ordered(weak, *ORDER)
dw = weak.diagnostics
ar = sp.anderson_rubin_test(g, y="lw", endog="iq", instruments=["age", "mrt"],
                            exog=EXOG + YEARS, h0=0)
print({k: v for k, v in ar.items() if not isinstance(v, (list, dict, np.ndarray))})
n_w, k_z = int(weak.nobs), 2
ar_f = ar["statistic"] if "statistic" in ar else ar["ar_stat"]
ex8_12_stats = scalars(sargan=dw["Sargan statistic"], idstat=dw["KP rk LM"],
                       cdf=dw["First-stage F (iq)"], arf=ar_f,
                       archi2=ar_f * k_z * n_w / (n_w - len(weak.params) - k_z + 1))
print(weak.summary())
# Stata: ... redundant(mrt): is mrt redundant given age?
red = sp.iv_redundancy(weak, "mrt")
ex8_12_red = scalars(stat=red["statistic"], df=red["df"])
print(red["statistic"], red["pvalue"])

# %% [markdown]
# ## Testing for endogeneity

# %%
# Stata: ivreg2 ... (iq = med kww), small; regress ... iq; hausman iv ., constant sigmamore
iv_small = sp.iv(f2, data=g)
ols = sp.regress("lw ~ s + expr + tenure + rns + smsa + C(year) + iq", data=g)
ex8_13_iv = ordered(iv_small, *ORDER)
ex8_13_ols = ordered(ols, "s", "expr", "tenure", "rns", "smsa", "C(year)", "iq")
h = sp.hausman(iv_small, ols, constant=True, sigmamore=True)
ex8_13 = scalars(chi2=h["statistic"], df=h["df"], p=h["pvalue"])
print(h)

# %%
# Stata: ivreg2 lw s expr tenure rns smsa i.year (iq=med kww), endog(iq) small
ex8_14 = ex8_13_iv
en = sp.estat(iv_small, "endogenous", print_results=False)
ex8_14_endog = scalars(estat=en["durbin"], df=1, p=en["durbin_pvalue"])
print(en["durbin"], en["statistic"])

# %% [markdown]
# ## Lewbel's heteroskedasticity-based instruments
#
# `ivreg2h` (Baum and Schaffer) builds instruments `(z - z̄) ε̂` from the
# residuals `ε̂` of the regression of the endogenous variable on the
# exogenous ones, then runs `ivreg2`. The instruments are plain pandas; the
# estimation and the Hansen J after robust 2SLS are `sp.iv`'s.

# %%
def lewbel(data, endog, exog, z):
    """``exog``: the regressors of the first stage (``ivreg2h`` uses all the
    included exogenous variables for ``GenInst`` and only the ``z()`` list
    for ``GenExtInst``)."""
    first = sp.regress(f"{endog} ~ " + " + ".join(exog), data=data)
    e = first.residuals()
    out = data.loc[first.sample_index].copy()
    names = []
    for v in z:
        out[f"{endog}_{v}_g"] = (out[v] - out[v].mean()) * e
        names.append(f"{endog}_{v}_g")
    return out, names


def iv_robust(data, endog, exog, excluded):
    """ivreg2 ..., robust: 2SLS with HC0 standard errors and the Hansen J."""
    m = sp.iv(f"lw ~ ({endog} ~ " + " + ".join(excluded) + ") + " + " + ".join(exog), data=data,
              robust="hc1", small=False)
    return ordered(m, endog, *exog), m.diagnostics["Hansen J statistic"], m.diagnostics["Hansen J df"]


X4 = ["expr", "tenure", "rns", "smsa"]
# Stata: ivreg2h lw expr tenure rns smsa (iq =), robust
gl, gen4 = lewbel(g, "iq", X4, X4)
ex8_15, j15, jdf15 = iv_robust(gl, "iq", X4, gen4)
ex8_15_stats = scalars(j=j15, jdf=jdf15)
# Stata: ivreg2 lw expr tenure rns smsa (iq =_Iyear*), robust
ex8_16, j16, jdf16 = iv_robust(g, "iq", X4, YEARS)
ex8_16_stats = scalars(j=j16, jdf=jdf16)
# Stata: ivreg2h lw expr tenure rns smsa (iq =_Iyear*), z(expr tenure) robust
gl2, gen2 = lewbel(g, "iq", X4, ["expr", "tenure"])
ex8_17_StdIV, ex8_17_StdIV_stats = ex8_16, ex8_16_stats
ex8_17_GenInst, j, jdf = iv_robust(gl2, "iq", X4, gen2)
ex8_17_GenInst_stats = scalars(j=j, jdf=jdf)
# GenExtInst: ivreg2h's first stage is the regression on the z() list only
gl3, gen3 = lewbel(g, "iq", ["expr", "tenure"], ["expr", "tenure"])
ex8_17_GenExtInst, j, jdf = iv_robust(gl3, "iq", X4, gen3 + YEARS)
ex8_17_GenExtInst_stats = scalars(j=j, jdf=jdf)
print(pd.DataFrame({"StdIV": ex8_16.params, "GenInst": ex8_17_GenInst.params,
                    "GenExtInst": ex8_17_GenExtInst.params}))

# %% [markdown]
# ## Two endogenous regressors

# %%
g["wage"] = np.exp(g["lw"]).astype(np.float32).astype(float)
# Stata: ivregress 2sls wage expr tenure rns smsa i.year (iq s = med kww age), vce(robust)
ex8_18 = ordered(sp.iv("wage ~ (iq + s ~ med + kww + age) + expr + tenure + rns + smsa + C(year)",
                       data=g, robust="hc1", small=False),
                 "iq", "s", "expr", "tenure", "rns", "smsa", "C(year)")
print(ex8_18.params)

# %% [markdown]
# **Control function.** The book ends with Stata 19's `cfregress wage ...
# (iq = kww age) (s = med age), vce(robust)`, which is `sp.cfregress`. Its
# point estimates are OLS of `wage` on the regressors and the residuals of
# the two first stages; the do-file computes these in Stata 18 (the
# `cfregress` standard errors, which allow for the generated residuals, are
# not compared: there is no Stata 19 here).

# %%
cf = sp.cfregress(g, "wage", exog=["expr", "tenure", "rns", "smsa"] + YEARS,
                  endog={"iq": ["kww", "age"], "s": ["med", "age"]})
ex8_19 = scalars(**{v: cf.params[{"v_iq": "cf_iq", "v_s": "cf_s"}.get(v, v)]
                    for v in ["expr", "tenure", "rns", "smsa", "iq", "s", "v_iq", "v_s", "_cons"]})
print(cf.summary())

# %%
PARITY_NOTES = {
    "ex8_9": "Pagan-Hall on the two-step GMM residuals in bm_iv.py (sp.pagan_hall takes a 2SLS fit)",
    "ex8_10": "ivhettest bug with factor variables (not StatsPAI): with i.year it multiplies each year "
              "dummy from 1967 on by the coefficient of the year before; ex8_10_dummies is the same test "
              "run with the data set's _Iyear_* dummies",
    "ex8_10_dummies": "Pagan-Hall on the two-step GMM residuals in bm_iv.py",
    "ex8_11": "large-sample HAC 2SLS (Bartlett, bw 5) in bm_iv.py: sp.iv's HAC option is the GMM weight matrix",
    "ex8_19": "cfregress (Stata 19): point estimates of the two-step control function only",
}
