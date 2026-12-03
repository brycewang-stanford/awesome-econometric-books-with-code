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
# robust variances, the Sargan, Basmann and Hansen J tests, the
# Kleibergen–Paap and Cragg–Donald statistics, the Anderson–Rubin test and
# the Durbin endogeneity test. What it lacks — a HAC weight matrix, the
# Hansen J after robust 2SLS, the C statistic of `orthog()`, the Pagan–Hall
# test — is written out in NumPy in [`bm_iv.py`](bm_iv.py) with `ivreg2`'s
# formulas.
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
# (two lags). `sp.iv` has no HAC option; `bm_iv.fit` computes it.

# %%
ph = read("phillips").sort_values("year").reset_index(drop=True)
ex8_4 = summ(ph[ph["cinf"].notna()], ["cinf", "unem"])
ph["L2_unem"], ph["L3_unem"] = ph["unem"].shift(2), ph["unem"].shift(3)
y, X, Z, names, _ = bm_iv.design(ph, "cinf", [], ["unem"], ["L2_unem", "L3_unem"])
hac = bm_iv.fit(y, X, Z, names, robust=True, bw=3, gmm2s=True)
ex8_5 = hac
ex8_5_stats = scalars(j=hac.j, jdf=hac.jdf)
print(pd.DataFrame({"b": hac.params, "se": hac.std_errors}), "J =", round(hac.j, 4))

# %% [markdown]
# ## Testing a subset of the overidentifying restrictions: the C statistic
#
# `orthog(s)` asks whether `s` is a valid instrument: the J statistic of the
# full model minus the J of the model in which `s` is not used as an
# instrument (it stays a regressor), with the restricted model's moment
# covariance taken from the full one.

# %%
y, X, Z, names, _ = bm_iv.design(g, "lw", EXOG + YEARS, ["iq"], ["med", "kww", "age", "mrt"])
zcols = ["med", "kww", "age", "mrt"] + EXOG + YEARS + ["_cons"]
# Stata: ivreg2 ..., gmm2s robust orthog(s)
ex8_6 = ex8_3
c_s, j_full = bm_iv.cstat(y, X, Z, names, [i for i, c in enumerate(zcols) if c != "s"])
ex8_6_c = scalars(cstat=c_s, cstatdf=1, j=j_full)
# Stata: ivreg2 ..., gmm2s robust orthog(age mrt)
ex8_7 = ex8_3
c_am, _ = bm_iv.cstat(y, X, Z, names, [i for i, c in enumerate(zcols) if c not in ("age", "mrt")])
ex8_7_c = scalars(cstat=c_am, cstatdf=2, j=j_full)
print("C(s) =", c_s, " C(age mrt) =", c_am)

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
# `ivreg2 investment (income = L(1/2).income), robust bw(5)`. (The book
# follows it with `actest`, the Cumby–Huizinga test for autocorrelation,
# which neither StatsPAI nor this port has.)

# %%
lu = webuse("lutkepohl").sort_values("qtr").reset_index(drop=True)
lu["L1_income"], lu["L2_income"] = lu["income"].shift(1), lu["income"].shift(2)
y, X, Z, names, _ = bm_iv.design(lu, "investment", [], ["income"], ["L1_income", "L2_income"])
hac2 = bm_iv.fit(y, X, Z, names, robust=True, bw=5)
ex8_11 = hac2
ex8_11_stats = scalars(j=hac2.j, jdf=hac2.jdf)
print(pd.DataFrame({"b": hac2.params, "se": hac2.std_errors}))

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
# estimation is `sp.iv`. Its Hansen J after robust 2SLS comes from
# `bm_iv.fit`.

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
    y, X, Z, names, _ = bm_iv.design(data, "lw", exog, [endog], excluded)
    return ordered(m, endog, *exog), bm_iv.fit(y, X, Z, names, robust=True).j, len(excluded) - 1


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
# (iq = kww age) (s = med age), vce(robust)`. Its point estimates are OLS
# of `wage` on the regressors and the residuals of the two first stages; the
# do-file computes these in Stata 18 (the `cfregress` standard errors, which
# allow for the generated residuals, are not compared).

# %%
yrs = " + ".join(YEARS)
v_iq = sp.regress(f"iq ~ expr + tenure + rns + smsa + {yrs} + kww + age", data=g)
v_s = sp.regress(f"s ~ expr + tenure + rns + smsa + {yrs} + med + age", data=g)
g["v_iq"], g["v_s"] = v_iq.residuals(), v_s.residuals()
cf = sp.regress(f"wage ~ expr + tenure + rns + smsa + {yrs} + iq + s + v_iq + v_s", data=g, robust="hc1")
ex8_19 = scalars(**{v: cf.params[v if v != "_cons" else "Intercept"]
                    for v in ["expr", "tenure", "rns", "smsa", "iq", "s", "v_iq", "v_s", "_cons"]})
print(cf.params[["iq", "s", "v_iq", "v_s"]])

# %%
PARITY_NOTES = {
    "ex8_5": "HAC two-step GMM (Bartlett, bw 3) in bm_iv.py: sp.iv has no HAC",
    "ex8_6_c": "C statistic in bm_iv.py (no orthog() in StatsPAI)",
    "ex8_7_c": "C statistic in bm_iv.py (no orthog() in StatsPAI)",
    "ex8_9": "Pagan-Hall in bm_iv.py (no ivhettest in StatsPAI)",
    "ex8_10": "ivhettest bug with factor variables (not StatsPAI): with i.year it multiplies each year "
              "dummy from 1967 on by the coefficient of the year before; ex8_10_dummies is the same test "
              "run with the data set's _Iyear_* dummies",
    "ex8_10_dummies": "Pagan-Hall in bm_iv.py",
    "ex8_11": "HAC 2SLS (Bartlett, bw 5) in bm_iv.py: sp.iv has no HAC",
    "ex8_15_stats": "Hansen J after robust 2SLS in bm_iv.py",
    "ex8_16_stats": "Hansen J after robust 2SLS in bm_iv.py",
    "ex8_19": "cfregress (Stata 19): point estimates of the two-step control function only",
}
