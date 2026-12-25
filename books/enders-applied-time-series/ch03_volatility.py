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
# # Chapter 3 — Modeling volatility
#
# Enders, *Applied Econometric Time Series* (4th ed., 2015), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do). Example ids carry the page
# of the author's RATS program (`sec3_158_...` follows `AETS4p158.RPF`).
#
# | RATS | StatsPAI | Stata |
# |---|---|---|
# | `statistics` | `sp.sumstats` | `summarize, detail` |
# | `boxjenk(const,ar=2)` | `sp.arima(y, order=(2, 0, 0))` | `arima y, ar(1/2)` |
# | `linreg r2 ; # constant r2{1 to q}` + `exclude` (ARCH LM) | `sp.regress` + `sp.test` | `regress` + `test` |
# | `garch(p=1,q=1,reg) / y ; # constant y{1 2}` | `sp.garch(y, ar=2)` | `arch y, ar(1/2) arch(1) garch(1)` |
# | `garch(...,dist=t)` | `dist="t"` | `distribution(t)` |
# | `boxjenk(const,ar=||1,3||)` (subset lags) | `sp.arima(order=([1, 3], 0, 0), method="statespace")` | `arima, ar(1 3)` |
# | `garch(reg) / y ; # constant %mvgavge{1}` | `sp.garch(y, ma=1)` | `arch y, ma(1) arch(1) garch(1)` |
# | `garch(...,i=drift)` | `model="igarch"` | `arch, constraints()` with `[ARCH]L.arch + [ARCH]L.garch = 1` |
# | `garch(...) ; # ... %garchv` | `in_mean=True` | `archm` |
# | `garch(...,asymmetric)` (TARCH) | `model="gjr"` | `arch(1) tarch(1) garch(1)` |
# | `garch(...,exp,asymmetric)` (EGARCH) | `model="egarch"` | `earch(1) egarch(1)` |
# | `garch(q=12)` | `sp.garch(p=0, q=12)` | `arch(1/12)` |
#
# **How these numbers compare with the book's.** RATS's `garch` with
# `regressors` puts the lagged returns in the mean as regressors and drops
# the first two observations; `sp.garch(ar=2)` writes the same AR(2) mean
# as AR disturbances with a pre-sample value of zero and keeps every
# observation, as Stata's `arch, ar(1/2)` does. The two parametrisations
# have the same AR coefficients; the intercept is the mean of the series
# instead of the regression constant. RATS starts the variance recursion
# from the sample variance of the residuals, Stata (and `sp.garch`'s
# default `presample="stata"`) from the mean of the squared residuals.
# Standard errors are from the observed information on both sides
# (`vce="oim"`, Stata `technique(nr)`).
#
# **Not covered.** The spread's
# ARCH(2), GARCH(2, 1) and GARCH(1, 2) (page 136): Stata does not converge
# or stops at a lower local maximum. Variance regressors (RATS
# `xregressors`, the break dummy of page 135): `sp.garch` 1.48.0 puts
# regressors in the mean only (`exog=`). Multivariate GARCH (CCC, DCC,
# diagonal VECH, BEKK) and the volatility impulse responses of page 173:
# StatsPAI has no multivariate GARCH. Histograms, density and Q–Q plots.
#
# Original code for this chapter:
# [`AETS4p134(AllExamplesUsingOIL).RPF`](original/TextExamples/AETS4p134(AllExamplesUsingOIL).RPF),
# [`AETS4p135.RPF`](original/TextExamples/AETS4p135.RPF),
# [`AETS4p136.RPF`](original/TextExamples/AETS4p136.RPF),
# [`AETS4p158.RPF`](original/TextExamples/AETS4p158.RPF),
# [`AETS4p169.RPF`](original/TextExamples/AETS4p169.RPF)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aets_data import frame
from aetsfit import arch_fit, arima_fit, corrgram_fit, describe, gjr_fit, lagged, lb, scalars, test_fit

PARITY_NOTES = {
    "sec3_134_igarch": "a flat likelihood: with its default difference steps Stata's arch is up to 9e-6 off. The do-file "
                       "takes the last Newton steps from Stata's own estimates with smaller difference steps "
                       "(stata/tsfine.ado)",
    "sec3_134_igarch_archlm": "from the standardised residuals of sec3_134_igarch (same do-file run)",
    "sec3_134_igarch_archlm_reg": "from the standardised residuals of sec3_134_igarch (same do-file run)",
    "sec3_134_garchm": "log likelihoods equal; estimates within 2e-5 (relative, the mean constant 0.0256), "
                       "standard errors within 5e-4: sp.garch's numerical Hessian (MA mean, ARCH in mean) "
                       "against Stata's",
    "sec3_134_tarch": "log likelihoods equal; estimates within 1.4e-5, standard errors within 1.3e-4 "
                      "(numerical Hessians)",
    "sec3_134_signbias3": "regression on the standardised residuals of the IGARCH model. The do-file takes the last Newton "
                    "steps from Stata's own estimates with smaller difference steps (stata/tsfine.ado)",
    "sec3_158_tarch_t": "with constraints='positive_variance' sp.garch reaches Stata's maximum (alpha = -0.022, log "
                    "likelihood -4524.62). The do-file takes the last Newton steps from Stata's own estimates with "
                    "smaller difference steps (stata/tsfine.ado)",
    "sec3_158_egarch_t": "with its default difference steps Stata's standard errors are up to 4e-3 off (the absolute-value term puts "
                    "kinks in the likelihood). The do-file takes the last Newton steps from Stata's own estimates with "
                    "smaller difference steps (stata/tsfine.ado)",
    "sec3_158_arch12": "alpha1 = 0.00026 is near zero and the likelihood hardly pins it down. The do-file takes the last "
                    "Newton steps from Stata's own estimates with smaller difference steps (stata/tsfine.ado)",
}


def subset(y, ar=0, ma=0):
    """Exact ML ARMA with subset lags (state space), observed-information SEs."""
    return sp.arima(np.asarray(y, float), order=(ar, 0, ma), trend="c", vce="oim", method="statespace")


def arch_lm(e, q):
    """ARCH LM regression: squared residuals on q of their lags, the F test of the lags."""
    e2 = pd.Series(np.asarray(e, float) ** 2, name="e2")
    d = pd.concat([e2, lagged(e2, range(1, q + 1))], axis=1)
    lags = [f"e2_l{k}" for k in range(1, q + 1)]
    r = sp.regress("e2 ~ " + " + ".join(lags), data=d)
    return r, test_fit(sp.test(r, [f"{v}=0" for v in lags]))


# %% [markdown]
# ## Page 134 — The price of oil (`oil`)
#
# ```
# set rate = 100.0*(log(spot)-log(spot{1}))
# sta rate
# boxjenk(const,ar=||1,3||) rate ; boxjenk(const,ma=||1,3||) rate 1987:06:12 *
# boxjenk(const,ar=1,ma=||3||) rate 1987:06:12 *
# set ustd = resids^2 ; lin ustd ; # constant ustd{1 to 4} ; exc ; # ustd{1 to 4}
# ```
#
# Weekly percentage changes in the spot price, May 1987 – November 2013.
# The three ARMA models have subset lags (`sp.arima` with lag lists, see
# Chapter 2); the MA(1, 3) model is the one the book keeps, and the ARCH LM
# test is run on its residuals. The models start in June 1987 (observation
# 5 of the change), as in the program.

# %%
oil = frame("oil")
oil["rate"] = 100 * np.log(oil.spot).diff()
sec3_134_stats = describe(oil.rate)
rate = oil.rate.iloc[4:].to_numpy()
sec3_134_ar13 = arima_fit(subset(rate, ar=[1, 3]))
sec3_134_ar1_ma3 = arima_fit(subset(rate, ar=[1], ma=[3]))
m = subset(rate, ma=[1, 3])
sec3_134_ma13 = arima_fit(m)
sec3_134_ma13_q = lb(m.residuals, [4, 8], model_df=2)
r, sec3_134_archlm = arch_lm(m.residuals, 4)
sec3_134_archlm_reg = r
print(sec3_134_stats, sec3_134_ma13, sec3_134_archlm, sep="\n\n")

# %% [markdown]
# ### GARCH models of the oil price, MA(1) mean
#
# ```
# garch(reg,p=1,q=1,hseries=hh,resids=resids) / rate ; # constant %mvgavge{1}
# garch(reg,p=1,q=1,dist=t) / rate ; # constant %mvgavge{1}
# garch(reg,p=1,q=1,i=drift) / rate ; # constant %mvgavge{1}
# garch(reg,p=1,q=1) / rate ; # constant %mvgavge{1} %garchv
# garch(reg,asymmetric) / rate ; # constant %mvgavge{1}
# garch(reg,exp,asymmetric,hseries=hh) / rate ; # constant %mvgavge{1}
# ```
#
# The mean is a constant and an MA(1) term (`sp.garch(ma=1)`, Stata
# `arch rate, ma(1)`), on the sample of the ARMA models. The integrated
# GARCH with a drift (`i=drift`) is `model="igarch"`, alpha + beta = 1 with
# omega free (Stata `constraint 1 [ARCH]L.arch + [ARCH]L.garch = 1`); the
# GARCH-in-mean puts the conditional variance in the mean (`in_mean=True`,
# Stata `archm`). The asymmetric models are the TARCH and the EGARCH of
# page 158, with normal errors and without AR terms.

# %%
sec3_134_garch = arch_fit(sp.garch(rate, ma=1, vce="oim"))
sec3_134_garch_t = arch_fit(sp.garch(rate, ma=1, dist="t", vce="oim"))
ig = sp.garch(rate, ma=1, model="igarch", vce="oim")
sec3_134_igarch = arch_fit(ig)
sec3_134_garchm = arch_fit(sp.garch(rate, ma=1, in_mean=True, vce="oim"))
sec3_134_tarch = gjr_fit(sp.garch(rate, ma=1, model="gjr", vce="oim"))
sec3_134_egarch = arch_fit(sp.garch(rate, ma=1, model="egarch", vce="oim"))
print(sec3_134_garch, sec3_134_igarch, sec3_134_garchm, sep="\n\n")

# %% [markdown]
# The program keeps the IGARCH and checks its standardised residuals:
# Ljung–Box Q(15) of `stdu` and of its square, the ARCH LM test with five
# lags, the leverage regression of `stdu²` on three lags of `stdu`, and the
# Engle–Ng sign-bias regressions.
#
# ```
# set stdu = %resids/sqrt(hh) ; @regcorrs(qstats,number=15) stdu ; @archtest(lags=5) stdu
# linreg stdusq ; # constant stdu{1 2 3} ; exclude ; # stdu{1 2 3}
# set dsign = stdu<0 ; linreg stdusq ; # constant dsign{1}
# linreg stdusq ; # constant dsign{1} dsignu{1} dsignpu{1}
# ```

# %%
stdu = pd.Series(np.asarray(ig.std_residuals, float), name="stdu")
sec3_134_igarch_q = lb(stdu, [15])
sec3_134_igarch_q2 = lb(stdu ** 2, [15])
sec3_134_igarch_archlm_reg, sec3_134_igarch_archlm = arch_lm(stdu, 5)
lev = pd.concat([(stdu ** 2).rename("stdusq"), lagged(stdu, [1, 2, 3])], axis=1)
sec3_134_leverage_reg = sp.regress("stdusq ~ stdu_l1 + stdu_l2 + stdu_l3", data=lev)
sec3_134_leverage = test_fit(sp.test(sec3_134_leverage_reg, ["stdu_l1=0", "stdu_l2=0", "stdu_l3=0"]))
dsign = (stdu < 0).astype(float)
lev["dsign_l1"] = dsign.shift(1)
lev["dsignu_l1"] = (dsign * stdu).shift(1)
lev["dsignpu_l1"] = ((1 - dsign) * stdu).shift(1)
sec3_134_signbias = sp.regress("stdusq ~ dsign_l1", data=lev)
sec3_134_signbias3 = sp.regress("stdusq ~ dsign_l1 + dsignu_l1 + dsignpu_l1", data=lev)
print(sec3_134_igarch_q, sec3_134_leverage, sec3_134_signbias3.summary(), sep="\n\n")

# %% [markdown]
# ## Pages 135–136 — Volatility of real GDP growth (`real`)
#
# ```
# log rgdp / ly ; dif ly / dly
# lin dly / resids ; # constant dly{1}
# set r2 = resids^2 ; lin r2 ; # constant r2{1 to 4}
# ```

# %%
real = frame("real")
real["dly"] = np.log(real.rgdp).diff()
real["dly_l1"] = real.dly.shift(1)
sec3_135_ar1 = sp.regress("dly ~ dly_l1", data=real)
e = (real.dly - sec3_135_ar1.params["Intercept"] - sec3_135_ar1.params["dly_l1"] * real.dly_l1).dropna()
sec3_135_archlm_reg, sec3_135_archlm = arch_lm(e, 4)
print(sec3_135_ar1.summary(), sec3_135_archlm, sep="\n\n")

# %% [markdown]
# ## Pages 136–141 — ARCH effects in the spread (`quarterly`)
#
# ```
# box(constant,ar=2,ma=||1,7||,define=arma) y / resids
# set r2 = resids**2 ; lin r2 ; # constant r2{1 to 7} ; exc ; # r2{1 to 7}
# ```
#
# The ARMA(2, (1, 7)) of the spread on the whole sample (a subset model), Ljung–Box of the residuals and of their squares, and the
# LM test with seven lags.

# %%
q = frame("quarterly")
y = (q.r5 - q.tbill).to_numpy()
m = subset(y, ar=[1, 2], ma=[1, 7])
sec3_136_arma = arima_fit(m)
e = np.asarray(m.residuals, float)
sec3_136_q = lb(e, [4, 8, 12], model_df=4)
sec3_136_q2 = lb(e ** 2, [4, 8, 12])
sec3_136_archlm_reg, sec3_136_archlm = arch_lm(e, 7)
print(sec3_136_arma, sec3_136_archlm, sep="\n\n")

# %% [markdown]
# ### GARCH models of the spread, ARMA(2, (1, 7)) mean
#
# ```
# garch(regressors,q=1,p=1,...) / y ; # constant y{1 2} %mvgavge{1 7}
# garch(regressors,q=3,...) / y ; # constant y{1 2} %mvgavge{1 7}
# ```
#
# The GARCH(1, 1) and the ARCH(3) of the program with the subset ARMA
# mean: AR(2) disturbances and MA terms at lags 1 and 7
# (`sp.garch(ar=2, ma=[1, 7])`, Stata `arch y, ar(1 2) ma(1 7)`). The
# program's other variance equations are not compared: Stata's Newton–Raphson
# does not converge for the GARCH(2, 1) and the GARCH(1, 2), and for the
# ARCH(2) it stops at a lower local maximum (log likelihood −122.24) than
# `sp.garch` (−120.48).

# %%
sec3_136_garch = arch_fit(sp.garch(y, ar=2, ma=[1, 7], vce="oim"))
sec3_136_arch3 = arch_fit(sp.garch(y, ar=2, ma=[1, 7], p=0, q=3, vce="oim"))
print(sec3_136_garch, sec3_136_arch3, sep="\n\n")

# %% [markdown]
# ## Pages 158–165 — The NYSE US 100 (`nyse_returns`)
#
# ```
# cor(qstats,number=25,span=5) rate
# box(constant,ma=1) rate 2000:1:6 * ; box(constant,ma=2) ... ; box(constant,ar=1) ... ; box(constant,ar=2) ...
# box(constant,ar=2) rate / resids ; set r2 = resids**2
# lin r2 ; # constant r2{1 to 5} ; exc ; # r2{1 to 5}
# garch(regressors,q=1,p=1) / rate ; # constant rate{1 2}
# garch(regressors,q=1,p=1,distrib=t) / rate ; # constant rate{1 2}
# garch(dist=t,q=1,p=1,reg,asymmetric) / rate ; # constant rate{1 2}
# garch(dist=t,p=1,q=1,exp,asymmetric,regressors) / rate ; # constant rate{1 2}
# garch(q=12,regressors) / rate ; # constant rate{1 2}
# ```
#
# Daily returns, January 2000 – July 2012 (3,270 returns). The four ARMA
# models start at observation 4 so that all use the same sample.

# %%
ny = frame("nyse_returns")
rate = ny.rate.dropna().to_numpy()
sec3_158_stats = describe(rate)
sec3_158_acf = corrgram_fit(rate, 25, pac=False)
sec3_158_acf_q = lb(rate, [5, 10, 15, 20, 25])
r3 = rate[2:]
for name, (p, qq) in {"ma1": (0, 1), "ma2": (0, 2), "ar1": (1, 0), "ar2": (2, 0)}.items():
    globals()[f"sec3_158_{name}"] = arima_fit(sp.arima(r3, order=(p, 0, qq), trend="c", vce="oim"))
m = sp.arima(rate, order=(2, 0, 0), trend="c", vce="oim")
sec3_158_ar2_full = arima_fit(m)
sec3_158_ar2_full_q = lb(m.residuals, [5, 10, 15, 20, 25], model_df=2)
sec3_158_archlm5_reg, sec3_158_archlm5 = arch_lm(m.residuals, 5)
sec3_158_archlm1_reg, sec3_158_archlm1 = arch_lm(m.residuals, 1)

sec3_158_garch = arch_fit(sp.garch(rate, ar=2, vce="oim"))
sec3_158_garch_t = arch_fit(sp.garch(rate, ar=2, dist="t", vce="oim"))
# Stata's unconstrained maximum has alpha = arch + tarch < 0; constraints=
# "positive_variance" drops sp.garch's alpha >= 0 and only asks for positive
# variances, as Stata's arch does.
sec3_158_tarch_t = gjr_fit(sp.garch(rate, ar=2, dist="t", model="gjr", vce="oim",
                                    constraints="positive_variance"))
sec3_158_egarch_t = arch_fit(sp.garch(rate, ar=2, dist="t", model="egarch", vce="oim"))
sec3_158_arch12 = arch_fit(sp.garch(rate, ar=2, p=0, q=12, vce="oim"))
print(sec3_158_garch_t, sec3_158_tarch_t, sec3_158_egarch_t, sep="\n\n")

# %% [markdown]
# ## Pages 169–171 — Daily exchange rates (`exrates_daily`)
#
# ```
# set sw = 1/sw1 ; log euro / leu ; dif leu / dleu   (pound, franc alike)
# lin dleu ; # constant ; cor(qstats,number=12,span=4) %resids
# set eu2 = %resids^2 ; lin eu2 ; # constant eu2{1 to 5} ; exc ; # eu2{1 to 5}
# garch(q=1,p=1) / dleu
# ```
#
# The dollar prices of the euro, the pound and the Swiss franc (the file
# has francs per dollar). The returns are in log points; RATS's univariate
# GARCH(1, 1) has a constant mean, `sp.garch`'s default.

# %%
fx = frame("exrates_daily")
fx["sw"] = 1 / fx.sw
for name, col in {"euro": "euro", "pound": "pound", "franc": "sw"}.items():
    d = np.log(fx[col]).diff().dropna().to_numpy()
    e = d - d.mean()
    globals()[f"sec3_169_{name}_q"] = lb(e, [4, 8, 12])
    globals()[f"sec3_169_{name}_archlm_reg"], globals()[f"sec3_169_{name}_archlm"] = arch_lm(e, 5)
    globals()[f"sec3_169_{name}_garch"] = arch_fit(sp.garch(d, vce="oim"))
print(sec3_169_euro_garch, sec3_169_pound_garch, sec3_169_franc_garch, sep="\n\n")
