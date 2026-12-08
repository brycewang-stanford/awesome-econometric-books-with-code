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
# **Not covered.** GARCH models whose mean has moving-average terms (the
# oil price's MA(1) mean on page 134 and the spread's ARMA(2, (1, 7)) on
# page 136): `sp.garch` has AR terms only (Stata `arch, ma()`). The
# integrated GARCH (`i=drift`), and with it the leverage tests on its
# standardised residuals: `sp.garch` 1.47 has no IGARCH. Variance
# regressors (RATS `xregressors`, the break dummy of page 135): `sp.garch`
# has none. Multivariate GARCH (CCC, DCC, diagonal VECH, BEKK) and the
# volatility impulse responses of page 173: StatsPAI has no multivariate
# GARCH. Histograms, density and Q–Q plots.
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
from aetsfit import arch_fit, arima_fit, corrgram_fit, describe, gjr_fit, lagged, lb, sarimax, sm_fit, test_fit

PARITY_NOTES = {
    "sec3_136_q": "the subset ARMA residuals of statsmodels and Stata differ slightly in the first quarters "
                  "(both exact ML, different start of the filter); Q differs by 1e-4 (relative)",
    "sec3_136_q2": "as sec3_136_q, for the squared residuals (4e-4)",
    "sec3_158_tarch_t": "StatsPAI difference: sp.garch(model='gjr') keeps alpha >= 0 and stops on the boundary "
                        "(alpha 0, log likelihood -4528.10, with a boundary warning); Stata's unconstrained "
                        "maximum has alpha = arch + tarch = -0.022 and log likelihood -4524.62",
    "sec3_158_egarch_t": "estimates and log likelihood match; standard errors from two numerical Hessians differ "
                         "by up to 4e-3 (relative)",
    "sec3_158_arch12": "log likelihoods equal to 1e-12; the largest relative difference (7e-4) is in alpha1 = "
                       "0.00026, near zero, which the likelihood hardly pins down",
    "sec3_169_euro_garch": "StatsPAI difference: estimates and log likelihood match; the observed-information standard errors of omega (about 1e-7 here), alpha and beta differ by up to 15% because sp.garch's numerical-Hessian step is not scaled to omega; on returns multiplied by 100 the same fit gives Stata's standard errors",
    "sec3_169_pound_garch": "StatsPAI difference: estimates and log likelihood match; the observed-information standard errors of omega (about 1e-7 here), alpha and beta differ by up to 10% because sp.garch's numerical-Hessian step is not scaled to omega; on returns multiplied by 100 the same fit gives Stata's standard errors",
    "sec3_169_franc_garch": "StatsPAI difference: estimates and log likelihood match; the observed-information standard errors of omega (about 1e-7 here), alpha and beta differ by up to 6% because sp.garch's numerical-Hessian step is not scaled to omega; on returns multiplied by 100 the same fit gives Stata's standard errors",
}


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
# The three ARMA models have subset lags (fitted with statsmodels, see
# Chapter 2); the MA(1, 3) model is the one the book keeps, and the ARCH LM
# test is run on its residuals. The models start in June 1987 (observation
# 5 of the change), as in the program.

# %%
oil = frame("oil")
oil["rate"] = 100 * np.log(oil.spot).diff()
sec3_134_stats = describe(oil.rate)
rate = oil.rate.iloc[4:].to_numpy()
m = sarimax(rate, ar=[1, 3])
sec3_134_ar13 = sm_fit(m)
m = sarimax(rate, ar=[1], ma=[3])
sec3_134_ar1_ma3 = sm_fit(m)
m = sarimax(rate, ma=[1, 3])
sec3_134_ma13 = sm_fit(m)
sec3_134_ma13_q = lb(m.resid, [4, 8], model_df=2)
r, sec3_134_archlm = arch_lm(m.resid, 4)
sec3_134_archlm_reg = r
print(sec3_134_stats, sec3_134_ma13, sec3_134_archlm, sep="\n\n")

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
# The ARMA(2, (1, 7)) of the spread on the whole sample (statsmodels, a
# subset model), Ljung–Box of the residuals and of their squares, and the
# LM test with seven lags.

# %%
q = frame("quarterly")
y = (q.r5 - q.tbill).to_numpy()
m = sarimax(y, ar=[1, 2], ma=[1, 7])
sec3_136_arma = sm_fit(m)
sec3_136_q = lb(m.resid, [4, 8, 12], model_df=4)
sec3_136_q2 = lb(m.resid ** 2, [4, 8, 12])
sec3_136_archlm_reg, sec3_136_archlm = arch_lm(m.resid, 7)
print(sec3_136_arma, sec3_136_archlm, sep="\n\n")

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
sec3_158_tarch_t = gjr_fit(sp.garch(rate, ar=2, dist="t", model="gjr", vce="oim"))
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
