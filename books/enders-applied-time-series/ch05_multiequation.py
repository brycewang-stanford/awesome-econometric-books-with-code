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
# # Chapter 5 — Multiequation time-series models
#
# Enders, *Applied Econometric Time Series* (4th ed., 2015), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do). Example ids carry the page
# of the author's RATS program (`sec5_309_...` follows `AETS4p309.RPF`).
#
# | RATS | StatsPAI | Stata |
# |---|---|---|
# | `linreg` | `sp.regress` | `regress` |
# | `boxjenk(regressors,ar=2) y ; # constant x{1}` | `sp.arima(y, order=(2, 0, 0), exog=x)` | `arima y L.x, ar(1/2)` |
# | `@varlagselect` | `sp.varsoc` | `varsoc` |
# | `system ... estimate` | `sp.var` | `var` |
# | `errors` (variance decomposition) | `VARResult.fevd` | `irf create` + `fevd` |
# | `cvmodel(factor=g)` | `sp.svar(fit, A=I, B=pattern)` | `svar, aeq() beq()` |
# | `%bqfactor` | `sp.svar(fit, long_run=pattern)` | `svar, lreq()` |
# | `@erstest` | `sp.unitroot(test="dfgls")` | `dfgls` |
#
# **How these numbers compare with the book's.** The VARs are least squares
# equation by equation on both sides. RATS's `cvmodel` and `%bqfactor`
# and Stata's `svar` estimate the same structural matrices; RATS reports
# the overidentification test against the VAR's covariance with divisor
# T, as Stata's `svar` and `sp.svar` do.
#
# **Not covered.** Transfer-function models with rational lags
# (`boxjenk(inputs=)` on page 277: numerator and denominator lag
# polynomials of an input series): neither `sp.arima` nor Stata's `arima`
# has them; the ARMAX model and the least-squares versions of the program
# are covered. Monte Carlo bands of the impulse responses
# (`@MCVARDoDraws`); historical decompositions; plots.
#
# Original code for this chapter:
# [`AETS4p260.RPF`](original/TextExamples/AETS4p260.RPF),
# [`AETS4p277.RPF`](original/TextExamples/AETS4p277.RPF),
# [`AETS4p309.RPF`](original/TextExamples/AETS4p309.RPF),
# [`AETS4p323.RPF`](original/TextExamples/AETS4p323.RPF),
# [`AETS4p331.RPF`](original/TextExamples/AETS4p331.RPF)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aets_data import frame
from aetsfit import Fit, arima_fit, lagged, scalars

PARITY_NOTES = {}


def varsoc_fit(tab) -> Fit:
    """Log likelihood and the AIC, HQIC and SBIC of each lag of a ``varsoc`` table."""
    out = {}
    for lag, row in tab.iterrows():
        for col, name in (("LL", "ll"), ("AIC", "aic"), ("HQIC", "hqic"), ("SBIC", "sbic")):
            out[f"{name}{int(lag)}"] = row[col]
    return scalars(**out)


def fevd_fit(f, steps=(1, 4, 8, 12)) -> Fit:
    """Shares of the forecast-error variance (``fevd_<shock>_<response>_<step>``)."""
    out = {}
    for _, r in f[f.period.isin(steps)].iterrows():
        out[f"fevd_{r.shock}_{r.response}_{int(r.period)}"] = r.fevd
    return scalars(**out)


def svar_table(s) -> Fit:
    t = s.table
    return Fit(t["estimate"].astype(float), t["se"].astype(float))


# %% [markdown]
# ## Page 260 — Transnational terrorism (`terrorism`)
#
# ```
# lin transnational ; # constant transnational{1 to 2}
# ```

# %%
ter = frame("terrorism")
ter = pd.concat([ter, lagged(ter.transnational, [1, 2], "trans")], axis=1)
sec5_260_ar2 = sp.regress("transnational ~ trans_l1 + trans_l2", data=ter)
print(sec5_260_ar2.summary())

# %% [markdown]
# ## Pages 290–294 — Terrorism and Italy's share of tourism (`italy`)
#
# ```
# boxjenk(regressors,ar=2) slitaly ; # constant attkit{1}
# linreg slitaly ; # slitaly{1 2} attkit{1}
# linreg slitaly ; # slitaly{1 2} attkit{0}
# linreg slitaly ; # attkit{1 2}
# linreg slitaly ; # slitaly{1} attkit{1 2}
# ```
#
# The AR(2) with the lagged attacks as a regressor (exact ML from the second
# quarter on), and the four least-squares models without a constant.

# %%
it = frame("italy")
it = pd.concat([it, lagged(it.slitaly, [1, 2], "s"), lagged(it.attkit, [1, 2], "a")], axis=1)
m = sp.arima(it.slitaly.to_numpy()[1:], order=(2, 0, 0), exog=pd.DataFrame({"attkit_l1": it.a_l1.iloc[1:]}),
             trend="c", vce="oim")
sec5_277_armax = arima_fit(m)
sec5_277_m2 = sp.regress("slitaly ~ s_l1 + s_l2 + a_l1 - 1", data=it)
sec5_277_m3 = sp.regress("slitaly ~ s_l1 + s_l2 + attkit - 1", data=it)
sec5_277_m4 = sp.regress("slitaly ~ a_l1 + a_l2 - 1", data=it)
sec5_277_m5 = sp.regress("slitaly ~ s_l1 + a_l1 + a_l2 - 1", data=it)
print(sec5_277_armax, sec5_277_m2.summary(), sep="\n\n")

# %% [markdown]
# ## Pages 309–313 — A VAR of domestic and transnational terrorism (`terrorism`)
#
# ```
# lin ddom 1979:4 * ; # constant dom{1} ddom{1 to 2}
# lin dtrans 1979:4 * ; # constant trans{1} dtrans{1 to 1}
# @ERSTEST(LAGS=2) dom 1979:4 * ; @ERSTEST(LAGS=1) trans 1979:4 *
# @varlagselect(lags=4,crit=bic) 1979:4 * ; # dom trans
# system(model=VAR) ; variables dom trans ; lags 1 to 3 ; det constant ; end(system)
# estimate 1979:4 * ; errors(results=ferrors,steps=12,model=VAR)
# ```
#
# The file starts in 1970Q1, so 1979Q4 is observation 40. The variance
# decomposition orders domestic incidents first (Cholesky).

# %%
ter = frame("terrorism").rename(columns={"domestic": "dom", "transnational": "trans"})
for v in ("dom", "trans"):
    ter[f"d{v}"] = ter[v].diff()
ter = pd.concat([ter, lagged(ter.dom, [1]), lagged(ter.trans, [1]), lagged(ter.ddom, [1, 2]),
                 lagged(ter.dtrans, [1])], axis=1)
late = ter.iloc[39:]
sec5_309_adf_dom = sp.regress("ddom ~ dom_l1 + ddom_l1 + ddom_l2", data=late)
sec5_309_adf_trans = sp.regress("dtrans ~ trans_l1 + dtrans_l1", data=late)
sec5_309_ers_dom = sp.unitroot(late.dom.to_numpy(), test="dfgls", trend="c", lags=2).statistic
sec5_309_ers_trans = sp.unitroot(late.trans.to_numpy(), test="dfgls", trend="c", lags=1).statistic
sec5_309_varsoc = varsoc_fit(sp.varsoc(ter.iloc[35:], ["dom", "trans"], maxlag=4))
v = sp.var(ter.iloc[36:].reset_index(drop=True), variables=["dom", "trans"], lags=3)
sec5_309_var = v
sec5_309_fevd = fevd_fit(v.fevd(12))
print(v.summary(), sec5_309_fevd, sep="\n\n")

# %% [markdown]
# ## Pages 323–326 — A structural VAR of grain prices (`enders_holt`)
#
# ```
# @varlagselect(lags=12,crit=aic) ; # pe ex r pg
# system(model=model1) ; var pe ex r pg ; lags 1 to 4 ; det constant ; end(system)
# frml g_form = || g11,0,0,0 | 0,g22,0,0 | 0,0,g33,0 | g41,g42,g43,g44 ||
# cvmodel(factor=g) v g_form
# frml g_form = || g11,0,0,0 | 0,g22,g23,0 | 0,0,g33,0 | g41,g42,g43,g44 ||
# ```
#
# Monthly energy prices, the exchange rate, the interest rate and grain
# prices, 1974–2011. The structural factor `G` with `Σ = G G'` is the
# B-model of Stata's `svar` (A = I); the two patterns leave three and two
# overidentifying restrictions.

# %%
eh = frame("enders_holt").dropna().reset_index(drop=True)
names = ["pe", "ex", "r", "pg"]
sec5_323_varsoc = varsoc_fit(sp.varsoc(eh, names, maxlag=12))
v4 = sp.var(eh, variables=names, lags=4)
sec5_323_var = v4
nan = np.nan
B1 = np.array([[nan, 0, 0, 0], [0, nan, 0, 0], [0, 0, nan, 0], [nan, nan, nan, nan]])
B2 = np.array([[nan, 0, 0, 0], [0, nan, nan, 0], [0, 0, nan, 0], [nan, nan, nan, nan]])
s1 = sp.svar(v4, A=np.eye(4), B=B1)
s2 = sp.svar(v4, A=np.eye(4), B=B2)
sec5_323_svar1 = svar_table(s1)
sec5_323_svar1_lr = s1.overid["statistic"]
sec5_323_svar2 = svar_table(s2)
sec5_323_svar2_lr = s2.overid["statistic"]
print(sec5_323_svar1, s1.overid, sec5_323_svar2, s2.overid, sep="\n\n")

# %% [markdown]
# ## Pages 331–335 — Blanchard–Quah decomposition of real and nominal exchange rates (`exrates`)
#
# ```
# set logex = log(ex_canada) ; set logr = log(ex_canada)-log(ppi_canada)+log(ppi_us)
# linreg dlogr ; # constant logr{1} dlogr{1} ; linreg dlogex ; # constant logex{1} dlogex{1}
# @varlagselect(crit=aic,lags=4) ; # dlogr dlogex
# system(model=chap5) ; var dlogr dlogex ; lags 1 to 3 ; ... ; estimate
# ratio(degrees=2*2*2,mcorr=7) 1974:1 * ; # resids3 ; # resids1
# compute bqfactor=%bqfactor(%sigma,%varlagsums)
# ```
#
# Canada–US real and nominal exchange rates, quarterly from 1973. The
# likelihood-ratio test of three lags against one uses Sims's small-sample
# correction, `(T − c)(ln|Σ₁| − ln|Σ₃|)` with `c = 7` coefficients per
# equation, both VARs on 1974Q1 onward. The Blanchard–Quah restriction:
# the nominal shock (second) has no long-run effect on the real rate.

# %%
ex = frame("exrates")
ex["logex"] = np.log(ex.ex_canada)
ex["logr"] = ex.logex - np.log(ex.ppi_canada) + np.log(ex.ppi_us)
ex["dlogr"] = ex.logr.diff()
ex["dlogex"] = ex.logex.diff()
ex = pd.concat([ex, lagged(ex.logr, [1]), lagged(ex.logex, [1]), lagged(ex.dlogr, [1]), lagged(ex.dlogex, [1])],
               axis=1)
sec5_331_adf_r = sp.regress("dlogr ~ logr_l1 + dlogr_l1", data=ex)
sec5_331_adf_ex = sp.regress("dlogex ~ logex_l1 + dlogex_l1", data=ex)
sec5_331_varsoc = varsoc_fit(sp.varsoc(ex.iloc[1:], ["dlogr", "dlogex"], maxlag=4))
v3 = sp.var(ex.iloc[1:].reset_index(drop=True), variables=["dlogr", "dlogex"], lags=3)
v1 = sp.var(ex.iloc[3:].reset_index(drop=True), variables=["dlogr", "dlogex"], lags=1)
sec5_331_var3 = v3
sec5_331_var1 = v1
T = v3.n_obs
ld3, ld1 = np.log(v3.det_sigma), np.log(v1.det_sigma)
sec5_331_ic = scalars(logdet3=ld3, logdet1=ld1, aic3=T * ld3 + 2 * 14, sbc3=T * ld3 + 14 * np.log(T),
                      aic1=T * ld1 + 2 * 6, sbc1=T * ld1 + 6 * np.log(T))
sec5_331_lr = (T - 7) * (ld1 - ld3)
bq = sp.svar(v3, long_run=np.array([[nan, 0.0], [nan, nan]]))
sec5_331_bq = svar_table(bq)
sec5_331_bq_impact = scalars(**{f"b{i + 1}{j + 1}": bq.impact.iloc[i, j] for i in range(2) for j in range(2)})
print(sec5_331_ic, sec5_331_lr, bq.table, bq.impact, sep="\n\n")
