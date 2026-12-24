# %% [markdown]
# # Chapter 11 — Univariate time-series modelling: ARMA
#
# *Python Guide*, Chapter 11: the monthly percentage change in the average
# UK house price (`dhp`, February 1991 to March 2018), its correlogram, an
# ARMA(1,1) and the AIC / SBIC of every ARMA(p, q) with p, q ≤ 5. Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `corrgram dhp, lags(12)` | `sp.corrgram(dhp, lags=12)` |
# | `arima dhp, arma(1,1)` | `sp.arima(dhp, order=(1, 0, 1))` |
# | `estat ic` | `.aic`, `.bic` |
#
# Stata's `arima` reports σ where `sp.arima` reports σ²; the comparison
# converts. The do-file tightens `arima`'s convergence tolerances, which
# by default stop short of the maximum.
#
# Original code for this chapter:
# [`ARMA.py.py`](original/src/chapter-11-ARMA/ARMA.py.py)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import arima_fit, scalars

# %%
data = bf_data.ukhp()
dhp = data["dhp"]

# %% [markdown]
# ## Correlogram
#
# statsmodels' `pacf`, which the guide uses, solves the Yule–Walker
# equations; Stata's `corrgram` and `sp.corrgram` regress on the lags, so
# the partial autocorrelations differ slightly from the guide's.

# %%
cg = sp.corrgram(dhp, lags=12)
print(cg)
sec11_1_corrgram = scalars(**{f"ac{k}": cg.loc[k, "AC"] for k in cg.index},
                           **{f"pac{k}": cg.loc[k, "PAC"] for k in cg.index},
                           **{f"q{k}": cg.loc[k, "Q"] for k in cg.index})

# %% [markdown]
# ## ARMA(1,1)

# %%
arma11 = sp.arima(dhp.to_numpy(), order=(1, 0, 1))
print(arma11.summary())
sec11_2_arma11 = arima_fit(arma11)
sec11_2_ic = scalars(ll=arma11.log_likelihood, aic=arma11.aic, bic=arma11.bic)
print(arma11.aic, arma11.bic)

# %% [markdown]
# ## Information criteria for ARMA(p, q), p, q = 0, ..., 5
#
# The guide's `arma_order_select_ic` fits by conditional-then-exact
# likelihood; here every model is fitted by exact maximum likelihood, as
# Stata's `arima` does.

# %%
aic = pd.DataFrame(index=range(6), columns=range(6), dtype=float)
bic = aic.copy()
for p in range(6):
    for q in range(6):
        # two of the models need extra random starts to reach the maximum (see below)
        r = sp.arima(dhp.to_numpy(), order=(p, 0, q), n_starts=100 if (p, q) in [(2, 4), (2, 5)] else 0)
        aic.loc[p, q], bic.loc[p, q] = r.aic, r.bic
print("AIC\n", aic.round(3), "\nSBIC\n", bic.round(3))
print("AIC minimum at", aic.stack().idxmin(), "; SBIC minimum at", bic.stack().idxmin())
for p in range(6):
    globals()[f"sec11_3_ar{p}"] = scalars(**{k: v for q in range(6) for k, v in
                                             ((f"aic_q{q}", aic.loc[p, q]), (f"bic_q{q}", bic.loc[p, q]))})

# %% [markdown]
# The likelihoods of the larger ARMA models have several maxima, some of
# them with a moving-average root on the unit circle, and one run of either
# program often stops at a lower one. The do-file therefore starts Stata's
# `arima` from its own values and from 30 random points and keeps the
# highest stationary maximum ([`arimams.ado`](stata/arimams.ado)): it is
# not Stata's default run, which is lower in 17 of the 35 models. `sp.arima`
# tries several starts by itself; ARMA(2,4) and ARMA(2,5) need
# `n_starts=100`. All models with p ≤ 2 and most of the others then agree.
#
# Eight do not: ARMA(3,4), (3,5), (4,3), (4,4), (4,5), (5,3), (5,4) and (5,5).
# There Stata's best of 31 runs is higher than `sp.arima`'s, by 14 to 18 in
# log likelihood in five of them (ARMA(3,4): −434.76 against −452.91; an
# independent computation of the exact likelihood at Stata's estimates
# gives −434.76 too). `sp.arima(boundary="adopt", n_starts=100)` closes
# some of these gaps but not all, and Stata reached most of these maxima in
# only one to seven of its runs, so they may not be the highest either (for
# ARMA(3,3) `sp.arima` with 100 starts records a point on the unit circle at
# −438.54, above the −453.63 that both report). For the
# choice of the model: the SBIC picks ARMA(4,3) on both sides, the AIC
# ARMA(4,3) here and ARMA(5,5) at Stata's best points.

# %%
PARITY_NOTES = {
    f"sec11_3_ar{p}": "ARMA likelihoods with several maxima. The reference is the best of 31 Stata runs; it is higher "
                      f"than sp.arima's for {cells}. The other orders of this row agree"
    for p, cells in {3: "ARMA(3,4) (log likelihood -434.76 against -452.91) and ARMA(3,5) (-434.25 against -435.20)",
                     4: "ARMA(4,3) (-434.15 against -434.18), ARMA(4,4) (-433.56 against -447.43) and ARMA(4,5) "
                        "(-433.56 against -448.05)",
                     5: "ARMA(5,3) (-433.77 against -448.34), ARMA(5,4) (-432.59 against -433.56) and ARMA(5,5) "
                        "(-430.05 against -446.12)"}.items()
}
