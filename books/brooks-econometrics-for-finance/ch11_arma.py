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
        # boundary="adopt": some maxima have a moving-average root on the unit circle (see below)
        r = sp.arima(dhp.to_numpy(), order=(p, 0, q), boundary="adopt" if p and q else "interior")
        aic.loc[p, q], bic.loc[p, q] = r.aic, r.bic
print("AIC\n", aic.round(3), "\nSBIC\n", bic.round(3))
print("AIC minimum at", aic.stack().idxmin(), "; SBIC minimum at", bic.stack().idxmin())
for p in range(6):
    globals()[f"sec11_3_ar{p}"] = scalars(**{k: v for q in range(6) for k, v in
                                             ((f"aic_q{q}", aic.loc[p, q]), (f"bic_q{q}", bic.loc[p, q]))})

# %% [markdown]
# The likelihoods of the larger ARMA models have several maxima, some of
# them with a moving-average root on the unit circle, and one run of either
# program often stops at a lower one. `sp.arima` tries several starts by
# itself, among them a pair of complex AR roots that nearly cancels a pair
# of MA roots; `boundary="adopt"` lets it report a maximum on the unit
# circle, as Stata's `arima` does.
#
# The do-file is given the same chance, from Stata's own estimates only: it
# starts `arima` from its own values and from 30 random points
# ([`arimams.ado`](stata/arimams.ado)), then from Stata's smaller models
# multiplied by a common factor near the unit circle and from the maxima with
# one term fewer ([`arimacf.ado`](stata/arimacf.ado)), and keeps the highest
# stationary maximum. This is not Stata's default run, which is lower in 17 of
# the 35 models. The choice of the model depends on it: from its own start
# Stata's AIC picks ARMA(5,4) and its SBIC an AR(2); at the highest maxima
# the AIC picks ARMA(5,5) and the SBIC ARMA(4,3). Those maxima have AR and MA
# roots that nearly cancel at the unit circle, at a period of 12 months: they
# fit the seasonal pattern of house prices, not a short memory.

# %%
PARITY_NOTES = {
    f"sec11_3_ar{p}": "ARMA likelihoods with several maxima: the reference is the best of Stata's runs from its own start, "
                      "30 random starts and its own smaller models (stata/arimams.ado, stata/arimacf.ado), not its "
                      "default run"
    for p in (2, 3, 4, 5)
}
