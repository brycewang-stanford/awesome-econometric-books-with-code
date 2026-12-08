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
        r = sp.arima(dhp.to_numpy(), order=(p, 0, q))
        aic.loc[p, q], bic.loc[p, q] = r.aic, r.bic
print("AIC\n", aic.round(3), "\nSBIC\n", bic.round(3))
print("AIC minimum at", aic.stack().idxmin(), "; SBIC minimum at", bic.stack().idxmin())
for p in range(6):
    globals()[f"sec11_3_ar{p}"] = scalars(**{k: v for q in range(6) for k, v in
                                             ((f"aic_q{q}", aic.loc[p, q]), (f"bic_q{q}", bic.loc[p, q]))})

# %% [markdown]
# The likelihoods of the larger ARMA models have several maxima, and
# neither program searches for the global one. Where the two disagree
# (14 of the 36 models: ARMA(1,5), ARMA(3,1)-(3,5), ARMA(4,1)-(4,4) and
# ARMA(5,2)-(5,5)), `sp.arima` (StatsPAI 1.48.0) reaches the higher
# maximum in every one: its AIC is lower by 1.0 to 40.6. Stata's `arima`,
# evaluated at the StatsPAI estimates (`from(b, copy) iterate(0)`), gives
# the StatsPAI log likelihood (ARMA(4,3): −434.1646 against Stata's own
# −454.49).

# %%
PARITY_NOTES = {
    f"sec11_3_ar{p}": "multimodal ARMA likelihoods: the programs stop at different local maxima for some "
                      "large (p, q); sp.arima's is the higher one in all 14 models where they differ (lower AIC; "
                      "Stata's likelihood at the StatsPAI estimates equals StatsPAI's)"
    for p in (1, 3, 4, 5)
}
