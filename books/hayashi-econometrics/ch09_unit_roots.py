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
# # Chapter 9 — Unit-root econometrics: purchasing power parity
#
# Hayashi, *Econometrics* (2000), Chapter 9 (the application to the
# dollar–sterling real exchange rate, 1791–1990, Lothian and Taylor 1996),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `dfuller z` (DF, constant) | `sp.unitroot(df, "z", test="adf", trend="c", lags=0)` |
# | `dfuller z, lags(p)` | `sp.unitroot(..., lags=p)` |
# | lag order by AIC / BIC on a common sample (loop of `regress`, `estat ic`) | `sp.unitroot(..., lags="aic", max_lags=14)` |
# | `dfuller z, trend lags(p)` | `sp.unitroot(..., trend="ct")` |
# | `pperron z` | `sp.unitroot(..., test="pp")` |
# | `dfgls z, notrend maxlag(p)` | `sp.unitroot(..., test="dfgls", lags=p)` |
#
# **What is computed.** hayashir has no code for this chapter. The real
# exchange rate is $z_t = \log S_t + \log P^{UK}_t - \log P^{US}_t$, with
# $S_t$ dollars per pound and the two wholesale price indices. The
# examples are the tests of Chapter 9 applied to it: the Dickey–Fuller
# $\rho^\mu$ and $t^\mu$ statistics, the augmented test with the lag
# order chosen by AIC, by BIC and by Hayashi's general-to-specific
# sequential $t$ rule (from $p_{max} = \lfloor 12 (T/100)^{1/4} \rfloor = 14$,
# dropping the last lag while its $|t| < 1.645$, all fits on the common
# sample), the test with a trend, Phillips–Perron and DF-GLS. The book's
# own table is not reproduced: which lag rule and sample it reports is not
# in the original code.
#
# Original data: `LT.ASC` in Hayashi's zip, as read by hayashir
# ([`data-raw/lothiantaylor.R`](original/data-raw/lothiantaylor.R);
# [sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from hy_data import read
from hyfit import scalars, summ

lt = read("lothiantaylor")
lt["z"] = np.log(lt["usd_gbp"]) + np.log(lt["wpi_uk"]) - np.log(lt["wpi_us"])
T = len(lt)
PMAX = int(12 * (T / 100) ** 0.25)
PMAX


def ur(r):
    """A unit-root result as numbers: statistic, lags, the coefficient of z_{t-1} and its s.e."""
    return scalars(stat=r.statistic, lags=r.lags, b_zlag=r.rho, se_zlag=r.se)


# %% [markdown]
# ## The data
# Stata: `summarize z`

# %%
sec9_6_summ = summ(lt, ["z"])
sec9_6_summ

# %% [markdown]
# ## Dickey–Fuller with a constant
# $\rho^\mu = T(\hat\rho - 1)$ and $t^\mu$, $T = 199$ usable years.
# Stata: `dfuller z`; `regress D.z L.z`

# %%
df0 = sp.unitroot(lt, "z", test="adf", trend="c", lags=0)
sec9_6_df = ur(df0)
sec9_6_df_rho = df0.n_obs * df0.rho
sec9_6_df, sec9_6_df_rho

# %% [markdown]
# ## Augmented Dickey–Fuller, the lag order by AIC and by BIC
# Stata: for $p = 0..14$, `regress D.z L.z L(1/p)D.z` on the common
# sample and `estat ic`; then `dfuller z, lags(p)` with the chosen $p$

# %%
sec9_6_adf_aic = ur(sp.unitroot(lt, "z", test="adf", trend="c", lags="aic", max_lags=PMAX))
sec9_6_adf_bic = ur(sp.unitroot(lt, "z", test="adf", trend="c", lags="bic", max_lags=PMAX))
sec9_6_adf_aic, sec9_6_adf_bic

# %% [markdown]
# ## The sequential $t$ rule (general to specific)
# Each ADF regression is fitted with `sp.regress` on the common sample.

# %%
x = pd.DataFrame({"dz": lt["z"].diff(), "zlag": lt["z"].shift(1)})
for j in range(1, PMAX + 1):
    x[f"dz{j}"] = x["dz"].shift(j)
common = x.dropna().reset_index(drop=True)
p_t = 0
for p in range(PMAX, 0, -1):
    fit = sp.regress("dz ~ zlag + " + " + ".join(f"dz{j}" for j in range(1, p + 1)), data=common)
    if abs(fit.tvalues[f"dz{p}"]) >= 1.645:
        p_t = p
        break
sec9_6_adf_seq = ur(sp.unitroot(lt, "z", test="adf", trend="c", lags=p_t))
sec9_6_adf_seq

# %% [markdown]
# ## The ADF $\rho$ statistic
# $\rho^\mu = T (\hat\rho - 1) / (1 - \hat\zeta_1 - \dots - \hat\zeta_p)$ from the
# ADF regression with the sequential-$t$ order, fitted with `sp.regress`
# (`sp.unitroot` reports the $t$ statistic only).
# Stata: `regress D.z L.z L(1/14)D.z`

# %%
full = x.dropna(subset=["dz", "zlag"] + [f"dz{j}" for j in range(1, p_t + 1)])
adf_fit = sp.regress("dz ~ zlag + " + " + ".join(f"dz{j}" for j in range(1, p_t + 1)), data=full)
zeta = sum(adf_fit.params[f"dz{j}"] for j in range(1, p_t + 1))
sec9_6_adf_rho = len(full) * adf_fit.params["zlag"] / (1 - zeta)
sec9_6_adf_rho

# %% [markdown]
# ## With a linear trend (lag order by BIC)
# Stata: the BIC loop with `trend`; `dfuller z, trend lags(p)`

# %%
sec9_6_adf_trend = ur(sp.unitroot(lt, "z", test="adf", trend="ct", lags="bic", max_lags=PMAX))
sec9_6_adf_trend

# %% [markdown]
# ## Phillips–Perron and DF-GLS
# Phillips–Perron with Newey–West lag $\lfloor 4 (T/100)^{2/9} \rfloor$;
# DF-GLS (constant only) with one lagged difference.
# Stata: `pperron z`; `dfgls z, notrend maxlag(1)`

# %%
pp = sp.unitroot(lt, "z", test="pp", trend="c")
sec9_6_pp = scalars(zt=pp.statistic, zrho=pp.z_rho, lags=pp.lags)
sec9_6_dfgls = sp.unitroot(lt, "z", test="dfgls", trend="c", lags=1).statistic
sec9_6_pp, sec9_6_dfgls
