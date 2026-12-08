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
# # Chapter 8 — Univariate time series models
#
# Verbeek, *A Guide to Modern Econometrics*, Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# **Data: the 2nd edition's, not the 5th's.** The 5th edition's series
# (`priceearnings` to 2009, `ppp2` for the euro area and the UK,
# `inflation`, `irates5`, `usd`) are not openly available. The 2nd
# edition's files carry the same illustrations on older samples:
#
# - `pe`: the S&P 500 price and earnings indices, annual 1871–2002 (5th
#   edition: to 2009);
# - `ppp`: price indices of Italy and France and the lira/franc exchange
#   rate, monthly January 1981 – June 1996 (5th edition: euro area and UK);
# - `irates`: US interest rates for ten maturities, monthly, of which the
#   book uses January 1970 – February 1991 (the same sample in both
#   editions);
# - `garch`: daily exchange rates against the dollar, January 1980 – May
#   1987; the volatility models below are for the Deutsche mark, 100 times
#   the change in the log rate (the 5th edition models the US$/€ rate).
#
# So the numbers differ from the 5th edition's tables, but each is checked
# against Stata on the same data.
#
# | R (Negash) | StatsPAI | Stata |
# |---|---|---|
# | `ur.df(x, type="trend", lags=k)` (urca) | `sp.unitroot(x, test="adf", trend="ct", lags=k)` | `dfuller x, trend lags(k)` |
# | `ur.df(x, type="drift", lags=k)` | `sp.unitroot(x, test="adf", trend="c", lags=k)` | `dfuller x, lags(k)` |
# | `arfimafit(armaOrder=c(1,0))` (rugarch) | `sp.arima(x, order=(1, 0, 0), vce="oim")` | `arima x, ar(1)` |
# | `ugarchfit(garchOrder=c(6,0))` | `sp.garch(y, p=0, q=6)` | `arch y, arch(1/6)` |
# | `ugarchfit(garchOrder=c(1,1))` | `sp.garch(y)` | `arch y, arch(1) garch(1)` |
# | `distribution.model="std"` | `dist="t"` | `distribution(t)` |
# | `model="eGARCH"` | `model="egarch"` | `earch(1) egarch(1)` |
#
# **How the estimates compare with R's.** rugarch starts the GARCH
# variance recursion with the sample variance and parametrises EGARCH
# differently from Stata's `arch`; `sp.garch` follows Stata
# (`presample="stata"`). Standard errors are the inverse observed
# information (`vce="oim"`, Stata `technique(nr)`).
#
# Negash's code gives no table numbers for this chapter; the example ids
# number the examples in order.
#
# **Not covered.** Figures 8.1–8.2 (simulated AR(1) and MA(1) series and
# their theoretical autocorrelations) and the other plots; Section 8.7's
# ARMA models for inflation (the 5th edition's `inflation` series has no
# open copy); the expected average of future short rates (a sum of powers
# of θ, no estimation).
#
# Original code for this chapter:
# [`negash-r/chapter08.R`](original/negash-r/chapter08.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from vb_data import read
from vbfit import scalars, arima_fit, arch_fit

PARITY_NOTES = {
    "ex8_7_egarch": "the EGARCH likelihood is flat at its maximum: StatsPAI's log likelihood -2065.1259299 is "
                    "7e-7 above Stata's -2065.1259306 (Stata's Newton-Raphson backs up for ever with "
                    "nrtolerance(1e-7) and stops at 1e-5); estimates differ by up to 5e-4 (relative), standard "
                    "errors by 9e-5",
}


def adf(x, trend, lags):
    """ADF t statistics at each number of lags (``dfuller``'s r(Zt))."""
    x = np.asarray(x, float)
    return scalars(**{f"t{k}": sp.unitroot(x, test="adf", trend=trend, lags=k).statistic for k in lags})


# %% [markdown]
# ## Unit root tests for log stock prices
#
# Dickey–Fuller and augmented Dickey–Fuller t statistics, with a constant
# and a trend, for 0 to 6 lags. Stata: `dfuller lnp, trend lags(k)`

# %%
pe = read("pe")
pe["lnp"] = np.log(pe["price"])
ex8_1 = adf(pe["lnp"], "ct", range(7))
ex8_1

# %% [markdown]
# ## Unit root test for the log price/earnings ratio
#
# The Dickey–Fuller test with a constant. Stata: `dfuller logpe, lags(0)`

# %%
r = sp.unitroot(pe["logpe"].to_numpy(), test="adf", trend="c", lags=0)
print(r.summary())
ex8_4_logpe = r.statistic

# %% [markdown]
# ## Unit root tests for log price indices
#
# Italy (`lnit`) and France (`lnfr`), constant and trend, 0 to 12 lags.
# Stata: `dfuller lnit, trend lags(k)`

# %%
ppp = read("ppp")
ex8_2_it = adf(ppp["lnit"], "ct", range(13))
ex8_2_fr = adf(ppp["lnfr"], "ct", range(13))
ex8_2_fr

# %% [markdown]
# ## Unit root tests for the log exchange rate
#
# Without and with a trend, 0 to 6 lags. Stata: `dfuller lnx, lags(k)`
# and `dfuller lnx, trend lags(k)`

# %%
ex8_3_c = adf(ppp["lnx"], "c", range(7))
ex8_3_ct = adf(ppp["lnx"], "ct", range(7))
ex8_3_ct

# %% [markdown]
# ## Unit root tests for the log real exchange rate
#
# The real exchange rate lnx − (lnit − lnfr). Lags 0 to 6 and 12.

# %%
ppp["rer"] = ppp["lnx"] - ppp["lnp"]
ex8_4_c = adf(ppp["rer"], "c", [0, 1, 2, 3, 4, 5, 6, 12])
ex8_4_ct = adf(ppp["rer"], "ct", [0, 1, 2, 3, 4, 5, 6, 12])
ex8_4_c

# %% [markdown]
# ## AR(1) model for the 1-month interest rate, 1970:1–1991:2
#
# Exact maximum likelihood. Stata: `arima r1 if t >= 278, ar(1)`

# %%
ir = read("irates").iloc[277:].reset_index(drop=True)  # January 1970 is the 278th month
ar1 = sp.arima(ir["r1"].to_numpy(), order=(1, 0, 0), vce="oim")
print(ar1.summary())
ex8_5 = arima_fit(ar1)
ex8_5

# %% [markdown]
# ## The expectations hypothesis: long rates on the short rate
#
# Stata: `regress r3 r1`, `regress r12 r1`, `regress r60 r1` on the same
# sample. (R's code subtracts the mean of the long rate from the regressor,
# which changes only the intercept.)

# %%
ex8_9_r3 = sp.regress("r3 ~ r1", data=ir)
ex8_9_r12 = sp.regress("r12 ~ r1", data=ir)
ex8_9_r60 = sp.regress("r60 ~ r1", data=ir)
print(ex8_9_r60.summary())

# %% [markdown]
# ## ARCH(6) and GARCH(1,1) for the $/DM exchange rate
#
# y = 100 × the daily change in the log $/DM rate (`ddm`). Stata:
# `arch y, arch(1/6)` and `arch y, arch(1) garch(1)` with Newton–Raphson
# to a tight tolerance.

# %%
fx = read("garch")
y = (100 * fx["ddm"]).dropna().to_numpy()
ex8_6_arch6 = arch_fit(sp.garch(y, p=0, q=6, vce="oim"))
ex8_6_garch = arch_fit(sp.garch(y, vce="oim"))
ex8_6_garch

# %% [markdown]
# ## GARCH(1,1) with t errors and EGARCH(1,1)
#
# Stata: `arch y, arch(1) garch(1) distribution(t)` and
# `arch y, earch(1) egarch(1)`

# %%
ex8_7_garch_t = arch_fit(sp.garch(y, dist="t", vce="oim"))
ex8_7_egarch = arch_fit(sp.garch(y, model="egarch", vce="oim"))
ex8_7_egarch
