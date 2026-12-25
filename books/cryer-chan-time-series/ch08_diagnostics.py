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
# # Chapter 8 — Model diagnostics
#
# Cryer and Chan (2nd ed.), Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | R | Stata | StatsPAI |
# |---|---|---|
# | `arima(x, order=c(p,0,q))` | `arima x, arima(p,0,q)` | `sp.arima(x, order=(p, 0, q), vce="oim")` |
# | `arima(x, order=c(3,0,0), fixed=c(NA,0,NA,NA))` | `arima x, ar(1 3)` | `sp.arima(x, order=([1, 3], 0, 0), vce="oim")` |
# | `acf(residuals(m))` | `predict e, residuals`; `corrgram e` | `sp.corrgram(m.residuals)` |
# | `tsdiag(m, gof=15)` (Ljung–Box, df $K - p - q$) | `wntestq e, lags(K)`, p-value with $K - p - q$ df | `sp.ljungbox(m.residuals, lags=K, model_df=p+q)` |
#
# The residuals of all three are the one-step prediction errors of the exact
# likelihood (the first one is $Y_1 - \hat\mu$), as R's `residuals(arima)`.
#
# Not covered: the residual plots, QQ plots and histograms.
#
# Original code for this chapter: [`chap8.R`](original/chap8.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

from tsa_data import series
from tsafit import acf_fit, arima_fit, lb_fit

color = series("color")
sh = np.sqrt(series("hare"))

# %% [markdown]
# ## Exhibits 8.1, 8.9–8.12 — AR(1) for the color property: residual ACF and Ljung–Box
#
# ```r
# m1.color = arima(color, order=c(1,0,0)); acf(residuals(m1.color)); tsdiag(m1.color, gof=15)
# ```

# %%
m1 = sp.arima(color, order=(1, 0, 0), vce="oim")
ex8_1_color_ar1 = arima_fit(m1)
ex8_9_color_acf = acf_fit(m1.residuals, 15)
ex8_12_color_lb = lb_fit(m1.residuals, [6, 12, 15], model_df=1)
print(ex8_1_color_ar1.summary(), ex8_12_color_lb.params.round(4).to_dict(), sep="\n")

# %% [markdown]
# ## Exhibit 8.10 — Residual ACF of an AR(2) for the hare series
#
# ```r
# acf(residuals(arima(sqrt(hare), order=c(2,0,0))))
# ```

# %%
m_h2 = sp.arima(sh, order=(2, 0, 0), vce="oim")
ex8_10_hare_ar2 = arima_fit(m_h2)
ex8_10_hare_acf = acf_fit(m_h2.residuals, 14)

# %% [markdown]
# ## Exhibit 8.5 — AR(3) for the hare series with $\phi_2$ fixed at zero
#
# ```r
# m2.hare = arima(sqrt(hare), order=c(3,0,0), fixed=c(NA,0,NA,NA))
# ```

# %%
ex8_5_hare_ar13 = arima_fit(sp.arima(sh, order=([1, 3], 0, 0), vce="oim"))
print(ex8_5_hare_ar13.summary())

# %% [markdown]
# ## Exhibit 8.3 — IMA(1,1) for the log oil price: Ljung–Box of the residuals
#
# ```r
# m1.oil = arima(log(oil.price), order=c(0,1,1))
# ```

# %%
m_oil = sp.arima(np.log(series("oil.price")), order=(0, 1, 1), vce="oim")
e_oil = m_oil.residuals[1:]   # the differenced series starts at the second month
ex8_3_oil_lb = lb_fit(e_oil, [6, 12, 24], model_df=1)
print(ex8_3_oil_lb.params.round(4).to_dict())

# %% [markdown]
# ## Exhibits 8.13–8.15 — Overfitting the AR(1) for color
#
# ```r
# arima(color, order=c(2,0,0)); arima(color, order=c(1,0,1)); arima(color, order=c(2,0,1))
# ```

# %%
ex8_13_color_ar2 = arima_fit(sp.arima(color, order=(2, 0, 0), vce="oim"))
ex8_14_color_arma11 = arima_fit(sp.arima(color, order=(1, 0, 1), vce="oim"))
ex8_15_color_arma21 = arima_fit(sp.arima(color, order=(2, 0, 1), vce="oim"))
print(ex8_13_color_ar2.summary(), ex8_14_color_arma11.summary(), ex8_15_color_arma21.summary(), sep="\n\n")

# %% [markdown]
# ## Parity notes

# %%
PARITY_NOTES = {
    "ex8_15_color_arma21": "flat likelihood: the AR and MA terms nearly cancel (standard errors of 1 to 2 on coefficients of 0.2"
                    " to 0.3). The do-file takes the last Newton steps from Stata's own estimates with smaller difference"
                    " steps (stata/tsfine.ado)",
}
