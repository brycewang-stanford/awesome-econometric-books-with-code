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
# # Chapter 8 — Complicated Patterns and Messy Data
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Finding a good deal among hotels with nonlinear function*,
# *How is life expectancy related to the average income of a country?* and
# *Hotel ratings and measurement error*. The authors' code:
# [`ch08-hotels-nonlinear-reg.do`](original/ch08-hotels-nonlinear/ch08-hotels-nonlinear-reg.do),
# [`ch08-life-expectancy-income.do`](original/ch08-life-expectancy-income/ch08-life-expectancy-income.do),
# [`ch08-hotels-measeerror.do`](original/ch08-hotels-measurement-error/ch08-hotels-measeerror.do).
# Stata reference: [`stata/ch08.do`](stata/ch08.do).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import scalars, stats


def vienna_hotels():
    h = read("hotels-vienna.dta")
    h = h[h["stars"].between(3, 4) & (h["accommodation_type"] == "Hotel") & ~(h["price"] > 600)]
    return h[h["city_actual"] == "Vienna"].copy()


# %% [markdown]
# ## Case study 8.1 — Hotels: taking logs

# %%
hotels = vienna_hotels()
hotels["lnprice"] = np.log(hotels["price"])
# Stata: generate lndistance = ln(distance); replace ... = ln(distance+0.05) if distance==0
hotels["lndistance"] = np.log(np.where(hotels["distance"] == 0, hotels["distance"] + 0.05,
                                       hotels["distance"]))
ex8_1_n = scalars(N=len(hotels), zero=(hotels["distance"] == 0).sum())
# Stata: regress price distance, r; regress lnprice distance, r; reg price lndistance, r
ex8_1_level_level = sp.regress("price ~ distance", data=hotels, robust="hc1")
ex8_1_log_level = sp.regress("lnprice ~ distance", data=hotels, robust="hc1")
ex8_1_level_log = sp.regress("price ~ lndistance", data=hotels, robust="hc1")
# Stata: regress lnprice lndistance
ex8_1_log_log = sp.regress("lnprice ~ lndistance", data=hotels)
print(sp.esttab(ex8_1_level_level, ex8_1_log_level, ex8_1_level_log, ex8_1_log_log))

# %%
fig, ax = plt.subplots(1, 4, figsize=(14, 3))
for a, (y, x) in zip(ax, [("price", "distance"), ("lnprice", "distance"), ("price", "lndistance"),
                          ("lnprice", "lndistance")]):
    a.scatter(hotels[x], hotels[y], s=6)
    a.set_xlabel(x)
    a.set_ylabel(y)
plt.show()

# %% [markdown]
# ## Case study 8.2 — Life expectancy and income, 2017

# %%
xc = read("worldbank-lifeexpectancy.dta")
xc = xc[xc["year"] == 2017].copy()
both = xc["gdppc"].notna() & xc["lifeexp"].notna()
ex8_2_sample = scalars(N=len(xc), complete=both.sum(), incomplete=(~both).sum(),
                       pop_complete=xc.loc[both, "population"].mean())
# (the countries without data have no population figure either)
xc = xc[both].sort_values("countryname").copy()
xc["gdptotal"] = xc["gdppc"] * xc["population"]
xc["lngdptot"] = np.log(xc["gdptotal"])
xc["lngdppc"] = np.log(xc["gdppc"])
# Stata: tabstat lifeexp gdppc gdptotal lngdptot lngdppc, statistics(mean sd min median max n)
ex8_2_tabstat = scalars(**{f"{s}_{v}": stats(xc[v], s).params[s]
                           for v in ("lifeexp", "gdppc", "gdptotal", "lngdptot", "lngdppc")
                           for s in ("mean", "sd", "min", "p50", "max", "N")})

# %%
# Stata: regress lifeexp gdppc; regress lifeexp lngdppc
ex8_2_level = sp.regress("lifeexp ~ gdppc", data=xc)
ex8_2_log = sp.regress("lifeexp ~ lngdppc", data=xc)
xc["resid"] = xc["lifeexp"] - ex8_2_log.predict(xc)
ex8_2_resid = scalars(below_m12=(xc["resid"] < -12).sum(), above_7=(xc["resid"] > 7).sum(),
                      usa=xc.loc[xc["countrycode"] == "USA", "resid"].iloc[0],
                      jpn=xc.loc[xc["countrycode"] == "JPN", "resid"].iloc[0])
print(xc.loc[xc["resid"] < -12, ["countryname", "population", "lifeexp", "resid"]])
# Stata: regress lifeexp gdptotal; regress lifeexp lngdptot
ex8_2_total = sp.regress("lifeexp ~ gdptotal", data=xc)
ex8_2_lntotal = sp.regress("lifeexp ~ lngdptot", data=xc)

# %%
# Stata: mkspline lngdppc_low 3.9 lngdppc_high = lngdppc; regress lifeexp lngdppc_*
xc["lngdppc_low"] = np.minimum(xc["lngdppc"], 3.9)
xc["lngdppc_high"] = np.maximum(xc["lngdppc"] - 3.9, 0)
ex8_2_spline = sp.regress("lifeexp ~ lngdppc_low + lngdppc_high", data=xc)
xc["resid_spline"] = xc["lifeexp"] - ex8_2_spline.predict(xc)
# Stata: regress lifeexp lngdppc lngdppc_sq
xc["lngdppc_sq"] = xc["lngdppc"] ** 2
ex8_2_quad = sp.regress("lifeexp ~ lngdppc + lngdppc_sq", data=xc)
# Stata: regress lifeexp lngdppc_sq (as in the authors' do-file)
ex8_2_sq_only = sp.regress("lifeexp ~ lngdppc_sq", data=xc)
xc["resid_quad"] = xc["lifeexp"] - ex8_2_sq_only.predict(xc)
ex8_2_resid2 = scalars(spline_below=(xc["resid_spline"] < -12).sum(),
                       spline_above=(xc["resid_spline"] > 6.5).sum(),
                       quad_below=(xc["resid_quad"] < -12).sum(), quad_above=(xc["resid_quad"] > 7.5).sum())
# Stata: regress lifeexp lngdppc [weight=population]   (analytic weights)
ex8_2_weighted = sp.regress("lifeexp ~ lngdppc", data=xc, weights="population")
print(ex8_2_quad.summary())
print(ex8_2_weighted.summary())

# %%
fig, ax = plt.subplots(1, 2, figsize=(10, 3))
ax[0].scatter(xc["lngdppc"], xc["lifeexp"], s=6)
grid = np.linspace(xc["lngdppc"].min(), xc["lngdppc"].max(), 100)
ax[0].plot(grid, ex8_2_quad.params["Intercept"] + ex8_2_quad.params["lngdppc"] * grid
           + ex8_2_quad.params["lngdppc_sq"] * grid ** 2, color="green")
ax[1].scatter(xc["lngdppc"], xc["lifeexp"], s=xc["population"] / 5, alpha=0.4)
plt.show()

# %% [markdown]
# ## Case study 8.3 — Hotel ratings and measurement error
#
# The rating is an average of few reviews for some hotels: a noisier
# measure. Regressions of log price on the rating, by the number of reviews.

# %%
hotels = vienna_hotels()
hotels["lnprice"] = np.log(hotels["price"])
ex8_3_count = stats(hotels["rating_count"], "N", "mean", "sd", "p25", "p50", "p75", "max")
groups = {"lt100": hotels["rating_count"] < 100,
          "100to200": (hotels["rating_count"] >= 100) & (hotels["rating_count"] < 200),
          # Stata: if rating_count >= 200 -- a missing count is >= 200 in Stata
          "ge200": (hotels["rating_count"] >= 200) | hotels["rating_count"].isna()}
ex8_3_groups = scalars(**{f"{s}_{v}_{k}": stats(hotels.loc[m, v], s).params[s]
                          for k, m in groups.items() for v in ("rating_count", "rating")
                          for s in ("N", "mean", "sd")})
# Stata: regress lnprice rating if rating_count <100 (and the other two groups)
ex8_3_noisy = sp.regress("lnprice ~ rating", data=hotels[groups["lt100"]])
ex8_3_mid = sp.regress("lnprice ~ rating", data=hotels[groups["100to200"]])
ex8_3_precise = sp.regress("lnprice ~ rating", data=hotels[groups["ge200"]])
for r in (ex8_3_noisy, ex8_3_mid, ex8_3_precise):
    print(r.params.round(3).to_dict(), r.nobs)
