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
# # Chapter 9 — Generalizing Results of a Regression
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 9, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Estimating gender and age differences in earnings* (CPS
# 2014, market research analysts) and *How stable is the hotel price–distance
# to center relationship?* The authors' code:
# [`ch09-earnings-inference.do`](original/ch09-gender-age-earnings/ch09-earnings-inference.do),
# [`ch09-hotels-externalvalid.do`](original/ch09-hotels-europe-stability/ch09-hotels-externalvalid.do).
# Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# The bootstrap uses the 1,000 samples drawn in `bk_sim.py`, which Stata
# reads too.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bk_sim import draws
from bkfit import lc, scalars, stats

# %% [markdown]
# ## Case study 9.1 — Gender and age differences in earnings

# %%
cps = read("morg-2014-emp.dta")
cps["female"] = (cps["sex"] == 2).astype(int)
cps["w"] = cps["earnwke"] / cps["uhours"]
cps["lnw"] = np.log(cps["w"])
# Stata: sample = 1 if occ2012 == 0735 (market research analysts)
cps["sample"] = np.select([cps["occ2012"] == 735, cps["occ2012"].between(1005, 1240)], [1, 2], 0)
ex9_1_samples = scalars(N=len(cps), **{f"n{k}": (cps["sample"] == k).sum() for k in (0, 1, 2)})
earn = cps[cps["sample"] == 1].reset_index(drop=True)
# Stata: tabstat earnwke uhours w, statistics(mean min p5 p50 p95 max n)
ex9_1_tabstat = scalars(**{f"{s}_{v}": stats(earn[v], s).params[s] for v in ("earnwke", "uhours", "w")
                           for s in ("mean", "min", "p5", "p50", "p95", "max", "N")})
ex9_1_female = scalars(women=earn["female"].sum(), men=(1 - earn["female"]).sum())

# %%
# Stata: regress lnw female; regress lnw female, robust
ex9_1_reg = sp.regress("lnw ~ female", data=earn)
ex9_1_reg_robust = sp.regress("lnw ~ female", data=earn, robust="hc1")
print(sp.esttab(ex9_1_reg, ex9_1_reg_robust))

# %%
# Stata: bootstrap, reps(1000): reg lnw female  (the shared samples)
idx = draws("ch09_bootstrap").to_numpy() - 1
y, x = earn["lnw"].to_numpy(), earn["female"].to_numpy(float)
boot = np.array([np.polyfit(x[i], y[i], 1)[0] for i in idx])
ex9_1_bootstrap = scalars(mean=boot.mean(), se=boot.std(ddof=1), N=len(boot))
print(ex9_1_bootstrap.params)
fig, ax = plt.subplots(figsize=(5, 3))
ax.hist(boot, bins=np.arange(-0.5, 0.25, 0.025))
plt.show()

# %% [markdown]
# Log earnings and age: linear, quadratic and piecewise linear spline
# (knots at 30 and 40), with robust standard errors; the predicted log wage
# and its standard error (`predict, stdp`) at ages 25, 35, 45 and 55 come
# from `sp.lincom`.

# %%
earn["agesq"] = earn["age"] ** 2
earn["agesp1"] = np.minimum(earn["age"], 30)
earn["agesp2"] = np.clip(earn["age"] - 30, 0, 10)
earn["agesp3"] = np.maximum(earn["age"] - 40, 0)
ex9_2_linear = sp.regress("lnw ~ age", data=earn, robust="hc1")
ex9_2_quadratic = sp.regress("lnw ~ age + agesq", data=earn, robust="hc1")
ex9_2_spline = sp.regress("lnw ~ agesp1 + agesp2 + agesp3", data=earn, robust="hc1")
print(sp.esttab(ex9_2_linear, ex9_2_quadratic, ex9_2_spline))
for a in (25, 35, 45, 55):
    globals()[f"ex9_2_pred_quad{a}"] = lc(sp.lincom(ex9_2_quadratic, f"Intercept + {a}*age + {a * a}*agesq"))
    globals()[f"ex9_2_pred_spline{a}"] = lc(sp.lincom(
        ex9_2_spline, f"Intercept + {min(a, 30)}*agesp1 + {min(max(a - 30, 0), 10)}*agesp2 "
                      f"+ {max(a - 40, 0)}*agesp3"))
print(ex9_2_pred_quad45.params, ex9_2_pred_quad45.std_errors)

# %% [markdown]
# ## Case study 9.2 — How stable is the hotel price–distance relationship?

# %%
europe = read("hotels-europe_price.dta").merge(read("hotels-europe_features.dta"), on="hotel_id",
                                                how="outer")
europe = europe[europe["city_actual"].isin(["Vienna", "Amsterdam", "Barcelona"])
                & europe["accommodation_type"].isin(["Hotel", "Apartment"])
                & (europe["nnights"] != 4) & ~(europe["price"] > 1000)]
dups = int(europe.duplicated().sum())
europe = europe.drop_duplicates()
date = np.select([(europe["month"] == 11) & (europe["weekend"] == 0),
                  (europe["month"] == 11) & (europe["weekend"] == 1),
                  (europe["month"] == 12) & (europe["holiday"] == 1),
                  (europe["month"] == 6) & (europe["weekend"] == 1)],
                 ["2017-NOV-weekday", "2017-NOV-weekend", "2017-DEC-holiday", "2018-JUNE-weekend"],
                 default="")
europe = europe.assign(date=date)
europe = europe[europe["date"] != ""].copy()
europe["lnprice"] = np.log(europe["price"])
work = europe[["hotel_id", "date", "city", "accommodation_type", "stars", "rating", "distance", "price",
               "lnprice"]].copy()
work["dist_0_2"] = np.minimum(work["distance"], 2)
work["dist_2_7"] = np.maximum(work["distance"] - 2, 0)
ex9_3_sample = scalars(dups=dups, N=len(work),
                       **{f"n_{c}": n for c, n in work["city"].value_counts().sort_index().items()},
                       **{f"n_{d}": n for d, n in work["date"].value_counts().sort_index().items()})
print(ex9_3_sample.params)

# %%
# Vienna hotels, 3-4 stars: the same regression on four dates
vh = work[work["stars"].between(3, 4) & (work["accommodation_type"] == "Hotel") & (work["city"] == "Vienna")].copy()
dates = ["2017-NOV-weekday", "2017-NOV-weekend", "2017-DEC-holiday", "2018-JUNE-weekend"]
ex9_3_price_by_date = scalars(**{f"{s}_{k}": stats(vh.loc[vh["date"] == d, "price"], s).params[s]
                                 for k, d in enumerate(dates) for s in ("min", "max", "p50", "mean", "N")})
for k, d in enumerate(dates, start=1):
    # Stata: regress lnprice dist_0_2 dist_2_7 if date=="...", robust
    globals()[f"ex9_3_date{k}"] = sp.regress("lnprice ~ dist_0_2 + dist_2_7", data=vh[vh["date"] == d],
                                             robust="hc1")
# Stata: egen hotelcount = count(price), by(hotel_id); keep if hotelcount==4
vh["hotelcount"] = vh.groupby("hotel_id")["price"].transform("count")
vh4 = vh[vh["hotelcount"] == 4].copy()
for k, d in enumerate(dates, start=1):
    globals()[f"ex9_3_balanced{k}"] = sp.regress("lnprice ~ dist_0_2 + dist_2_7",
                                                 data=vh4[vh4["date"] == d], robust="hc1")
print(sp.esttab(ex9_3_date1, ex9_3_date2, ex9_3_date3, ex9_3_date4))

# %%
# Stata: regress lnprice we c.dist_0_2##we c.dist_2_7##we, robust (weekday and weekend, balanced)
we = vh4[vh4["date"].isin(dates[:2])].copy()
we["we"] = (we["date"] == "2017-NOV-weekend").astype(int)
ex9_3_interact = sp.regress("lnprice ~ we + dist_0_2 + we:dist_0_2 + dist_2_7 + we:dist_2_7", data=we,
                            robust="hc1")
print(ex9_3_interact.summary())

# %%
# Three cities, weekday in November 2017
ch = work[work["stars"].between(3, 4) & (work["accommodation_type"] == "Hotel")
          & (work["date"] == "2017-NOV-weekday")]
for c in ("Vienna", "Amsterdam", "Barcelona"):
    globals()[f"ex9_4_{c.lower()}"] = sp.regress("lnprice ~ dist_0_2 + dist_2_7", data=ch[ch["city"] == c],
                                                 robust="hc1")
print(sp.esttab(ex9_4_vienna, ex9_4_amsterdam, ex9_4_barcelona))
# Hotels and apartments, Vienna (Stata: regress ... without robust)
va = work[(work["city"] == "Vienna") & (work["date"] == "2017-NOV-weekday") & work["stars"].between(3, 4)]
ex9_4_types = scalars(**{f"n_{a}_{s:g}": n for (a, s), n in
                         va.groupby(["accommodation_type", "stars"]).size().items()})
ex9_4_hotel = sp.regress("lnprice ~ dist_0_2 + dist_2_7", data=va[va["accommodation_type"] == "Hotel"])
ex9_4_apartment = sp.regress("lnprice ~ dist_0_2 + dist_2_7", data=va[va["accommodation_type"] == "Apartment"])
print(sp.esttab(ex9_4_hotel, ex9_4_apartment))
