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
# # Chapter 13 — Regression
#
# Huntington-Klein, *The Effect*, Chapter 13, in StatsPAI. Restaurant health
# inspections. The do-file [`stata/ch13.do`](stata/ch13.do) runs the
# chapter's Stata code; [`parity/PARITY.md`](parity/PARITY.md) compares.
#
# Not compared: the bootstrap standard errors (Stata and NumPy resample
# differently) and the cross-validated lasso (the folds are random); the
# regression the book runs after the lasso is compared.
#
# Original code for this chapter:
# [`StatisticalAdjustment.do`](original/StatisticalAdjustment.do),
# [`StatisticalAdjustment.py`](original/StatisticalAdjustment.py) and
# [`StatisticalAdjustment.R`](original/StatisticalAdjustment.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from effect_data import read_data
from fxfit import mg, summ

ri = read_data("restaurant_inspections")
d = ri.copy()
d["NumberofLocations"] = d.groupby("business_name")["business_name"].transform("size").astype(float)
ex13_1_summ = summ(d, ["inspection_score", "NumberofLocations", "year", "weekend"])

# %% [markdown]
# ## 13.1 — A first regression
#
# ```stata
# regress inspection_score NumberofLocations
# regress inspection_score NumberofLocations year
# esttab m1 m2, se
# ```

# %%
ex13_2_m1 = sp.regress("inspection_score ~ NumberofLocations", data=d)
ex13_3_m2 = sp.regress("inspection_score ~ NumberofLocations + year", data=d)
print(sp.regtable(ex13_2_m1, ex13_3_m2))

# %% [markdown]
# ## 13.2 — Polynomials, interactions and a logit
#
# ```stata
# reg inspection_score c.numberoflocations##c.numberoflocations year
# margins, dydx(numberoflocations) at(numberoflocations = 100)
# reg inspection_score c.numberoflocations##i.weekend year
# margins, dydx(numberoflocations) at(weekend = 1)
# logit weekend year
# margins, dydx(year)
# ```

# %%
ex13_4_poly = sp.regress("inspection_score ~ numberoflocations + I(numberoflocations**2) + year", data=ri)
print(ex13_4_poly.summary())
ex13_5_poly_margins = mg(sp.margins(ex13_4_poly, ri, variables=["numberoflocations"],
                                    at={"numberoflocations": 100}))
ex13_6_inter = sp.regress("inspection_score ~ C(weekend) + numberoflocations + C(weekend):numberoflocations + year",
                          data=ri)
ex13_7_inter_margins = mg(sp.margins(ex13_6_inter, ri, variables=["numberoflocations"], at={"weekend": 1}))
ex13_8_logit = sp.logit("weekend ~ year", data=ri)
ex13_9_logit_margins = mg(sp.margins(ex13_8_logit, ri, variables=["year"]))
print(ex13_7_inter_margins.params, ex13_9_logit_margins.params)

# %% [markdown]
# ## 13.3 — Standard errors
#
# ```stata
# reg inspection_score weekend year, vce(hc3)
# * 1st edition (2021): reg inspection_score weekend year, robust
# collapse (mean) weekend inspection_score, by(year)
# newey inspection_score weekend, lag(3)
# reg inspection_score weekend year, vce(cluster weekend)
# reg inspection_score weekend year, vce(boot, reps(2000))
# ```

# %%
f = "inspection_score ~ weekend + year"
ex13_10_hc3 = sp.regress(f, data=ri, robust="hc3")
# The 1st edition (2021) prints the same regression with `, robust` (HC1)
ex13_10_robust1e = sp.regress(f, data=ri, robust="hc1")
ts = sp.collapse(ri, {"weekend": "mean", "inspection_score": "mean"}, by="year")
ts = ts[ts.year <= 2009].sort_values("year")
ex13_11_newey = sp.regress("inspection_score ~ weekend", data=ts, robust="hac", hac_lags=3, hac_small=True)
ex13_12_cluster = sp.regress(f, data=ri, cluster="weekend")
boot = sp.bootstrap(ri, lambda x: sp.regress(f, data=x).params["weekend"], n_boot=200, seed=1)
print(f"HC3 se {ex13_10_hc3.std_errors['weekend']:.4f}, Newey-West (lag 3) se "
      f"{ex13_11_newey.std_errors['weekend']:.4f}, bootstrap se {boot.se:.4f}")

# %% [markdown]
# ## 13.4 — Inverse-variance weights
#
# ```stata
# collapse (mean) inspection_score (min) year (sum) Num_Inspections, by(business_name)
# reg inspection_score year [aw = Num_Inspections]
# ```

# %%
agg = sp.collapse(ri.assign(Num_Inspections=1.0),
                  {"inspection_score": "mean", "year": "min", "Num_Inspections": "sum"}, by="business_name")
ex13_13_aweight = sp.regress("inspection_score ~ year", data=agg, weights="Num_Inspections")
print(ex13_13_aweight.summary())

# %% [markdown]
# ## 13.4.4 — Penalized regression
#
# The book standardizes the variables, picks terms with a cross-validated
# lasso, and refits OLS on the raw data with the selected terms (all but
# locations × weekend).

# %%
z = ri.copy()
for v in ["inspection_score", "numberoflocations", "year", "weekend"]:
    z[v] = (z[v] - z[v].mean()) / z[v].std(ddof=1)
terms = ["numberoflocations", "year", "weekend"]
X = z[terms].copy()
X["loc_year"] = z.numberoflocations * z.year
X["loc_weekend"] = z.numberoflocations * z.weekend
X["year_weekend"] = z.year * z.weekend
X["loc_year_weekend"] = z.numberoflocations * z.year * z.weekend
X["loc2"] = z.numberoflocations ** 2
X["year2"] = z.year ** 2
X["y"] = z.inspection_score
las = sp.glmnet(X, y="y", x=[c for c in X.columns if c != "y"], alpha=1.0, cv=True, n_folds=10)
print(las.summary() if hasattr(las, "summary") else las)

w = ri.copy()
w["loc_year"] = w.numberoflocations * w.year
w["year_weekend"] = w.year * w.weekend
w["loc_year_weekend"] = w.numberoflocations * w.year * w.weekend
w["loc2"] = w.numberoflocations ** 2
w["year2"] = w.year ** 2
ex13_14_postlasso = sp.regress(
    "inspection_score ~ numberoflocations + year + loc_year + weekend + year_weekend + loc_year_weekend + loc2 + year2",
    data=w)
print(ex13_14_postlasso.summary())
