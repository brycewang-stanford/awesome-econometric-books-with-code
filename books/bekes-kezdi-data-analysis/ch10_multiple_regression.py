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
# # Chapter 10 — Multiple Linear Regression
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 10, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Understanding the gender difference in earnings* (CPS 2014,
# employees with a graduate degree) and *Finding a good deal among hotels
# with multiple regression*. The authors' code:
# [`ch10-gender-earnings-multireg.do`](original/ch10-gender-earnings-understand/ch10-gender-earnings-multireg.do),
# [`ch10-hotels-multiple-reg.do`](original/ch10-hotels-multiple-reg/ch10-hotels-multiple-reg.do).
# Stata reference: [`stata/ch10.do`](stata/ch10.do).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import scalars, stata_order, stats


def encode(s: pd.Series) -> pd.Series:
    """Stata's ``encode``: codes 1, 2, ... in the sorted order of the strings."""
    levels = sorted(s.dropna().unique())
    return s.map({v: i for i, v in enumerate(levels, start=1)})


# %% [markdown]
# ## Case study 10.1 — The gender difference in earnings

# %%
cps = read("morg-2014-emp.dta")
# Stata: keep if grade92>=44 & age>=24 & uhours>=20
cps = cps[(cps["grade92"] >= 44) & (cps["age"] >= 24) & (cps["uhours"] >= 20)].copy()
cps["female"] = (cps["sex"] == 2).astype(int)
cps["w"] = cps["earnwke"] / cps["uhours"]
cps["lnw"] = np.log(cps["w"])
ex10_1_tabstat = scalars(**{f"{s}_{v}": stats(cps[v], s).params[s] for v in ("earnwke", "uhours", "w")
                            for s in ("mean", "min", "p5", "p50", "p95", "max", "N")})

# %%
# Stata: regress lnw female, robust; regress lnw female age, robust; regress age female, robust
ex10_1_reg1 = sp.regress("lnw ~ female", data=cps, robust="hc1")
ex10_1_reg2 = sp.regress("lnw ~ female + age", data=cps, robust="hc1")
ex10_1_reg3 = sp.regress("age ~ female", data=cps, robust="hc1")
print(sp.esttab(ex10_1_reg1, ex10_1_reg2, ex10_1_reg3))

# %%
# Age in polynomials
cps["agesq"], cps["agecu"], cps["agequ"] = cps["age"] ** 2, cps["age"] ** 3, cps["age"] ** 4
ex10_2_quad = sp.regress("lnw ~ female + age + agesq", data=cps, robust="hc1")
ex10_2_quartic = sp.regress("lnw ~ female + age + agesq + agecu + agequ", data=cps, robust="hc1")
# Education: MA is the reference, then professional degree
cps["ed_MA"] = (cps["grade92"] == 44).astype(int)
cps["ed_Profess"] = (cps["grade92"] == 45).astype(int)
cps["ed_PhD"] = (cps["grade92"] == 46).astype(int)
ex10_2_educ = sp.regress("lnw ~ female + ed_Profess + ed_PhD", data=cps, robust="hc1")
ex10_2_educ2 = sp.regress("lnw ~ female + ed_MA + ed_Profess", data=cps, robust="hc1")
print(sp.esttab(ex10_2_quad, ex10_2_quartic, ex10_2_educ, ex10_2_educ2))

# %%
# Interactions with age, women and men separately and pooled
cps["fXage"] = cps["female"] * cps["age"]
ex10_3_women = sp.regress("lnw ~ age", data=cps[cps["female"] == 1], robust="hc1")
ex10_3_men = sp.regress("lnw ~ age", data=cps[cps["female"] == 0], robust="hc1")
ex10_3_pooled = sp.regress("lnw ~ age + female + fXage", data=cps, robust="hc1")
print(sp.esttab(ex10_3_women, ex10_3_men, ex10_3_pooled))
for v in ("agesq", "agecu", "agequ"):
    cps[f"fX{v}"] = cps["female"] * cps[v]
ex10_3_women4 = sp.regress("lnw ~ age + agesq + agecu + agequ", data=cps[cps["female"] == 1], robust="hc1")
ex10_3_men4 = sp.regress("lnw ~ age + agesq + agecu + agequ", data=cps[cps["female"] == 0], robust="hc1")
ex10_3_pooled4 = sp.regress("lnw ~ age + agesq + agecu + agequ + female + fXage + fXagesq + fXagecu + fXagequ",
                            data=cps, robust="hc1")
pred = ex10_3_pooled4.predict(cps, what="confidence")
fig, ax = plt.subplots(figsize=(5, 3))
for f, lab in ((0, "men"), (1, "women")):
    m = (cps["female"] == f).to_numpy()
    o = np.argsort(cps["age"].to_numpy()[m])
    ax.plot(cps["age"].to_numpy()[m][o], pred["yhat"].to_numpy()[m][o], label=lab)
ax.legend()
plt.show()

# %% [markdown]
# ### Towards causal analysis: employees aged 40 to 60, with controls
#
# The do-file builds its controls from `encode`d strings, and some of the
# codes are used as numbers: `ind2dig = int(ind02/100)` divides the
# alphabetical code of the industry name, and `nonUSborn` is codes 4 and 5
# of the citizenship variable (*Native, born in US* and *born in PR or US
# outlying area*). The Python code builds the same variables.

# %%
c = cps[(cps["age"] >= 40) & (cps["age"] <= 60)].copy()
c["class"] = encode(c["class"])
c = c[~(c["class"] >= 6)]
c["white"] = (c["race"] == 1).astype(int)
c["afram"] = (c["race"] == 2).astype(int)
c["asian"] = (c["race"] == 4).astype(int)
c["hisp"] = c["ethnic"].between(1, 8).astype(int)
c["othernonw"] = ((c["white"] == 0) & (c["afram"] == 0) & (c["asian"] == 0) & (c["hisp"] == 0)).astype(int)
c["prcitshp"] = encode(c["prcitshp"])
c["nonUSborn"] = c["prcitshp"].isin([4, 5]).astype(int)
c["edProf"] = (c["grade92"] == 45).astype(int)
c["edPhd"] = (c["grade92"] == 46).astype(int)
c["married"] = c["marital"].isin([1, 2]).astype(int)
c["divorced"] = c["marital"].isin([3, 5, 6]).astype(int)
c["widowed"] = (c["marital"] == 4).astype(int)
for k in (1, 2, 3):
    c[f"child{k}"] = (c["chldpres"] == k).astype(int)
c["child4pl"] = (c["chldpres"] >= 4).astype(int)
c["stfips"] = encode(c["stfips"])
c["hours"] = c["uhours"]
c["fedgov"] = (c["class"] == 1).astype(int)
c["stagov"] = (c["class"] == 2).astype(int)
c["locgov"] = (c["class"] == 3).astype(int)
c["nonprof"] = (c["class"] == 5).astype(int)
c["ind2dig"] = (encode(c["ind02"]) // 100).astype(int)
c["occ2dig"] = (c["occ2012"] // 100).astype(int)
c["union"] = ((c["unioncov"] == "Yes") | (c["unionmme"] == "Yes")).astype(int)
for p, k in (("sq", 2), ("cu", 3), ("qu", 4)):
    c[f"hours{p}"] = c["hours"] ** k
ex10_4_union = scalars(**{f"n{k}": v for k, v in c["union"].value_counts().sort_index().items()})

DEMOG = "age + afram + hisp + asian + othernonw + nonUSborn + edProf + edPhd"
FAMILY = "married + divorced + widowed + child1 + child2 + child3 + child4pl + C(stfips)"
WORK = "hours + fedgov + stagov + locgov + nonprof + union + C(ind2dig) + C(occ2dig)"
ex10_4_m1 = sp.regress("lnw ~ female", data=c, robust="hc1")
ex10_4_m2 = sp.regress("lnw ~ female + age + edProf + edPhd", data=c, robust="hc1")
rhs3 = f"female + {DEMOG} + {FAMILY} + {WORK}"
rhs4 = rhs3 + " + agesq + agecu + agequ + hourssq + hourscu + hoursqu"
m3 = sp.regress(f"lnw ~ {rhs3}", data=c, robust="hc1")
m4 = sp.regress(f"lnw ~ {rhs4}", data=c, robust="hc1")
# the C() blocks come first in StatsPAI's output; put them back in Stata's order
ex10_4_m3 = stata_order(m3, rhs3)
ex10_4_m4 = stata_order(m4, rhs4)
print(pd.DataFrame({m: [r.params["female"], r.std_errors["female"], r.nobs] for m, r in
                    (("M1", ex10_4_m1), ("M2", ex10_4_m2), ("M3", m3), ("M4", m4))},
                   index=["female", "se", "N"]).round(4))

# %% [markdown]
# ## Case study 10.2 — Finding a good deal among hotels with multiple regression

# %%
h = read("hotels-vienna.dta")
h = h[h["stars"].between(3, 4) & (h["accommodation_type"] == "Hotel") & ~(h["price"] > 600)]
h = h[h["city_actual"] == "Vienna"].copy()
h["lnprice"] = np.log(h["price"])
# Stata: mkspline distsp1 1 distsp2 4 distsp3 = distance; mkspline ratingsp1 3.5 ratingsp2 = rating
h["distsp1"] = np.minimum(h["distance"], 1)
h["distsp2"] = np.clip(h["distance"] - 1, 0, 3)
h["distsp3"] = np.maximum(h["distance"] - 4, 0)
h["ratingsp1"] = np.minimum(h["rating"], 3.5)
h["ratingsp2"] = np.maximum(h["rating"] - 3.5, 0)
h["star35"] = (h["stars"] == 3.5).astype(int)
h["star4"] = (h["stars"] == 4).astype(int)
ex10_5_tabstat = scalars(**{f"{s}_{v}": stats(h[v], s).params[s] for v in ("price", "distance", "lnprice")
                            for s in ("mean", "sd", "min", "p25", "p50", "p75", "max", "N")})
ex10_5_distance = sp.regress("lnprice ~ distance", data=h, robust="hc1")
ex10_5_rating = sp.regress("lnprice ~ rating", data=h, robust="hc1")
ex10_5_both = sp.regress("lnprice ~ distance + rating", data=h, robust="hc1")
ex10_5_aux = sp.regress("distance ~ rating", data=h, robust="hc1")
print(sp.esttab(ex10_5_distance, ex10_5_rating, ex10_5_both, ex10_5_aux))

# %%
ex10_6_full = sp.regress("lnprice ~ distsp1 + distsp2 + distsp3 + star35 + star4 + ratingsp1 + ratingsp2",
                         data=h, robust="hc1")
ex10_6_dist = sp.regress("lnprice ~ distsp1 + distsp2 + distsp3", data=h, robust="hc1")
h["lnprice_hat"] = ex10_6_full.predict(h)
h["lnprice_resid"] = h["lnprice"] - h["lnprice_hat"]
# Stata: sort lnprice_resid; list ... if _n <= 5   (ties broken by hotel_id)
deals = h[h["lnprice_resid"].notna()].sort_values(["lnprice_resid", "hotel_id"]).head(5)
print(deals[["hotel_id", "price", "lnprice_resid", "distance", "stars", "rating"]])
ex10_6_deals = scalars(**{f"id{i + 1}": v for i, v in enumerate(deals["hotel_id"])},
                       **{f"e{i + 1}": v for i, v in enumerate(deals["lnprice_resid"])})
fig, ax = plt.subplots(figsize=(4, 4))
ax.scatter(h["lnprice_hat"], h["lnprice"], s=6)
ax.plot([3.8, 6], [3.8, 6], color="green")
plt.show()
