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
# # Chapter 9 — Spatial Inequality Dynamics
#
# Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*,
# [Chapter 9](https://geographicdata.science/book/notebooks/09_spatial_inequality.html):
# per capita income of 3,076 US counties, 1969–2017, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# The book measures inequality with the `inequality` package and spatial
# autocorrelation with `esda`; here `sp.inequality_index`,
# `sp.subgroup_decompose` and `sp.moran` do it. The queen contiguity weights
# come from the county polygons (`gds_data.contiguity`, in place of
# `libpysal.weights.Queen`); contiguity does not depend on the projection,
# so the book's reprojection to EPSG:5070 is not needed.
#
# Original code for this chapter:
# [`09_spatial_inequality.qmd`](original/notebooks/09_spatial_inequality.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import gds_data as gd
from gdsfit import nums

# %%
pci_df, geoms = gd.read_gpkg("us_county_income/uscountypcincome.gpkg")
years = np.arange(1969, 2018).astype(str)
pci_df[years] = pci_df[years].astype(float)
print(pci_df.shape)
pci_df.query('NAME == "Jackson" & STATEFP == "28"').loc[:, "1969":"1979"]

# %% [markdown]
# ## Global inequality
#
# The 20:20 ratio (pandas quantiles, linear interpolation) and the Lorenz
# curve need no estimator; they are reproduced with pandas.

# %%
def ineq_20_20(values):
    top20, bottom20 = values.quantile([0.8, 0.2])
    return top20 / bottom20


ratio_2020 = pci_df[years].apply(ineq_20_20, axis=0)
fig, ax = plt.subplots(figsize=(8, 3))
ratio_2020.plot(ax=ax)
ax.set_ylabel("20:20 ratio")
plt.show()

# %%
def lorenz(y):
    incomes = np.sort(np.asarray(y))
    return np.arange(1, len(y) + 1) / len(y), (incomes / incomes.sum()).cumsum()


fig, ax = plt.subplots(figsize=(5, 5))
for year in ("1969", "2017"):
    ax.plot(*lorenz(pci_df[year]), label=year)
ax.plot([0, 1], [0, 1], c="k", lw=0.5)
ax.legend()
plt.show()

# %% [markdown]
# ### Gini and Theil indices
#
# `sp.inequality_index(y, "gini")` returns the bias-corrected Gini, the
# plug-in Gini times $n/(n-1)$ (as `ineq::Gini(corr=TRUE)`); the book's
# `inequality.gini.Gini` and the Stata reference report the plug-in Gini.
# With 3,076 counties the factor is 1.000325.

# %%
inequalities = pd.DataFrame(index=years)
inequalities["gini"] = [sp.inequality_index(pci_df[y].to_numpy(), "gini") for y in years]
inequalities["theil"] = [sp.inequality_index(pci_df[y].to_numpy(), "theil_t") for y in years]
sec9_2_gini = nums(**{f"y{y}": inequalities.loc[y, "gini"] for y in years})
sec9_2_theil = nums(**{f"y{y}": inequalities.loc[y, "theil"] for y in years})
inequalities.head()

# %%
fig, ax = plt.subplots(figsize=(8, 3))
inequalities[["gini", "theil"]].plot(ax=ax)
plt.show()

# %% [markdown]
# ## Personal versus spatial inequality
#
# Moran's I of each year's incomes with the row-standardised queen weights.

# %%
wq = gd.contiguity(geoms)
print("islands:", (gd.cardinalities(wq) == 0).sum(), " mean neighbours:", gd.cardinalities(wq).mean())
Wq = gd.row_standardize(wq)
wq_r = sp.W({i: list(np.flatnonzero(Wq[i])) for i in range(wq.n)},
            {i: list(Wq[i][Wq[i] > 0]) for i in range(wq.n)}, id_order=list(range(wq.n)))
moran_stats = pd.DataFrame(
    [(m.value, m.p_sim) for m in (sp.moran(pci_df[y].to_numpy(), wq_r, permutations=999, seed=12345)
                                   for y in years)],
    index=years, columns=["I", "I-P value"])
inequalities = inequalities.join(moran_stats)
sec9_3_moran = nums(**{f"y{y}": inequalities.loc[y, "I"] for y in years})
moran_stats.head()

# %%
gd.export_data(pci_df[["GEOID", "Region"] + list(years)].rename(columns={y: f"y{y}" for y in years}),
               "pcincome")
gd.export_w(wq, "pcincome_queen")

# %% [markdown]
# ## Regional decomposition of the Theil index
#
# `inequality.theil.TheilD(..., pci_df.Region)` splits the Theil index into
# the inequality between the eight BEA regions and within them;
# `sp.subgroup_decompose` does the same.

# %%
region_names = {1: "New England", 2: "Mideast", 3: "Great Lakes", 4: "Plains",
                5: "Southeast", 6: "Southwest", 7: "Rocky Mountain", 8: "Far West"}
rmeans = pci_df.assign(Region_Name=pci_df.Region.map(region_names)).groupby("Region_Name")[years].mean()
dec = {y: sp.subgroup_decompose(pci_df, y, "Region", index="theil_t") for y in years}
inequalities["theil_between"] = [dec[y].between for y in years]
inequalities["theil_within"] = [dec[y].within for y in years]
inequalities["theil_between_share"] = inequalities["theil_between"] / inequalities["theil"]
sec9_4_theil_between = nums(**{f"y{y}": dec[y].between for y in years})
sec9_4_theil_within = nums(**{f"y{y}": dec[y].within for y in years})
inequalities[["theil_between", "theil_within", "theil_between_share"]].head()

# %%
fig, ax = plt.subplots(figsize=(8, 3))
rmeans.T.plot(ax=ax)
ax.legend(fontsize=7)
plt.show()

# %% [markdown]
# ## Spatial Gini
#
# Rey and Smith's (2013) spatial Gini splits the Gini's sum of absolute
# differences into neighbouring pairs and the rest (`inequality.gini.Gini_Spatial`
# with binary queen weights). StatsPAI has no spatial Gini, so the
# deterministic part is computed with NumPy below and is not compared; the
# book's permutation p-values are not reproduced.

# %%
A = gd.dense(wq)


def gini_spatial(x):
    x = np.asarray(x, dtype=float)
    d = np.abs(x[:, None] - x[None, :])
    denom = 2 * x.mean() * len(x) ** 2
    return pd.Series({"gini": d.sum() / denom, "near_diffs": (A * d).sum() / denom,
                      "far_diffs": ((1 - A) * d).sum() / denom})


spatial_gini_results = pci_df[years].apply(gini_spatial).T
inequalities["near_diffs"] = spatial_gini_results["near_diffs"]
spatial_gini_results.head()

# %%
fig, ax = plt.subplots(figsize=(8, 3))
(inequalities[["near_diffs", "I"]] / inequalities[["near_diffs", "I"]].iloc[0]).plot(ax=ax)
plt.show()

# %%
PARITY_NOTES = {
    "sec9_2_gini": "convention: sp.inequality_index('gini') is the bias-corrected Gini (plug-in x n/(n-1), "
                   "documented); the book's inequality.gini.Gini and Stata report the plug-in Gini; "
                   "n/(n-1) = 1.000325",
}
