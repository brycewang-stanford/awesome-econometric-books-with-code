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
# # Chapter 3 — Measurement
#
# Imai, *Quantitative Social Science* (2017), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The book's R
# code is `MEASUREMENT/measurement.R`; Stata reference:
# [`stata/ch03.do`](stata/ch03.do).
#
# Two studies: a survey of civilian victimization in Afghanistan (missing
# data, a list experiment) and DW-NOMINATE scores of the US Congress
# (polarization, correlation with income inequality, k-means clustering).
# Histograms, box plots, scatter plots and the Q–Q plot are drawn but not
# compared; the R tutorial on matrices and lists (`colSums`, `apply`) is
# left out.
#
# Original code for this chapter: [`MEASUREMENT/`](original/MEASUREMENT/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.cluster import KMeans
from qss_data import qss
from qssfit import gmeans, props, q7, rsumm, scalars, series

# %% [markdown]
# ## 3.1 Measuring civilian victimization during wartime
#
# R: `summary()` of age, years of education and employment, the income
# categories, and the joint distribution of harm by the ISAF and by the
# Taliban (`prop.table(table(...))`, missing answers dropped).

# %%
afghan = qss("MEASUREMENT", "afghan.csv")
sec3_1_summary = rsumm(afghan, ["age", "educ.years", "employed"])
print(sp.sumstats(afghan, vars=["age", "educ.years", "employed"], percentile_method="linear"))
sec3_1_income = props(afghan, "income", missing=True)
print(afghan["income"].value_counts(dropna=False).sort_index())
sec3_1_harm = props(afghan, "violent.exp.ISAF", "violent.exp.taliban")
print(sp.tab(afghan, "violent.exp.ISAF", "violent.exp.taliban", normalize="all", test=False))

# %% [markdown]
# ## 3.2 Handling missing data
#
# R: the number and share of missing income answers, the joint table with
# nonresponse as a category (`exclude = NULL`), listwise deletion
# (`na.omit`) and the number of non-missing incomes.

# %%
sec3_2_missing = scalars(n_missing=afghan["income"].isna().sum(), share=afghan["income"].isna().mean(),
                         n_listwise=len(afghan.dropna()), n_income=afghan["income"].notna().sum())
sec3_2_harm_na = props(afghan, "violent.exp.ISAF", "violent.exp.taliban", missing=True)
print(sec3_2_missing.params)

# %% [markdown]
# ## 3.3 Visualizing the univariate distribution
#
# R: the share of each answer about harm (nonresponse included), the
# histograms of age and education and the median of education, and the
# box plot of education by province.

# %%
sec3_3_isaf = props(afghan, "violent.exp.ISAF", missing=True)
sec3_3_taliban = props(afghan, "violent.exp.taliban", missing=True)
sec3_3_median_educ = scalars(median=q7(afghan["educ.years"], 0.5))
fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
ax[0].hist(afghan["age"], density=True, bins=range(15, 85, 5))
ax[0].set_xlabel("Age")
ax[1].hist(afghan["educ.years"], density=True, bins=np.arange(-0.5, 19, 1))
ax[1].axvline(afghan["educ.years"].median())
ax[1].set_xlabel("Years of education")
plt.show()

# %% [markdown]
# ## 3.4 Survey sampling
#
# R: the share of respondents harmed by the Taliban and by the ISAF in each
# province, the share of nonresponse in each province, and the list
# experiment: the mean number of items among those shown the ISAF item
# minus the control group (Stata `ttest`), and the table of responses by
# group. Provinces sorted: Helmand, Khost, Kunar, Logar, Uruzgan.

# %%
sec3_4_taliban = gmeans(afghan, "violent.exp.taliban", "province")
sec3_4_isaf = gmeans(afghan, "violent.exp.ISAF", "province")
afghan["na_taliban"] = afghan["violent.exp.taliban"].isna().astype(float)
afghan["na_isaf"] = afghan["violent.exp.ISAF"].isna().astype(float)
sec3_4_na_taliban = gmeans(afghan, "na_taliban", "province")
sec3_4_na_isaf = gmeans(afghan, "na_isaf", "province")
print(sp.sumstats(afghan, vars=["violent.exp.taliban", "violent.exp.ISAF", "na_taliban", "na_isaf"],
                  by="province", stats=["mean"]))
lst = afghan[afghan["list.group"].isin(["ISAF", "control"])].assign(
    isaf=lambda d: (d["list.group"] == "ISAF").astype(float))
r = sp.ttest(lst, "list.response", by="isaf", reverse=True)
sec3_4_list = scalars(diff=r.estimate)
sec3_4_list_table = props(afghan, "list.response", "list.group")
print(r)
print(sp.tab(afghan, "list.response", "list.group", test=False))

# %% [markdown]
# ## 3.5 Measuring political polarization
#
# R: the median first-dimension DW-NOMINATE score of each party in each
# Congress (80th to 112th), and their difference.

# %%
congress = qss("MEASUREMENT", "congress.csv")
dem = congress[congress.party == "Democrat"]
rep = congress[congress.party == "Republican"]
med = lambda d: sp.sumstats(d, vars=["dwnom1"], by="congress", stats=["median"], output="numeric",
                            percentile_method="linear").loc["dwnom1"].to_numpy(float)
dem_median, rep_median = med(dem), med(rep)
sec3_5_dem_median = series(dem_median, "c")
sec3_5_rep_median = series(rep_median, "c")
fig, ax = plt.subplots(figsize=(5, 3.5))
ax.plot(range(80, 113), dem_median, "b-", range(80, 113), rep_median, "r-")
ax.set_xlabel("Congress")
ax.set_ylabel("DW-NOMINATE score (1st dimension)")
plt.show()

# %% [markdown]
# ## 3.6 Summarizing bivariate relationships
#
# R: `cor()` of the Gini coefficient (every other year, 1948–2012) with the
# partisan gap of the 33 Congresses (`sp.pwcorr`, Stata `correlate`).

# %%
gini = qss("MEASUREMENT", "USGini.csv")
pol = pd.DataFrame({"gini": gini["gini"].iloc[1::2].to_numpy(), "gap": rep_median - dem_median})
sec3_6_cor = scalars(cor=sp.pwcorr(pol, ["gini", "gap"], output="dataframe", stars=False, decimals=12)
                     .astype(float).loc["gini", "gap"])
print(sp.pwcorr(pol, ["gini", "gap"]))

# %% [markdown]
# ## 3.7.3 The k-means algorithm
#
# R: `kmeans(dwnom, centers = 2 or 4, nstart = 5)` on the two DW-NOMINATE
# dimensions of the 80th and the 112th Congress. R picks random starting
# centers; here both programs start from the first *k* legislators (Stata
# `cluster kmeans ..., start(firstk)`) and run Lloyd's algorithm to
# convergence (scikit-learn, as StatsPAI has no k-means), so the final
# centers and cluster sizes can be compared. With these starts the
# two-cluster solutions are R's; R's best-of-five four-cluster solution may
# differ (k-means has local optima).

# %%
def kmeans_fit(x, k):
    km = KMeans(n_clusters=k, init=x[:k], n_init=1, algorithm="lloyd", tol=0, max_iter=1000).fit(x)
    sizes = np.bincount(km.labels_, minlength=k)
    b = {}
    for j in range(k):
        b[f"c{j + 1}_1"], b[f"c{j + 1}_2"], b[f"n{j + 1}"] = *km.cluster_centers_[j], sizes[j]
    return scalars(**b), km


dw = {c: congress.loc[congress.congress == c, ["dwnom1", "dwnom2"]].to_numpy() for c in (80, 112)}
sec3_7_k80_2, k80two = kmeans_fit(dw[80], 2)
sec3_7_k112_2, k112two = kmeans_fit(dw[112], 2)
sec3_7_k80_4, k80four = kmeans_fit(dw[80], 4)
sec3_7_k112_4, k112four = kmeans_fit(dw[112], 4)
print(k80two.cluster_centers_, k112two.cluster_centers_, sep="\n")
print(pd.crosstab(congress.loc[congress.congress == 112, "party"].to_numpy(), k112two.labels_ + 1))
fig, ax = plt.subplots(1, 2, figsize=(9, 4))
for a, c, km in ((ax[0], 80, k80four), (ax[1], 112, k112four)):
    a.scatter(dw[c][:, 0], dw[c][:, 1], c=km.labels_, s=8)
    a.scatter(km.cluster_centers_[:, 0], km.cluster_centers_[:, 1], marker="*", s=200, c="k")
    a.set_title(f"{c}th Congress")
plt.show()
