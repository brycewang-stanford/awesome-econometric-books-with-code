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
# # Chapter 12 — Unsupervised learning (lab 12.5)
#
# ISLP, lab of Chapter 12, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The principal
# components of `USArrests` are `sp.pca`, checked against Stata's `pca`
# ([`stata/ch12.do`](stata/ch12.do)). K-means and hierarchical clustering
# of the lab's simulated data are `sp.kmeans` and `sp.hclust` (StatsPAI
# 1.48.0), checked against Stata's `cluster kmeans` and `cluster
# completelinkage` / `averagelinkage` / `singlelinkage`. Matrix completion
# (NumPy's SVD in the lab) is run but not compared: neither program has it.
# Not ported: the correlation-based dissimilarity on a new unseeded sample,
# and the NCI60 analysis of Section 12.5.4 (its data are not fetched by
# `isl_data.py`).
#
# Original code for this chapter:
# [`Ch12-unsup-lab.ipynb`](original/Ch12-unsup-lab.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.cluster.hierarchy import cut_tree, linkage
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from isl_data import data, save_csv
from islfit import scalars

# %% [markdown]
# ## 12.5.1 Principal components analysis
#
# Means and variances of the four columns, then PCA of the standardized
# data: `sp.pca` works on the correlation matrix, as the lab's
# `StandardScaler` + `PCA` do. A component's sign is arbitrary: both sides
# report each loading vector with a positive `Murder` loading. The lab's
# `explained_variance_` divides by n − 1, so it is the eigenvalue of the
# correlation matrix times n/(n − 1).

# %%
USArrests = data("USArrests")
sec12_5_1_moments = scalars(**{f"mean_{c}": v for c, v in USArrests.mean().items()},
                            **{f"var_{c}": v for c, v in USArrests.var().items()})
pcaUS = sp.pca(USArrests)
L = pcaUS.loadings * np.sign(pcaUS.loadings.loc["Murder"])
n = len(USArrests)
ev = pcaUS.eigenvalues
sec12_5_1_loadings = scalars(**{f"pc{i + 1}_{c}": L.iloc[k, i] for i in range(4)
                                for k, c in enumerate(USArrests.columns)})
sec12_5_1_variance = scalars(**{f"var_pc{i + 1}": v * n / (n - 1) for i, v in enumerate(ev.eigenvalue)},
                             **{f"ratio_pc{i + 1}": v for i, v in enumerate(ev.proportion)})
print(L, ev, sep="\n")
X = StandardScaler().fit_transform(USArrests)
print(PCA().fit(X).explained_variance_)  # the lab's numbers

# %% [markdown]
# ## 12.5.2 Matrix completion
#
# Twenty entries removed (`np.random.seed(15)`), filled in by the lab's
# iterative rank-1 approximation.

# %%
n_omit = 20
np.random.seed(15)
r_idx = np.random.choice(np.arange(X.shape[0]), n_omit, replace=False)
c_idx = np.random.choice(np.arange(X.shape[1]), n_omit, replace=True)
Xna = X.copy()
Xna[r_idx, c_idx] = np.nan


def low_rank(X, M=1):
    U, D, V = np.linalg.svd(X)
    return (U[:, :M] * D[None, :M]).dot(V[:M])


Xhat = Xna.copy()
Xbar = np.nanmean(Xhat, axis=0)
Xhat[r_idx, c_idx] = Xbar[c_idx]
ismiss = np.isnan(Xna)
mssold = np.mean(Xhat[~ismiss] ** 2)
mss0 = np.mean(Xna[~ismiss] ** 2)
rel_err, count = 1, 0
while rel_err > 1e-7:
    count += 1
    Xapp = low_rank(Xhat, M=1)
    Xhat[ismiss] = Xapp[ismiss]
    mss = np.mean(((Xna - Xapp)[~ismiss]) ** 2)
    rel_err = (mssold - mss) / mss0
    mssold = mss
print(count, np.corrcoef(Xapp[ismiss], X[ismiss])[0, 1])

# %% [markdown]
# ## 12.5.3 Clustering
#
# K-means with K = 2 and K = 3 on the lab's simulated data, and complete,
# average and single linkage on the same data.
#
# The lab's `KMeans(n_init=20)` keeps the best of 20 random k-means++
# starts, which neither Stata nor StatsPAI can redraw. Here `sp.kmeans`
# starts from the first K rows (`start="firstk"`, Stata `start(firstk)`)
# and runs Lloyd's algorithm; on these data that reaches the lab's best
# solution for both K (total within sum of squares 71.846 and 56.840, the
# lab's `inertia_`). Compared: the total within sum of squares, the group
# sizes and the centres, group j being the one grown from row j. The lab's
# single random start (`n_init=1`, 62.308) is not compared.

# %%
rng = np.random.default_rng(1)
Xs = rng.standard_normal((50, 2))
Xs[:25, 0] += 3
Xs[:25, 1] -= 4
sim = pd.DataFrame(Xs, columns=["x1", "x2"])
save_csv("ch12_sim", sim.map(lambda v: f"{v:.17g}"))


def km_fit(r):
    c = r.centers.to_numpy()
    return scalars(tot_withinss=r.tot_withinss,
                   **{f"size{j + 1}": s for j, s in enumerate(r.sizes)},
                   **{f"c{j + 1}_{v}": c[j, i] for j in range(len(c)) for i, v in enumerate(["x1", "x2"])})


km2 = sp.kmeans(sim, 2, start="firstk")
km3 = sp.kmeans(sim, 3, start="firstk")
sec12_5_3_kmeans2 = km_fit(km2)
sec12_5_3_kmeans3 = km_fit(km3)
print(km2.labels.to_numpy(), km3.tot_withinss)
lab2 = KMeans(n_clusters=2, random_state=2, n_init=20).fit(Xs)
lab3 = KMeans(n_clusters=3, random_state=3, n_init=20).fit(Xs)
print("lab:", lab2.inertia_, lab3.inertia_, KMeans(n_clusters=3, random_state=3, n_init=1).fit(Xs).inertia_)

# %% [markdown]
# Hierarchical clustering with Euclidean distances (`HClust(linkage=...)`
# in the lab), then the complete-linkage tree on the standardized data
# (`StandardScaler`, divisor n). Compared: the 49 merge heights in
# increasing order, and for the unscaled trees the sizes of the four
# clusters of `cut_tree(..., n_clusters=4)`, largest first (the two
# programs number the clusters differently).

# %%
def hc_fit(h, cut=True):
    out = {f"h{j + 1}": v for j, v in enumerate(np.sort(h.height))}
    if cut:
        out.update({f"s{j + 1}": v for j, v in enumerate(np.sort(h.cut(k=4).value_counts().to_numpy())[::-1])})
    return scalars(**out)


for method in ("complete", "average", "single"):
    hc = sp.hclust(sim, method=method)
    globals()[f"sec12_5_3_hc_{method}"] = hc_fit(hc)
    print(method, hc.cut(k=4).to_numpy(), cut_tree(linkage(Xs, method), n_clusters=4).ravel(), sep="\n")
sim_scaled = pd.DataFrame(StandardScaler().fit_transform(Xs), columns=["x1", "x2"])
sec12_5_3_hc_scaled = hc_fit(sp.hclust(sim_scaled, method="complete"), cut=False)
