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
# ([`stata/ch12.do`](stata/ch12.do)). StatsPAI has no k-means or
# hierarchical clustering, so that part keeps the lab's scikit-learn and
# SciPy code and is not compared; neither is matrix completion (NumPy's SVD
# in the lab).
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
from isl_data import data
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

# %%
rng = np.random.default_rng(1)
Xs = rng.standard_normal((50, 2))
Xs[:25, 0] += 3
Xs[:25, 1] -= 4
km2 = KMeans(n_clusters=2, random_state=2, n_init=20).fit(Xs)
km3 = KMeans(n_clusters=3, random_state=3, n_init=20).fit(Xs)
print(km2.labels_, km3.inertia_)
for method in ("complete", "average", "single"):
    print(method, cut_tree(linkage(Xs, method), n_clusters=4).T)
