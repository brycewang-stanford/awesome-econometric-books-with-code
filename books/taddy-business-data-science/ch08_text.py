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
# # Chapter 8 — Text as Data
#
# Matt Taddy, *Business Data Science* (McGraw-Hill, 2019), Chapter 8,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch08.do`](stata/ch08.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `textir::pls(f, y, K)` and its out-of-sample loop | `sp.pls` (shown, not compared) | – |
# | `cv.gamlr(x, y)` on phrase counts or indicators | `sp.glmnet` on a fixed path with given folds | `lasso linear` ([`stata/cvlam.ado`](stata/cvlam.ado)) |
# | `prcomp(x, scale=TRUE)` | `sp.pca` | `pca` |
# | `maptpx::topics`, `distrom::dmr`, `arules::apriori` | – | – |
#
# **How the numbers compare with the book's.** The data are textir's
# `congress109` (phrase counts in the speeches of the 109th Congress) and
# `we8there` (restaurant reviews), as the book uses them. The lasso uses
# saved NumPy folds instead of `cv.gamlr`'s random ones (Stata repeats it);
# the count designs have duplicate columns (phrases that always occur
# together), so the compared numbers are the cross-validated error and the
# chosen penalties, not the coefficients.
#
# **Not covered:**
#
# * topic models (`maptpx::topics`) and the topic regressions built on
#   them: StatsPAI has no topic model;
# * multinomial inverse regression (`distrom::dmr`, `textir::srproj`):
#   not in StatsPAI;
# * association rules on the Last.fm playlists (`arules::apriori`): not in
#   StatsPAI;
# * the first part of `text.R` reads the PDF lecture slides of the
#   author's course, which are not in the repository.
#
# Original code for this chapter: [`text.R`](original/examples/text.R),
# [`lastfm.R`](original/examples/lastfm.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bds_data import read, read_sparse, save
from bdsfit import cv_summary, folds, lasso_cv, nums

# %% [markdown]
# ## 8.3 Partisan slant in congressional speech
#
# 529 members of the 109th Congress, counts of 1,000 phrases; `repshare`
# is the Republican vote share of the member's constituency. Partial least
# squares with one to three directions (shown; Stata has no PLS) and the
# book's out-of-sample loop for 1 to 10 directions on five folds (each fold
# keeps the phrases that occur in its training set, as the book's `fb`).

# %%
counts, members, phrases = read_sparse("congress109Counts")
ideo = read("congress109Ideology").loc[members]
f = pd.DataFrame(counts.toarray(), columns=[f"p{j + 1}" for j in range(counts.shape[1])])
f["repshare"] = ideo["repshare"].to_numpy()
pcols = [c for c in f.columns if c != "repshare"]
slant = sp.pls(f, "repshare", pcols, n_components=3)
fig, axes = plt.subplots(1, 3, figsize=(11, 3.5))
colors = ideo["party"].map({"D": "blue", "R": "red", "I": "green"})
for k, ax in enumerate(axes, start=1):
    ax.scatter(f["repshare"], slant.predict(f, n_components=k), c=colors, s=8)
    ax.set_title(f"PLS({k})")
plt.show()
cfold = folds(len(f), 5, seed=81)
oos = np.zeros((5, 10))
for b in range(1, 6):
    tr, te = f[cfold != b], f[cfold == b]
    keep = [c for c in pcols if tr[c].sum() != 0]  # the book's fb: phrases used in training
    fit = sp.pls(tr, "repshare", keep, n_components=10)
    for k in range(1, 11):
        oos[b - 1, k - 1] = np.mean((te["repshare"] - fit.predict(te, n_components=k)) ** 2)
plt.boxplot(oos, tick_labels=range(1, 11))
plt.yscale("log")
plt.xlabel("K")
plt.ylabel("mean squared error")
plt.title("PLS")
plt.show()

# %% [markdown]
# The lasso of `repshare` on phrase indicators (`counts > 0`), 5-fold CV.

# %%
fz = (f[pcols] > 0).astype(float).assign(repshare=f["repshare"], fold=cfold)
save(fz, "congress_lasso")
lassoslant = lasso_cv(fz, "repshare", pcols, cfold, lambda_min_ratio=0.01)
save(pd.DataFrame({"lambda": lassoslant.path["lambda"]}), "congress_lambda")
sec8_3_slant = cv_summary(lassoslant, nzero=False)
print(sec8_3_slant.params)
b = lassoslant.coef(lassoslant.lambda_min).drop("intercept")
b = b[b != 0].rename(index=dict(zip(pcols, phrases))).sort_values()
print(b.head(8).round(4))
print(b.tail(8).round(4))

# %% [markdown]
# ## 8.2 Restaurant reviews: principal components of the phrase counts
#
# 6,166 reviews, counts of 2,640 bigrams. PCA of the scaled counts; the
# first component's score against the overall rating.

# %%
wc, _, wterms = read_sparse("we8thereCounts")
ratings = read("we8thereRatings")
X = pd.DataFrame(wc.toarray(), columns=[f"t{j + 1}" for j in range(wc.shape[1])])
pca = sp.pca(X, n_components=4)
v = pca.scores(X)
sec8_2_pca_eigen = nums(**{f"ev{j + 1}": e for j, e in enumerate(pca.eigenvalues["eigenvalue"].iloc[:4])})
pc1_by = v.iloc[:, 0].groupby(ratings["Overall"].to_numpy()).mean()
sec8_2_pca_pc1 = nums(**{f"overall{int(k)}": m for k, m in pc1_by.items()})
print(pca.eigenvalues.head(4).round(3))
print(pc1_by.round(3))
plt.boxplot([v.iloc[:, 0][ratings["Overall"].to_numpy() == r] for r in range(1, 6)], tick_labels=range(1, 6))
plt.xlabel("overall rating")
plt.ylabel("PC1 score")
plt.show()

# %% [markdown]
# The lasso of the overall rating on the bigram counts, 5-fold CV, and the
# largest out-of-sample R².

# %%
wfold = folds(len(X), 5, seed=82)
X["stars"] = ratings["Overall"].to_numpy()
save(X.assign(fold=wfold), "we8there_lasso")
tcols = [f"t{j + 1}" for j in range(wc.shape[1])]
regwords = lasso_cv(X, "stars", tcols, wfold, lambda_min_ratio=0.01)
save(pd.DataFrame({"lambda": regwords.path["lambda"]}), "we8there_lambda")
cvm = regwords.cv["cvm"].to_numpy()
sec8_2_words = nums(**cv_summary(regwords, nzero=False).params, oos_r2=1 - cvm.min() / cvm[0])
print(sec8_2_words.params)
plt.errorbar(np.log(regwords.cv["lambda"]), cvm, yerr=regwords.cv["cvsd"], fmt="o", ms=3)
plt.xlabel("log lambda")
plt.ylabel("mean squared error")
plt.show()

# %%
PARITY_NOTES = {
    "sec8_2_words": "The penalties are identical; the CV error differs by 4.5e-4 (and the "
                    "out-of-sample R2 built from it). In folds 2-4 some bigram columns are "
                    "linearly dependent on others within the training set: Stata's lasso drops "
                    "them first (fold 3: t295, t380, t1472, t1489, t1804, t2512), sp.glmnet keeps "
                    "every column, as R's glmnet does. Without those six columns StatsPAI's fold-3 "
                    "fit equals Stata's (826 non-zero coefficients, largest difference 2.3e-7, "
                    "held-out MSE 1.0881464 in both); with them it is 1.0860462. Folds 1 and 5 "
                    "agree to 4e-10. Not a StatsPAI error.",
}
