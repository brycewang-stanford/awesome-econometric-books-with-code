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
# # Chapter 7 — Factorization
#
# Matt Taddy, *Business Data Science* (McGraw-Hill, 2019), Chapter 7,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch07.do`](stata/ch07.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `kmeans(x, centers=k, nstart=...)` | `sp.kmeans(start=...)` from NumPy-drawn starting rows | `cluster kmeans, start(firstk)` from the same rows |
# | `prcomp(x, scale=TRUE)`, `predict()` | `sp.pca`, `.scores()` | `pca`, `predict, score` |
# | `glm(y ~ PCs)`, `AICc()`, `BIC()` | `sp.regress`, log-likelihood | `regress`, `e(ll)` |
# | `cv.gamlr(...)` | `sp.glmnet` on a fixed path with given folds | `lasso linear` ([`stata/cvlam.ado`](stata/cvlam.ado)) |
# | `textir::pls(x, y, K)` | `sp.pls` (shown, not compared) | – |
#
# **How the numbers compare with the book's.** The data are the book's.
# k-means and cross-validation depend on random draws: here the starting
# centres (k distinct rows) and the folds are drawn with NumPy and saved,
# and Stata starts from the same rows and uses the same folds. R's `kmeans`
# uses the Hartigan–Wong algorithm by default; `sp.kmeans` and Stata use
# Lloyd's, so from the same start they reach the same partition, which can
# differ from R's. Principal components are defined up to sign; StatsPAI
# signs each eigenvector so that its elements sum to a positive number, as
# Stata prints them (R's `prcomp` may flip some).
#
# **Not covered:**
#
# * partial least squares has no Stata counterpart (no `pls` in Stata 18):
#   `sp.pls` is shown, not compared;
# * the classification and regression trees and the random forest at the
#   end of `nbc.R` (`tree`, `randomForest`): StatsPAI has no CART tree and
#   no Breiman random forest (see Chapter 9);
# * the lasso PCR with AICc selection (`gamlr(zpilot, PE)`): AICc is not in
#   StatsPAI; the cross-validated version is compared;
# * the information criteria of the 200 k-means fits of the wine data
#   (`kIC.R`, one random start each) are shown for every fifth K, not
#   compared;
# * the lasso of wine quality on the 298 raw three-way interactions is
#   shown, not compared, as is the lasso of octane on the 401 NIR
#   wavelengths: coordinate descent does not converge on either design at
#   a tight tolerance (see 7.1 and 7.4 below).
#
# Original code for this chapter: [`protein.R`](original/examples/protein.R),
# [`rollcall_votes.R`](original/examples/rollcall_votes.R),
# [`nbc.R`](original/examples/nbc.R), [`gas.R`](original/examples/gas.R),
# [`wine.R`](original/examples/wine.R), [`kIC.R`](original/examples/kIC.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bds_data import read, save
from bdsfit import cv_summary, folds, lasso_cv, nums


def scale(df):
    """R's scale(): centre and divide by the standard deviation (divisor n - 1)."""
    return (df - df.mean()) / df.std()


def distinct_rows(x: pd.DataFrame, k: int, rng) -> np.ndarray:
    """k row positions drawn without replacement from the first occurrences
    of the distinct rows of x."""
    uniq = np.flatnonzero(~x.duplicated().to_numpy())
    return uniq[rng.choice(len(uniq), k, replace=False)]


def best_kmeans(x: pd.DataFrame, k: int, nstart: int, seed: int, name: str):
    """sp.kmeans from `nstart` sets of k distinct rows drawn with NumPy; the fit
    with the smallest within-group sum of squares. Its starting rows are saved.
    As R's kmeans, the rows are drawn from the distinct rows of x: two equal
    starting centres would leave one group empty."""
    rng = np.random.default_rng(seed)
    best, rows = None, None
    for _ in range(nstart):
        r = distinct_rows(x, k, rng)
        fit = sp.kmeans(x, k, start=x.iloc[r].to_numpy())
        if best is None or fit.tot_withinss < best.tot_withinss:
            best, rows = fit, r
    save(pd.DataFrame({"row": rows + 1}), name)
    return best


def kmeans_nums(fit, x: pd.DataFrame):
    """The fit as numbers: total within SS, group sizes and centres."""
    out = {"tot_withinss": fit.tot_withinss}
    out.update({f"n{g + 1}": s for g, s in enumerate(np.asarray(fit.sizes))})
    C = np.asarray(fit.centers)
    out.update({f"c{g + 1}_{v}": C[g, j] for g in range(C.shape[0]) for j, v in enumerate(x.columns)})
    return nums(**out)


# %% [markdown]
# ## 7.1 Clustering: European protein consumption
#
# Protein from nine food groups in 25 countries, scaled; k-means with 3
# groups (10 starts) and with 7 (50 starts).

# %%
food = read("protein.csv").rename(columns=lambda c: c.replace("&", ""))
xfood = scale(food)
grpMeat = best_kmeans(xfood, 3, 10, seed=71, name="protein_start3")
grpProtein = best_kmeans(xfood, 7, 50, seed=72, name="protein_start7")
sec7_1_k3 = kmeans_nums(grpMeat, xfood)
sec7_1_k7 = kmeans_nums(grpProtein, xfood)
print(pd.Series(np.asarray(grpProtein.labels), index=food.index).sort_values().groupby(lambda c: 0).apply(list))
print(pd.DataFrame(np.asarray(grpProtein.centers), columns=food.columns).round(2))

fig, ax = plt.subplots()
for country, (x, y), g in zip(food.index, xfood[["RedMeat", "WhiteMeat"]].to_numpy(), grpProtein.labels):
    ax.text(x, y, country, color=plt.cm.rainbow(g / 7), fontsize=8)
ax.set_xlim(-2, 2.75)
ax.set_ylim(-2, 2.5)
ax.set_xlabel("Red Meat")
ax.set_ylabel("White Meat")
plt.show()

# %% [markdown]
# ## 7.2 Principal components of the protein data
#
# PCA of the correlation matrix (`prcomp(food, scale=TRUE)`): the variance
# of each component, the first two rotations, and France's scores.

# %%
pcfood = sp.pca(food)
print(pcfood.loadings.round(2))
zfood = pcfood.scores(food)
sec7_2_eigen = nums(**{f"ev{j + 1}": v for j, v in enumerate(pcfood.eigenvalues["eigenvalue"])})
L = pcfood.loadings
sec7_2_rotation = nums(**{f"pc{j + 1}_{v}": L.iloc[i, j] for j in range(2) for i, v in enumerate(food.columns)})
sec7_2_france = nums(**{f"pc{j + 1}": zfood.loc["France"].iloc[j] for j in range(9)})
print(pcfood.eigenvalues.round(3))

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, (a, b) in zip(axes, [(0, 1), (2, 3)]):
    for country, row, g in zip(food.index, zfood.to_numpy(), grpProtein.labels):
        ax.text(row[a], row[b], country, color=plt.cm.rainbow(g / 7), fontsize=7)
    ax.set_xlim(zfood.iloc[:, a].min() - 1, zfood.iloc[:, a].max() + 1)
    ax.set_ylim(zfood.iloc[:, b].min() - 1, zfood.iloc[:, b].max() + 1)
    ax.set_xlabel(f"PC{a + 1}")
    ax.set_ylabel(f"PC{b + 1}")
plt.show()

# %% [markdown]
# ## 7.2 Roll-call votes in the 111th US House
#
# 445 representatives × 1,647 votes (1 yea, −1 nay, 0 absent). The first
# component is left–right ideology; the second picks up attendance.

# %%
votes = read("rollcall-votes.csv")
legis = read("rollcall-members.csv")
votes.columns = [f"v{j + 1}" for j in range(votes.shape[1])]
pcavote = sp.pca(votes, n_components=5)
votepc = pcavote.scores(votes)
votepc.index = legis["member"]
sec7_2_votes_eigen = nums(**{f"ev{j + 1}": v for j, v in enumerate(pcavote.eigenvalues["eigenvalue"].iloc[:5])})
pc1 = votepc.iloc[:, 0].sort_values()
sec7_2_votes_pc1 = nums(**{f"low{j + 1}": v for j, v in enumerate(pc1.iloc[:5])},
                        **{f"high{j + 1}": v for j, v in enumerate(pc1.iloc[::-1][:5])})
print(pc1.head(5).round(2))
print(pc1.tail(5).round(2))
print("most absent:", (votes == 0).sum(axis=1).set_axis(legis["member"]).sort_values(ascending=False)[:5].to_dict())
plt.scatter(votepc.iloc[:, 0], votepc.iloc[:, 1], c=legis["party"].map({"D": "blue", "R": "red", "DR": "green"}), s=10)
plt.xlabel("PC1")
plt.ylabel("PC2")
plt.show()

# %% [markdown]
# ## 7.3 Principal components regression: NBC pilot surveys
#
# Average answers of focus groups to 20 survey questions for 40 pilots;
# the response is the pilot's projected engagement `PE`. Regression on the
# first two components, then the AICc and BIC of the regressions on the
# first K = 1, ..., 20 (`AICc = -2 logLik + 2 d n/(n - d - 1)`, `d = K + 2`
# parameters with the error variance, as R's `logLik` counts them).

# %%
shows = read("nbc_showdetails.csv")
survey = read("nbc_pilotsurvey.csv")
qs = [c for c in survey.columns if c not in ("Viewer", "Show")]
Xpilot = survey.groupby("Show")[qs].mean().loc[shows.index]
PCApilot = sp.pca(Xpilot)
zpilot = PCApilot.scores(Xpilot)
zpilot.columns = [f"PC{j + 1}" for j in range(zpilot.shape[1])]
Z = zpilot.assign(PE=shows["PE"].to_numpy()).reset_index(drop=True)
print(PCApilot.loadings.iloc[:, :3].round(1))
sec7_3_pcr = sp.regress("PE ~ PC1 + PC2", data=Z)
n = len(Z)
ic = {}
for K in range(1, 21):
    f = sp.regress("PE ~ " + " + ".join(f"PC{j}" for j in range(1, K + 1)), data=Z)
    ll, d = f.diagnostics["Log-Likelihood"], K + 2
    ic[K] = (-2 * ll + 2 * d * n / (n - d - 1), -2 * ll + np.log(n) * d)
ic = pd.DataFrame(ic, index=["aicc", "bic"]).T
sec7_3_ic = nums(**{f"{c}{K}": ic.loc[K, c] for K in ic.index for c in ic.columns})
print(f"AICc picks K = {ic['aicc'].idxmin()}, BIC picks K = {ic['bic'].idxmin()}")
plt.plot(ic.index, ic["aicc"], "o", color="maroon")
plt.xlabel("K")
plt.ylabel("AICc")
plt.show()

# %% [markdown]
# The lasso on the components, on the raw survey answers, and on both,
# with 20-fold cross-validation (two shows per fold).

# %%
S = pd.concat([Xpilot.reset_index(drop=True).set_axis([f"q{j + 1}" for j in range(20)], axis=1), Z], axis=1)
nfold = folds(len(S), 20, seed=73)
save(S.assign(fold=nfold), "nbc_pcr")
pcs, qcols = list(zpilot.columns), [f"q{j + 1}" for j in range(20)]
cvfits = {}
for name, xs in [("pcr", pcs), ("x", qcols), ("both", qcols + pcs)]:
    cvfits[name] = lasso_cv(S, "PE", xs, nfold, lambda_min_ratio=0.01)
    save(pd.DataFrame({"lambda": cvfits[name].path["lambda"]}), f"nbc_lambda_{name}")
sec7_3_lasso_pcr = cv_summary(cvfits["pcr"], "1se")
sec7_3_lasso_x = cv_summary(cvfits["x"], "1se")
sec7_3_lasso_both = cv_summary(cvfits["both"], "1se", nzero=False)
b = cvfits["pcr"].coef(cvfits["pcr"].lambda_1se)
print("lasso PCR at 1se:", b[b != 0].round(3).to_dict())
fig, axes = plt.subplots(1, 3, figsize=(12, 3.5), sharey=True)
for ax, (name, fit) in zip(axes, cvfits.items()):
    ax.errorbar(np.log(fit.cv["lambda"]), fit.cv["cvm"], yerr=fit.cv["cvsd"], fmt="o", ms=3)
    ax.set_title(name)
    ax.set_xlabel("log lambda")
axes[0].set_ylabel("mean squared error")
plt.show()

# %% [markdown]
# ## 7.4 Gasoline octane from NIR spectra
#
# 60 gasoline samples, NIR absorbance at 401 wavelengths. Marginal
# regression: one factor `v = X φ` with `φ_j = cor(x_j, y)/sd(x_j)`, then
# OLS of octane on `v`.

# %%
gas = read("gasoline.csv")
nir = gas.drop(columns="octane")
nm = [int(c.split()[0]) for c in nir.columns]
nir.columns = [f"n{w}" for w in nm]
octane = gas["octane"]
phi = nir.corrwith(octane) / nir.std()
G = nir.assign(octane=octane, v=nir.to_numpy() @ phi.to_numpy()).copy()
sec7_4_mr = sp.regress("octane ~ v", data=G)
print(sec7_4_mr.params.round(4))
plt.plot(nm, nir.T.to_numpy(), lw=0.6)
plt.xlabel("nanometres")
plt.ylabel("NIR")
plt.show()

# %% [markdown]
# Partial least squares with three directions, and its cross-validated
# error for 1 to 10 directions on six folds (shown; Stata has no PLS).

# %%
gaspls = sp.pls(G, "octane", list(nir.columns), n_components=3)
print(gaspls.summary())
gfold = folds(len(G), 6, seed=74)
plscv = sp.pls(G, "octane", list(nir.columns), n_components=10, foldid=gfold)
print(plscv.summary())

# %% [markdown]
# The lasso with 5-fold CV (path to `lmr = 1e-4`), and principal components
# regression on the first 10 components; the BIC of the regressions on 5 to
# 8 components (`-2 logLik + log(n) (K + 2)`).
#
# The lasso is shown, not compared: the 401 absorbances are nearly
# collinear and coordinate descent does not converge on them at a tight
# tolerance (R's `glmnet` with `thresh = 1e-12` stops at the 54th penalty
# after 100,000 passes; `sp.glmnet` at `tol=1e-12` needs about half an
# hour for the cross-validated path). It is fitted at `tol=1e-7`, the
# default of R's `glmnet` and `gamlr`.

# %%
lfold = folds(len(G), 5, seed=75)
save(G, "gas")
gasgl = lasso_cv(G, "octane", list(nir.columns), lfold, lambda_min_ratio=1e-4, tol=1e-7)
print(cv_summary(gasgl).params)
gaspca = sp.pca(nir, n_components=10)
gaspc = gaspca.scores(nir)
gaspc.columns = [f"PC{j + 1}" for j in range(10)]
GP = gaspc.assign(octane=octane)
sec7_4_pcr = sp.regress("octane ~ " + " + ".join(gaspc.columns), data=GP)
bic = {}
for K in range(5, 9):
    f = sp.regress("octane ~ " + " + ".join(f"PC{j}" for j in range(1, K + 1)), data=GP)
    bic[f"bic{K}"] = -2 * f.diagnostics["Log-Likelihood"] + np.log(len(GP)) * (K + 2)
sec7_4_bic = nums(**bic)
print(sec7_4_bic.params.round(3))

# %% [markdown]
# ## 7.1 k-means of the wine data
#
# 6,497 wines, 11 chemical measurements (scaled). Two groups (10 starts)
# split red from white.

# %%
wine = read("wine.csv")
chem = list(wine.columns[:11])
xwine = scale(wine[chem]).set_axis([f"x{j + 1}" for j in range(11)], axis=1)
two = best_kmeans(xwine, 2, 10, seed=76, name="wine_start2")
sec7_1_wine2 = kmeans_nums(two, xwine)
print(pd.crosstab(np.asarray(two.labels), wine["color"]))

# %% [markdown]
# The within-group fit as K grows (the book's `kIC`: deviance
# `tot.withinss`, `df = K p`, AICc and BIC), one random start per K, every
# fifth K (shown).

# %%
rng = np.random.default_rng(77)
kic = {}
for k in [1] + list(range(5, 201, 5)):
    f = sp.kmeans(xwine, k, start=xwine.iloc[distinct_rows(xwine, k, rng)].to_numpy())
    df, nw = k * xwine.shape[1], len(xwine)
    kic[k] = (f.tot_withinss + 2 * df * nw / (nw - df - 1), f.tot_withinss + np.log(nw) * df)
kic = pd.DataFrame(kic, index=["aicc", "bic"]).T
plt.plot(kic.index, kic["aicc"], label="AICc")
plt.plot(kic.index, kic["bic"], label="BIC")
plt.xlabel("K")
plt.legend()
plt.show()

# %% [markdown]
# K = 30: the in-sample R² of the clustering, then the lasso of quality on
# the cluster dummies and colour, and on all three-way interactions of the
# raw measurements and colour (path to `lmr = 1e-5`, 5-fold CV), compared
# by the largest out-of-sample R², `1 - cvm/cvm[null]`.
#
# The lasso on the 298 raw interactions is shown, not compared. The
# products of unscaled measurements are nearly collinear and coordinate
# descent does not converge on them at a tight tolerance: R's `glmnet`
# with `thresh = 1e-12` stops at the 31st penalty (100,000 passes), and
# `sp.glmnet` at `tol=1e-12` had not finished one path after several
# minutes. It is fitted at `tol=1e-7`, the default of R's `glmnet` and
# `gamlr`, where its numbers depend on the stopping rule.

# %%
k30 = best_kmeans(xwine, 30, 1, seed=78, name="wine_start30")
sec7_1_wine30 = nums(tot_withinss=k30.tot_withinss, r2=1 - k30.tot_withinss / k30.totss)
print(f"R2 of 30 clusters: {1 - k30.tot_withinss / k30.totss:.3f}")
print(pd.DataFrame({"quality": wine["quality"], "cluster": np.asarray(k30.labels)})
      .groupby("cluster")["quality"].mean().round(2).to_dict())
W = pd.DataFrame({f"k{g}": (np.asarray(k30.labels) == g).astype(float) for g in range(2, 31)})
W["white"] = (wine["color"] == "white").astype(float)
W["quality"] = wine["quality"].astype(float)
X3 = wine[chem].set_axis([f"x{j + 1}" for j in range(11)], axis=1).assign(white=W["white"])
base = list(X3.columns)
cols = {c: X3[c] for c in base}
for i, a in enumerate(base):
    for j in range(i + 1, len(base)):
        b_ = base[j]
        cols[f"{a}_{b_}"] = X3[a] * X3[b_]
        for c in base[j + 1:]:
            cols[f"{a}_{b_}_{c}"] = X3[a] * X3[b_] * X3[c]
X3 = pd.DataFrame(cols)
x3cols = list(X3.columns)
wfold = folds(len(W), 5, seed=79)
WW = pd.concat([W, X3.drop(columns="white")], axis=1).assign(fold=wfold)
save(WW, "wine_design")
kcols = [f"k{g}" for g in range(2, 31)] + ["white"]
regclust = lasso_cv(WW, "quality", kcols, wfold, lambda_min_ratio=1e-5)
regraw = lasso_cv(WW, "quality", x3cols, wfold, lambda_min_ratio=1e-5, tol=1e-7)
save(pd.DataFrame({"lambda": regclust.path["lambda"]}), "wine_lambda_clust")
sec7_1_wine_clustreg = nums(**cv_summary(regclust).params, oos_r2=1 - regclust.cv["cvm"].min() / regclust.cv["cvm"].iloc[0])
rawreg = nums(**cv_summary(regraw, nzero=False).params,
              oos_r2=1 - regraw.cv["cvm"].min() / regraw.cv["cvm"].iloc[0])
print(f"{len(x3cols)} interaction columns")
print(pd.DataFrame({"clusters": sec7_1_wine_clustreg.params, "raw x^3": rawreg.params}).round(4))
