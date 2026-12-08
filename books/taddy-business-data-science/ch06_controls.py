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
# # Chapter 6 — Controls
#
# Matt Taddy, *Business Data Science* (McGraw-Hill, 2019), Chapter 6,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch06.do`](stata/ch06.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `lm()`, `glm()` with controls; residual-on-residual (FWL) | `sp.regress` | `regress` |
# | `cv.gamlr(x, y, free=...)`, `predict(..., select="min")` | `sp.glmnet(penalty_factor=...)` on a fixed path with given folds | `lasso linear` with always-included variables ([`stata/cvlam.ado`](stata/cvlam.ado)) |
# | `orthoPLTE()` (the book's double ML with `cv.gamlr` / `gamlr` nuisance fits) | `sp.dml(model="plr")` with the plug-in lasso (`sp.rlasso`) | cross-fitting with lassopack's `rlasso` in the do-file |
# | `gamlr(x, y, lambda.start=0)` with store, item and week dummies | `sp.feols("... | STORE + UPC + WEEK")` | `reghdfe` |
# | synthetic control by lasso (`gamlr` on the pre-1969 regions) | `sp.glmnet` with leave-one-out CV | `lasso linear` with the same folds |
#
# **How the numbers compare with the book's.** The regressions with
# controls (orange juice, abortion and crime, the Dominick's beer
# elasticities) reproduce the book's. Every lasso in the chapter chooses its
# penalty with `gamlr`'s default, the corrected AIC (AICc), which StatsPAI
# does not offer; here each lasso uses cross-validation on folds drawn once
# with NumPy and saved (penalty path down to `gamlr`'s `lmr`), so the
# chosen penalties and coefficients differ from the book's, and Stata
# repeats this computation exactly. The designs (`naref` factors, all
# dummies, phone × state) have exactly collinear columns, so the lasso's
# coefficients on them are not unique; what is compared is the
# cross-validated error, the chosen penalties and the coefficients that are
# unique: the treatment's.
#
# The book's double ML (`orthoPLTE`) fits each nuisance regression with
# `cv.gamlr` or `gamlr` inside every fold, with random inner folds or AICc.
# Here `sp.dml` cross-fits on the saved folds with the plug-in ("rigorous")
# lasso of Belloni, Chernozhukov and Hansen, whose penalty needs no
# selection, so Stata (lassopack's `rlasso`) repeats it.
#
# **Not covered:**
#
# * AICc selection (`gamlr`'s default) on a lasso path: not in StatsPAI;
# * the heterogeneous beer elasticities of `dominicks-beer.R` (`fullhte`,
#   `mlehte`, `naivehte`, `dmlhte`): the full-data fit is a 1.6 million ×
#   1,000 dummy design that `sp.glmnet` would need as a dense matrix, the
#   subsample fits pick their penalty by AICc, and the per-beer
#   elasticities of the rank-deficient MLE are not identified;
# * the parallel placebo loop is run serially here (same numbers).
#
# Original code for this chapter: [`oj.R`](original/examples/oj.R),
# [`abortion.R`](original/examples/abortion.R),
# [`orthoML.R`](original/examples/orthoML.R),
# [`ORhealth.R`](original/examples/ORhealth.R),
# [`dominicks-beer.R`](original/examples/dominicks-beer.R),
# [`basque.R`](original/examples/basque.R)
# ([sources and licence](original/README.md)).

# %%
from itertools import combinations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bds_data import ohie, read, save
from bdsfit import RLasso, coefs, cv_summary, est, folds, lasso_cv, nums

# Coordinate-descent tolerance of the abortion, OHIE and Basque lassos:
# their regressors are nearly collinear (state trends, dummies, regions'
# GDP), and at the 1e-12 used elsewhere the coefficients stop up to 0.4%
# short of the minimum of the objective that Stata's `lasso` reaches.
TOL = 1e-16

# %% [markdown]
# ## 6.1 Conditional ignorability: orange juice
#
# The price elasticity without and with brand controls, and the
# Frisch–Waugh–Lovell construction: regress sales on the part of price the
# brand does not predict.

# %%
oj = read("oj.csv")
oj["lsales"], oj["lp"] = np.log(oj["sales"]), np.log(oj["price"])
sec6_1_base = sp.regress("lsales ~ lp", data=oj)
sec6_1_brand = sp.regress("lsales ~ C(brand) + lp", data=oj)
oj["phat"] = sp.regress("lp ~ C(brand)", data=oj).fitted_values()
oj["presid"] = oj["lp"] - oj["phat"]
sec6_1_resid = sp.regress("lsales ~ presid", data=oj)
sec6_1_resid2 = sp.regress("lsales ~ phat + lp", data=oj)
oj["sresid"] = sp.regress("lsales ~ C(brand)", data=oj).residuals()
sec6_1_resid3 = sp.regress("sresid ~ presid - 1", data=oj)
print(pd.Series({"base": sec6_1_base.params["lp"], "brand": sec6_1_brand.params["lp"],
                 "resid": sec6_1_resid.params["presid"], "resid2 (lp)": sec6_1_resid2.params["lp"],
                 "resid3": sec6_1_resid3.params["presid"]}).round(4))

# %% [markdown]
# ## 6.2 Abortion and crime (Donohue and Levitt)
#
# Murder rates of 48 states, 1985–1997. `d` is the effective abortion rate,
# `t` a linear trend, `s` state effects, and eight controls plus log
# population. The cellphone "effect" shows what a smooth trend can pick up.

# %%
ab = read("abortion.dat")
ab.columns = ["state", "year", "pop", "y_viol", "y_prop", "y_murd", "a_murd", "a_viol", "a_prop",
              "prison", "police", "ur", "inc", "pov", "afdc", "gun", "beer"]
ab = ab[~ab["state"].isin([2, 9, 12]) & (ab["year"] > 84) & (ab["year"] < 98)].reset_index(drop=True)
ab["pop"] = np.log(ab["pop"])
ab["t"] = ab["year"] - 85
ab["y"], ab["d"] = ab["y_murd"], ab["a_murd"]
ctrl = ["pop", "prison", "police", "ur", "inc", "pov", "afdc", "gun", "beer"]
cell = read("us_cellphone.csv")
cellrate = (5 * cell["subscribers"] / (1000 * cell["pop"])).to_numpy()
ab["phone"] = cellrate[ab["t"]]
C = " + ".join(ctrl)
sec6_2_orig = coefs(sp.regress(f"y ~ d + t + C(state) + {C}", data=ab), ["d"])
sec6_2_tech = coefs(sp.regress(f"y ~ phone + C(state) + t + {C}", data=ab), ["phone"])
print(pd.DataFrame({"b": [sec6_2_orig.params["d"], sec6_2_tech.params["phone"]],
                    "se": [sec6_2_orig.std_errors["d"], sec6_2_tech.std_errors["phone"]]},
                   index=["abortion", "cellphones"]).round(4))

fig, ax = plt.subplots()
ax.scatter(range(1985, 1998), ab.groupby("t")["d"].mean(), color="red", label="abortions")
ax.scatter(range(1985, 1998), cellrate, color="blue", label="cellphones")
ax.set_xlabel("year")
ax.set_ylabel("rate")
ax.legend()
plt.show()

# %% [markdown]
# The design of `interact` and of the lasso: year dummies, phone × state
# (with every state a dummy: `naref`), the controls and all their pairwise
# products. 624 rows and 154 columns, many of them collinear.

# %%
X = pd.DataFrame({f"t{k}": (ab["t"] == k).astype(float) for k in range(1, 13)})
X["phone"] = ab["phone"]
states = sorted(ab["state"].unique())
for s in states:
    X[f"s{s}"] = (ab["state"] == s).astype(float)
for c in ctrl:
    X[c] = ab[c]
X = pd.concat([X, pd.DataFrame({f"ps{s}": X["phone"] * X[f"s{s}"] for s in states}),
               pd.DataFrame({f"{a}_{b}": ab[a] * ab[b] for a, b in combinations(ctrl, 2)})], axis=1)
xcols = list(X.columns)
A = pd.concat([ab[["y", "d"]], X], axis=1)
print(A.shape)
sec6_2_interact = coefs(sp.regress("y ~ d + " + " + ".join(xcols), data=A), ["d"])
print(f"d with all the controls: {sec6_2_interact.params['d']:.4f} ({sec6_2_interact.std_errors['d']:.4f})")

# %% [markdown]
# The naive lasso of `y` on `d` and the controls (the book reads `d`'s
# coefficient at the 1se penalty, `coef()`'s default for `cv.gamlr`); the
# lasso that predicts `d` from the controls (`lmr = 1e-3`, CV-min), and how
# much of `d` it explains; then the lasso of `y` with `dhat` unpenalized.

# %%
afold = folds(len(A), 5, seed=11)
naive = lasso_cv(A, "y", ["d"] + xcols, afold, lambda_min_ratio=0.01, tol=TOL)
save(pd.DataFrame({"lambda": naive.path["lambda"]}), "abortion_naive_lambda")
sec6_2_naive = nums(**cv_summary(naive, "1se", nzero=False).params, d=naive.coef(naive.lambda_1se)["d"])
print(sec6_2_naive.params)

treat = lasso_cv(A, "d", xcols, afold, lambda_min_ratio=1e-3, tol=TOL)
save(pd.DataFrame({"lambda": treat.path["lambda"]}), "abortion_treat_lambda")
A["dhat"] = np.asarray(treat.predict(A, s=treat.lambda_min), float)
sec6_2_treat = nums(**cv_summary(treat, nzero=False).params, r2=np.corrcoef(A["dhat"], A["d"])[0, 1] ** 2)
print(sec6_2_treat.params)
plt.scatter(A["dhat"], A["d"], s=8, color="gray")
plt.xlabel("dhat")
plt.ylabel("d")
plt.show()

A["dres"] = A["d"] - A["dhat"]
sec6_2_dres = sp.regress("y ~ dres", data=A)
sec6_2_ddhat = sp.regress("y ~ d + dhat", data=A)
causal = lasso_cv(A, "y", ["d", "dhat"] + xcols, afold, lambda_min_ratio=1e-3,
                  penalty_factor=[1.0, 0.0] + [1.0] * len(xcols), tol=TOL)
save(A.assign(fold=afold), "abortion_lasso")
save(pd.DataFrame({"lambda": causal.path["lambda"]}), "abortion_causal_lambda")
sec6_2_causal = nums(**cv_summary(causal, nzero=False).params, d=causal.coef(causal.lambda_min)["d"])
print(sec6_2_causal.params)

# %% [markdown]
# ### Double machine learning
#
# Cross-fitting on the same five folds: the plug-in lasso predicts `y` and
# `d` from the controls out of fold, and the effect is the regression of
# one residual on the other (`sp.dml`, partialling-out score).

# %%
dml = sp.dml(A, y="y", treat="d", covariates=xcols, model="plr", ml_g=RLasso(), ml_m=RLasso(),
             fold_indices=afold)
sec6_2_dml = est(dml.estimate, dml.se, len(A))
print(f"DML: {dml.estimate:.4f} ({dml.se:.4f})")

# %% [markdown]
# ## 6.3 Heterogeneous treatment effects in the Oregon experiment
#
# `ORhealth.R`'s linear HTE lasso: `doc_any_12m` on the survey covariates
# `x` (factors with missing as reference, numeric variables with missing
# values imputed and flagged), the selection dummy `d`, and `d × x`;
# `numhh` and `d` unpenalized. The average effect is `γ_d + x̄'γ_dx`.

# %%
P, Y, Xs = ohie()


def mzimpute(v):
    impt = 0.0 if (v == 0).mean() > 0.5 else v.mean()
    return v.fillna(impt)


cols = {"numhh2": (P["numhh"] == 2).astype(float), "numhh3": (P["numhh"] == 3).astype(float)}
names = ["numhh2", "numhh3"]
num = [c for c in Xs.columns if str(Xs[c].dtype) != "category"]
for c in Xs.columns:
    if c in num:
        cols[c] = mzimpute(Xs[c].astype(float))
    else:
        for lev in Xs[c].cat.categories:
            cols[f"{c}{lev}"] = (Xs[c] == lev).astype(float)
for c in num:
    cols[f"{c}.NA"] = Xs[c].isna().astype(float)
xhte = pd.DataFrame(cols)
xhte = xhte.loc[:, xhte.std() > 0]
hname = dict(zip([f"h{j + 1}" for j in range(xhte.shape[1])], xhte.columns))
xhte.columns = list(hname)
d = P["selected"]
H = pd.concat([xhte, d.rename("d"), pd.DataFrame({f"d{c}": d * xhte[c] for c in hname}),
               P["doc_any_12m"].rename("y")], axis=1)
hcols = list(hname) + ["d"] + [f"d{c}" for c in hname]
print(f"{xhte.shape[1]} covariate columns, {len(hcols)} in the HTE design")
hfold = folds(len(H), 5, seed=12)
save(H.assign(fold=hfold), "ohie_hte")
pf = [0.0 if c in ("h1", "h2", "d") else 1.0 for c in hcols]
htefit = lasso_cv(H, "y", hcols, hfold, penalty_factor=pf, lambda_min_ratio=0.01, tol=TOL)
save(pd.DataFrame({"lambda": htefit.path["lambda"]}), "ohie_hte_lambda")
b = htefit.coef(htefit.lambda_min)
gam = b[[f"d{c}" for c in hname]]
ate_hte = b["d"] + xhte.mean().to_numpy() @ gam.to_numpy()
sec6_3_hte = nums(**cv_summary(htefit, nzero=False).params, ate=ate_hte)
print(sec6_3_hte.params)
g = gam[gam != 0].rename(index=lambda k: hname[k[1:]]).sort_values()
print("most negative:", g.head(6).round(4).to_dict())
print("most positive:", g.tail(6).round(4).to_dict())

# %% [markdown]
# ## 6.4 Beer elasticities at Dominick's
#
# 1.6 million store × beer (UPC) × week sales. Log price per 12 oz `lp`,
# log units sold. First the marginal regression on a subsample of 5,000
# (drawn with NumPy and saved), then the full-data fit with store, beer and
# week fixed effects (the book's `gamlr(..., lambda.start=0)`, an
# unpenalized fit: the coefficient on `lp` is that of the fixed-effects
# regression; the beer descriptions are constant within beer and add
# nothing).

# %%
wber = read("wber")
upc = read("upc")
wber["lp"] = np.log(12 * wber["PRICE"].to_numpy() / upc.loc[wber["UPC"], "OZ"].to_numpy())
wber["lmove"] = np.log(wber["MOVE"].astype(float))
wber["WEEK"] = wber["WEEK"].astype(str)
print(f"{len(wber):,} rows; {wber['UPC'].nunique()} beers, {wber['STORE'].nunique()} stores, "
      f"{wber['WEEK'].nunique()} weeks")
save(wber[["STORE", "UPC", "WEEK", "lp", "lmove"]], "beer")
ss = np.sort(np.random.default_rng(888).choice(len(wber), 5000, replace=False))
small = wber.iloc[ss].reset_index(drop=True)
sec6_4_marg = sp.regress("lmove ~ lp", data=small)
full = sp.feols("lmove ~ lp | STORE + UPC + WEEK", data=wber, vcov="iid")
mle = sp.feols("lmove ~ lp | STORE + UPC + WEEK", data=small, vcov="iid")
sec6_4_fe = nums(full=full.params["lp"], subsample=mle.params["lp"])
print(sec6_4_marg.params.round(4))
print(sec6_4_fe.params.round(4))

# %% [markdown]
# The controls of the subsample as `dominicks-beer.R` builds them: store,
# beer and week dummies and the words of each beer's description (`tm`'s
# defaults: lower case, words of three letters or more, split at spaces),
# columns that are all zero in the subsample left out. The naive lasso
# keeps `lp` unpenalized and does not standardize (`free=1,
# standardize=FALSE`); then double ML with the plug-in lasso.

# %%
words = upc["DESCRIP"].str.lower().str.split()
vocab = sorted({w for ws in words for w in ws if len(w) >= 3})
descr = pd.DataFrame([[float(w in set(ws)) for w in vocab] for ws in words], index=upc.index,
                     columns=[f"w{j + 1}" for j in range(len(vocab))])
ctl = pd.concat([pd.get_dummies(small["STORE"], prefix="st", dtype=float),
                 pd.get_dummies(small["UPC"], prefix="u", dtype=float),
                 pd.get_dummies(small["WEEK"], prefix="wk", dtype=float),
                 descr.loc[small["UPC"]].reset_index(drop=True)], axis=1)
ctl = ctl.loc[:, ctl.std() > 0]
ctl.columns = [f"c{j + 1}" for j in range(ctl.shape[1])]
ccols = list(ctl.columns)
Bz = pd.concat([small[["lmove", "lp"]], ctl], axis=1)
bfold = folds(len(Bz), 5, seed=13)
save(pd.concat([Bz.assign(fold=bfold), small[["STORE", "UPC", "WEEK"]]], axis=1), "beer_small")
naivebeer = lasso_cv(Bz, "lmove", ["lp"] + ccols, bfold, lambda_min_ratio=0.01, standardize=False,
                     penalty_factor=[0.0] + [1.0] * len(ccols))
save(pd.DataFrame({"lambda": naivebeer.path["lambda"]}), "beer_lambda")
sec6_4_naive = nums(**cv_summary(naivebeer, nzero=False).params,
                    lp=naivebeer.coef(naivebeer.lambda_min)["lp"])
print(f"{len(ccols)} controls")
print(sec6_4_naive.params)

dmlbeer = sp.dml(Bz, y="lmove", treat="lp", covariates=ccols, model="plr", ml_g=RLasso(), ml_m=RLasso(),
                 fold_indices=bfold)
sec6_4_dml = est(dmlbeer.estimate, dmlbeer.se, len(Bz))
print(f"DML elasticity: {dmlbeer.estimate:.4f} ({dmlbeer.se:.4f})")

# %% [markdown]
# ## 6.5 Synthetic controls: the Basque Country
#
# GDP per capita of 17 Spanish regions, 1955–1989; terrorism in the Basque
# Country starts around 1969. The synthetic Basque Country is a lasso of
# its pre-1969 GDP on the other regions' (14 years, 16 regions; the path
# down to `lmr = 1e-4`). The book picks the penalty by AICc; with 14
# observations, leave-one-out cross-validation does it here. The placebo
# runs treat each region in turn as the treated one.

# %%
basque = read("basque")
wide = basque.pivot(index="regionno", columns="year", values="gdpcap")
names_r = basque.drop_duplicates("regionno").set_index("regionno")["regionname"]
order = [17] + list(range(2, 17)) + [18]
yb = wide.loc[order, 1955.0:1989.0]
years = yb.columns.astype(int)
pre = years <= 1968
loo = np.arange(1, pre.sum() + 1)
save(yb.T.set_axis([f"r{r}" for r in order], axis=1).reset_index(drop=True).assign(year=years), "basque_wide")


def synthc(j):
    y0t = yb.T.set_axis([f"r{r}" for r in order], axis=1)
    target, others = f"r{order[j]}", [f"r{r}" for r in order if r != order[j]]
    fit = lasso_cv(y0t[pre].reset_index(drop=True), target, others, loo, lambda_min_ratio=1e-4, tol=TOL)
    save(pd.DataFrame({"lambda": fit.path["lambda"]}), f"basque_lambda_{order[j]}")
    return fit, np.asarray(fit.predict(y0t, s=fit.lambda_min), float)


sc, y0hat = synthc(0)
w = sc.coef(sc.lambda_min)
sec6_5_basque = nums(**cv_summary(sc).params, **{k: v for k, v in w[w != 0].items()})
print(w[w != 0].rename(index=lambda k: names_r.get(int(k[1:]), k) if k.startswith("r") else k).round(4))

gaps = {}
for j in range(len(order)):
    _, yhat = synthc(j)
    gaps[order[j]] = yhat - yb.iloc[j].to_numpy()
diff = pd.DataFrame(gaps, index=years)
sec6_5_placebo = nums(**{f"r{r}": diff.loc[1969:, r].mean() for r in order})
print("mean post-1968 gap (synthetic - observed):")
print(diff.loc[1969:].mean().rename(index=names_r).round(3))

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
axes[0].plot(years, y0hat, color="dodgerblue", label="synthetic basque")
axes[0].plot(years, yb.iloc[0], color="darkorange", label="observed basque")
axes[0].axvline(1968, ls="--", color="gray")
axes[0].set_ylabel("gdp per capita")
axes[0].legend()
axes[1].plot(years, diff, color="lightgray", lw=1)
axes[1].plot(years, diff[17], color="red", label="basque")
axes[1].plot(years, diff[14], color="black", ls="--", label="(madrid)")
axes[1].set_ylabel("synthetic - observed")
axes[1].legend()
plt.show()

# %%
PARITY_NOTES = {
    "sec6_3_hte": "The cross-validation curve is flat at its minimum: StatsPAI's CV errors at the "
                  "82nd and 83rd penalties (0.0022441, 0.0021421) differ by 2.4e-8, less than the "
                  "2e-6 by which the fold fits of the two programs differ, so StatsPAI picks the "
                  "82nd and Stata the 83rd. lambda_1se is identical and the CV error at the minimum "
                  "agrees to 2.2e-6; at Stata's penalty StatsPAI's average effect is 0.0561512 "
                  "(Stata 0.0561544, 5.8e-5). A tie between neighbouring penalties, not a StatsPAI error.",
    "sec6_5_placebo": "16 of the 17 regions agree to 5e-5. Madrid (r14) differs: in one leave-one-out "
                      "training set Stata's lasso stops at the 67th of the 87 penalties (also with "
                      "dtolerance(1e-13)), so cvlam has no CV error below that penalty and picks the "
                      "64th, a local minimum (CV error 0.0055121; StatsPAI 0.0055120 there, and the same "
                      "gap, -0.86268). StatsPAI fits all 87 penalties, and its CV error keeps falling to "
                      "the end of the path (0.0027725), so its gap is -1.3899. Not a StatsPAI error.",
}
