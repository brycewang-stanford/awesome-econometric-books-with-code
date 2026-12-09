# %% [markdown]
# # Chapter 9 — Penalised regression and machine learning
#
# Damian Clarke, *Applied Microeconometrics* (MIT Press, 2026), Chapter 9,
# re-done with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# The NSW job-training data with Farrell's (2015) 171 controls: OLS, the
# lasso at fixed penalties, by cross-validation and by the plug-in rule;
# ridge. Abortion and crime (Belloni, Chernozhukov and Hansen 2014):
# first-difference regressions, post-double-selection and double/debiased
# machine learning with lasso. Name-based discrimination in hiring
# (Oreopoulos 2011): OLS with interactions.
#
# Not ported: `cate` (generalised random forests, Stata 19) and the H2O
# SHAP plots, which need Stata 19 and an H2O cluster; `xporegress` and the
# cross-validated lasso fits, whose fold assignment comes from Stata's
# random-number generator (StatsPAI's own cross-validated lasso is shown
# instead, without comparison).
#
# Original code for this chapter: [`ch09.do`](original/ch09.do),
# [`ch09.py`](original/ch09.py) and [`ch09.R`](original/ch09.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.linear_model import Lasso

import cl_data
import cl_sim
from clfit import Fit, scalars, vec, coefs, bse, f32

warnings.filterwarnings("ignore")

# %% [markdown]
# ## OLS with many controls
#
# ```stata
# reg y treat if nsw == 1, vce(robust)
# reg y treat if nsw == 0, vce(robust)
# reg y treat `covariates' `continuous_interactions' `dummy_interactions' `polynomials' if nsw == 0, vce(robust)
# ```

# %%
fa = cl_data.read("Farrell_2015.dta")
controls = [f"v{j}" for j in range(3, 174)]
ex9_1_nsw = sp.regress("y ~ treat", data=fa[fa.nsw == 1], robust="hc1")
psid = fa[fa.nsw == 0].reset_index(drop=True)
ex9_1_psid = sp.regress("y ~ treat", data=psid, robust="hc1")
full = sp.regress("y ~ treat + " + " + ".join(controls), data=psid, robust="hc1")
ex9_1_psid_controls = coefs(full, ["treat"])
print(f"experimental {ex9_1_nsw.params['treat']:.1f}; PSID {ex9_1_psid.params['treat']:.1f}; "
      f"PSID with 171 controls {full.params['treat']:.1f}")

# %% [markdown]
# ## The lasso at a fixed penalty
#
# Stata's `lasso` minimises (1/2N) Σ(y − Xb)² + λ Σ|b_j| with the
# covariates standardised (divisor N). StatsPAI has no lasso at a given
# penalty in Stata's parameterisation, so scikit-learn's coordinate descent
# is used on the same objective. For λ = 10 and λ = 1,000: the number of
# controls selected and the post-selection OLS on them.
# ```stata
# lasso linear y `controls' if nsw == 0, selection(none)
# lassoselect lambda = 10
# lassocoef, display(coef, postselection)
# ```

# %%
# Like Stata's `lasso`, which first drops covariates collinear with earlier
# ones (`_rmcoll`), the duplicated polynomial terms are dropped before the
# lasso; otherwise both copies of a duplicate share its coefficient and are
# both counted as selected.
def drop_collinear(df, cands, base=(), tol=1e-10):
    """Drop each candidate whose centred, unit-length column has a share of
    less than `tol` left after projecting on the constant, `base` and the
    candidates kept before it (Gram-Schmidt, twice for accuracy): the
    in-order rule of Stata's `_rmcoll`, which `lasso` runs first."""
    def unit(c):
        v = df[c].to_numpy(float)
        v = v - v.mean()
        n = np.linalg.norm(v)
        return v / n if n > 0 else None
    Q, keep = [u for u in map(unit, base) if u is not None], []
    for c in cands:
        r = unit(c)
        if r is None:
            continue
        for _ in range(2):
            for q in Q:
                r = r - (q @ r) * q
        if r @ r > tol:
            Q.append(r / np.linalg.norm(r))
            keep.append(c)
    return keep


lasso_vars = drop_collinear(psid, controls)
print(f"{len(controls) - len(lasso_vars)} collinear controls dropped before the lasso")
Xs = psid[lasso_vars].to_numpy(float)
Xstd = (Xs - Xs.mean(0)) / Xs.std(0)
ycen = psid.y.to_numpy(float)


# `lassoselect lambda = #` does not refit at #: it picks the nearest of the
# 100 penalties of Stata's grid, log-spaced from lambda_max (the smallest
# penalty that keeps every coefficient at zero, max|x_j'(y - ybar)|/N) down
# to lambda_max/10^4. For 10 and 1,000 that is 9.8747 and 1,034.49
# (Stata's e(lambda_sel)).
lam_max = np.max(np.abs(Xstd.T @ (ycen - ycen.mean()))) / len(ycen)
grid = lam_max * np.logspace(0, -4, 100)


def lasso_at(lam):
    lam = grid[np.argmin(np.abs(grid - lam))]
    fit = Lasso(alpha=lam, fit_intercept=True, max_iter=100_000, tol=1e-8).fit(Xstd, ycen)
    return lam, [c for c, b in zip(lasso_vars, fit.coef_) if b != 0]


for lam in (10, 1000):
    lam_sel, sel = lasso_at(lam)
    print(f"lassoselect lambda = {lam}: grid penalty {lam_sel:.4f}")
    post = sp.regress("y ~ " + " + ".join(sel), data=psid)
    globals()[f"ex9_2_lasso{lam}"] = scalars(n_selected=len(sel))
    globals()[f"ex9_2_post{lam}"] = Fit(post.params, post.std_errors, int(post.nobs))
    print(f"lambda {lam}: {len(sel)} controls selected")

# %% [markdown]
# The book's cross-validated lasso (`selection(cv)`) splits the sample with
# Stata's random-number generator, and Stata's `lasso` cannot be given the
# folds, so it is not compared. StatsPAI's own ten-fold cross-validated
# lasso is shown instead (about a minute on these controls).

# %%
cvl = sp.lasso_select(psid, y="y", x=lasso_vars, method="cv", verbose=False)
print(cvl.summary() if hasattr(cvl, "summary") else cvl)

# %% [markdown]
# The plug-in penalty: `sp.rlasso` with the `lassopack` iteration
# (Belloni et al.'s heteroskedastic loadings). Stata's official
# `selection(plugin)` refreshes the loadings from the lasso residuals, not
# the post-lasso ones, which is `post=False` here (`post=True` picks one
# control more, v163). Only the selection is used.

# %%
rl = sp.rlasso(Xs, ycen, post=False, colnames=lasso_vars, control={"iteration": "lassopack"})
sel_pl = [c for c, b in zip(lasso_vars, np.asarray(rl.beta)) if b != 0]
ex9_2_plugin = scalars(n_selected=len(sel_pl))
print(f"plug-in lasso: {len(sel_pl)} controls selected: {sel_pl}")

# %% [markdown]
# Ridge (`sp.ridge`, penalty by generalised cross-validation; the book's
# `elasticnet ..., alpha(0)` cross-validates with Stata's folds).

# %%
rg = sp.ridge(data=psid, y="y", x=["treat"] + controls)
print(rg.summary() if hasattr(rg, "summary") else rg)

# %% [markdown]
# ## Abortion and crime
#
# Belloni, Chernozhukov and Hansen's (2014) re-analysis of Donohue and
# Levitt: first differences of crime on first differences of the
# effective abortion rate, with year effects, and with 420 candidate
# controls built from eight state characteristics (differences, squares,
# interactions, lags, state means, initial values, and their interactions
# with a quadratic trend). Generated variables are stored as floats, as
# `gen` does.

# %%
bl = cl_data.read("Belloni_et_al_2014.dta")
bl = bl[(bl.statenum != 9) & (bl.year >= 85) & (bl.year <= 97)].sort_values(["statenum", "year"]).reset_index(drop=True)
bl["trend"] = f32((bl.year - 85) / 12)
for v, k in (("xxincome", 100), ("xxpover", 100), ("xxafdc15", 10000), ("xxbeer", 100)):
    bl[v] = bl[v] / k
xx = ["xxprison", "xxpolice", "xxunemp", "xxincome", "xxpover", "xxafdc15", "xxgunlaw", "xxbeer"]
g = bl.groupby("statenum")
prev = (g.year.shift() == bl.year - 1)


new = {}
for x in xx:
    new[f"D{x}"] = f32(np.where(prev, bl[x] - g[x].shift(), np.nan))
    new[f"D{x}2"] = f32(new[f"D{x}"] ** 2)
Dxx = [f"D{x}" for x in xx]
Dxx2 = [f"D{x}2" for x in xx]
# The book's loop reads `if "`var2'"=="`var1'" break`: Stata has no `break`
# command for loops (that is `continue, break`), so the line does nothing for
# the diagonal and every ordered pair is generated: 56 interactions, each
# product twice (DxxprisonXDxxpolice and DxxpoliceXDxxprison). `regress`
# omits the second copy of each; the same 56 are generated here.
DxxInt = []
for v1 in Dxx:
    for v2 in Dxx:
        if v2 != v1:
            new[f"{v1}X{v2}"] = f32(new[v1] * new[v2])
            DxxInt.append(f"{v1}X{v2}")
for x in xx:
    new[f"L{x}"] = f32(np.where(prev, g[x].shift(), np.nan))
    new[f"L{x}2"] = f32(new[f"L{x}"] ** 2)
    new[f"M{x}"] = f32(g[x].transform("mean"))
    new[f"M{x}2"] = f32(new[f"M{x}"] ** 2)
    new[f"{x}0"] = f32(g[x].transform("first"))
    new[f"{x}02"] = f32(new[f"{x}0"] ** 2)
tmp = pd.DataFrame(new)
for x in Dxx:
    new[f"{x}0"] = f32(tmp.groupby(bl.statenum)[x].transform(lambda s: s.iloc[1]))
    new[f"{x}02"] = f32(new[f"{x}0"] ** 2)
Lxx, Lxx2 = [f"L{x}" for x in xx], [f"L{x}2" for x in xx]
Mxx, Mxx2 = [f"M{x}" for x in xx], [f"M{x}2" for x in xx]
xx0, xx02 = [f"{x}0" for x in xx], [f"{x}02" for x in xx]
Dxx0, Dxx02 = [f"{x}0" for x in Dxx], [f"{x}02" for x in Dxx]
inputs = Dxx + Dxx2 + DxxInt + Lxx + Lxx2 + Mxx + Mxx2 + xx0 + xx02 + Dxx0 + Dxx02
intT = []
for x in inputs:
    new[f"{x}Xt"] = f32(new[x] * bl.trend)
    new[f"{x}Xt2"] = f32(new[x] * f32(bl.trend) ** 2)
    intT += [f"{x}Xt", f"{x}Xt2"]
All = {}
for nm in ("viol", "prop", "murd"):
    e = bl[f"efa{nm}"]
    new[f"D{nm}"] = f32(np.where(prev, e - g[f"efa{nm}"].shift(), np.nan))
    new[f"{nm}0"] = f32(g[f"efa{nm}"].transform("first"))
    new[f"D{nm}0"] = f32(pd.Series(new[f"D{nm}"]).groupby(bl.statenum).transform(lambda s: s.iloc[1]))
    new[f"{nm}02"] = f32(new[f"{nm}0"] ** 2)
    new[f"D{nm}02"] = f32(new[f"D{nm}0"] ** 2)
    for a in (f"{nm}0", f"{nm}02", f"D{nm}0", f"D{nm}02"):
        new[f"{a}Xt"] = f32(new[a] * bl.trend)
        new[f"{a}Xt2"] = f32(new[a] * (bl.trend.astype(float) ** 2))
    c = [f"{nm}0", f"{nm}0Xt", f"{nm}0Xt2", f"{nm}02", f"{nm}02Xt", f"{nm}02Xt2", f"D{nm}0", f"D{nm}0Xt",
         f"D{nm}0Xt2", f"D{nm}02", f"D{nm}02Xt", f"D{nm}02Xt2"]
    All[nm] = c + inputs + intT
    new[f"Dy{nm}"] = f32(np.where(prev, bl[f"lpc_{nm}"] - g[f"lpc_{nm}"].shift(), np.nan))
bl = pd.concat([bl, pd.DataFrame(new, index=bl.index)], axis=1)
years = [f"_year{j}" for j in range(3, 14)]
for j, yr in enumerate(range(85, 98), start=1):
    bl[f"_year{j}"] = (bl.year == yr).astype(float)
print(f"{len(All['viol'])} candidate controls")

# %% [markdown]
# First differences with year effects, without and with all 420 controls
# (clustered by state).

# %%
# With all the controls `sp.regress(..., cluster=)` stops with a TypeError
# (problem report): there are more regressors than states and some are
# collinear. The OLS is done here as Stata does it: collinear regressors
# dropped in order, CR1 standard errors with the rank as K.
def ols_cluster(df, y, xs, cl, term):
    d = df.dropna(subset=[y, cl] + xs)
    X = np.column_stack([d[xs].to_numpy(float), np.ones(len(d))])
    keep = []
    for j in [X.shape[1] - 1] + list(range(X.shape[1] - 1)):
        if np.linalg.matrix_rank(X[:, keep + [j]]) == len(keep) + 1:
            keep.append(j)
    Xk, yv = X[:, keep], d[y].to_numpy(float)
    XtXi = np.linalg.inv(Xk.T @ Xk)
    b = XtXi @ Xk.T @ yv
    u = yv - Xk @ b
    g = d[cl].to_numpy()
    S = sum(np.outer(sc, sc) for sc in (pd.DataFrame(Xk * u[:, None]).groupby(g).sum().to_numpy()))
    n, k, G = len(yv), len(keep), len(np.unique(g))
    V = XtXi @ S @ XtXi * G / (G - 1) * (n - 1) / (n - k)
    i = keep.index(xs.index(term))
    return Fit(pd.Series({term: b[i]}), pd.Series({term: np.sqrt(V[i, i])}), n)


est = bl.dropna(subset=["Dyviol", "Dviol"] + All["viol"]).reset_index(drop=True)
fd = {}
for nm in ("viol", "prop", "murd"):
    r = sp.regress(f"Dy{nm} ~ D{nm} + " + " + ".join(years), data=bl, cluster="statenum")
    globals()[f"ex9_3_fd_{nm}"] = coefs(r, [f"D{nm}"])
    globals()[f"ex9_3_controls_{nm}"] = ols_cluster(bl, f"Dy{nm}", [f"D{nm}"] + All[nm] + years, "statenum", f"D{nm}")
print(ex9_3_fd_viol.params, ex9_3_controls_viol.params)

# %% [markdown]
# Post-double selection: a plug-in lasso of the outcome on the controls,
# and one of the treatment, each with the year effects left unpenalised
# (partialled out, which gives the same lasso), then OLS on the union of
# the selections (`pds`, the book's two `lasso linear` calls for violent
# crime). `dsregress ..., cluster(statenum)` does the same with
# cluster-robust penalty loadings (`ds`, all three crimes).

# %%
def partial(df, cols, base):
    Z = np.column_stack([np.ones(len(df)), df[base].to_numpy(float)])
    A = df[cols].to_numpy(float)
    return A - Z @ np.linalg.lstsq(Z, A, rcond=None)[0]


def select(df, target, cands, cluster=None):
    yv = partial(df, [target], years)[:, 0]
    Xv = partial(df, cands, years)
    kw = {"cluster": df[cluster].to_numpy()} if cluster else {}
    f = sp.rlasso(Xv, yv, post=False, intercept=False, colnames=cands, control={"iteration": "lassopack"}, **kw)
    beta = np.asarray(f.beta)
    return [c for c, b in zip(cands, beta) if b != 0]


cands = {}
for nm in ("viol", "prop", "murd"):
    est = bl.dropna(subset=[f"Dy{nm}", f"D{nm}"] + All[nm]).reset_index(drop=True)
    cands[nm] = drop_collinear(est, All[nm], base=years)
    for tag, cl in (("pds", None), ("ds", "statenum")):
        if tag == "pds" and nm != "viol":
            continue  # the book's by-hand double selection is for violent crime only
        s1 = select(est, f"Dy{nm}", cands[nm], cl)
        s2 = select(est, f"D{nm}", cands[nm], cl)
        sel = [c for c in All[nm] if c in set(s1) | set(s2)]
        r = sp.regress(f"Dy{nm} ~ D{nm} + " + " + ".join(sel + years), data=est, cluster="statenum")
        globals()[f"ex9_4_{tag}_{nm}"] = coefs(r, [f"D{nm}"])
        globals()[f"ex9_4_{tag}_selected_{nm}"] = (scalars(y=len(s1), d=len(s2)) if tag == "pds"
                                                    else scalars(n=len(sel) + len(years)))  # e(k_controls_sel) counts the year effects
        print(f"{nm} ({tag}): {len(s1)} controls for the outcome, {len(s2)} for the treatment; "
              f"effect {r.params[f'D{nm}']:.3f} ({r.std_errors[f'D{nm}']:.3f})")

# %% [markdown]
# Double/debiased machine learning by hand: ten folds (drawn here and
# shared with the do-file, as `splitsample` would), in each fold a plug-in
# lasso and post-lasso OLS on the other nine folds for the outcome and for
# the treatment, the out-of-fold residuals, and the regression of one
# residual on the other.

# %%
est = bl.dropna(subset=["Dyviol", "Dviol"] + All["viol"]).reset_index(drop=True)
rng = np.random.default_rng(121316)
est["split"] = rng.permutation(np.arange(len(est)) % 10) + 1
cl_sim.save("ch09_folds", est[["statenum", "year", "split"]])
est["Ytilde"] = np.nan
est["Dtilde"] = np.nan
for fold in range(1, 11):
    tr, te = est.split != fold, est.split == fold
    for target, out in (("Dyviol", "Ytilde"), ("Dviol", "Dtilde")):
        sel = select(est[tr].reset_index(drop=True), target, cands["viol"])
        r = sp.regress(f"{target} ~ " + " + ".join(years + sel), data=est[tr])
        est.loc[te, out] = f32(est.loc[te, target] - r.predict(est[te]))
ex9_5_dml = sp.regress("Ytilde ~ Dtilde", data=est, cluster="statenum")
print(ex9_5_dml.summary())

# %% [markdown]
# ## Names and callbacks
#
# Oreopoulos (2011): callbacks (in percentage points) on an English-
# sounding name, with résumé characteristics, then with the name
# interacted with sex and degree quality.

# %%
orp = cl_data.read("Oreopoulos_2011.dta")
orp["Y"] = f32(orp.callback * 100)
X_or = ["female", "ba_quality", "extracurricular_skills", "language_skills", "ma", "same_exp", "exp_highquality",
        "reference", "accreditation", "legal"]
ex9_6_ols = sp.regress("Y ~ canadian_name + " + " + ".join(X_or), data=orp, robust="hc1")
orp["canadian_name_female"] = f32(orp.female * orp.canadian_name)
orp["canadian_name_BA"] = f32(orp.ba_quality * orp.canadian_name)
ex9_6_interactions = sp.regress("Y ~ canadian_name + canadian_name_female + canadian_name_BA + " + " + ".join(X_or),
                                data=orp, robust="hc1")
print(ex9_6_interactions.summary())

# %%
BEL = ("the regression on all 420 controls is numerically singular (condition number 3e10 once the exact "
       "duplicates are dropped): Stata's `regress` omits 105 columns, among them four near-collinear trend "
       "terms of income and gun laws that an in-order rule keeps (101 omitted here). Refitting with exactly "
       "Stata's omitted set gives 0.128052 against Stata's 0.128049 for violent crime, so the gap is which "
       "near-collinear columns are dropped, not the data")
PARITY_NOTES = {
    "ex9_5_dml": None,
}
SEL = ("not resolved: with the same plug-in rule (it reproduces Stata's selection exactly on Farrell's "
       "data) the outcome lasso picks nothing and the treatment lasso 8 controls, as in Stata, but 5 of the 8 "
       "are different members of groups of almost collinear candidates (police and income levels, squares, "
       "means and trend interactions; Stata: Lxxunemp, Lxxpolice2, Mxxpolice, Dxxincome0Xt; here Dxxincome0, "
       "LxxpoliceXt, LxxincomeXt, MxxincomeXt). The 420 candidates, 100 of them dropped as collinear by "
       "different rules, make the lasso path unstable at this penalty, so the post-selection estimates differ")
PARITY_NOTES["ex9_5_dml"] = SEL + "; the fold-by-fold lassos inherit the same instability"
for _k in ("ex9_4_pds_viol", "ex9_4_ds_viol", "ex9_4_ds_selected_viol", "ex9_4_ds_prop",
           "ex9_4_ds_selected_prop", "ex9_4_ds_murd", "ex9_4_ds_selected_murd"):
    PARITY_NOTES[_k] = SEL + ("; `dsregress, cluster()` uses cluster loadings, so its selection differs from "
                              "the by-hand one in both programs" if "_ds_" in _k else "")
for _nm in ("viol", "prop", "murd"):
    PARITY_NOTES[f"ex9_3_controls_{_nm}"] = BEL
