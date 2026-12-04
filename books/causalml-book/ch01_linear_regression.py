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
# # Module PM1 — Predictive inference with linear regression
#
# Chernozhukov, Hansen, Kallus, Spindler and Syrgkanis, *Applied Causal
# Inference Powered by ML and AI* ([causalml-book.org](https://causalml-book.org/)),
# notebooks of module PM1 (book Chapter 1) redone with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
#
# * `python-linear-model-overfitting.ipynb` (Section 1.1 below)
# * `python-ols-and-lasso-for-wage-prediction.ipynb` (Sections 1.2–1.3)
# * `python-ols-and-lasso-for-wage-gap-inference.ipynb` (Sections 1.4–1.6)
#
# Stata reference: [`stata/ch01.do`](stata/ch01.do). Run this script first:
# it writes the random draws and the train/test split that the do-file reads.
#
# Original code for this chapter: [`PM1/`](original/PM1/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import patsy
import statspai as sp
from cml_data import read, save
from cmfit import RLasso, est, scalars

df = read("wage2015_subsample_inference.csv")
df["occ2"] = df["occ2"].astype(int)
df["ind2"] = df["ind2"].astype(int)
df.shape

# %% [markdown]
# ## 1.1 Overfitting: R² of a regression on pure noise
#
# `y` and the `p` regressors are independent standard normals (n = 1000),
# drawn with `np.random.seed(123)` as in the notebook; the regression has no
# constant, so R² is uncentred. Stata: `regress y x*, noconstant`.

# %%
overfit = {}
for p in (1000, 500, 50):
    np.random.seed(123)
    X = np.random.normal(size=(1000, p))
    y = np.random.normal(size=(1000, 1))
    d = pd.DataFrame(X, columns=[f"x{j + 1}" for j in range(p)])
    d.insert(0, "y", y.ravel())
    save(d, f"ch01_overfit_{p}")
    r = sp.regress("y ~ " + " + ".join(d.columns[1:]) + " - 1", data=d, coef_only=(p == 1000))
    overfit[p] = r
    print(f"p/n = {p / 1000}:  R2 = {r.r2:.6f},  adjusted R2 = {r.r2_adj:.6f}")

sec1_1_p1000 = scalars(r2=overfit[1000].r2)
sec1_1_p500 = scalars(r2=overfit[500].r2, r2_adj=overfit[500].r2_adj)
sec1_1_p50 = scalars(r2=overfit[50].r2, r2_adj=overfit[50].r2_adj)

# %% [markdown]
# With p = n the fit is perfect and the adjusted R² is undefined (no
# residual degrees of freedom), in both programs; `sp.regress` refuses such a
# fit unless asked for the coefficients only (`coef_only=True`).
#
# ## 1.2 Wage prediction: in-sample fit on the training sample
#
# The notebook splits the data 80/20 with
# `train_test_split(df, test_size=0.20, random_state=123)`. The split is made
# once here and saved; Stata reads the indicator.
#
# * Basic model: `lwage ~ sex + exp1 + shs + hsg + scl + clg + mw + so + we
#   + C(occ2) + C(ind2)` (51 coefficients).
# * Flexible model: the four experience terms interacted with education,
#   occupation, industry and region.
#
# MSE is the mean squared residual, the adjusted MSE divides the sum of
# squares by n − p, and the adjusted R² is Stata's `e(r2_a)`.

# %%
from sklearn.model_selection import train_test_split

train_idx, test_idx = train_test_split(df.index, test_size=0.20, random_state=123)
df["train"] = 0
df.loc[train_idx, "train"] = 1
save(df[["train"]], "ch01_split")
train, test = df.loc[df.train == 1], df.loc[df.train == 0]

base = "lwage ~ sex + exp1 + shs + hsg + scl + clg + mw + so + we + C(occ2) + C(ind2)"
flex = ("lwage ~ sex + shs + hsg + scl + clg + C(occ2) + C(ind2) + mw + so + we"
        " + (exp1 + exp2 + exp3 + exp4):(shs + hsg + scl + clg + C(occ2) + C(ind2) + mw + so + we)"
        " + exp1 + exp2 + exp3 + exp4")


def insample(r):
    b = np.asarray(r.params, float)
    n, k = r.nobs, int(np.sum(np.isfinite(b) & (b != 0)))
    mse = np.mean(np.asarray(r.residuals()) ** 2)
    r2_adj = 1 - (1 - r.r2) * (n - 1) / (n - k)
    return scalars(r2=r.r2, r2_adj=r2_adj, mse=mse, mse_adj=mse * n / (n - k), p=k)


fit_base = sp.regress(base, data=train)
fit_flex = sp.regress(flex, data=train)
sec1_2_base = insample(fit_base)
sec1_2_flex = insample(fit_flex)
pd.DataFrame({"basic": sec1_2_base.params, "flexible": sec1_2_flex.params})

# %% [markdown]
# The notebook's third row, a cross-validated lasso on the flexible model
# (`LassoCV`), picks its penalty by
# cross-validation: here `sp.shrinkage(method="lasso")` does the same job.
# Its penalty grid is StatsPAI's, so this row is shown, not compared.

# %%
Zflex = patsy.dmatrix(flex.split("~")[1] + " - 1", train, return_type="dataframe")
Zflex.columns = [f"z{j}" for j in range(Zflex.shape[1])]
tr = pd.concat([train[["lwage"]].reset_index(drop=True), Zflex.reset_index(drop=True)], axis=1)
lasso_cv = sp.shrinkage(tr, "lwage", list(Zflex.columns), method="lasso", n_folds=5)
print(f"penalty {lasso_cv.penalty:.4f}, {lasso_cv.n_nonzero} of {lasso_cv.n_predictors} "
      f"coefficients non-zero, in-sample R2 {1 - lasso_cv.rmspe_in**2 / np.var(tr.lwage):.4f}")

# %% [markdown]
# ## 1.3 Out-of-sample fit
#
# The notebook draws a new, unseeded split for each model; here every model is
# fitted on the same training sample (the seed-123 split above) and predicts
# the same test sample. R² on the test sample is 1 − MSE / Var(y), Var with
# divisor n as in `np.var`.
#
# The extra-flexible model (all two-way interactions of the 13 terms,
# including occupation × industry) is shown in-sample on the full data, as in
# the notebook. Its design has 980 columns of rank 780: `sp.regress` crashes
# on it with a `TypeError` while flagging the standard errors of the omitted
# columns, so it is fitted with `coef_only=True` (the fit statistics need no
# standard errors). Even then the fit is not the least-squares fit: StatsPAI
# keeps 783 columns where the rank is 780 and its R² (0.44725) is below
# Stata's and `numpy.linalg.lstsq`'s 0.44885, so its collinearity check drops
# at least one column that is not redundant (the design mixes `exp4`, up to
# about 1e6, with dummies).


# %%
def oos(r):
    yhat = np.asarray(r.predict(test), float)
    mse = np.mean((test.lwage.to_numpy() - yhat) ** 2)
    return scalars(mse=mse, r2=1 - mse / np.var(test.lwage.to_numpy()))


sec1_3_base_test = oos(fit_base)
sec1_3_flex_test = oos(fit_flex)

extra = "lwage ~ sex + (exp1 + exp2 + exp3 + exp4 + shs + hsg + scl + clg + C(occ2) + C(ind2) + mw + so + we)**2"
fit_extra = sp.regress(extra, data=df, coef_only=True)
Xx = patsy.dmatrix(extra.split("~")[1], df, return_type="dataframe").drop(columns="Intercept")
Xx.columns = [f"z{j + 1}" for j in range(Xx.shape[1])]
save(pd.concat([df[["lwage"]], Xx], axis=1), "ch01_extra_full")
sec1_3_extra = insample(fit_extra)
pd.DataFrame({"basic": sec1_3_base_test.params, "flexible": sec1_3_flex_test.params})

# %% [markdown]
# ## 1.4 The gender wage gap: descriptive statistics
#
# Means of the variables for everybody, men and women.

# %%
cols = ["lwage", "sex", "shs", "hsg", "scl", "clg", "ad", "ne", "mw", "so", "we", "exp1"]
table = pd.DataFrame({"All": df[cols].mean(), "Male": df.loc[df.sex == 0, cols].mean(),
                      "Female": df.loc[df.sex == 1, cols].mean()})
sec1_4_all = scalars(**table["All"])
sec1_4_male = scalars(**table["Male"])
sec1_4_female = scalars(**table["Female"])
sec1_4_gap = table.loc["lwage", "Female"] - table.loc["lwage", "Male"]
table

# %% [markdown]
# ## 1.5 The gap with and without controls (HC3 standard errors)
#
# Stata: `regress lwage sex, vce(hc3)`, then the flexible model with
# `vce(hc3)`, and the partialling-out (Frisch–Waugh–Lovell) version: the
# residuals of `lwage` and of `sex` on the controls, regressed on each other
# without a constant.

# %%
sec1_5_nocontrol = sp.regress("lwage ~ sex", data=df, robust="hc3")
flex_controls = flex.split("~")[1].replace("sex + ", "")
fit_control = sp.regress("lwage ~ sex + " + flex_controls, data=df, robust="hc3")
sec1_5_control = est(fit_control.params["sex"], fit_control.std_errors["sex"])

t_y = np.asarray(sp.regress("lwage ~ " + flex_controls, data=df).residuals())
t_d = np.asarray(sp.regress("sex ~ " + flex_controls, data=df).residuals())
part = pd.DataFrame({"t_y": t_y, "t_d": t_d})
sec1_5_partial = sp.regress("t_y ~ t_d - 1", data=part, robust="hc3")
pd.DataFrame({"estimate": [sec1_5_nocontrol.params["sex"], fit_control.params["sex"],
                           sec1_5_partial.params["t_d"]],
              "se (HC3)": [sec1_5_nocontrol.std_errors["sex"], fit_control.std_errors["sex"],
                           sec1_5_partial.std_errors["t_d"]]},
             index=["no controls", "full regression", "partialling out"])

# %% [markdown]
# ### Oaxaca–Blinder decomposition
#
# The explained part uses the pooled coefficients of the controls; the
# two-fold version fits the flexible model separately for men and women.
# The notebook solves the separate regressions by a pseudo-inverse; StatsPAI
# and Stata drop the collinear columns instead (each sex lacks some
# occupation × experience cells), which gives the same fitted values but, for
# the intercepts, different numbers. The pooled decomposition is invariant to
# that choice.

# %%
pooled = fit_control.params.drop(["Intercept", "sex"])
Xf = patsy.dmatrix(flex_controls, df, return_type="dataframe")[pooled.index]
diff_explained = float(pooled @ (Xf[df.sex == 1].mean() - Xf[df.sex == 0].mean()))
sec1_5_oaxaca = scalars(unexplained=fit_control.params["sex"], explained=diff_explained)
sec1_5_oaxaca.params

# %% [markdown]
# ## 1.6 Partialling out with the rigorous lasso
#
# The notebook residualises `lwage` and `sex` on the flexible controls with
# `hdmpy.rlasso(post=False)`, a port of R's `hdm::rlasso`. StatsPAI's
# `sp.rlasso` reproduces `hdm` exactly (default `iteration="hdm"`); Stata's
# `rlasso` (lassopack) iterates the penalty loadings differently (it refreshes
# them from the lasso residuals when asked with `lassopsi`, at most twice,
# with tolerance 1e-4), and `iteration="lassopack"` follows it. The compared
# number uses the lassopack scheme; the book's (hdm) number is printed beside
# it. Stata: `rlasso y X, robust lassopsi` and `predict, resid lasso`.

# %%
X = patsy.dmatrix(flex_controls, df, return_type="dataframe").drop(columns="Intercept")
X = X.loc[:, X.std() > 0]
X.columns = [f"w{j + 1}" for j in range(X.shape[1])]
save(pd.concat([df[["lwage", "sex"]], X], axis=1), "ch01_flex_design")


def partial_lasso(X, y, d, iteration):
    ry = y - RLasso(post=False, iteration=iteration).fit(X, y).predict(X)
    rd = d - RLasso(post=False, iteration=iteration).fit(X, d).predict(X)
    return sp.regress("ry ~ rd - 1", data=pd.DataFrame({"ry": ry, "rd": rd}), robust="hc3")


y_, d_ = df.lwage.to_numpy(), df.sex.to_numpy()
sec1_6_lasso = partial_lasso(X, y_, d_, "lassopack")
book_hdm = partial_lasso(X, y_, d_, "hdm")
pd.DataFrame({"lassopack (compared)": [sec1_6_lasso.params["rd"], sec1_6_lasso.std_errors["rd"]],
              "hdm (book)": [book_hdm.params["rd"], book_hdm.std_errors["rd"]]},
             index=["estimate", "se (HC3)"])

# %% [markdown]
# ### The extra-flexible model on 1,000 observations
#
# `train_test_split(df, train_size=1000, random_state=2724)`. With all two-way
# interactions the regression has more coefficients than the subsample has
# rows, so OLS fits perfectly and its standard errors are undefined (the
# notebook's table prints them anyway from a pseudo-inverse); the lasso
# version still works. (The notebook's table then reprints the full-sample
# lasso estimate by mistake: `partial_lasso_fit.params[0]`; the numbers below
# are the subsample's.)

# %%
subset, _ = train_test_split(df, train_size=1000, random_state=2724)
extra_controls = extra.split("~")[1].replace("sex + ", "")
Xe = patsy.dmatrix(extra_controls, subset, return_type="dataframe").drop(columns="Intercept")
Xe = Xe.loc[:, Xe.std() > 0]
Xe.columns = [f"w{j + 1}" for j in range(Xe.shape[1])]
save(pd.concat([subset[["lwage", "sex"]].reset_index(drop=True), Xe.reset_index(drop=True)], axis=1),
     "ch01_extra_design")
print("columns:", Xe.shape[1], " rows:", Xe.shape[0])
fit_sub = partial_lasso(Xe, subset.lwage.to_numpy(), subset.sex.to_numpy(), "lassopack")
sec1_6_extra_lasso = est(fit_sub.params["rd"], fit_sub.std_errors["rd"])
hc0 = sp.regress("ry ~ rd - 1", data=pd.DataFrame(
    {"ry": subset.lwage.to_numpy() - RLasso().fit(Xe, subset.lwage.to_numpy()).predict(Xe),
     "rd": subset.sex.to_numpy() - RLasso().fit(Xe, subset.sex.to_numpy()).predict(Xe)}), robust="hc0")
sec1_6_extra_lasso_hc0 = est(hc0.params["rd"], hc0.std_errors["rd"])
sec1_6_extra_lasso_hc0.params

# %%
PARITY_NOTES = {
    "sec1_3_extra": "StatsPAI problem: on this rank-780 design of 980 columns sp.regress keeps 783 "
    "columns yet fits worse (R2 0.44725) than least squares (0.44885 in Stata and numpy lstsq): "
    "its collinearity check drops a column that is not redundant",
}
