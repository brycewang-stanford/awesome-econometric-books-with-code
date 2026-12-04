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
# # Chapter 2 — Multiple Regression
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# The simulated draws are made once with NumPy and saved to the data cache,
# so the do-file sees the same numbers (see Chapter 1).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(y ~ x + w)` | `sp.regress("y ~ x + w", data=df)` | `regress y x w` |
# | `cov(x, w)` | `np.cov(x, w)[0, 1]` | `correlate x w, covariance` |
# | dual path `beta_tilde_hat - Delta_hat %*% gamma_hat` | NumPy | Mata |
#
# Original code for this chapter:
# [`LMMwR.R`, lines 270–526](original/LMMwR.R#L270-L526)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from adm_data import read, sim
from admfit import bs_index, q7, scalars

rng = np.random.default_rng(20201)


def ols(X, y):
    """(X'X)^{-1} X'y, the book's `solve(t(X)%*%X)%*%t(X)%*%y`."""
    return np.linalg.solve(X.T @ X, X.T @ y)


def dual_path(X, W, y):
    """The book's dual path estimator: beta_tilde - Delta gamma."""
    return ols(X, y) - ols(X, W) @ ols(W, y)


# %% [markdown]
# ## 2.2 Long and short regression — simulation
#
# R: `y <- 2 + 3*x + 4*w + u` with `N = 1000`, where
# `x, w <- (1 - alpha)*runif(N) + alpha*u_x` share the common shock `u_x`.
# With `alpha = 0` the short regression `lm(y ~ x)` is fine; as `alpha`
# grows `x` and `w` are correlated and the short regression is biased.

# %%
N = 1000
draws = pd.DataFrame({"u_x": rng.normal(size=N), "u": rng.normal(size=N)})
for k in (1, 2, 3):
    draws[f"rx{k}"] = rng.uniform(size=N)
    draws[f"rw{k}"] = rng.uniform(size=N)
sim("ch02_sim", draws)

d = pd.DataFrame({"u": draws.u})
for k, alpha in zip((1, 2, 3), (0, 0.5, 0.95)):
    d[f"x{k}"] = (1 - alpha) * draws[f"rx{k}"] + alpha * draws.u_x
    d[f"w{k}"] = (1 - alpha) * draws[f"rw{k}"] + alpha * draws.u_x
    d[f"y{k}"] = 2 + 3 * d[f"x{k}"] + 4 * d[f"w{k}"] + d.u

sec2_2_lm1 = sp.regress("y1 ~ x1", data=d)
sec2_2_lm2 = sp.regress("y1 ~ x1 + w1", data=d)
sec2_2_lm3 = sp.regress("y2 ~ x2", data=d)
sec2_2_lm4 = sp.regress("y2 ~ x2 + w2", data=d)
sec2_2_lm5 = sp.regress("y3 ~ x3", data=d)
sec2_2_lm6 = sp.regress("y3 ~ x3 + w3", data=d)
print(pd.DataFrame({k: v.params for k, v in
                    dict(lm1=sec2_2_lm1, lm2=sec2_2_lm2, lm3=sec2_2_lm3,
                         lm4=sec2_2_lm4, lm5=sec2_2_lm5, lm6=sec2_2_lm6).items()}))

# %% [markdown]
# ### Matrix algebra of short regression
#
# R: `cov(x1, w1)`, `cov(x2, w2)`, `t(x1)%*%w1/N`, `t(x2)%*%w2/N`.

# %%
sec2_2_cov = scalars(cov1=np.cov(d.x1, d.w1)[0, 1], cov2=np.cov(d.x2, d.w2)[0, 1],
                     xw1=d.x1 @ d.w1 / N, xw2=d.x2 @ d.w2 / N)
print(sec2_2_cov.params)

# %% [markdown]
# ## 2.3 Understanding multicollinearity
#
# R (`alpha = 0.95`): `solve(t(X2)%*%X2)%*%t(X2)%*%u`, `mean(u)`,
# `cov(x3, u)`, `cov(w3, u)`, `t(X2)%*%u/N`, `1/det(t(X2)%*%X2)`.

# %%
X2 = np.column_stack([np.ones(N), d.x3, d.w3])
u = d.u.to_numpy()
err = ols(X2, u)
xu = X2.T @ u / N
sec2_3_multicol = scalars(err1=err[0], err2=err[1], err3=err[2], mean_u=u.mean(),
                          cov_xu=np.cov(d.x3, u)[0, 1], cov_wu=np.cov(d.w3, u)[0, 1],
                          xu1=xu[0], xu2=xu[1], xu3=xu[2], inv_det=1 / np.linalg.det(X2.T @ X2))
print(sec2_3_multicol.params)

# %% [markdown]
# ## 2.4 Returns to schooling
#
# R: the NLSM rows with a 1976 log wage; experience `age76 - ed76 - 6` and
# its square over 100; four regressions adding race, region, urban and 1966
# region controls.

# %%
x1 = read("nls.csv", na_values=".")
x1 = x1[x1.lwage76.notna()].copy()
x1["exp"] = x1.age76 - x1.ed76 - 6
x1["exp2"] = x1.exp ** 2 / 100
sec2_4_lm1 = sp.regress("lwage76 ~ ed76", data=x1)
sec2_4_lm2 = sp.regress("lwage76 ~ ed76 + exp + exp2", data=x1)
sec2_4_lm3 = sp.regress("lwage76 ~ ed76 + exp + exp2 + black + reg76r", data=x1)
sec2_4_lm4 = sp.regress("lwage76 ~ ed76 + exp + exp2 + black + reg76r + smsa76r + smsa66r"
                        " + reg662 + reg663 + reg664 + reg665 + reg666 + reg667 + reg668 + reg669",
                        data=x1)
print(sec2_4_lm4.summary())

# %% [markdown]
# ## 2.5 Causal pathways — the dual path model
#
# R: `N = 50`, `x <- round(runif(N))`, `w <- runif(N) + 4*x`,
# `y <- 1 + 0*x + 3*w + u`. The dual path estimate of the direct effect is
# `e_hat - c_hat*d_hat` from three short regressions.

# %%
n = 50
dp = sim("ch02_dual", pd.DataFrame({"x": np.rint(rng.uniform(size=n)), "rw": rng.uniform(size=n),
                                    "u": rng.normal(size=n)}))
dp["w"] = dp.rw + 4 * dp.x
dp["y"] = 1 + 3 * dp.w + dp.u
e_hat = sp.regress("y ~ x", data=dp).params["x"]
c_hat = sp.regress("y ~ w", data=dp).params["w"]
d_hat = sp.regress("w ~ x", data=dp).params["x"]
sec2_5_dual = scalars(b_hat=e_hat - c_hat * d_hat)
print(sec2_5_dual.params)

# %% [markdown]
# ### Dual path estimator versus long regression
#
# R: 100 samples; for each, the long regression's coefficient on `x` and
# its t statistic, and the dual path estimate. We report each column's mean
# and standard deviation. Then the matrix form of the dual path estimator,
# `beta_tilde_hat - Delta_hat %*% gamma_hat`, on the last sample.

# %%
R = 100
mx = np.rint(rng.uniform(size=(R, n)))
mw = rng.uniform(size=(R, n))
mu = rng.normal(size=(R, n))
for name, m in (("x", mx), ("w", mw), ("u", mu)):
    sim(f"ch02_rep_{name}", pd.DataFrame(m.T, columns=[f"{name}{r}" for r in range(1, R + 1)]))
b_mat = np.empty((R, 3))
for r in range(R):
    dr = pd.DataFrame({"x": mx[r], "w": mw[r] + 4 * mx[r]})
    dr["y"] = 1 + 3 * dr.w + mu[r]
    long = sp.regress("y ~ x + w", data=dr)
    b_mat[r] = (long.params["x"], long.params["x"] / long.std_errors["x"],
                sp.regress("y ~ x", data=dr).params["x"]
                - sp.regress("w ~ x", data=dr).params["x"] * sp.regress("y ~ w", data=dr).params["w"])
sec2_5_rep = scalars(mean_std=b_mat[:, 0].mean(), mean_t=b_mat[:, 1].mean(), mean_dual=b_mat[:, 2].mean(),
                     sd_std=b_mat[:, 0].std(ddof=1), sd_t=b_mat[:, 1].std(ddof=1),
                     sd_dual=b_mat[:, 2].std(ddof=1))
print(pd.DataFrame(b_mat, columns=["Standard Est", "T-Stat of Standard", "Proposed Est"]).describe())

Xl = np.column_stack([np.ones(n), dr.x])
Wl = np.column_stack([np.ones(n), dr.w])
dm = dual_path(Xl, Wl, dr.y.to_numpy())
sec2_5_matrix = scalars(icpt=dm[0], x=dm[1])
print(sec2_5_matrix.params)

# %% [markdown]
# ## 2.6 Are bankers racist or greedy? Boston HMDA data
#
# R: `deny` is 1 if `s7 == 3`, 0 if `s7` is 1 or 2; `black` is
# `s13 == 3`. Missing-value codes (999999 and up) become `NA`; a comparison
# with a missing value stays missing, as in R.

# %%
x = read("hmda_aer.csv")


def eq(s, v):
    """R's `s == v`: missing where `s` is missing."""
    return (s == v).astype(float).where(s.notna())


def na_big(s, cut=999999):
    return s.where(~(s > cut))


x["deny"] = np.select([x.s7 == 3, x.s7.isin([1, 2])], [1.0, 0.0], np.nan)
x["black"] = eq(x.s13, 3)
x["lwage"] = np.log(x.s31a.where((x.s31a > 0) & (x.s31a < 999999)))
x["mhist"], x["chist"], x["phist"] = x.s42, x.s43, x.s44
x["emp"] = x.s25a.where(~(x.s25a > 1000))

small = ["lwage", "chist", "mhist", "phist", "emp"]


def dual_data(cols):
    Z = pd.concat([x[["deny", "black"]], x[cols]], axis=1).dropna()
    one = np.ones(len(Z))
    return (np.column_stack([one, Z.black]), np.column_stack([one, Z[cols]]), Z.deny.to_numpy())


X2, W2, Y2 = dual_data(small)
est = dual_path(X2, W2, Y2)
sec2_6_direct = scalars(icpt=est[0], black=est[1], n=len(Y2))
print(sec2_6_direct.params)

# %% [markdown]
# ### Adding in more variables
#
# R: 39 controls (marital status, debt ratios, credit lines, assets, loan
# and property ratios, co-applicant, neighbourhood and property variables,
# and squares of employment, `lr`, `pr` and credit lines).

# %%
x["married"] = eq(x.s23a, "M")
x["dr"] = na_big(x.s45)
x["clines"] = na_big(x.s41)
x["male"] = eq(x.s15, 1)
x["suff"] = na_big(x.s11)
x["assets"] = na_big(x.s35)
for v in ("s6", "s50", "s33", "school", "s57", "s48", "s39", "chval", "s20"):
    x[v] = na_big(x[v])
x["lr"] = x.s6 / x.s50
x["pr"] = x.s33 / x.s50
x["coap"] = eq(x.s16, 4)
x["lwage_coap"] = np.log(x.s31c.where((x.s31c > 0) & (x.s31c < 999999)))
x["lwage_coap2"] = np.where(x.coap == 1, x.lwage_coap, 0.0)
x.loc[x.coap.isna(), "lwage_coap2"] = np.nan
x["emp_sq"], x["lr_sq"], x["pr_sq"], x["clines_sq"] = x.emp ** 2, x.lr ** 2, x.pr ** 2, x.clines ** 2

large = ["lwage", "chist", "mhist", "phist", "emp", "emp_sq", "married", "dr", "clines", "male",
         "suff", "assets", "lr", "pr", "coap", "s20", "s24a", "s27a", "s39", "s48", "s53", "s55",
         "s56", "s57", "chval", "school", "bd", "mi", "old", "vr", "uria", "netw", "dnotown",
         "dprop", "lwage_coap2", "lr_sq", "pr_sq", "clines_sq", "rtdum"]
X2, W2, Y2 = dual_data(large)
est = dual_path(X2, W2, Y2)
sec2_6_direct_large = scalars(icpt=est[0], black=est[1], n=len(Y2))
print(sec2_6_direct_large.params)

# %% [markdown]
# ### Bootstrap dual path estimator
#
# R: 1,000 bootstrap samples of the rows, `round(runif(n, 1, n))`; the
# mean, standard deviation, and 2.5% and 97.5% quantiles of the intercept
# and the direct effect.

# %%
K = 1000
idx = bs_index(rng, len(Y2), K)
sim("ch02_bs", pd.DataFrame(idx.T, columns=[f"i{k}" for k in range(1, K + 1)]))
bs_mat = np.array([dual_path(X2[i - 1], W2[i - 1], Y2[i - 1]) for i in idx])
tab_res = pd.DataFrame({"Estimate": bs_mat.mean(0), "SD": bs_mat.std(0, ddof=1),
                        "2.5%": [q7(bs_mat[:, j], .025) for j in (0, 1)],
                        "97.5%": [q7(bs_mat[:, j], .975) for j in (0, 1)]},
                       index=["intercept", "direct effect"])
print(tab_res)
sec2_6_bootstrap = scalars(**{f"{k}_{j}": tab_res.iloc[j][c] for j in (0, 1)
                              for k, c in zip(("est", "sd", "lo", "hi"), tab_res.columns)})
