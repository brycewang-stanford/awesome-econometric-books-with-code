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
# # Chapter 12 — Portfolio theory with matrix algebra
#
# Zivot, *Introduction to Computational Finance and Financial Econometrics
# with R*, Chapter 12, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `crossprod`, `%*%`, `solve` | none: NumPy | Mata |
# | IntroCompFinR `globalMin.portfolio`, `efficient.portfolio`, `tangency.portfolio`, `efficient.frontier` | none: the closed forms in NumPy (below) | the same closed forms in Mata |
# | `colMeans`, `cov` of the Vanguard returns | `sp.sumstats(df, stats=["mean"])`, pandas `.cov()` | `summarize`, `correlate, covariance` |
#
# StatsPAI has no portfolio functions (global minimum variance, efficient
# and tangency portfolios, frontier), so this chapter is NumPy against
# Mata; the gap is in the problem file.
#
# **How the book's numbers compare.** Same inputs, same closed forms
# (IntroCompFinR 1.0 with `shorts=TRUE`). The book's code uses a tangency
# weight vector `t.vec` in §12.5 that it never defines; it is
# Σ⁻¹(μ − r_f·1)/1′Σ⁻¹(μ − r_f·1) from the text (the same as
# `tangency.portfolio`).
#
# **Not covered.** The 200 random portfolios of §12.1 (`set.seed(123)`,
# `runif`, only plotted); the plots and stacked bar charts; the
# no-short-sales portfolios of Chapter 13 (quadratic programs).
#
# Original code for this chapter:
# [`ch12-Portfolio-Theory-with-Matrix-Algebra.R`](original/ch12-Portfolio-Theory-with-Matrix-Algebra.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from zcf_data import read
from zcffit import scalars, simple, vector

assets = ["MSFT", "NORD", "SBUX"]
mu = pd.Series([0.0427, 0.0015, 0.0285], index=assets)
S = pd.DataFrame([[0.0100, 0.0018, 0.0011], [0.0018, 0.0109, 0.0026], [0.0011, 0.0026, 0.0199]],
                 index=assets, columns=assets)
rf = 0.005


def port(w, mu, S):
    """Expected return and standard deviation of portfolio ``w``."""
    return float(w @ mu), float(np.sqrt(w @ S @ w))


def gmin(S):
    w = np.linalg.solve(S, np.ones(len(S)))
    return w / w.sum()


def efficient(mu, S, target):
    """IntroCompFinR ``efficient.portfolio``: minimum variance for a target mean."""
    M = np.column_stack([mu, np.ones(len(mu))])
    Si = np.linalg.inv(S)
    return Si @ M @ np.linalg.solve(M.T @ Si @ M, np.array([target, 1.0]))


def tangency(mu, S, rf):
    w = np.linalg.solve(S, mu - rf)
    return w / w.sum()


def frontier(mu, S, a):
    """IntroCompFinR ``efficient.frontier``: a·w_gmin + (1 − a)·w(max μ)."""
    W = np.outer(a, gmin(S)) + np.outer(1 - a, efficient(mu, S, mu.max()))
    return W @ mu, np.sqrt(np.einsum("ij,jk,ik->i", W, S, W))


# %% [markdown]
# ## 12.1 — Portfolio mean, variance and covariance
#
# ```r
# x.vec = rep(1,3)/3; mu.p.x = crossprod(x.vec,mu.vec); sig.p.x = sqrt(t(x.vec)%*%sigma.mat%*%x.vec)
# y.vec = c(0.8, 0.4, -0.2); sig.xy = t(x.vec)%*%sigma.mat%*%y.vec; rho.xy = sig.xy/(sig.p.x*sig.p.y)
# ```

# %%
x, y = np.ones(3) / 3, np.array([0.8, 0.4, -0.2])
mx, sx = port(x, mu, S)
my, sy = port(y, mu, S)
sxy = float(x @ S @ y)
ex12_1_port = scalars(mu_x=mx, sd_x=sx, mu_y=my, sd_y=sy, cov_xy=sxy, cor_xy=sxy / (sx * sy))
ex12_1_port

# %% [markdown]
# ## 12.2 — Global minimum variance portfolio
#
# ```r
# Am.mat = rbind(cbind(2*sigma.mat, rep(1, 3)), c(rep(1, 3), 0)); z.m.mat = solve(Am.mat)%*%b.vec
# m.mat = sigma.inv.mat%*%one.vec / as.numeric(t(one.vec)%*%sigma.inv.mat%*%one.vec)
# ```

# %%
A = np.block([[2 * S.to_numpy(), np.ones((3, 1))], [np.ones((1, 3)), np.zeros((1, 1))]])
m = np.linalg.solve(A, np.r_[0, 0, 0, 1.0])[:3]
mg, sg = port(m, mu, S)
ex12_2_gmv = scalars(**vector("m_", pd.Series(m, index=assets)), mu_gmin=mg, sig2_gmin=sg ** 2, sig_gmin=sg,
                     **vector("closed_", pd.Series(gmin(S.to_numpy()), index=assets)))
ex12_2_gmv

# %% [markdown]
# ## 12.3 — Efficient portfolios with the same mean as MSFT and SBUX
#
# ```r
# Ax.mat = rbind(cbind(2*sigma.mat, mu.vec, rep(1, 3)), c(mu.vec, 0, 0), c(rep(1, 3), 0, 0))
# x.vec = (solve(Ax.mat)%*%c(rep(0, 3), mu.vec["MSFT"], 1))[1:3]    # and SBUX
# x.vec.2 = solve(sigma.mat)%*%M.mat%*%solve(B.mat)%*%mu.tilde.msft
# ```

# %%
Sa, mua = S.to_numpy(), mu.to_numpy()
Ax = np.block([[2 * Sa, mua[:, None], np.ones((3, 1))], [mua[None, :], np.zeros((1, 2))], [np.ones((1, 3)), np.zeros((1, 2))]])
xv = np.linalg.solve(Ax, np.r_[0, 0, 0, mu["MSFT"], 1])[:3]
yv = np.linalg.solve(Ax, np.r_[0, 0, 0, mu["SBUX"], 1])[:3]
mpx, spx = port(xv, mua, Sa)
mpy, spy = port(yv, mua, Sa)
sxy = float(xv @ Sa @ yv)
ex12_3_eff = scalars(**vector("x_", pd.Series(xv, index=assets)), mu_px=mpx, sd_px=spx,
                     **vector("y_", pd.Series(yv, index=assets)), mu_py=mpy, sd_py=spy, cov_xy=sxy,
                     cor_xy=sxy / (spx * spy), **vector("x2_", pd.Series(efficient(mua, Sa, mu["MSFT"]), index=assets)))
ex12_3_eff

# %% [markdown]
# ## 12.4 — Combinations of two efficient portfolios
#
# ```r
# z.vec = 0.5*x.vec + 0.5*y.vec
# a.05 = (0.05 - mu.py)/(mu.px - mu.py); z.05 = a.05*x.vec + (1 - a.05)*y.vec
# a.nord = (mu.vec["NORD"] - mu.py)/(mu.px - mu.py)
# a = seq(0, 1, by=0.1); z = a*x.vec + (1-a)*m.vec        # the frontier from gmin and x
# ```

# %%
out = {}
for lab, a in [("half", 0.5), ("a05", (0.05 - mpy) / (mpx - mpy)), ("anord", (mu["NORD"] - mpy) / (mpx - mpy))]:
    z = a * xv + (1 - a) * yv
    mz, sz = port(z, mua, Sa)
    out.update({f"{lab}_a": a, **vector(f"{lab}_w_", pd.Series(z, index=assets)), f"{lab}_mu": mz, f"{lab}_sd": sz})
ex12_4_frontier = scalars(**out)
a = np.linspace(0, 1, 11)
Z = np.outer(a, xv) + np.outer(1 - a, m)
ex12_4_algo = scalars(**vector("mu_", Z @ mua), **vector("sd_", np.sqrt(np.einsum("ij,jk,ik->i", Z, Sa, Z))))
ex12_4_frontier

# %% [markdown]
# ## 12.5 — The tangency portfolio and mixtures with T-bills
#
# ```r
# mu.t = crossprod(t.vec, mu.vec); sig.t = sqrt(t(t.vec)%*%sigma.mat%*%t.vec); SR.t = (mu.t - r.f)/sig.t
# x.t.02 = 0.02/sig.t; mu.t.02 = x.t.02*mu.t + (1-x.t.02)*r.f
# x.t.07 = (0.07 - r.f)/(mu.t - r.f); sig.t.07 = x.t.07*sig.t
# ```

# %%
tv = tangency(mua, Sa, rf)
mt, st = port(tv, mua, Sa)
x02, x07 = 0.02 / st, (0.07 - rf) / (mt - rf)
ex12_5_tan = scalars(**vector("t_", pd.Series(tv, index=assets)), mu_t=mt, sig_t=st, SR_t=(mt - rf) / st,
                     x_t02=x02, mu_t02=x02 * mt + (1 - x02) * rf, sig_t02=x02 * st,
                     x_t07=x07, mu_t07=x07 * mt + (1 - x07) * rf, sig_t07=x07 * st)
ex12_5_tan

# %% [markdown]
# ## 12.6 — A covariance matrix from fewer observations than assets
#
# ```r
# VanguardRetS = na.omit(Return.calculate(VanguardPrices, method="simple"))
# covhat = cov(VanguardRetS[1:5, ])          # 6 funds, 5 months: singular
# ```

# %%
van = read("VanguardPrices")
vret = simple(van)
ev = np.linalg.eigvalsh(vret.iloc[:5].cov().to_numpy())
ex12_6_rank = scalars(rank=np.linalg.matrix_rank(vret.iloc[:5].cov().to_numpy()), eig_max=ev.max(), n=5)
ex12_6_rank

# %% [markdown]
# ## 12.7 — The IntroCompFinR functions
#
# ```r
# getPortfolio(er=mu.vec, cov.mat=sigma.mat, weights=rep(1,3)/3)
# globalMin.portfolio(mu.vec, sigma.mat); efficient.portfolio(mu.vec, sigma.mat, mu.vec[1])
# tangency.portfolio(mu.vec, sigma.mat, r.f); efficient.frontier(mu.vec, sigma.mat, alpha.min=-0.5, alpha.max=2, nport=20)
# ```

# %%
def summary(prefix, w, mu, S):
    m_, s_ = port(w, mu, S)
    return {**{f"{prefix}w_{k}": float(v) for k, v in zip(assets if len(w) == 3 else van.columns, w)},
            f"{prefix}er": m_, f"{prefix}sd": s_}


ef_er, ef_sd = frontier(mua, Sa, np.linspace(-0.5, 2, 20))
ex12_7_ports = scalars(**summary("ew_", np.ones(3) / 3, mua, Sa), **summary("gmin_", gmin(Sa), mua, Sa),
                       **summary("emsft_", efficient(mua, Sa, mu["MSFT"]), mua, Sa), **summary("tan_", tv, mua, Sa),
                       sr_tan=(mt - rf) / st)
ex12_7_ef = scalars(**vector("er_", ef_er), **vector("sd_", ef_sd))
ex12_7_ports

# %% [markdown]
# ## 12.8 — Application: Vanguard funds, January 2010 to December 2014
#
# ```r
# smpl = "2010-1::2014-12"; muhat = 12*colMeans(VanguardRetS[smpl]); covhat = 12*cov(VanguardRetS[smpl])
# r.f = 0.001; (muhat - r.f)/sqrt(diag(covhat))
# gmin.port = globalMin.portfolio(muhat, covhat); tan.port = tangency.portfolio(muhat, covhat, r.f)
# ef = efficient.frontier(muhat, covhat, alpha.min=-0.5, alpha.max=1.5, nport=20)
# ```

# %%
v = vret.loc["2010-01":"2014-12"]
mh = 12 * sp.sumstats(v, stats=["mean"], output="numeric")["Mean"]
Ch = 12 * v.cov()
sdh = np.sqrt(np.diag(Ch))
rfv = 0.001
mhv, Chv = mh.to_numpy(), Ch.to_numpy()
wg, wt = gmin(Chv), tangency(mhv, Chv, rfv)
mtv, stv = port(wt, mhv, Chv)
ef_er, ef_sd = frontier(mhv, Chv, np.linspace(-0.5, 1.5, 20))
ex12_8_est = scalars(n=len(v), **vector("mu_", mh), **vector("sd_", pd.Series(sdh, index=mh.index)),
                     **vector("sr_", (mh - rfv) / sdh))
ex12_8_ports = scalars(**summary("gmin_", wg, mhv, Chv), **summary("tan_", wt, mhv, Chv), sr_tan=(mtv - rfv) / stv)
ex12_8_ef = scalars(**vector("er_", ef_er), **vector("sd_", ef_sd))
ex12_8_ports
