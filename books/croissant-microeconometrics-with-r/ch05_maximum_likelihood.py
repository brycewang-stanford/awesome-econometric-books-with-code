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
# # Chapter 5 — Maximum likelihood estimator
#
# Croissant, *Microeconometrics with R* (2025), Chapter 5, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R | Python | Stata |
# |---|---|---|
# | Poisson and exponential ML by hand | closed forms | closed forms |
# | exponential regression (Newton–Raphson by hand) | `sp.survreg(dist="exponential")` | `mlexp` |
# | information, Hessian, gradient (OPG) and sandwich variances | numpy | `mlexp, vce()` / `matrix accum` |
# | `lm()`, `micsr::loglm()` | `sp.regress` + the Jacobian term | `regress`, `e(ll)` |
# | `maxLik(zellner_revankar)` (generalized production function) | `scipy.optimize` with the book's log-likelihood | `mlexp` |
# | Wald, likelihood-ratio, score and conditional-moment tests | numpy | `test`, Mata |
#
# StatsPAI has no general maximum-likelihood routine, so the
# Zellner–Revankar model is fitted with scipy on the book's
# log-likelihood, gradient and Hessian. Not compared: the plots of the
# likelihood functions, the Newton–Raphson iteration log, the five-number
# summary's quartiles (Tukey's hinges; the minimum, median and maximum
# are compared) and the Vuong-test simulation (§5.3.4).
#
# Original code for this chapter:
# [`maximum_likelihood.qmd`](original/chapters/maximum_likelihood.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import optimize, stats
from mx_data import read_data
from mxfit import Fit, scalars

# %% [markdown]
# ## 5.1 Poisson and exponential distributions
#
# Number of cartels caught per semester (`cartels`): the ML estimator of
# the Poisson parameter is the mean. Duration of oil-field development
# (`oil`): the ML estimator of the exponential rate is one over the mean.

# %%
cartels = read_data("cartels")
y = cartels.ncaught
sec5_1_cartels = scalars(m=y.mean(), v=y.var(), theta=y.sum() / len(y))
oil = read_data("oil")
sec5_1_oil = scalars(m=oil.dur.mean(), s=oil.dur.std(), theta=len(oil) / oil.dur.sum())
sec5_1_cartels.params

# %% [markdown]
# ## 5.2 Variance of the ML estimator
#
# The four estimators of the standard deviation of $\hat\theta$:
# information, gradient (outer product), Hessian and sandwich.

# %%
N, m_, v_ = len(y), y.mean(), ((y - y.mean()) ** 2).mean()
sec5_2_se_poisson = scalars(info=np.sqrt(m_ / N), gradient=np.sqrt(m_**2 / v_ / N),
                            hessian=np.sqrt(m_ / N), sandwich=np.sqrt(v_ / N))
d = oil.dur
N, m_, v_ = len(d), d.mean(), ((d - d.mean()) ** 2).mean()
sec5_2_se_exp = scalars(info=np.sqrt(1 / (N * m_**2)), gradient=np.sqrt(1 / (N * v_)),
                        hessian=np.sqrt(1 / (N * m_**2)), sandwich=np.sqrt(v_ / (N * m_**4)))
sec5_2_se_exp.params

# %% [markdown]
# ## 5.2.4 Exponential regression
#
# Duration with rate $\theta_n = e^{-\gamma^\top z_n}$, $z$ = constant,
# `p98`, `varp98`. This is the exponential accelerated-failure-time model
# with no censoring, so `sp.survreg(dist="exponential")` fits it; its
# standard errors come from the Hessian. The information-matrix, gradient
# (OPG) and sandwich standard errors are computed from the score
# contributions.

# %%
er = sp.survreg("dur ~ p98 + varp98", data=oil.assign(ev=1.0), event="ev", dist="exponential")
sec5_2_expreg = er
names = ["_cons", "p98", "varp98"]
g_hat = er.params[names].to_numpy()
Z = np.column_stack([np.ones(len(oil)), oil.p98, oil.varp98])
th = np.exp(-Z @ g_hat)
G = -(1 - oil.dur.to_numpy() * th)[:, None] * Z
H = -(Z * (th * oil.dur.to_numpy())[:, None]).T @ Z
V_i, V_h, V_g = np.linalg.inv(Z.T @ Z), np.linalg.inv(-H), np.linalg.inv(G.T @ G)
V_s = V_h @ (G.T @ G) @ V_h


def fit_v(b, V, names, nobs):
    return Fit(pd.Series(b, index=names), pd.Series(np.sqrt(np.diag(V)), index=names), nobs)


sec5_2_expreg_info = fit_v(g_hat, V_i, names, len(oil))
sec5_2_expreg_hess = fit_v(g_hat, V_h, names, len(oil))
sec5_2_expreg_opg = fit_v(g_hat, V_g, names, len(oil))
sec5_2_expreg_sand = fit_v(g_hat, V_s, names, len(oil))
print(er.summary())

# %% [markdown]
# ## 5.3 Generalized production function
#
# Apple producers in 1986, output and inputs divided by their means.
# The Cobb–Douglas in logs, its log-likelihood, and the log-likelihood of
# the output level (minus $\sum \ln y$, the Jacobian); then the
# reparametrization with constant returns to scale tested by the
# coefficient of $\ln m$.

# %%
apples = read_data("apples")
a = apples[apples.year == 1986]
aps = pd.DataFrame({"y": a.apples + a.otherprod, "k": a.capital, "l": a.labor, "m": a.materials})
aps = aps / aps.mean()
for v in "yklm":
    aps["l" + v] = np.log(aps[v])
aps["lkm"], aps["llm"], aps["lym"] = aps.lk - aps.lm, aps.ll - aps.lm, aps.ly - aps.lm
cd = sp.regress("ly ~ lk + ll + lm", data=aps)
sec5_3_cobb_douglas = cd
n = len(aps)


def ols_loglik(res):
    e2 = (np.asarray(res.residuals(), dtype=float) ** 2).mean()
    return -n / 2 * (np.log(2 * np.pi * e2) + 1)


ll_cd = ols_loglik(cd)
sec5_3_loglik = scalars(lnl_log=ll_cd, lnl_y=ll_cd - aps.ly.sum())
cd_repar = sp.regress("lym ~ lkm + llm + lm", data=aps)
sec5_3_cd_repar = cd_repar
sec5_3_loglik.params

# %% [markdown]
# Zellner and Revankar's generalized production function,
# $\ln y + \lambda y = \gamma^\top z + \epsilon$ with normal errors; the
# log-likelihood has the Jacobian $\ln(1 + \lambda y) - \ln y$. With
# `repar=True` the covariates are $\ln(k/m)$, $\ln(l/m)$, $\ln m$ plus the
# offset $\ln m$, as in `micsr::zellner_revankar`.

# %%
yv = aps.y.to_numpy()
Zp = np.column_stack([np.ones(n), aps.lk, aps.ll, aps.lm])


def zr(theta, repar=True):
    """Log-likelihood contributions, gradient matrix and Hessian (book's code)."""
    gam, lam, sig = theta[:4], theta[4], theta[5]
    Z = Zp.copy()
    if repar:
        Z[:, 1:3] = Z[:, 1:3] - Z[:, [3]]
    mu = Z @ gam + (Z[:, 3] if repar else 0)
    eps = np.log(yv) + lam * yv - mu
    l = -np.log(sig) + np.log(1 + lam * yv) - np.log(yv) + stats.norm.logpdf(eps / sig)
    G = np.column_stack([eps[:, None] / sig**2 * Z, yv / (1 + lam * yv) - eps / sig**2 * yv,
                         -1 / sig + eps**2 / sig**3])
    h_bb = -Z.T @ Z / sig**2
    h_bg = (Z * yv[:, None]).sum(0) / sig**2
    h_bs = -2 / sig**3 * (Z * eps[:, None]).sum(0)
    h_gg = -np.sum(yv**2 / (1 + lam * yv) ** 2 + yv**2 / sig**2)
    h_gs = 2 / sig**3 * np.sum(eps * yv)
    h_ss = n / sig**2 - 3 / sig**4 * np.sum(eps**2)
    H = np.zeros((6, 6))
    H[:4, :4], H[:4, 4], H[:4, 5], H[4, 4], H[4, 5], H[5, 5] = h_bb, h_bg, h_bs, h_gg, h_gs, h_ss
    H = np.triu(H) + np.triu(H, 1).T
    return l, G, H, eps


def zr_fit(start, repar=True):
    res = optimize.minimize(lambda t: -zr(t, repar)[0].sum(), start, method="trust-exact",
                            jac=lambda t: -zr(t, repar)[1].sum(0), hess=lambda t: -zr(t, repar)[2],
                            options={"gtol": 1e-10})
    return res.x, np.linalg.inv(-zr(res.x, repar)[2]), -res.fun


zr_names = ["Intercept", "lk", "ll", "lm", "lam", "sig"]
s_rep = np.sqrt((np.asarray(cd_repar.residuals(), dtype=float) ** 2).mean())
st = np.r_[cd_repar.params[["Intercept", "lkm", "llm", "lm"]].to_numpy(), 0, s_rep]
th_gpf, V_gpf, ll_gpf = zr_fit(st)
sec5_3_gpf = fit_v(th_gpf, V_gpf, zr_names, n)
s_cd = np.sqrt((np.asarray(cd.residuals(), dtype=float) ** 2).mean())
st2 = np.r_[cd.params[["Intercept", "lk", "ll", "lm"]].to_numpy(), 0, s_cd]
th_gpf2, V_gpf2, ll_gpf2 = zr_fit(st2, repar=False)
sec5_3_gpf2 = fit_v(th_gpf2, V_gpf2, zr_names, n)
elast = lambda x: (th_gpf[3] + 1) / (1 + th_gpf[4] * x)
sec5_3_elast = scalars(min=elast(yv.min()), median=elast(np.median(yv)), max=elast(yv.max()))
sec5_3_gpf.params

# %% [markdown]
# ### Tests of constant returns to scale and $\lambda = 0$
#
# Wald (on either parametrization), likelihood ratio against the
# constrained Cobb–Douglas, and the score test at the constrained
# estimates with the Hessian and with the outer product of the gradient.

# %%
def wald(b, V, R, q):
    d = R @ b - q
    return float(d @ np.linalg.solve(R @ V @ R.T, d))


R1 = np.zeros((2, 6)); R1[0, 3] = R1[1, 4] = 1
R2 = np.zeros((2, 6)); R2[0, 1:4] = 1; R2[1, 4] = 1
crs = sp.regress("lym ~ lkm + llm", data=aps)
s_crs = np.sqrt((np.asarray(crs.residuals(), dtype=float) ** 2).mean())
ll_crs = ols_loglik(crs) - aps.ly.sum()
th_c = np.r_[crs.params[["Intercept", "lkm", "llm"]].to_numpy(), 0, 0, s_crs]
_, Gc, Hc, _ = zr(th_c)
gc = Gc.sum(0)
sec5_3_tests = scalars(wald=wald(th_gpf, V_gpf, R1, np.zeros(2)),
                       wald2=wald(th_gpf2, V_gpf2, R2, np.array([1.0, 0])),
                       lr=2 * (ll_gpf - ll_crs),
                       lm_h=float(gc @ np.linalg.solve(-Hc, gc)),
                       lm_g=float(gc @ np.linalg.solve(Gc.T @ Gc, gc)))
sec5_3_tests.params

# %% [markdown]
# Tests that all the slopes are zero, and the three pseudo-$R^2$ derived
# from them.

# %%
R0 = np.eye(6)[1:5]
W0 = wald(th_gpf2, V_gpf2, R0, np.zeros(4))
a_c = np.log(yv).mean()
s_c = np.sqrt(((np.log(yv) - a_c) ** 2).mean())
l0, G0, _, _ = zr(np.r_[a_c, 0, 0, 0, 0, s_c], repar=False)
LR0 = 2 * (ll_gpf2 - l0.sum())
g0 = G0.sum(0)
LM0 = float(g0 @ np.linalg.solve(G0.T @ G0, g0))
sec5_3_r2 = scalars(W0=W0, LR0=LR0, LM0=LM0, r2_w=W0 / (n + W0), r2_lr=1 - np.exp(-LR0 / n), r2_lm=LM0 / n)
sec5_3_r2.params

# %% [markdown]
# Conditional moment test of normality: the third moment and the excess
# fourth moment of the residuals, with the two variance estimators of the
# book.

# %%
_, G, H, eps = zr(th_gpf)
sg = th_gpf[5]
M = np.column_stack([eps**3, eps**4 - 3 * sg**4])
mm = M.sum(0)
Zr = Zp.copy(); Zr[:, 1:3] -= Zr[:, [3]]
W = np.column_stack([np.r_[-3 * (eps[:, None] ** 2 * Zr).sum(0), 3 * np.sum(eps**2 * yv), 0],
                     np.r_[-4 * (eps[:, None] ** 3 * Zr).sum(0), 4 * np.sum(eps**3 * yv), -12 * sg**3]])
A1 = M - G @ np.linalg.solve(H, W)
A2 = M - G @ np.linalg.solve(G.T @ G, G.T @ M)
sec5_3_cmtest = scalars(cm1=mm @ np.linalg.solve(A1.T @ A1, mm), cm2=mm @ np.linalg.solve(A2.T @ A2, mm))
sec5_3_cmtest.params
