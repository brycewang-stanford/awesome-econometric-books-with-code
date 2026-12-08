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
# # Chapter 7 — Heteroskedasticity and ARCH
#
# Bauwens, Lubrano and Richard, *Bayesian Inference in Dynamic Econometric
# Models* (Oxford University Press, 1999), Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# The book's programs are GAUSS. Most of what they compute is a posterior
# density on a grid (a trapezoid or Simpson rule over one or two
# parameters, or over four in 7.5) or a sampler. StatsPAI has no Bayesian
# heteroskedastic regression and no Bayesian ARCH, so those parts are
# hand-coded NumPy, written line by line from the GAUSS code; the Stata
# reference computes the same grids in Mata. Where a frequentist model of
# StatsPAI applies, it is used and checked as usual.
#
# | GAUSS (book) | StatsPAI / Python | Stata |
# |---|---|---|
# | `meanc`, `stdc`, `minc`, `maxc` | `sp.sumstats` | `summarize` |
# | weighted least squares `x'x`, `invpd(xx)*x'y` | `sp.regress(..., weights=)` | `regress ... [aw=], noconstant` |
# | posterior of γ, trapezoid on 66 points (`PO_GA`) | NumPy | Mata |
# | `studt` + rejection (truncated Student draws) | NumPy, with the random numbers of `bld_data.random_numbers("cda")` | Mata, reading the same random numbers |
# | `simp2` (2-D Simpson, 33 × 33) | NumPy | Mata |
# | — (anchor) unconstrained ARCH(3) | `sp.garch(y, p=0, q=3, mean=False)` | `arch y, noconstant arch(1/3)` |
# | `maxlik(..., &lfgarch, ...)` | `scipy.optimize` on the GAUSS likelihood (`bldfit.ml_fit`) | Mata `optimize()`, technique `nr` |
# | `ols`, `ftest` (ARCHTEST) | `sp.regress`, `sp.test` | `regress`, `test` |
#
# **How the comparisons work.** Grid results are deterministic: NumPy and
# Mata use the same grid and weights and agree to rounding. The truncated
# Student sampler of 7.2.4 consumes uniforms, normals and chi-squares drawn
# once by NumPy (fixed seed) and written to a CSV file that Mata reads, so
# both sides make the same 2,000 draws and reject the same candidates. The
# book's own numbers (from its random draws, its griddy-Gibbs runs or its
# GAUSS optimiser) are printed beside ours; they agree to within their
# Monte Carlo error or to the printed digits.
#
# **Not covered.** The six-parameter griddy-Gibbs posterior of the
# Student-t GARCH(1,1) of formula 7.64 (`GGARCHS.prg`, 1,000 draws): a
# six-dimensional grid is out of reach, and the book's sampler is not
# reproducible without its random numbers (its posterior means are listed
# below, the maximum likelihood fit is reproduced). The graphs (posterior
# densities, `fig4c9.dat`) compute nothing new.
#
# Original code for this chapter:
# [`CDAH.G`](original/Ch7CDA/CDAH.G),
# [`ARCH.prg`](original/Ch7ARCH/ARCH.prg),
# [`ARCHA.prg`](original/Ch7ARCH/ARCHA.prg),
# [`GGARCH.prg`](original/Ch7ARCH/GGARCH.prg),
# [`GGARCHS.prg`](original/Ch7ARCH/GGARCHS.prg),
# [`ARCHTEST.g`](original/Ch7ARCH/ARCHTEST.g)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.signal import lfilter
from scipy.special import gammaln
from bld_data import random_numbers, read
from bldfit import Fit, arch_fit, lag_sum, ml_fit, scalars, simpson, trapezoid

PARITY_NOTES = {}

# %% [markdown]
# ## 7.2.4 — End-use electricity demand with heteroskedasticity (`CDAH.G`)
#
# Working-day load `y` (282 days) on 19 end-use indicators, no constant;
# the error variance is proportional to `DTOT^γ`, where `DTOT` is the sum of
# the first 11 regressors (before they are divided by 100). With a flat
# prior on β and log σ, the marginal posterior of γ is
#
# p(γ | y) ∝ ∏ w_t · |X_w'X_w|^{-1/2} · s_w^{-ν/2},  w_t = DTOT_t^{-γ/2},  ν = n − k = 263,
#
# tabulated on 66 points of [0.5, 1.3] and integrated by the trapezoid rule.
#
# ```gauss
# z = zu[1:282,1 6 13:18 2 4 19 20 7:11 3 5 12];
# yu = z[.,1]/100;  xu = z[.,2:20];  dtot = xu[.,1]+...+xu[.,11];  xu = xu/100;
# ```

# %%
wd = read("wd")
order = [1, 6, 13, 14, 15, 16, 17, 18, 2, 4, 19, 20, 7, 8, 9, 10, 11, 3, 5, 12]
z = wd[[f"v{j}" for j in order]].to_numpy()
cda = pd.DataFrame({"y": z[:, 0] / 100})
for j in range(19):
    cda[f"x{j + 1}"] = z[:, j + 1] / 100
dtot = z[:, 1:12].sum(axis=1)
cda["dtot"] = dtot
X = cda[[f"x{j}" for j in range(1, 20)]].to_numpy()
yv = cda["y"].to_numpy()
n, k = X.shape
nu = n - k

# 20 columns as the program orders them (CDAH.G's commented-out summary)
desc = sp.sumstats(pd.DataFrame(z, columns=["y"] + [f"x{j}" for j in range(1, 20)]),
                   stats=["mean", "sd", "min", "max"])
print(desc)
zf = pd.DataFrame(z, columns=["y"] + [f"x{j}" for j in range(1, 20)])
ex7_1_desc = scalars(**{f"{s}_{c}": getattr(zf[c], s)() if s != "sd" else zf[c].std()
                       for c in zf.columns for s in ["mean", "sd", "min", "max"]})

# %% [markdown]
# Weighted least squares with γ = 1 (the variance proportional to `DTOT`,
# the case of Bauwens, Fiebig and Steel, 1994), as a StatsPAI anchor.

# %%
cda["w1"] = 1 / dtot
formula = "y ~ 0 + " + " + ".join(f"x{j}" for j in range(1, 20))
ex7_1_wls = sp.regress(formula, data=cda, weights="w1")
print(ex7_1_wls.summary())

# %% [markdown]
# The marginal posterior of γ, by the trapezoid rule (book: E = 0.9070,
# sd = 0.1054). The kernel is evaluated on the log scale and rescaled by its
# maximum before exponentiation (the book exponentiates directly); the
# normalised density is the same.


# %%
def cda_wls(ga):
    """b, X'X^{-1}, s and the log kernel of gamma (PO_GA) at gamma = ga."""
    w = 1 / np.sqrt(dtot ** ga)
    yw, Xw = yv * w, X * w[:, None]
    xx = Xw.T @ Xw
    xxi = np.linalg.inv(xx)
    b = xxi @ Xw.T @ yw
    s = yw @ yw - b @ xx @ b
    logk = np.log(w).sum() + 0.5 * np.linalg.slogdet(xxi)[1] - nu * np.log(s) / 2
    return b, xxi, s, logk


M, gainf, gasup = 66, 0.5, 1.3
step = (gasup - gainf) / (M - 1)
gagr = gainf + step * np.arange(M)
logf = np.array([cda_wls(g)[3] for g in gagr])
fi = np.exp(logf - logf.max())
som = fi + np.r_[0.0, fi[:-1]]
som[0] = 0.0
cdf = 0.5 * step * np.cumsum(som)
intg = cdf[-1]
cdf, fi = cdf / intg, fi / intg
wt = trapezoid(M)
ega = step * np.sum(wt * fi * gagr)
vga = step * np.sum(wt * fi * gagr ** 2) - ega ** 2
ex7_1_gamma = scalars(mean=ega, sd=np.sqrt(vga))
print(f"E(gamma|y) = {ega:.4f}, sd = {np.sqrt(vga):.4f}   (book 0.9070, 0.1054)")

# untruncated posterior mean of beta: E(b(gamma)) over the same rule
bs = np.array([cda_wls(g)[0] for g in gagr])
ebeta = step * (wt * fi) @ bs
ex7_1_beta_untr = scalars(**{f"b{j + 1}": ebeta[j] for j in range(k)})
print(ex7_1_beta_untr)

# %% [markdown]
# **Truncated posterior (β₂ … β₁₁ > 0).** The program draws γ by inverting
# its tabulated cdf (linear interpolation), then β | γ from the Student
# posterior b + chol(s (X'X)^{-1} / ν)' z / sqrt(χ²_ν / ν), drawing β again
# (same γ) until β₂ … β₁₁ are all positive; 2,000 draws are kept. The
# random numbers come from `random_numbers("cda")`: a uniform per kept draw,
# and a row of 19 normals and a χ²₂₆₃ per candidate β. Book: rejection rate
# 94.44 % of 35,990 candidates.
#
# The program prints the correlation of every column with column k = 19,
# that is with β₁₉, under the label "correlation between gamma and beta";
# the correlation with γ (column 20) is reported here as `cg_*`, the
# program's column as `c19_*`.

# %%
R = random_numbers("cda")
U = R["u"].to_numpy()
C = R["c"].to_numpy()
Z = R[[f"z{j}" for j in range(1, 20)]].to_numpy()
ndraw, a, rejected = 2000, 0, 0
draws = np.empty((ndraw, k + 1))
for j in range(ndraw):
    u = U[j]
    i = int(np.argmax(cdf > u))
    ga = gagr[i - 1] + (u - cdf[i - 1]) * step / (cdf[i] - cdf[i - 1])
    b, xxi, s, _ = cda_wls(ga)
    L = np.linalg.cholesky(s * xxi / nu)
    while True:
        beta = b + L @ Z[a] / np.sqrt(C[a] / nu)
        a += 1
        if np.all(beta[1:11] > 0):
            break
        rejected += 1
    draws[j] = np.r_[beta, ga]
dm, dsd = draws.mean(axis=0), draws.std(axis=0, ddof=1)
cor = np.corrcoef(draws, rowvar=False)
names = [f"b{j}" for j in range(1, 20)] + ["gamma"]
vals = {"rejected": rejected}
for j, nm in enumerate(names):
    vals[f"m_{nm}"] = dm[j]
    vals[f"sd_{nm}"] = dsd[j]
    vals[f"cg_{nm}"] = cor[j, 19]
    vals[f"c19_{nm}"] = cor[j, 18]
ex7_1_beta = scalars(**vals)
book = [4.937, 1.287, 2.071, 5.366, 3.154, 2.213, 9.042, 10.62, 14.87, 2.883, 1.993,
        2.507, -0.2362, 0.4959, 1.610, 0.9584, 2.104, 2.313, 0.9200, 0.9068]
print(f"rejection rate {100 * rejected / (ndraw + rejected):.2f} % of {ndraw + rejected} (book 94.44 % of 35,990)")
print(pd.DataFrame({"mean": dm, "sd": dsd, "corr gamma": cor[:, 19], "book mean": book}, index=names).round(4))
PARITY_NOTES["ex7_1_beta"] = ("same random numbers on both sides (NumPy draws read by Mata); "
                              f"{rejected} of {ndraw + rejected} candidates rejected (book 94.44 % of 35,990)")

# %% [markdown]
# ## 7.3 — ARCH(3) with fixed lag weights: USD/DM (`ARCH.prg`)
#
# Monthly changes of the USD/DM rate (378), divided by their standard
# deviation (0.05576). The conditional variance is
# h_t = ω + 2α Σ_j w_j y²_{t−j} with w_j = 2(p + 1 − j)/(p(p + 1)), p = 3
# (weights 1/2, 1/3, 1/6); the likelihood conditions on the first 3
# observations. The "kurtosis" the program prints is 3·E(y⁴)/E(y²)², three
# times the moment ratio.

# %%
fx = read("excusdgm")
sdy = fx["d_rate"].std()
yt = fx["d_rate"].to_numpy() / sdy
p = 3
ytt = yt[p:]
ycs = lag_sum(yt ** 2, p)
print(f"scale {sdy:.5f} (book 0.05576)")
ex7_3_desc = scalars(scale=sdy, mean=ytt.mean(), var=ytt.var(ddof=1),
                     kurt3=3 * np.mean(ytt ** 4) / np.mean(ytt ** 2) ** 2)
print(ex7_3_desc, "  (book: mean -0.1142, var 1.008, kurtosis 19.29)")

# %% [markdown]
# Formula 7.43: the posterior of (α, ω) under a flat prior, by Simpson's
# rule on 33 × 33 points of α ∈ [0.15, 0.75], ω ∈ [0.15, 0.65]. The
# truncated kurtosis integrates 3(1 + α)(1 − α)/(1 − 3α²), with α set to 0
# where α ≥ 1/√3. Book: E(α) = 0.4179 (0.07873), E(ω) = 0.3844 (0.05415),
# covariance −0.002434, correlation −0.5710, kurtosis 6.298.


# %%
def simp2_moments(logxf, gas, cas):
    """simp2's moments of a kernel on the grid (rows omega = gas, columns alpha = cas)."""
    n_g, n_c = len(gas), len(cas)
    hga, hca = (gas[-1] - gas[0]) / (n_g - 1), (cas[-1] - cas[0]) / (n_c - 1)
    isga, isca = simpson(n_g), simpson(n_c)
    xf = np.exp(logxf - logxf.max())
    W = np.outer(isga, isca) * hca * hga / 9
    intg = np.sum(xf * W)
    xf = xf / intg
    eca = np.sum(xf * W * cas[None, :])
    vca = np.sum(xf * W * cas[None, :] ** 2) - eca ** 2
    ega = np.sum(xf * W * gas[:, None])
    vga = np.sum(xf * W * gas[:, None] ** 2) - ega ** 2
    cov = np.sum(xf * W * gas[:, None] * cas[None, :]) - ega * eca
    castrc = cas * (cas < np.sqrt(1 / 3))
    kurts = 3 * (1 + castrc) * (1 - castrc) / (1 - 3 * castrc ** 2)
    ekurt = np.sum(xf * W * kurts[None, :])
    return dict(m_a=eca, sd_a=np.sqrt(vca), m_w=ega, sd_w=np.sqrt(vga), cov=cov,
                corr=cov / np.sqrt(vca * vga), kurt=ekurt), xf, W


def grid(lo, hi, n=33):
    return lo + (hi - lo) / (n - 1) * np.arange(n)


gas, cas = grid(0.15, 0.65), grid(0.15, 0.75)
H = gas[:, None, None] + 2 * cas[None, :, None] * ycs[None, None, :]
logxf = -0.5 * np.log(H).sum(axis=2) - 0.5 * (ytt ** 2 / H).sum(axis=2)
mom, _, _ = simp2_moments(logxf, gas, cas)
ex7_3_post = scalars(**mom)
print(ex7_3_post)

# %% [markdown]
# Two maximum likelihood fits of the same series. First the anchor: an
# unconstrained ARCH(3) without a mean, which StatsPAI and Stata's `arch`
# fit with their presample convention (the first lags are filled with the
# sample mean of y², not dropped). Then the book's model, the fixed-weight
# ARCH(3) conditional on the first three observations, which neither
# `sp.garch` nor `arch` can fit (no constraint across the lags with this
# likelihood): maximised with `scipy` on the GAUSS likelihood and in Mata.

# %%
r = sp.garch(yt, p=0, q=3, mean=False, vce="oim")
ex7_3_free = arch_fit(r)
print(ex7_3_free)


def ll_arch_fixed(b):
    h = b[0] + 2 * b[1] * ycs
    if np.any(h <= 0):
        return -1e300
    return float(-0.5 * np.sum(np.log(h) + ytt ** 2 / h))


ex7_3_mle = ml_fit(ll_arch_fixed, [0.4, 0.4], ["omega", "arch"], nobs=len(ytt))
print(ex7_3_mle)

# %% [markdown]
# ## 7.3.6 — Regression with ARCH errors, approximate posterior (`ARCHA.prg`)
#
# Δy_t = ρ y_{t−1} + δ Δy_{t−1} + u_t on the scaled level `rate` and its
# change (377 observations, no constant). The approximate method of formula
# 7.49 plugs the OLS residuals into the ARCH variance,
# h_t = ω + α Σ_j w_j û²_{t−j}, integrates β = (ρ, δ) out analytically and
# tabulates (α, ω) on 33 × 33 points of α ∈ [0.3, 1.3], ω ∈ [0.2, 0.65].
#
# The first-stage OLS is also the first step of the ARCH test of 7.6.3.

# %%
dytt = fx["d_rate"].to_numpy() / sdy
lev = fx["rate"].to_numpy() / sdy
reg = pd.DataFrame({"dy": dytt[1:], "ylag": lev[:-1], "dylag": dytt[:-1]})
ex7_7_ols = sp.regress("dy ~ 0 + ylag + dylag", data=reg)
print(ex7_7_ols.summary())
ut = reg["dy"].to_numpy() - ex7_7_ols.params[["ylag", "dylag"]].to_numpy() @ reg[["ylag", "dylag"]].to_numpy().T
nt = len(ut)

# %%
ucs = lag_sum(ut ** 2, p)
ya = reg["dy"].to_numpy()[p:]
xa = reg[["ylag", "dylag"]].to_numpy()[p:]
gas, cas = grid(0.2, 0.65), grid(0.3, 1.3)
logxf = np.empty((33, 33))
BL = np.empty((33, 33, 2)); BB = np.empty((33, 33, 2, 2)); ML_ = np.empty((33, 33, 2, 2)); SL = np.empty((33, 33))
for i, ga in enumerate(gas):
    for j, ca in enumerate(cas):
        sht = np.sqrt(ga + ca * ucs)
        yls, xls = ya / sht, xa / sht[:, None]
        mls = xls.T @ xls
        mlsi = np.linalg.inv(mls)
        bls = mlsi @ xls.T @ yls
        sls = yls @ yls - bls @ mls @ bls
        logxf[i, j] = -np.log(sht).sum() - 0.5 * np.log(np.linalg.det(mls)) - 0.5 * sls
        BL[i, j], BB[i, j], ML_[i, j], SL[i, j] = bls, np.outer(bls, bls), mlsi * sls, sls
mom, xf, W = simp2_moments(logxf, gas, cas)
wxf = xf * W  # normalised weights: sum = 1
cbl = np.einsum("ij,ijk->k", wxf, BL)
cbbl = np.einsum("ij,ijkl->kl", wxf, BB)
cml = np.einsum("ij,ijkl->kl", wxf, ML_) / (nt - 2)
csl = np.sum(wxf * SL) / (nt - 2)
ecb = np.sqrt(np.diag(cml + cbbl - np.outer(cbl, cbl)))
schwarz = np.log(csl) + (2 / nt + 1) * np.log(nt)
ex7_4_archa = scalars(b_ylag=cbl[0], b_dylag=cbl[1], sd_ylag=ecb[0], sd_dylag=ecb[1],
                      sig2=csl, schwarz=schwarz, **mom)
print(ex7_4_archa)
print("book: E(b) = (-0.001571, 0.3403), sd (0.0007044, 0.06925), E(sig2) 0.9814, Schwarz 5.945,\n"
      "      E(alpha) 0.6919 (0.1340), E(omega) 0.4146 (0.05233), cov -0.003627, corr -0.5173, kurtosis 4.509")

# %% [markdown]
# ## 7.3.6 — Regression with ARCH errors: likelihood and posterior (`GGARCH.prg`)
#
# The same regression with the ARCH(3) variance computed from the
# residuals of each (ρ, δ): formula 7.48. Maximum likelihood (the book
# maximises over √ω, √α, ρ, δ and reports the natural parameters with
# delta-method standard errors; at an interior maximum this is the same as
# maximising over the natural parameters with OIM standard errors). Book:
# b = (0.4023, 0.6792, −0.001271, 0.3029), se (0.05185, 0.1362, 0.0006606,
# 0.05797).

# %%
yt1, dyt1, dyt = lev[:-1], dytt[:-1], dytt[1:]


def ll_ggarch(b):
    omega, alpha, rho, delta = b
    uq = (dyt - rho * yt1 - delta * dyt1) ** 2
    h = omega + alpha * lag_sum(uq, p)
    if np.any(h <= 0):
        return -1e300
    return float(-0.5 * np.sum(np.log(h) + uq[p:] / h))


ex7_5_mle = ml_fit(ll_ggarch, [0.0013, 0.43, 0.0, 0.29], ["omega", "arch", "ylag", "dylag"], nobs=nt - p)
print(ex7_5_mle)
print(f"mean log-likelihood {ll_ggarch(ex7_5_mle.params.to_numpy()) / (nt - p):.6f}")

# %% [markdown]
# The book's posterior is a griddy-Gibbs sampler on the box ω ∈ [0.22, 0.65],
# α ∈ [0.25, 1.30], ρ ∈ [−0.004, 0.001], δ ∈ [0.05, 0.55] (33 points per
# parameter, 500 draws kept): means 0.4134, 0.7022, −0.0012, 0.2986, sds
# 0.0551, 0.1449, 0.000652, 0.05802. Here the posterior moments are
# computed by a 4-D Simpson rule on the same 33⁴ grid (about 1.19 million
# likelihood evaluations); the book's Gibbs means should be within their
# Monte Carlo error of these.

# %%
binf = np.array([0.22, 0.25, -0.004, 0.05])
bsup = np.array([0.65, 1.30, 0.001, 0.55])
gr = [grid(binf[i], bsup[i]) for i in range(4)]
logk = np.empty((33, 33, 33, 33))
for i, rho in enumerate(gr[2]):
    for j, delta in enumerate(gr[3]):
        uq = (dyt - rho * yt1 - delta * dyt1) ** 2
        Hm = gr[0][:, None, None] + gr[1][None, :, None] * lag_sum(uq, p)[None, None, :]
        logk[:, :, i, j] = -0.5 * (np.log(Hm) + uq[p:] / Hm).sum(axis=2)
ws = simpson(33)
Wt = np.einsum("a,b,c,d->abcd", ws, ws, ws, ws)
post = np.exp(logk - logk.max()) * Wt
post /= post.sum()
m4, s4 = [], []
for d in range(4):
    marg = post.sum(axis=tuple(x for x in range(4) if x != d))
    m = marg @ gr[d]
    m4.append(m); s4.append(np.sqrt(marg @ gr[d] ** 2 - m ** 2))
ex7_5_post = scalars(m_omega=m4[0], m_arch=m4[1], m_ylag=m4[2], m_dylag=m4[3],
                     sd_omega=s4[0], sd_arch=s4[1], sd_ylag=s4[2], sd_dylag=s4[3])
print(ex7_5_post)
gibbs = pd.DataFrame({"Simpson mean": m4, "book Gibbs mean": [0.4134, 0.7022, -0.0012, 0.2986],
                      "Simpson sd": s4, "book Gibbs sd": [0.0551, 0.1449, 0.000652, 0.05802]},
                     index=["omega", "alpha", "rho", "delta"])
gibbs["|diff| / (sd/sqrt(500))"] = (gibbs["Simpson mean"] - gibbs["book Gibbs mean"]).abs() / (
    gibbs["Simpson sd"] / np.sqrt(500))
print(gibbs)

# %% [markdown]
# ## 7.5 — Student-t GARCH(1,1) regression (`GGARCHS.prg`, formula 7.64)
#
# h_t = ω + α u²_{t−1} + β h_{t−1}, started at the sample variance of the
# first 30 Δy, and u_t / √(ν h_t) Student with ν degrees of freedom (the
# scale is ν h_t, not (ν − 2) h_t, so ν ≤ 2 is allowed and the estimate is
# 1.78). `sp.garch(dist="t")` uses the standardised t (ν > 2) and has no
# regressors in the mean, so this likelihood is hand-coded. The program
# uses its own Stirling-series `lngam`; here and in Stata the exact log
# gamma function. Book: b = (0.0002363, 0.2674, 0.4908, 1.779, −2.772e−5,
# 0.3086), se (0.0002038, 0.05887, 0.05872, 0.2219, 7.702e−5, 0.05101).

# %%
dep = dyt[:30].var(ddof=1)


def ll_tgarch(b):
    omega, alpha, beta, nuv, rho, delta = b
    if nuv <= 0 or omega <= 0 or alpha < 0 or beta < 0:
        return -1e300
    uc = dyt - rho * yt1 - delta * dyt1
    uq, uq1 = uc[1:] ** 2, uc[:-1] ** 2
    x = omega + alpha * uq1
    x[0] = dep
    h = lfilter([1.0], [1.0, -beta], x)
    nh = nuv * h
    nu1 = (nuv + 1) / 2
    return float(np.sum(gammaln(nu1) - gammaln(nuv / 2) - 0.5 * np.log(nh) - nu1 * np.log(1 + uq / nh)))


ex7_6_mle = ml_fit(ll_tgarch, [0.16, 0.11, 0.83, 2.18, -0.00045, 0.30],
                   ["omega", "arch", "garch", "df", "ylag", "dylag"], nobs=nt - 1)
print(ex7_6_mle)
print(f"mean log-likelihood {ll_tgarch(ex7_6_mle.params.to_numpy()) / (nt - 1):.6f}")

# %% [markdown]
# ## 7.6.3 — A test of heteroskedasticity (`ARCHTEST.g`, p. 229)
#
# The squared OLS residuals û²_t (from the regression above) are regressed
# on a constant, the standardised P_t = x_t'(X'X)x_t, and three of their own
# lags; the F test of the three lags. The program uses X'X, not its inverse
# (a leverage would be x_t'(X'X)^{-1}x_t); that is reproduced. Book:
# coefficients 0.565753, −0.180915, 0.114533, 0.103522, 0.163966, F(3, 369)
# = 8.403.

# %%
mx = reg[["ylag", "dylag"]].to_numpy()
pxtt = np.einsum("ij,jk,ik->i", mx, mx.T @ mx, mx)[p:]
aux = pd.DataFrame({"u2": ut[p:] ** 2, "pxtt": (pxtt - pxtt.mean()) / pxtt.std(ddof=1)})
for i in range(1, p + 1):
    aux[f"u2l{i}"] = ut[p - i:nt - i] ** 2
ex7_7_reg = sp.regress("u2 ~ pxtt + u2l1 + u2l2 + u2l3", data=aux)
print(ex7_7_reg.summary())
ex7_7 = sp.test(ex7_7_reg, "u2l1 = u2l2 = u2l3 = 0")
print(ex7_7)
