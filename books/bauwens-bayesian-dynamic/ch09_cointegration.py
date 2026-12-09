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
# # Chapter 9 — Bayesian cointegration analysis
#
# Bauwens, Lubrano and Richard, *Bayesian Inference in Dynamic Econometric
# Models* (Oxford University Press, 1999), Section 9.3.5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# The VECM Δy_t = α β' y_{t−1} + Γ x_t + ε_t with a flat prior on α, Γ and
# Σ has, after α, Γ and Σ are integrated out, the posterior kernel of
# the free elements θ of β (§9.3.3)
#
# p(θ | y) ∝ |β'W₀β|^{l₀} / |β'W₁β|^{l₁},
#
# with W₀ = Z'M_X Z, W₁ = W₀ − Z'M_X Y (Y'M_X Y)^{-1} Y'M_X Z (Y the
# differences, Z the lagged levels, X the other regressors),
# l₁ = (T − k_x − r)/2 and l₀ = l₁ − n/2. StatsPAI has no Bayesian
# cointegration analysis; the kernel, its mode and its moments are
# hand-coded NumPy, and the Stata reference computes the same in Mata. The
# maximum likelihood (Johansen) estimate of β is the StatsPAI anchor.
#
# | GAUSS (book) | StatsPAI / Python | Stata |
# |---|---|---|
# | `w0`, `w1`, `w2` (moment matrices) | NumPy | Mata |
# | `maxlik(y, 0, &lpost, teta_i)` (posterior mode) | `scipy.optimize` + Hessian (`bldfit.ml_fit`) | Mata `optimize()` |
# | Gibbs on the money posterior (2 parameters) | 2-D Simpson rule on the same box (401 × 401) | Mata, the same grid |
# | griddy-Gibbs on the imports posterior (8 parameters) | NumPy griddy-Gibbs, uniforms from `bld_data.random_numbers("imports")` | Mata griddy-Gibbs, the same uniforms |
# | — (anchor) Johansen ML | `sp.vec(d, vars, lags=, rank=, trend="c")` | `vec vars, rank() lags() trend(constant)` |
#
# **Comparisons.** The quadrature and the griddy-Gibbs chain are
# deterministic given the grid and the uniforms, so NumPy and Mata agree
# to rounding. The book's own numbers come from its 10,000-draw samplers
# and are printed beside ours.
#
# **Not covered.** The poly-t columns of Table 9.1 (`Bmbook.out`, computed
# by the DOS program BRP, which cannot be run here); the marginal densities
# of α (`univt` on 67 points, graphs only).
#
# Original code for this chapter:
# [`Ch9Money/CVAR.PRG`](original/Ch9Money/CVAR.PRG),
# [`Ch9Money/Cres.prg`](original/Ch9Money/Cres.prg),
# [`Ch9Imports/CVAR.PRG`](original/Ch9Imports/CVAR.PRG),
# [`Ch9Imports/CRES.PRG`](original/Ch9Imports/CRES.PRG)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bld_data import random_numbers, read
from bldfit import Fit, ml_fit, scalars, simpson, trapezoid

PARITY_NOTES = {}


def moments(Y, Z, X):
    """W0, W1, W2 and Y'M_X Y of CVAR.PRG / Cres.prg."""
    xxi = np.linalg.inv(X.T @ X)
    P = X @ xxi @ X.T
    w0 = Z.T @ Z - Z.T @ P @ Z
    ymy = Y.T @ Y - Y.T @ P @ Y
    ymz = Y.T @ Z - Y.T @ P @ Z
    w1 = w0 - ymz.T @ np.linalg.inv(ymy) @ ymz
    w2 = Z.T @ Y - Z.T @ P @ Y
    return w0, w1, w2, ymy


def upper(name, W):
    i, j = np.triu_indices(len(W))
    return {f"{name}_{a + 1}{b + 1}": W[a, b] for a, b in zip(i, j)}


# %% [markdown]
# ## 9.3.5.1 — Belgian money demand (`Ch9Money/CVAR.PRG`)
#
# m = ln M − ln P, y = ln GNP, r = ln(1 + R/100), 30 annual observations;
# one lagged difference and a constant (X), rank r = 1, so T = 28,
# l₁ = (28 − 4 − 1)/2 = 11.5, l₀ = 10. β = (−1, θ₁, θ₂)': the money
# coefficient is normalised.
#
# ```gauss
# m = ln(money)-ln(cpi); y = ln(gnp); r = ln(1+ir/100);
# zf = m1~y1~r1;  yf = dm~dy~dr;  xf = ones(30,1)~dm1~dy1~dr1;   @ trimr(.,2,0) @
# w0 = z'*z-z'*x*xxi*x'*z;  w1 = w0-ymz'*inv(ymy)*ymz;
# ```

# %%
md = read("money_demand")
lv = pd.DataFrame({"m": np.log(md.money) - np.log(md.cpi), "y": np.log(md.gnp),
                   "r": np.log(1 + md.ir / 100)})
dl = lv.diff()
Z = lv.shift(1).to_numpy()[2:]
Y = dl.to_numpy()[2:]
X = np.column_stack([np.ones(28), dl.shift(1).to_numpy()[2:]])
T = len(Y)
w0, w1, w2, ymy = moments(Y, Z, X)
l1 = (T - X.shape[1] - 1) / 2
l0 = l1 - Y.shape[1] / 2
ex9_1_w = scalars(**upper("w0", w0), **upper("w1", w1), l0=l0, l1=l1)
print(np.round(w0, 7), np.round(w1, 7), l0, l1, sep="\n")
print("book: W0[1,1] = 1.0233051, W1[1,1] = 0.78183723")

# %% [markdown]
# The posterior mode (book: θ = (0.8757, −3.2279), s.e. from the inverse
# Hessian (0.0848, 1.0660)).


# %%
def lpost_money(t):
    b = np.array([-1.0, t[0], t[1]])
    return l0 * np.log(b @ w0 @ b) - l1 * np.log(b @ w1 @ b)


ex9_1_mode = ml_fit(lpost_money, [1.0, -3.0], ["theta_y", "theta_r"], nobs=T)
print(ex9_1_mode)

# %% [markdown]
# The Johansen maximum likelihood estimate (anchor): the same model, rank
# 1, one lagged difference (`lags=1`; Stata counts the lags of the levels,
# `lags(2)`), unrestricted constant. Stata and StatsPAI normalise the money
# coefficient to +1, so θ = −β.

# %%
joh = sp.vec(lv, ["m", "y", "r"], lags=1, rank=1, trend="c")
bj, aj = joh.beta.iloc[:, 0], joh.alpha.iloc[:, 0]
ex9_1_joh = scalars(b_y=bj["y"], b_r=bj["r"], b_cons=bj["_cons"],
                    se_y=joh.beta_se.iloc[:, 0]["y"], se_r=joh.beta_se.iloc[:, 0]["r"],
                    a_m=aj["D_m"], a_y=aj["D_y"], a_r=aj["D_r"])
print(joh.beta, joh.alpha, joh.beta_se, sep="\n")

# %% [markdown]
# **Table 9.1 (flat prior on the box).** The book's Gibbs sampler draws θ
# on θ₁ ∈ [0.5, 1.5], θ₂ ∈ [−12, 4] (33-point trapezoid conditionals,
# 10,000 draws): means 0.9407 (sd 0.1697) and −3.868 (2.168), correlation
# −0.789. With two parameters the posterior on the box is computed directly
# by a 2-D Simpson rule on 401 × 401 points.
#
# **Table 9.2 (α).** Given β, α' | β, y is matricvariate Student with mean
# (β'W₀β)^{-1}β'W₂ and variance S ⊗ (β'W₀β)^{-1}/(2l₀ − 1), where
# S = Y'M_X Y − W₂'β(β'W₀β)^{-1}β'W₂ (Cres.prg builds the last two from the
# regression on [X, Zβ]; by the partitioned inverse they are the same).
# Book (from the Gibbs draws): means −0.098787, −0.088659, 0.124360; sds
# 0.16750, 0.10137, 0.095176.


# %%
def quad_money(n=401):
    g1 = np.linspace(0.5, 1.5, n)
    g2 = np.linspace(-12.0, 4.0, n)
    t1, t2 = np.meshgrid(g1, g2, indexing="ij")
    B = np.stack([-np.ones_like(t1), t1, t2], axis=-1)
    q0 = np.einsum("abi,ij,abj->ab", B, w0, B)
    q1 = np.einsum("abi,ij,abj->ab", B, w1, B)
    lk = l0 * np.log(q0) - l1 * np.log(q1)
    W = np.outer(simpson(n), simpson(n)) * np.exp(lk - lk.max())
    W /= W.sum()
    m1, m2 = np.sum(W * t1), np.sum(W * t2)
    v1, v2 = np.sum(W * t1 ** 2) - m1 ** 2, np.sum(W * t2 ** 2) - m2 ** 2
    c12 = np.sum(W * t1 * t2) - m1 * m2
    bw2 = np.einsum("abi,ij->abj", B, w2)           # beta'W2
    ea = bw2 / q0[..., None]                          # E(alpha | beta)
    S = np.diag(ymy)[None, None, :] - bw2 ** 2 / q0[..., None]
    va = S / q0[..., None] / (2 * l0 - 1)             # Var(alpha | beta), diagonal
    ma = np.einsum("ab,abj->j", W, ea)
    sa = np.sqrt(np.einsum("ab,abj->j", W, va + ea ** 2) - ma ** 2)
    return (m1, m2, np.sqrt(v1), np.sqrt(v2), c12 / np.sqrt(v1 * v2)), ma, sa


(m1, m2, s1, s2, c12), ma, sa = quad_money()
ex9_1_post = scalars(m_theta_y=m1, m_theta_r=m2, sd_theta_y=s1, sd_theta_r=s2, corr=c12)
ex9_1_alpha = scalars(m_a_m=ma[0], m_a_y=ma[1], m_a_r=ma[2], sd_a_m=sa[0], sd_a_y=sa[1], sd_a_r=sa[2])
print(ex9_1_post, ex9_1_alpha, sep="\n")

# %% [markdown]
# ## 9.3.5.2 — Belgian import demand (`Ch9Imports/CVAR.PRG`)
#
# Five variables, m = log IM, y = log YY − log PD, f = log PMU − log PD,
# x = log EXR + f, d = log PD (81 quarters), where the program's `log` is
# GAUSS's base-10 logarithm (`ln` is the natural one): with log10 the moment
# matrices reproduce the printed W₀ and W₁; θ, α and the posterior do not
# depend on the base (all levels scale by the same factor); X holds a constant, three
# seasonal dummies and three lagged differences of each variable (19
# columns); rank 2, T = 77, l₁ = 28, l₀ = 25.5. The two cointegrating
# vectors are
#
# β₁ = (θ₁, θ₂, θ₃, −1, θ₄)',  β₂ = (−1, θ₅, θ₆, θ₇, θ₈)',
#
# and θ₂, θ₄, θ₅, θ₆ have normal priors with precision 100 centred at
# 0, 0, 1, 0 (the other θ flat).
#
# **A bug in the book's sampler.** The kernel `POST` used by the Gibbs
# sampler sets `beta[5,2]` twice (to θ₆, then θ₈) and never sets
# `beta[3,2]`, which stays 0; `LPOST` (the mode) is right. So in the book's
# Gibbs output θ₆ (γ_f) does not enter the likelihood: its posterior is its
# N(0, 0.1²) prior (book: mean 0.00023, sd 0.1026, conditional mean
# −3.5e−18), and β₂ has 0 in place of θ₆. The sampler here uses the
# intended kernel (that of `LPOST`), so the γ_f column differs from the
# book; the others are close.

# %%
im = read("imports")
pdl = np.log10(im.pdo)
lvi = pd.DataFrame({"m": np.log10(im.im), "y": np.log10(im.yy) - pdl,
                    "f": np.log10(im.pmu) - pdl})
lvi["x"] = np.log10(im.exr) + lvi["f"]
lvi["d"] = pdl
dli = lvi.diff()
Zi = lvi.shift(1).to_numpy()[4:]
Yi = dli.to_numpy()[4:]
lags = [dli[c].shift(k).to_numpy()[4:] for c in ["m", "y", "f", "x", "d"] for k in (1, 2, 3)]
Xi = np.column_stack([np.ones(77), im[["q1", "q2", "q3"]].to_numpy()[4:]] + lags)
Ti = len(Yi)
iw0, iw1, iw2, iymy = moments(Yi, Zi, Xi)
r = 2
il1 = (Ti - Xi.shape[1] - r) / 2
il0 = il1 - Yi.shape[1] / 2
ex9_2_w = scalars(**upper("w0", iw0), **upper("w1", iw1), l0=il0, l1=il1)
print(f"W0[1,1] = {iw0[0, 0]:.8f}, W1[1,1] = {iw1[0, 0]:.8f}, l0 = {il0}, l1 = {il1}"
      "  (book 0.52261435, 0.44414592, 25.5, 28)")

eteta = np.array([0, 0, 0, 0, 1, 0, 0, 0.0])
prec = np.array([0, 100, 0, 100, 100, 100, 0, 0.0])
tnames = ["beta_m", "beta_y", "beta_f", "beta_d", "gama_y", "gama_f", "gama_x", "gama_d"]


def beta_imports(t):
    """beta (5 x 2) from theta, for one theta (8,) or a stack (..., 8)."""
    t = np.asarray(t, float)
    B = np.zeros(t.shape[:-1] + (5, 2))
    B[..., 0, 0], B[..., 1, 0], B[..., 2, 0], B[..., 3, 0], B[..., 4, 0] = t[..., 0], t[..., 1], t[..., 2], -1, t[..., 3]
    B[..., 0, 1], B[..., 1, 1], B[..., 2, 1], B[..., 3, 1], B[..., 4, 1] = -1, t[..., 4], t[..., 5], t[..., 6], t[..., 7]
    return B


def det2(Q):
    return Q[..., 0, 0] * Q[..., 1, 1] - Q[..., 0, 1] * Q[..., 1, 0]


def lpost_imports(t):
    B = beta_imports(t)
    q0 = np.swapaxes(B, -1, -2) @ iw0 @ B
    q1 = np.swapaxes(B, -1, -2) @ iw1 @ B
    d = np.asarray(t) - eteta
    return il0 * np.log(det2(q0)) - il1 * np.log(det2(q1)) - 0.5 * np.sum(prec * d * d, axis=-1)


# %% [markdown]
# The posterior mode (book: 0.2073, 0.0042, 0.5736, 0.0202, 1.0187,
# −0.0253, −0.2333, 0.3687; s.e. 0.0996, 0.0937, 0.0591, 0.0696, 0.0587,
# 0.0939, 0.2286, 0.0930). The mode agrees with the book to all printed
# digits; the standard errors here (inverse of the exact-arithmetic Hessian,
# computed by central differences in Python and by Mata's `optimize()`)
# are up to 4 % larger than the book's, which come from GAUSS `maxlik`'s
# own numerical Hessian (for the money model the two agree).

# %%
teta_i = [0.22, 0.0, 0.61, -0.02, 1.06, -0.32, -0.32, 0.39]
# (steps 1e-3 * max(|theta|, 1e-3): with the default 1e-4 the steps for the
# near-zero theta_2 and theta_4 are too small for a stable second difference)
ex9_2_mode = ml_fit(lambda t: float(lpost_imports(t)), teta_i, tnames, nobs=Ti, rel=1e-3)
print(ex9_2_mode)

# %% [markdown]
# Johansen anchor: rank 2, three lagged differences (`lags(4)` in Stata),
# unrestricted constant, first without the seasonal dummies, then with
# them, as the book's model has them (`exog=` in `sp.vec`, `sindicators()`
# in Stata). Both normalise β to the identity in its first two rows.

# %%
jo2 = sp.vec(lvi, ["m", "y", "f", "x", "d"], lags=3, rank=2, trend="c")
print(jo2.beta, jo2.alpha, sep="\n")
vals = {}
for k, ce in enumerate(jo2.beta.columns, start=1):
    for v in ["f", "x", "d", "_cons"]:
        vals[f"b{k}_{v.strip('_')}"] = jo2.beta[ce][v]
    for v in jo2.alpha.index:
        vals[f"a{k}_{v}"] = jo2.alpha[ce][v]
ex9_2_joh = scalars(**vals)

# Stata: vec m y f x d, rank(2) lags(4) trend(constant) sindicators(q1 q2 q3)
lvq = lvi.assign(**{q: im[q].to_numpy() for q in ("q1", "q2", "q3")})
jo2s = sp.vec(lvq, ["m", "y", "f", "x", "d"], lags=3, rank=2, trend="c", exog=["q1", "q2", "q3"])
print(jo2s.beta, jo2s.alpha, sep="\n")
vals = {}
for k, ce in enumerate(jo2s.beta.columns, start=1):
    for v in ["f", "x", "d", "_cons"]:
        vals[f"b{k}_{v.strip('_')}"] = jo2s.beta[ce][v]
    for v in jo2s.alpha.index:
        vals[f"a{k}_{v}"] = jo2s.alpha[ce][v]
ex9_2_joh_s = scalars(ll=jo2s.log_likelihood, **vals)

# %% [markdown]
# **Tables 9.3 and 9.4: griddy-Gibbs.** As `CVAR.PRG`: 10,050 sweeps from
# the posterior mode, the first 50 dropped; each θᵢ is drawn from its
# conditional posterior tabulated on 33 points of the book's bounds
# (trapezoid cdf, linear interpolation); the conditional means of the
# sweeps give the Rao–Blackwell estimates ("ana" columns). The uniforms are
# NumPy's (`random_numbers("imports")`), read by Mata too. The α results
# (`CRES.PRG`) average E(α | β) over all 10,050 draws, as the program does.

# %%
teta_inf = np.array([-.20, -.35, .25, -.3, .75, -.4, -1.3, -.2])
teta_sup = np.array([.60, .35, .95, .3, 1.3, .4, .85, 1])
M = 33
step = (teta_sup - teta_inf) / (M - 1)
gr = teta_inf[None, :] + step[None, :] * np.arange(M)[:, None]
wtr = trapezoid(M)
Ui = random_numbers("imports")[[f"u{j}" for j in range(1, 9)]].to_numpy()
N, NDROP = 10050, 50
draws, cexp, cvar = np.empty((N, 8)), np.empty((N, 8)), np.empty((N, 8))
tc = ex9_2_mode.params.to_numpy().copy()
for j in range(N):
    for i in range(8):
        tt = np.repeat(tc[None, :], M, axis=0)
        tt[:, i] = gr[:, i]
        lk = lpost_imports(tt)
        pdf = np.exp(lk - lk.max())
        som = pdf + np.r_[0.0, pdf[:-1]]
        som[0] = 0.0
        cdf = 0.5 * step[i] * np.cumsum(som)
        intg = cdf[-1]
        pdf = pdf / intg
        cexp[j, i] = step[i] * np.sum(wtr * pdf * gr[:, i])
        cvar[j, i] = step[i] * np.sum(wtr * pdf * gr[:, i] ** 2) - cexp[j, i] ** 2
        u = Ui[j, i] * intg
        k = int(np.argmax(cdf > u))
        tc[i] = gr[k - 1, i] + (u - cdf[k - 1]) * step[i] / (cdf[k] - cdf[k - 1])
    draws[j] = tc
kept = draws[NDROP:]
pom, pos = kept.mean(axis=0), kept.std(axis=0, ddof=1)
pam = cexp[NDROP:].mean(axis=0)

# alpha (CRES.PRG), over all draws
B = beta_imports(draws)
q0 = np.swapaxes(B, -1, -2) @ iw0 @ B
q0i = np.linalg.inv(q0)
bw2 = np.swapaxes(B, -1, -2) @ iw2                     # (N, 2, 5)
ac = q0i @ bw2                                         # alpha' given beta
S = iymy[None] - np.swapaxes(bw2, -1, -2) @ ac         # (N, 5, 5)
dv = 2 * il0 - 1
va = np.einsum("nj,nk->njk", np.diagonal(S, axis1=1, axis2=2), np.diagonal(q0i, axis1=1, axis2=2)) / dv
ea = np.swapaxes(ac, 1, 2)                             # alpha (N, 5, 2)
ma = ea.mean(axis=0)
sa = np.sqrt(va.mean(axis=0) + ea.var(axis=0, ddof=1))
vnames = ["m", "y", "f", "x", "d"]
vals = {}
for i, nm in enumerate(tnames):
    vals[f"m_{nm}"], vals[f"sd_{nm}"], vals[f"rb_{nm}"] = pom[i], pos[i], pam[i]
for a, v in enumerate(vnames):
    for k in range(2):
        vals[f"ma_{v}{k + 1}"], vals[f"sa_{v}{k + 1}"] = ma[a, k], sa[a, k]
ex9_2_post = scalars(**vals)
book = [0.1989, 0.0141, 0.5755, 0.0061, 1.0219, 0.00023, -0.2551, 0.3950]
print(pd.DataFrame({"mean": pom, "sd": pos, "Rao-Blackwell": pam, "book mean": book}, index=tnames).round(4))
print(pd.DataFrame(ma, index=vnames, columns=["alpha1", "alpha2"]).round(4))
PARITY_NOTES["ex9_2_post"] = ("griddy-Gibbs with the same uniforms on both sides (NumPy draws read by Mata); "
                              "intended kernel, not the book's (whose gama_f is prior-only)")
