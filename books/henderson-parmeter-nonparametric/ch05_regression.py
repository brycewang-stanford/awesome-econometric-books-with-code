# %% [markdown]
# # Chapter 5 — Regression
#
# Henderson and Parmeter, *Applied Nonparametric Econometrics* (Cambridge,
# 2015), Chapter 5, re-run with StatsPAI. Stata reference:
# [`stata/ch05.do`](stata/ch05.do).
#
# Data: `hp.data`, complete cases (1,244 country-years); output y, physical
# capital k and human capital h, each divided by its mean.
#
# | Book (R, authors' code) | StatsPAI | Stata |
# |---|---|---|
# | `nls(y ~ a1*k^a2*h^a3)` (Cobb–Douglas) | `sp.nls("y ~ {a1}*k^{a2}*h^{a3}", start=...)` | `nl (y = {a1=0.1}*k^{a2=0.9}*h^{a3=0.1})` |
# | `cesEst("y", c("k","h"), vrs=TRUE)` (CES) | `sp.nls` with the CES function | `nl` with the CES function |
# | `lm(y ~ k + h + k² + h² + kh)` (generalised quadratic) | `sp.regress` | `regress` |
# | `lm(y ~ k + h + √(kh))` (generalised Leontief) | `sp.regress` | `regress` |
# | shares ∂ln y/∂ln k, ∂ln y/∂ln h and returns to scale: mean and quartiles | from the StatsPAI coefficients | from `e(b)` |
# | wild bootstrap of the shares, B = 399 | loop over `sp.nls` / `sp.regress` | loop over `nl` / `regress` on the same draws |
#
# **How these numbers compare with the book's.** The parametric fits are
# the book's. The bootstrap multipliers are drawn with NumPy and shared with
# Stata, so the bootstrap standard errors differ from the book's by
# bootstrap noise. (The authors' loop also skips the Cobb–Douglas refit in
# draw 140 and reuses draw 139's estimate; that quirk is not copied.)
#
# The CES surface is extremely flat: its least-squares minimum (SSR
# 588.469) is at δ = 1 − 2·10⁻⁸ and ρ ≈ 16.5, on the edge of the
# parameter space, where ρ is barely determined. From the book's start
# `sp.nls` gets close to that minimum (SSR 588.469, ρ = 16.47) and warns that
# it has not converged by R's criterion (relative offset 7·10⁻⁴). Stata's
# `nl`, written the same way, stops at a local minimum with ρ < 0
# (SSR 930.64), because its numerical derivatives fail so close to δ = 1.
# With δ = 1 − exp(−q) both reach the minimum (the do-file from 16 starting
# values), and those two fits are compared.
#
# **Not covered:** the nonparametric regressions of the chapter
# (local-constant, local-linear and local-quadratic least squares in two
# regressors, with LSCV and AICc bandwidths, their gradients, shares,
# returns to scale and bootstrap standard errors, Tables 5.4, 5.5 and 5.7)
# — StatsPAI has no kernel regression in several regressors (its
# `sp.lpoly` CV and AICc bandwidths are for one regressor); the counterfactual estimates (`*.counter`) for the
# same reason; the CES shares and their bootstrap (the CES fit is not
# stable, see below); the figures.
#
# Original code for this chapter: [`chapter5.replicate.R#L1-L235`](original/chapter5.replicate.R#L1-L235),
# [`sourcecode/chapter5.code.R`](original/sourcecode/chapter5.code.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from anp_data import read
from hpfit import Fit, mammen, save_derived, scalars, summary4, vec

hp = read("hp.data").dropna()
d = pd.DataFrame({c: hp[c].to_numpy(float) / hp[c].mean() for c in "ykh"})
d["k2"], d["h2"], d["kh"] = d["k"] ** 2, d["h"] ** 2, d["k"] * d["h"]
d["rkh"] = np.sqrt(d["k"] * d["h"])
k, h = d["k"].to_numpy(), d["h"].to_numpy()
n = len(d)
PARITY_NOTES = {
    "ex5_2_cd": "Stata settings: nl with eps(1e-12); the default command agrees to 1e-6",
}

# %% [markdown]
# ## Table 5.2 — Cobb–Douglas by nonlinear least squares
#
# Stata: `nl (y = {a1=0.1}*k^{a2=0.9}*h^{a3=0.1})`.

# %%
CD = "y ~ {a1}*k^{a2}*h^{a3}"
CD_START = {"a1": 0.1, "a2": 0.9, "a3": 0.1}
ex5_2_cd = sp.nls(CD, d, start=CD_START)
print(ex5_2_cd.summary())

# %% [markdown]
# ## Table 5.2 — CES with variable returns to scale
#
# y = γ (δ k^(−ρ) + (1 − δ) h^(−ρ))^(−ν/ρ), the parameterisation of
# `micEconCES::cesEst(vrs=TRUE)`. Stata: `nl` with the same function and
# start (γ, δ, ρ, ν) = (1, 0.5, 0.25, 1).
#
# The least-squares δ is within 2e-8 of its bound of 1, on a flat ridge, so
# the first fit warns that it stopped short of the minimum. Written with
# δ = 1 − exp(−q), which the do-file uses too, the same function has a
# regular minimum. The second fit starts at the first one; δ and its
# standard error follow by the delta method.

# %%
CES = "y ~ {g}*({dl}*k^(-{r})+(1-{dl})*h^(-{r}))^(-{nu}/{r})"
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    ces0 = sp.nls(CES, d, start={"g": 1, "dl": 0.5, "r": 0.25, "nu": 1})
print(ces0.summary())
print("warnings:", [str(w.message)[:120] for w in caught])
b0 = ces0.params
CESQ = "y ~ {g}*((1-exp(-{q}))*k^(-{r})+exp(-{q})*h^(-{r}))^(-{nu}/{r})"
cesq = sp.nls(CESQ, d, start={"g": b0["g"], "q": -np.log(1 - b0["dl"]), "r": b0["r"], "nu": b0["nu"]})
print(cesq.summary())
e_q = np.exp(-cesq.params["q"])
ex5_2_ces = Fit(pd.Series({"g": cesq.params["g"], "dl": 1 - e_q, "r": cesq.params["r"], "nu": cesq.params["nu"]}),
                pd.Series({"g": cesq.std_errors["g"], "dl": e_q * cesq.std_errors["q"],
                           "r": cesq.std_errors["r"], "nu": cesq.std_errors["nu"]}), nobs=n)
ex5_2_ces_ssr = float(cesq.diagnostics["Residual SS"])
print("residual sum of squares", ex5_2_ces_ssr)
PARITY_NOTES["ex5_2_ces"] = (
    "Stata settings: both programs with delta = 1 - exp(-q); written in delta, Stata's nl stops at a local minimum (SSR 930.64) "
    "and sp.nls on the flat ridge at rho = 16.470 instead of 16.464")

# %% [markdown]
# ## Table 5.2 — generalised quadratic and generalised Leontief by OLS
#
# Stata: `regress y k h k2 h2 kh` and `regress y k h rkh`.

# %%
ex5_2_gq = sp.regress("y ~ k + h + k2 + h2 + kh", data=d)
ex5_2_gl = sp.regress("y ~ k + h + rkh", data=d)
print(ex5_2_gq.summary())
print(ex5_2_gl.summary())


# %% [markdown]
# ## Table 5.2 — shares and returns to scale
#
# Each observation's output elasticities with respect to k and h and their
# sum, from the fitted coefficients (the authors' formulas); the table
# reports their mean and quartiles.

# %%
def shares_gq(b, fit):
    sk = (b["k"] + 2 * b["k2"] * k + b["kh"] * h) * (k / fit)
    sh = (b["h"] + 2 * b["h2"] * h + b["kh"] * k) * (h / fit)
    return sk, sh, sk + sh


def shares_gl(b, fit):
    sk = (b["k"] + b["rkh"] * np.sqrt(h) / (2 * np.sqrt(k))) * (k / fit)
    sh = (b["h"] + b["rkh"] * np.sqrt(k) / (2 * np.sqrt(h))) * (h / fit)
    return sk, sh, sk + sh


def table(sk, sh, rts):
    out = {}
    for name, v in (("k", sk), ("h", sh), ("rts", rts)):
        for stat, val in zip(("mean", "q1", "q2", "q3"), summary4(v)):
            out[f"{name}_{stat}"] = val
    return scalars(**out)


cd_b = ex5_2_cd.params
cd_rts = float(cd_b["a2"] + cd_b["a3"])
gq_s = shares_gq(ex5_2_gq.params, np.asarray(ex5_2_gq.fitted_values()))
gl_s = shares_gl(ex5_2_gl.params, np.asarray(ex5_2_gl.fitted_values()))
ex5_2_gq_shares = table(*gq_s)
ex5_2_gl_shares = table(*gl_s)
print("Cobb-Douglas: share k", round(cd_b["a2"], 4), "share h", round(cd_b["a3"], 4), "RTS", round(cd_rts, 4))
print(pd.DataFrame({"GQ": ex5_2_gq_shares.params, "GL": ex5_2_gl_shares.params}).round(4))

# %% [markdown]
# ## Table 5.2 — wild-bootstrap standard errors (B = 399)
#
# Residuals are multiplied by Mammen's two-point weights; each model is
# refitted to fitted + weighted residuals. For the Cobb–Douglas model the
# standard errors of the two shares and their sum; for GQ and GL the
# standard error of each observation's shares and returns to scale.

# %%
reps = 399
w = mammen(n, reps)
cd_fit, cd_e = np.asarray(ex5_2_cd.fitted_values()), np.asarray(ex5_2_cd.residuals())
gq_fit, gq_e = np.asarray(ex5_2_gq.fitted_values()), np.asarray(ex5_2_gq.residuals())
gl_fit, gl_e = np.asarray(ex5_2_gl.fitted_values()), np.asarray(ex5_2_gl.residuals())
cd_boot = np.empty((reps, 3))
gq_boot = np.empty((3, n, reps))
gl_boot = np.empty((3, n, reps))
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for b in range(reps):
        db = d.copy()
        db["y"] = cd_fit + w[:, b] * cd_e
        p = sp.nls(CD, db, start=CD_START).params
        cd_boot[b] = p["a2"], p["a3"], p["a2"] + p["a3"]
        db["y"] = gq_fit + w[:, b] * gq_e
        r = sp.regress("y ~ k + h + k2 + h2 + kh", data=db)
        gq_boot[:, :, b] = shares_gq(r.params, np.asarray(r.fitted_values()))
        db["y"] = gl_fit + w[:, b] * gl_e
        r = sp.regress("y ~ k + h + rkh", data=db)
        gl_boot[:, :, b] = shares_gl(r.params, np.asarray(r.fitted_values()))

cd_se = cd_boot.std(axis=0, ddof=1)
ex5_2_cd_boot = scalars(share_k=cd_se[0], share_h=cd_se[1], rts=cd_se[2])
gq_se = gq_boot.std(axis=2, ddof=1)
gl_se = gl_boot.std(axis=2, ddof=1)
ex5_2_gq_se_k, ex5_2_gq_se_h, ex5_2_gq_se_rts = (vec(v) for v in gq_se)
ex5_2_gl_se_k, ex5_2_gl_se_h, ex5_2_gl_se_rts = (vec(v) for v in gl_se)
print(ex5_2_cd_boot)


# the book's table shows the standard error at the observation whose
# estimate is closest to the mean and to each quartile
def table_se(est, se):
    rows = {}
    for name, v, s in zip(("k", "h", "rts"), est, se):
        for stat, target in zip(("mean", "q1", "q2", "q3"), summary4(v)):
            rows[f"{name}_{stat}"] = s[int(np.argmin(np.abs(target - v)))]
    return pd.Series(rows)


print(pd.DataFrame({"GQ": table_se(gq_s, gq_se), "GL": table_se(gl_s, gl_se)}).round(4))

# %%
save_derived("ch05_wild", pd.DataFrame(w, columns=[f"w{b + 1}" for b in range(reps)]))
