# %% [markdown]
# # Chapter 8 — Unification of the Fisherian and Neymanian inferences in randomized experiments
#
# The book's R code is [`original/chapter08.R`](original/chapter08.R); the
# Stata reference run is [`stata/ch08.do`](stata/ch08.do).
#
# Section 8.3's simulation of type I errors (500 data sets × 500
# permutations × 12 regressions, drawn as a histogram only) is not
# reproduced; its building blocks are the same studentized statistics used
# in Section 8.5 below.

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm

from dn_data import data
from dnfit import scalars

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 8.5 Chong et al. (2016): FRT with studentized statistics, stratum by stratum
#
# In each of the five class levels: Neyman's difference in means and Lin's
# estimator (anaemia at baseline as the covariate), both with HC2 standard
# errors, their normal p-values, and the FRT p-values of the two
# studentized statistics over 50,000 permutations. Stata permutes with its
# own random numbers, so the FRT p-values agree up to Monte Carlo error (🎲);
# everything else is exact.
#
# Stata: `regress y z, vce(hc2)` · `regress y z cx c.z#c.cx, vce(hc2)`

# %%
chong = data("chong")
use = ["treatment", "gradesq34", "class_level", "anemic_base_re"]
soccer = chong.loc[chong.treatment != "Physician", use].copy()
soccer["z"] = (soccer.treatment == "Soccer Player").astype(float)
physician = chong.loc[chong.treatment != "Soccer Player", use].copy()
physician["z"] = (physician.treatment == "Physician").astype(float)
for d in (soccer, physician):
    d["y"] = d["gradesq34"].astype(float)
    d["x"] = (d["anemic_base_re"] == "Yes").astype(float)


def cre_stat(d: pd.DataFrame):
    """Neyman and Lin estimates with HC2 standard errors (sp.regress / sp.lm_lin)."""
    ney = sp.regress("y ~ z", data=d, robust="hc2")
    lin = sp.lm_lin(d, "y", "z", ["x"], vce="hc2")
    return np.array([ney.params["z"], ney.std_errors["z"], lin.estimate, lin.se, len(d)])


def _hc2(D, y):
    """Coefficient of column 1 and its HC2 variance, for a batch of designs D (r, n, k)."""
    XtXi = np.linalg.inv(np.einsum("rni,rnj->rij", D, D))
    b = np.einsum("rij,rnj,n->ri", XtXi, D, y)
    e = y - np.einsum("rni,ri->rn", D, b)
    h = np.einsum("rni,rij,rnj->rn", D, XtXi, D)
    V = XtXi @ np.einsum("rni,rn,rnj->rij", D, e ** 2 / (1 - h), D) @ XtXi
    return b[:, 1], V[:, 1, 1]


def lin_batch(Z, y, x):
    """Lin's estimate and HC2 variance for every row of Z. When x is constant
    within one arm the interaction is collinear; like R's lm, which drops
    the aliased column, the fit is then y ~ z + x."""
    xs = (x - x.mean()) / x.std(ddof=1)
    X = np.broadcast_to(xs, Z.shape)
    full = np.stack([np.ones_like(Z), Z, X, Z * X], axis=2)
    sd1 = np.array([np.ptp(xs[z == 1]) for z in Z])
    sd0 = np.array([np.ptp(xs[z == 0]) for z in Z])
    alias = (sd1 == 0) | (sd0 == 0)
    b = np.empty(len(Z)); v = np.empty(len(Z))
    if (~alias).any():
        b[~alias], v[~alias] = _hc2(full[~alias], y)
    if alias.any():
        b[alias], v[alias] = _hc2(full[alias][:, :, :3], y)
    return b, v


def t_stats(Z, y, x):
    """The two HC2 t statistics for every row of the assignment matrix Z (closed form)."""
    n = len(y)
    n1 = Z.sum(1)
    n0 = n - n1
    m1 = Z @ y / n1
    m0 = (1 - Z) @ y / n0
    v1 = (Z * (y - m1[:, None]) ** 2).sum(1) / (n1 - 1)
    v0 = ((1 - Z) * (y - m0[:, None]) ** 2).sum(1) / (n0 - 1)
    tn = (m1 - m0) / np.sqrt(v1 / n1 + v0 / n0)
    b, v = lin_batch(Z, y, x)
    return tn, b / np.sqrt(v)


rng = np.random.default_rng(8)
MC = 50_000


def frt_table(d: pd.DataFrame):
    est = cre_stat(d)
    y, x, z = d["y"].to_numpy(), d["x"].to_numpy(), d["z"].to_numpy()
    Z = np.array([rng.permutation(z) for _ in range(MC)])
    tn, tl = t_stats(Z, y, x)
    t_obs = est[0] / est[1], est[2] / est[3]
    return est, [np.nanmean(np.abs(tn) >= abs(t_obs[0]) - 1e-10), np.nanmean(np.abs(tl) >= abs(t_obs[1]) - 1e-10)], (tn, tl)


results = {}
for lab, d in (("soccer", soccer), ("physician", physician)):
    for k in range(1, 6):
        est, p_frt, _ = frt_table(d[d.class_level == k])
        tn, tl = est[0] / est[1], est[2] / est[3]
        results[(lab, k)] = dict(est_n=est[0], se_n=est[1], p_n=2 * norm.sf(abs(tn)),
                                 est_l=est[2], se_l=est[3], p_l=2 * norm.sf(abs(tl)),
                                 frt_n=p_frt[0], frt_l=p_frt[1])
table = pd.DataFrame(results).T
print(table.round(3))
for (lab, k), r in results.items():
    globals()[f"sec8_5_{lab}{k}"] = scalars(**{c: r[c] for c in ("est_n", "se_n", "p_n", "est_l", "se_l", "p_l")})
    globals()[f"sec8_5_{lab}{k}_frt_n"] = float(r["frt_n"])
    globals()[f"sec8_5_{lab}{k}_frt_l"] = float(r["frt_l"])

# %% [markdown]
# ## 8.5 The pooled analysis of the stratified experiment
#
# The stratum estimates are combined with weights n_k/n; the FRT permutes
# within class levels.

# %%


def sre(d: pd.DataFrame):
    blocks = [d[d.class_level == k] for k in range(1, 6)]
    S = np.array([cre_stat(b) for b in blocks])
    n = S[:, 4].sum()
    tau_n = (S[:, 0] * S[:, 4]).sum() / n
    se_n = np.sqrt((S[:, 1] ** 2 * S[:, 4] ** 2).sum()) / n
    tau_l = (S[:, 2] * S[:, 4]).sum() / n
    se_l = np.sqrt((S[:, 3] ** 2 * S[:, 4] ** 2).sum()) / n
    # FRT: permute within blocks, combine the blocks' statistics the same way
    num_n = np.zeros(MC); var_n = np.zeros(MC); num_l = np.zeros(MC); var_l = np.zeros(MC)
    for b in blocks:
        y, x, z = b["y"].to_numpy(), b["x"].to_numpy(), b["z"].to_numpy()
        Z = np.array([rng.permutation(z) for _ in range(MC)])
        nk = len(z); n1 = Z.sum(1); n0 = nk - n1
        m1 = Z @ y / n1; m0 = (1 - Z) @ y / n0
        v1 = (Z * (y - m1[:, None]) ** 2).sum(1) / (n1 - 1)
        v0 = ((1 - Z) * (y - m0[:, None]) ** 2).sum(1) / (n0 - 1)
        num_n += (m1 - m0) * nk; var_n += (v1 / n1 + v0 / n0) * nk ** 2
        bl, vl = lin_batch(Z, y, x)
        num_l += bl * nk; var_l += vl * nk ** 2
    Tn = num_n / np.sqrt(var_n); Tl = num_l / np.sqrt(var_l)
    out = dict(est_n=tau_n, se_n=se_n, p_n=2 * norm.sf(abs(tau_n / se_n)),
               est_l=tau_l, se_l=se_l, p_l=2 * norm.sf(abs(tau_l / se_l)))
    return out, np.nanmean(np.abs(Tn) >= abs(tau_n / se_n) - 1e-10), np.nanmean(np.abs(Tl) >= abs(tau_l / se_l) - 1e-10)


for lab, d in (("soccer", soccer), ("physician", physician)):
    out, pn, pl = sre(d)
    print(lab, {k: round(v, 3) for k, v in out.items()}, round(pn, 3), round(pl, 3))
    globals()[f"sec8_5_{lab}_sre"] = scalars(**out)
    globals()[f"sec8_5_{lab}_sre_frt_n"] = float(pn)
    globals()[f"sec8_5_{lab}_sre_frt_l"] = float(pl)

PARITY_MC = {k: MC for k in list(globals()) if k.startswith("sec8_5_") and "_frt_" in k}
