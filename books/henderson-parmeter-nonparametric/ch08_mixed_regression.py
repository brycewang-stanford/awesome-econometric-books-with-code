# %% [markdown]
# # Chapter 8 — Regression with Discrete Covariates
#
# Henderson and Parmeter, *Applied Nonparametric Econometrics* (Cambridge,
# 2015), Chapter 8, re-run with StatsPAI. Stata reference:
# [`stata/ch08.do`](stata/ch08.do).
#
# Data: `hp.data`, complete cases; y, k and h divided by their means;
# region (7 unordered groups) and year (12 ordered periods) as discrete
# regressors.
#
# | Book (R, authors' code) | StatsPAI | Stata |
# |---|---|---|
# | `lm(y ~ k + h + k² + h² + kh + region and year dummies)` | `sp.regress` with the same dummies | `regress` |
# | shares and returns to scale (mean, quartiles) | from the StatsPAI coefficients | from `e(b)` |
# | wild bootstrap of the shares, B = 399 | loop over `sp.regress` | loop over `regress` on the same draws |
# | local-linear regression with Li–Racine kernels for the discrete regressors, LSCV bandwidths | no StatsPAI function | `npregress kernel` (not run) |
#
# The dummies are built as the authors build them (`d.r.2` … `d.r.7`,
# `d.y.2` … `d.y.12`) and named the same in Stata, so the terms are paired
# by name.
#
# **How these numbers compare with the book's.** The bootstrap multipliers
# are drawn with NumPy and shared with Stata, so the bootstrap standard
# errors differ from the book's by bootstrap noise.
#
# **Not covered:** the mixed-data local-linear regression of Table 8.4
# (gradients, shares, returns to scale, share of significant gradients) and
# its LSCV bandwidths: StatsPAI has no kernel regression in several
# regressors and no discrete (Aitchison–Aitken / Li–Racine) kernels.
#
# Original code for this chapter: [`chapter8.replicate.R#L1-L149`](original/chapter8.replicate.R#L1-L149)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from anp_data import read
from hpfit import mammen, save_derived, scalars, summary4, vec

hp = read("hp.data").dropna().reset_index(drop=True)
d = pd.DataFrame({c: hp[c].to_numpy(float) / hp[c].mean() for c in "ykh"})
d["k2"], d["h2"], d["kh"] = d["k"] ** 2, d["h"] ** 2, d["k"] * d["h"]
dummies = []
for r in range(2, 8):
    d[f"dr{r}"] = (hp["region"] == r).astype(float)
    dummies.append(f"dr{r}")
for j, yr in enumerate(range(1955, 2010, 5), start=2):
    d[f"dy{j}"] = (hp["year"] == yr).astype(float)
    dummies.append(f"dy{j}")
FORMULA = "y ~ k + h + k2 + h2 + kh + " + " + ".join(dummies)
k, h = d["k"].to_numpy(), d["h"].to_numpy()
n = len(d)

# %% [markdown]
# ## 8.1 — Generalised quadratic with region and year effects
#
# Stata: `regress y k h k2 h2 kh dr2-dr7 dy2-dy12`.

# %%
ex8_1_gq = sp.regress(FORMULA, data=d)
print(ex8_1_gq.summary())


def shares(b, fit):
    sk = (b["k"] + 2 * b["k2"] * k + b["kh"] * h) * (k / fit)
    sh = (b["h"] + 2 * b["h2"] * h + b["kh"] * k) * (h / fit)
    return sk, sh, sk + sh


fit = np.asarray(ex8_1_gq.fitted_values())
est = shares(ex8_1_gq.params, fit)
ex8_1_gq_shares = scalars(**{f"{nm}_{st}": v for nm, s in zip(("k", "h", "rts"), est)
                             for st, v in zip(("mean", "q1", "q2", "q3"), summary4(s))})
print(ex8_1_gq_shares.params.round(4))

# %% [markdown]
# ## 8.1 — Wild-bootstrap standard errors of the shares (B = 399)

# %%
reps = 399
w = mammen(n, reps)
e = np.asarray(ex8_1_gq.residuals())
boot = np.empty((3, n, reps))
for b in range(reps):
    db = d.copy()
    db["y"] = fit + w[:, b] * e
    r = sp.regress(FORMULA, data=db)
    boot[:, :, b] = shares(r.params, np.asarray(r.fitted_values()))
se = boot.std(axis=2, ddof=1)
ex8_1_gq_se_k, ex8_1_gq_se_h, ex8_1_gq_se_rts = (vec(v) for v in se)
print("median bootstrap s.e. (share k, share h, RTS):", np.round(np.median(se, axis=1), 4))

save_derived("ch08_wild", pd.DataFrame(w, columns=[f"w{b + 1}" for b in range(reps)]))
