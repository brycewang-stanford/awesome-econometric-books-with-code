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
# # Chapter 7 — Hypothesis Tests
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The authors' programs are `mma07p1mltests.do`, `mma07p2power.do`,
# `mma07p3montecarlo.do` and `mma07p4boot.do`; the Stata reference run is
# [`stata/ch07.do`](stata/ch07.do).
#
# The Monte Carlo study and the bootstrap draw random numbers. Stata's and
# NumPy's generators differ, so the draws are made once in `mma_sim.py`
# (fixed seeds) and both programs use them; the book's sample size (40) and
# numbers of replications (10,000 and 999) are kept.
#
# Original code for this chapter:
# [`mma07p1mltests.do`](original/mma07p1mltests.do),
# [`mma07p2power.do`](original/mma07p2power.do),
# [`mma07p3montecarlo.do`](original/mma07p3montecarlo.do) and
# [`mma07p4boot.do`](original/mma07p4boot.do)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from mma_data import read
from mma_sim import boot_counts, mc_draws, resample
from mmafit import scalars, stata_pctile

warnings.simplefilter("ignore")

# %% [markdown]
# ## 7.4 Table 7.1 — Wald, LR and LM tests in a Poisson regression
#
# $y \sim$ Poisson with mean $\exp(\beta_1 + \beta_2 x_2 + \beta_3 x_3 +
# \beta_4 x_4)$, 200 generated observations. The hypotheses are
# (A) $\beta_3 = 0$, (B) $\beta_3 = \beta_4 = 0$, (C) $\beta_3 = \beta_4$ and
# (D) $\beta_3/\beta_4 = 1$ (the same as C, written nonlinearly).

# %%
pt = read("mma07p1mltests.asc", names=["y", "x2", "x3", "x4"])
ex7_1_unrestricted = sp.poisson("y ~ x2 + x3 + x4", data=pt)
llu = ex7_1_unrestricted.model_info["ll"]

# Wald tests. Stata: test x3; test x3 x4; test x3 = x4; testnl _b[x3]/_b[x4] = 1
ex7_1_wald_A = sp.test(ex7_1_unrestricted, "x3 = 0")
ex7_1_wald_B = sp.test(ex7_1_unrestricted, ["x3 = 0", "x4 = 0"])
ex7_1_wald_C = sp.test(ex7_1_unrestricted, "x3 = x4")
d_ratio = sp.nlcom(ex7_1_unrestricted, "_b[x3]/_b[x4] - 1")
ex7_1_wald_D = (d_ratio["estimate"] / d_ratio["se"]) ** 2

# %%
pt["x3plusx4"] = pt.x3 + pt.x4
Z = np.column_stack([np.ones(len(pt)), pt.x2, pt.x3, pt.x4])


for h, rhs in [("A", "x2 + x4"), ("B", "x2"), ("C", "x2 + x3plusx4")]:
    m = sp.poisson(f"y ~ {rhs}", data=pt)
    globals()[f"ex7_1_restricted_{h}"] = m
    globals()[f"ex7_1_lr_{h}"] = -2 * (m.model_info["ll"] - llu)
    yhat = np.asarray(m.predict(pt))
    u = pt.y.to_numpy() - yhat
    # LM test, direct: g' (sum yhat z z')^-1 g with the score g = sum u z
    g = Z.T @ u
    Vb = (Z.T * yhat) @ Z
    globals()[f"ex7_1_lm_{h}"] = float(g @ np.linalg.solve(Vb, g))
    # LM test, auxiliary regression: N times the uncentered R2 of 1 on the scores
    aux = pd.DataFrame(Z * u[:, None], columns=["s1", "s2", "s3", "s4"]).assign(one=1.0)
    a = sp.regress("one ~ s1 + s2 + s3 + s4 - 1", data=aux)
    globals()[f"ex7_1_lmaux_{h}"] = len(aux) * (1 - np.sum(a.residuals() ** 2) / len(aux))

table71 = pd.DataFrame({
    "Wald": [ex7_1_wald_A["statistic"], ex7_1_wald_B["statistic"], ex7_1_wald_C["statistic"], ex7_1_wald_D],
    "LR": [ex7_1_lr_A, ex7_1_lr_B, ex7_1_lr_C, ex7_1_lr_C],
    "LM": [ex7_1_lm_A, ex7_1_lm_B, ex7_1_lm_C, ex7_1_lm_C],
    "LM*": [ex7_1_lmaux_A, ex7_1_lmaux_B, ex7_1_lmaux_C, ex7_1_lmaux_C]}, index=list("ABCD"))
print(table71.round(3))

# %% [markdown]
# ## 7.6.3 — power of a $\chi^2(1)$ test
#
# Power against noncentrality $\lambda$ is $1 - F_{\chi^2(1,\lambda)}(c_\alpha)$
# (`scipy.stats.ncx2`; Stata's `nchi2`).

# %%
for a in ["01", "05", "10"]:
    cv = stats.chi2.isf(int(a) / 100, 1)
    pw = {f"lam{l}": (stats.chi2.sf(cv, 1) if l == 0 else stats.ncx2.sf(cv, 1, l)) for l in (0, 5, 10, 20)}
    globals()[f"sec7_6_power_{a}"] = scalars(**pw)
    print(f"alpha = .{a}:", {k: round(v, 3) for k, v in pw.items()})

# %% [markdown]
# ## 7.7 — Monte Carlo study of the probit Wald test
#
# 10,000 samples of 40 observations: $x \sim N(0, 1)$,
# $y = 1(\beta_2 x + e > 0)$, $e \sim N(0, 1)$, with $\beta_2 = 1$ (the size
# of the Wald test of $\beta_2 = 1$) and $\beta_2 = 2$ (its power). A sample
# in which the probit fails (perfect prediction) gives missing statistics, as
# Stata's `simulate` records them.

# %%
mc = mc_draws("ch07_probit", 10000, 40, ["x", "e"], 10101)
X = mc.x.to_numpy().reshape(10000, 40)
E = mc.e.to_numpy().reshape(10000, 40)


def separated(y, x):
    """x predicts y perfectly: Stata's probit stops (r(2000)); sp.probit
    returns large finite estimates and reports convergence, so it is checked
    here."""
    if y.min() == y.max():
        return True
    return x[y == 0].max() < x[y == 1].min() or x[y == 1].max() < x[y == 0].min()


def probit_stats(y, x):
    if separated(y, x):
        return np.nan, np.nan
    m = sp.probit("y ~ x", data=pd.DataFrame({"y": y, "x": x}))
    if not m.model_info.get("converged", True):
        return np.nan, np.nan
    return m.params["x"], m.std_errors["x"]


res = np.full((10000, 5), np.nan)
for r in range(10000):
    y1 = (X[r] + E[r] > 0).astype(float)
    y2 = (2 * X[r] + E[r] > 0).astype(float)
    res[r, 0] = y1.mean()
    res[r, 1:3] = probit_stats(y1, X[r])
    res[r, 3:5] = probit_stats(y2, X[r])
sim = pd.DataFrame(res, columns=["ymean", "b2hat", "seb2hat", "b2hat2", "seb2hat2"])
sim["wald1"] = (sim.b2hat - 1) / sim.seb2hat
sim["wald2"] = (sim.b2hat2 - 1) / sim.seb2hat2
print(sim.describe().T.round(4))

# %%
avese = sim.seb2hat.mean()
nvalid = sim.seb2hat.notna().sum()
sec7_7_mc_b1 = scalars(ymean=sim.ymean.mean(), mean_b2hat=sim.b2hat.mean(), sd_b2hat=sim.b2hat.std(ddof=1),
                       mean_se=avese, n_valid=nvalid)
sec7_7_mc_wald_pct = scalars(p2_5=stata_pctile(sim.wald1, 2.5), p97_5=stata_pctile(sim.wald1, 97.5))
# (mma07p3montecarlo.do writes p(0.80,0.90,0.95,0.99), meaning the 80th ...
#  99th percentiles of |Wald|; both runs use p(80 90 95 99))
abswald1 = sim.wald1.abs()
sec7_7_mc_abswald_pct = scalars(**{f"p{p}": stata_pctile(abswald1, p) for p in (80, 90, 95, 99)})
size, power, asympt = {}, {}, {}
n2 = sim.wald2.notna().sum()
lam = 0.5 / avese ** 2
for a in ["01", "05", "10", "20"]:
    cv = stats.norm.isf(int(a) / 200)
    size[f"s{a}"] = (abswald1 > cv).sum() / nvalid
    power[f"p{a}"] = (sim.wald2.abs() > cv).sum() / n2
    asympt[f"p{a}"] = stats.ncx2.sf(stats.chi2.isf(int(a) / 100, 1), 1, lam)
sec7_7_mc_size = scalars(**size)
sec7_7_mc_power = scalars(**power, n_valid=n2)
sec7_7_mc_asympt_power = scalars(**asympt)
print(pd.DataFrame({"size": list(size.values()), "power": list(power.values()),
                    "asymptotic power": list(asympt.values())}, index=[0.01, 0.05, 0.10, 0.20]).round(4))

# %% [markdown]
# ## 7.8 — the bootstrap: probit, 40 observations, 999 resamples
#
# The bootstrap standard error of the probit slope, the percentile interval,
# and the percentile-t critical values of $(\hat\beta^* - \hat\beta)/s^*$ for
# the Wald test of $\beta_2 = 1$. The resamples are the shared draws of
# `mma_sim.py`.

# %%
bt = read("mma07p4boot.asc", names=["y", "x"])
sec7_8_probit = sp.probit("y ~ x", data=bt)
b2est, se2 = sec7_8_probit.params["x"], sec7_8_probit.std_errors["x"]
W = boot_counts("ch07_probit", len(bt), 999, 10105)
bs = np.array([probit_stats(*resample(bt, W[c])[["y", "x"]].to_numpy().T) for c in W.columns])
b, s = bs[:, 0], bs[:, 1]
sdb = np.nanstd(b, ddof=1)
sec7_8_boot = scalars(nvalid=np.isfinite(b).sum(), se_boot=sdb, wald_boot=(b2est - 1) / sdb)
sec7_8_boot_percentile_ci = scalars(lo=stata_pctile(b, 2.5), hi=stata_pctile(b, 97.5))
t = (b - b2est) / s
sec7_8_boot_t_crit = scalars(lo=stata_pctile(t, 2.5), hi=stata_pctile(t, 97.5), wald=(b2est - 1) / se2)
t0 = (b - b2est) / se2
sec7_8_boot_t0_crit = scalars(lo=stata_pctile(t0, 2.5), hi=stata_pctile(t0, 97.5))
print(f"probit slope {b2est:.4f}, se {se2:.4f}, bootstrap se {sdb:.4f}")
print("percentile-t critical values:", sec7_8_boot_t_crit.params.round(4).to_dict())
