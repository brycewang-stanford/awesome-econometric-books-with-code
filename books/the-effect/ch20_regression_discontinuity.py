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
# # Chapter 20 — Regression Discontinuity
#
# Huntington-Klein, *The Effect*, Chapter 20, in StatsPAI: Uruguay's PANES
# transfers and support for the government (Manacorda, Miguel and Vigorito),
# and Fetter's GI-Bill mortgage study. [`stata/ch20.do`](stata/ch20.do) runs
# the chapter's Stata code; [`parity/PARITY.md`](parity/PARITY.md) compares.
#
# Original code for this chapter:
# [`RegressionDiscontinuity.do`](original/RegressionDiscontinuity.do),
# [`RegressionDiscontinuity.py`](original/RegressionDiscontinuity.py) and
# [`RegressionDiscontinuity.R`](original/RegressionDiscontinuity.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from effect_data import read_data
from fxfit import Fit, rd, dens

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
gt = read_data("gov_transfers")

# %% [markdown]
# ## 20.2 — Means within bins
#
# ```stata
# egen bins = cut(income_centered), at(-.02(`step').02)
# collapse (mean) support, by(bins)
# ```

# %%
edges = -0.02 + np.arange(31) * (0.02 / 15)
pos = np.searchsorted(edges, gt.income_centered, side="right") - 1
gt["bins"] = np.where((pos >= 0) & (pos < 30), pos, np.nan)
means = sp.collapse(gt.dropna(subset=["bins"]), {"support": "mean"}, by="bins")
for j, v in enumerate(means.support, start=1):
    globals()[f"ex20_1_bin{j}"] = float(v)
plt.figure(figsize=(6, 3.5))
plt.plot(edges[means.bins.astype(int)], means.support, marker="o")
plt.axvline(0, color="grey", ls="--")
plt.xlabel("centered income")
plt.ylabel("support")
plt.show()

# %% [markdown]
# ## 20.2.1 — Parametric, kernel-weighted and local-polynomial estimates
#
# ```stata
# reg support i.participation##c.income_centered##c.income_centered, robust
# g w = 1 - 100*abs(income_centered); replace w = 0 if w < 0
# reg support i.participation##c.income_centered [aw = w], robust
# rdrobust support income_centered, c(0)
# ```

# %%
q = gt.assign(i2=gt.income_centered ** 2)
q["p_x"] = q.participation * q.income_centered
q["p_x2"] = q.participation * q.i2
ex20_2_quad = sp.regress("support ~ participation + income_centered + p_x + i2 + p_x2", data=q, robust="hc1")
q["w"] = f32(1 - 100 * np.abs(q.income_centered))
q.loc[q.w < 0, "w"] = 0
ex20_3_kernel = sp.regress("support ~ participation + income_centered + p_x", data=q[q.w > 0], weights="w",
                           robust="hc1")
r = sp.rdrobust(gt, y="support", x="income_centered", c=0)
print(r.summary())
ex20_4_rdrobust = rd(r)
fig, ax = sp.rdplot(gt, y="support", x="income_centered", c=0)
plt.show()

# %% [markdown]
# ## 20.2.2 — Fuzzy regression discontinuity
#
# ```stata
# ivreghdfe home_ownership nonwhite qob_minus_kw ///
#     (vet_wwko interaction_vet = above interaction_above), absorb(bpl qob) robust
# ivregress 2sls ... i.bpl_num i.qob (...), robust
# rdrobust home_ownership qob_minus_kw, c(0) fuzzy(vet_wwko) covs(nonwhite bpl qob)
# ```
# The book's last command lists the string `bpl` as a covariate, which
# `rdrobust` cannot use (it stops with "no observations"); both programs use
# the numeric code of `bpl` (Stata's `encode`).

# %%
mg = read_data("mortgages")
mg["above"] = (mg.qob_minus_kw > 0).astype(float)
s = mg[mg.qob_minus_kw.abs() < 12].copy()
s["interaction_vet"] = f32(s.vet_wwko * s.qob_minus_kw)
s["interaction_above"] = f32(s.above * s.qob_minus_kw)
rhs = "nonwhite + qob_minus_kw + (vet_wwko + interaction_vet ~ above + interaction_above)"
iv_hd = sp.iv(f"home_ownership ~ {rhs}", data=s, absorb=["bpl", "qob"], robust="hc1")
print(iv_hd.summary())
names = ["nonwhite", "qob_minus_kw", "vet_wwko", "interaction_vet"]
order_hd = ["vet_wwko", "interaction_vet", "nonwhite", "qob_minus_kw"]       # ivreghdfe lists endogenous first
ex20_5_ivreghdfe = Fit(iv_hd.params[order_hd], iv_hd.std_errors[order_hd], nobs=int(iv_hd.nobs))
iv_d = sp.iv(f"home_ownership ~ C(bpl) + C(qob) + {rhs}", data=s, robust="hc1", small=False)
ex20_6_ivregress = Fit(iv_d.params[names], iv_d.std_errors[names], nobs=int(iv_d.nobs))

m2 = mg[mg.qob_minus_kw.abs() <= 12].copy()
m2["bpl_num"] = pd.Categorical(m2.bpl, categories=sorted(m2.bpl.unique())).codes + 1.0
fz = sp.rdrobust(m2, y="home_ownership", x="qob_minus_kw", c=0, fuzzy="vet_wwko",
                 covs=["nonwhite", "bpl_num", "qob"])
print(fz.summary())
ex20_7_fuzzy = rd(fz)

# %% [markdown]
# ## 20.2.4 — The density test
#
# ```stata
# rddensity income_centered, c(0)
# ```

# %%
gd = read_data("gov_transfers_density")
gd = gd[gd.income_centered.abs() < .02]
de = sp.rddensity(gd, x="income_centered", c=0)
print(de.summary())
ex20_8_density = dens(de)
