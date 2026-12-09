# %% [markdown]
# # Chapter 24 — Application of the instrumental variable method: fuzzy RD
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 24, redone
# with StatsPAI. The book's R code is
# [`original/chapter24.R`](original/chapter24.R); the Stata reference run is
# [`stata/ch24.do`](stata/ch24.do).
#
# In a fuzzy regression discontinuity the cutoff changes the probability of
# treatment, not the treatment itself: crossing it is an instrument. Within
# a window |X| ≤ h the book fits 2SLS with separate slopes on the two sides
# (`left` = min(X, 0), `right` = max(X, 0)) and HC2 standard errors (`hccm`
# on the second stage with the residuals Y − (1, D, left, right) β̂, which is
# `sp.ivreg(robust="hc2")`), then `rdrobust(fuzzy = )`.

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dn_data import data
from dnfit import scalars, vector

warnings.filterwarnings("ignore")


def frd_by_h(df, y, d, z, run, hs):
    rows = []
    for h in hs:
        sub = df[df[run].abs() <= h]
        f = sp.ivreg(f"{y} ~ left + right + ({d} ~ {z})", data=sub, robust="hc2")
        rows.append((f.params[d], f.std_errors[d], len(sub)))
    out = pd.DataFrame(rows, index=hs, columns=["est", "se", "n"])
    out["l.ci95"], out["u.ci95"] = out.est - 1.96 * out.se, out.est + 1.96 * out.se
    return out


def plot_frd(out, xlab):
    fig, axes = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
    axes[0].fill_between(out.index, out["l.ci95"], out["u.ci95"], color="grey", alpha=.4)
    axes[0].plot(out.index, out.est, "k")
    axes[0].axhline(0, ls="--", alpha=.5)
    axes[0].set_ylabel("estimate")
    axes[1].plot(out.index, out.n, "k")
    axes[1].set(xlabel=xlab, ylabel="sample size")
    plt.show()


def rd_fuzzy(df, y, x, d):
    # rdrobust_version="4.1.1": the conventions of Stata's rdrobust 11.1.1;
    # the book's R rdrobust 4.0.0 (StatsPAI's default) is printed for reference
    r = sp.rdrobust(df, y, x, fuzzy=d, rdrobust_version="4.1.1")
    c, b = r.detail.iloc[0], r.detail.iloc[1]
    print(r.detail[["method", "estimate", "se"]])
    r0 = sp.rdrobust(df, y, x, fuzzy=d)
    print("rdrobust 4.0.0 (the book's): h =", r0.model_info["bandwidth_h"])
    print(r0.detail[["method", "estimate", "se"]])
    return scalars(est=c["estimate"], est_bc=b["estimate"], se=c["se"], se_robust=b["se"],
                   h=r.model_info["bandwidth_h"])


# %% [markdown]
# ## 24.3.1 Roads in rural India (Asher and Novosad)
#
# Z = `t` (population above the cutoff), D = `r2012` (road built by 2012),
# Y = the occupation index; the running variable is `left + right`.
#
# Stata: 2SLS with HC2 in Mata over h = 10, …, 80; `rdrobust y runv, fuzzy(r2012)`

# %%
road = data("indianroad")
print(pd.crosstab(road.t, road.r2012))
road["runv"] = road["left"] + road["right"]
india = frd_by_h(road, "occupation_index_andrsn", "r2012", "t", "runv", np.arange(10, 81))
sec24_3_india_est = vector("h", india.est)
sec24_3_india_se = vector("h", india.se)
plot_frd(india, "bandwidth h")
sec24_3_india_rdrobust = rd_fuzzy(road, "occupation_index_andrsn", "runv", "r2012")

# %% [markdown]
# ## 24.3.2 Italian university grants
#
# Z: the family income measure below the eligibility cutoff, D: the grant,
# Y: the outcome; running variable `rv0`.

# %%
italy = data("italy")
italy["left"] = italy["rv0"].clip(upper=0)
italy["right"] = italy["rv0"].clip(lower=0)
it = frd_by_h(italy, "outcome", "D", "Z", "rv0", np.round(np.arange(0.1, 1 + 1e-9, 0.01), 2))
sec24_3_italy_est = vector("h", it.est)
sec24_3_italy_se = vector("h", it.se)
plot_frd(it, "bandwidth h")
sec24_3_italy_rdrobust = rd_fuzzy(italy, "outcome", "rv0", "D")

# %% [markdown]
# With `rdrobust_version="4.1.1"`, `sp.rdrobust` follows Stata's `rdrobust`
# 11.1.1. R's `rdrobust` 4.0.0, the book's, selects a slightly different
# bandwidth on the Italian data (h = 0.280772 against 0.280790), so the
# book's estimates differ from Stata's in the fifth digit; StatsPAI's
# default (`"4.0.0"`) reproduces the book's to 1e-9.
