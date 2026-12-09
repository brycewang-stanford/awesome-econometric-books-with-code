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
# # Extensions, Section 2 — The Local Randomization Approach to RD Analysis
#
# Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression
# Discontinuity Designs: Extensions* (Cambridge Elements, 2024), Section 2,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch12.do`](stata/ch12.do) runs the authors' Stata code
# (`CIT_2024_CUP_locrand.do`); [`parity/PARITY.md`](parity/PARITY.md)
# compares the two. (The chapter files of the *Extensions* volume are
# numbered 12–16: Section *k* is `ch1k`.)
#
# Data: the U.S. Senate elections of Cattaneo, Frandsen and Titiunik (2015).
#
# **Randomization p-values.** `rdrandinf` and `rdwinselect` compute
# permutation p-values from 1,000 random re-assignments of treatment. Stata
# and NumPy draw different random numbers, so these p-values (and the
# Fisherian confidence intervals built from them) agree only up to Monte
# Carlo error; the parity report marks them 🎲 when they are within three
# Monte Carlo standard errors. Everything else (the observed statistics,
# the large-sample p-values, the window counts, binomial tests, window
# selection with `approx`) is deterministic and compared exactly.
#
# Original code for this chapter:
# [`CIT_2024_CUP_locrand.do`](original/CIT_2024_CUP/CIT_2024_CUP_locrand.do),
# [`CIT_2024_CUP_locrand.py`](original/CIT_2024_CUP/CIT_2024_CUP_locrand.py)
# and [`CIT_2024_CUP_locrand.R`](original/CIT_2024_CUP/CIT_2024_CUP_locrand.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from cit_data import read_data
from rdfit import plot, rd, ri, summ, ws

# The bandwidth conventions of rdrobust 11.1.1, the Stata reference run
# (StatsPAI's default is "4.0.0", whose bandwidths differ in the fifth digit).
RDV = "4.1.1"

df = read_data("locrand")
covs = ["presdemvoteshlag1", "demvoteshlag1", "demvoteshlag2", "demwinprv1",
        "demwinprv2", "dmidterm", "dpresdem", "dopen"]
R = 1000  # permutations, as rdrandinf's reps(1000)
PARITY_MC = {}


def ri_mc(name, res):
    """Keep a randomization p-value for the Monte Carlo comparison."""
    globals()[f"{name}_rp"] = res.pvalue
    PARITY_MC[f"{name}_rp"] = R
    return ri(res)


# %% [markdown]
# ## Descriptive statistics and Figure 4
#
# ```stata
# foreach x of global vars { summarize `x', detail }
# rdplot Y X, p(3)
# ```

# %%
sec12_0_tab = summ(df, ["X", "Y", "T"] + covs)
fig, ax = sp.rdplot(df, y="Y", x="X", p=3, x_label="Score", y_label="Outcome")
sec12_4_fig = plot(fig)
plt.show()

# %% [markdown]
# ## Snippet 1 — The continuity-based estimate, for comparison
#
# ```stata
# rdrobust Y X, kernel(triangular) p(1) bwselect(mserd)
# ```

# %%
r1 = sp.rdrobust(df, y="Y", x="X", kernel="triangular", p=1, bwselect="mserd", rdrobust_version=RDV)
print(r1.summary())
ex12_1 = rd(r1)

# %% [markdown]
# ## Snippets 2–4 — Randomization inference in the window [−2.5, 2.5]
#
# ```stata
# rdrandinf Y X, wl(-2.5) wr(2.5) seed(50)
# gen bern_prob = 1/2 if abs(X) <= 2.5
# rdrandinf Y X, wl(-2.5) wr(2.5) seed(50) bernoulli(bern_prob)
# rdrandinf Y X, wl(-2.5) wr(2.5) seed(50) ci(0.05 -20(0.10)20)
# ```
# Snippet 3 re-randomizes each unit independently with probability 1/2
# (Bernoulli) instead of keeping the numbers of treated and controls fixed.

# %%
r2 = sp.rdrandinf(df, y="Y", x="X", wl=-2.5, wr=2.5, seed=50)
print(r2.summary())
ex12_2 = ri_mc("ex12_2", r2)

df["bern_prob"] = np.where(df.X.abs() <= 2.5, 0.5, np.nan)
r3 = sp.rdrandinf(df, y="Y", x="X", wl=-2.5, wr=2.5, seed=50, bernoulli="bern_prob")
ex12_3 = ri_mc("ex12_3", r3)

grid = np.round(np.arange(-20, 20.0001, 0.1), 10)
r4 = sp.rdrandinf(df, y="Y", x="X", wl=-2.5, wr=2.5, seed=50, ci=grid)
print("95% Fisherian confidence interval:", r4.ci)
ex12_4 = ri_mc("ex12_4", r4)
ex12_4_ci_lb, ex12_4_ci_ub = r4.ci
PARITY_MC.update({"ex12_4_ci_lb": ("grid", 0.1), "ex12_4_ci_ub": ("grid", 0.1)})

# %% [markdown]
# ## Snippet 5 and Figure 6 — Window selection
#
# The window grows by two observations on each side (`wobs(2)`) until a
# covariate's balance test rejects at 15%; `approx` uses large-sample
# p-values, so these numbers are deterministic:
# ```stata
# rdwinselect X $covs, seed(50) wobs(2) approx
# rdwinselect X $covs, seed(50) wobs(2) nwindows(200) plot approx
# ```

# %%
w5 = sp.rdwinselect(df, x="X", covs=covs, seed=50, wobs=2, approx=True)
print(w5.round(3).to_string())
print("recommended window:", w5.attrs["recommended_window"], "with", w5.attrs["recommended_n"], "observations")
ex12_5 = ws(w5, approx=True)
ex12_5_w = w5.attrs["recommended_window"][1]

w6 = sp.rdwinselect(df, x="X", covs=covs, seed=50, wobs=2, nwindows=200, approx=True)
sec12_6_fig = ws(w6, approx=True)
fig, ax = plt.subplots(figsize=(8, 4.5))
ax.scatter(w6.window_right, w6.p_value, s=10)
ax.axhline(0.15, ls="--", color="gray")
ax.set(xlabel="window length / 2", ylabel="minimum p-value across all covariates")
plt.show()

# %% [markdown]
# ## Snippet 6 — Inference in the selected window [−0.7652, 0.7652]
#
# ```stata
# rdrandinf Y X, wl(-0.7652) wr(0.7652) seed(50) ci(0.05 -20(0.10)20) d(7.414)
# ```
# `d(7.414)` asks for the large-sample power against an effect of 7.414.

# %%
r6 = sp.rdrandinf(df, y="Y", x="X", wl=-0.7652, wr=0.7652, seed=50, ci=grid, d=7.414)
print(r6.summary())
print("power against d = 7.414:", round(r6.model_info["power"], 3))
ex12_6 = ri_mc("ex12_6", r6)
ex12_6_ci_lb, ex12_6_ci_ub = r6.ci
PARITY_MC.update({"ex12_6_ci_lb": ("grid", 0.1), "ex12_6_ci_ub": ("grid", 0.1)})

ex12_6_cov = ri_mc("ex12_6_cov", sp.rdrandinf(df, y="presdemvoteshlag1", x="X",
                                               wl=-0.7652, wr=0.7652, seed=50))

# %% [markdown]
# ## Table 2 — Falsification: the covariates in the selected window
#
# ```stata
# foreach y of global covs {
#     ttest `y' if abs(X) <= `window', by(T)
#     rdrandinf `y' X, wl(-`window') wr(`window') seed(50)
# }
# ```

# %%
win = df[df.X.abs() <= 0.7652]
rows = []
for y in covs:
    tt = sp.ttest(win, y=y, by="T")
    globals()[f"sec12_2_tab_{y}_t"] = tt.statistic
    r = sp.rdrandinf(df, y=y, x="X", wl=-0.7652, wr=0.7652, seed=50)
    globals()[f"sec12_2_tab_{y}"] = ri_mc(f"sec12_2_tab_{y}", r)
    rows.append({"covariate": y, "mean control": r.model_info["mean_left"],
                 "mean treated": r.model_info["mean_right"], "t-test p": tt.pvalue,
                 "randomization p": r.pvalue, "N": r.model_info["n_left"] + r.model_info["n_right"]})
print(pd.DataFrame(rows).round(3).to_string(index=False))

# %% [markdown]
# **Why three randomization p-values differ from Stata's.** For
# `demwinprv1`, `demwinprv2` and `dopen` (dummies, so the permutation
# distribution of the difference in means is lumpy and skewed with 15
# controls and 25 treated), Stata reports 0.466, 0.950 and 0.242 and
# StatsPAI 0.341, 1.000 and 0.129. rdlocrand defines the two-sided
# p-value as the share of permutations with |T\*| ≥ |T|, and so does
# StatsPAI. Stata 18's `permute` (version 3.2.0, January 2023), which
# `rdrandinf` calls, no longer returns that number: its two-sided p-value is
# min(1, 2 · min(lower, upper one-sided p)), and `rdrandinf` falls back to it.
# With 200,000 permutations the |T\*| ≥ |T| p-values are 0.336, 1.000 and
# 0.149; the doubled one-sided ones are 0.456, 0.993 and 0.234. Stata's
# numbers are the second kind, StatsPAI's the first. For continuous
# covariates the two definitions nearly coincide.

# %%
_why = ("Stata 18 permute (3.2.0) reports min(1, 2·min one-sided p), not rdlocrand's "
        "P(|T*| ≥ |T|); with 200,000 permutations P(|T*| ≥ |T|) = {} and the doubled "
        "one-sided p = {}: StatsPAI matches the first, Stata the second")
PARITY_NOTES = {
    "sec12_2_tab_demwinprv1_rp": _why.format("0.336", "0.456"),
    "sec12_2_tab_demwinprv2_rp": _why.format("1.000", "0.993"),
    "sec12_2_tab_dopen_rp": _why.format("0.149", "0.234"),
}

# %% [markdown]
# ## Density and binomial tests, placebo cutoff at 1 (not reported)
#
# ```stata
# rdwinselect X, wmin(0.7652) nwindows(1)
# bitesti 41 25 1/2
# rdrandinf Y X, c(1) wl(0.2348) wr(1.7652) seed(50)
# ```

# %%
ex12_6_dens = ws(sp.rdwinselect(df, x="X", wmin=0.7652, nwindows=1, seed=666), approx=False)
ex12_6_bin = sp.bitest(n=41, successes=25, p=0.5).pvalue
ex12_6_pl1 = ri_mc("ex12_6_pl1", sp.rdrandinf(df, y="Y", x="X", c=1, wl=0.2348, wr=1.7652, seed=50))

# %% [markdown]
# ## Table 3 — Placebo cutoffs at −1 and 1
#
# ```stata
# foreach c in -1 1 {
#     sum Y if X < `c' & X >= `c' - `window'
#     sum Y if X >= `c' & X < `c' + `window'
#     rdrandinf Y X, c(`c') wl(`left') wr(`right') seed(50)
# }
# ```

# %%
for c in (-1, 1):
    nm = "m1" if c < 0 else "1"
    globals()[f"sec12_3_tab_c{nm}_ml"] = df.Y[(df.X < c) & (df.X >= c - 0.7652)].mean()
    globals()[f"sec12_3_tab_c{nm}_mr"] = df.Y[(df.X >= c) & (df.X < c + 0.7652)].mean()
    r = sp.rdrandinf(df, y="Y", x="X", c=c, wl=c - 0.7652, wr=c + 0.7652, seed=50)
    globals()[f"sec12_3_tab_c{nm}"] = ri_mc(f"sec12_3_tab_c{nm}", r)
    print(f"cutoff {c}: difference in means {r.estimate:.3f}, randomization p {r.pvalue:.3f}")

# %% [markdown]
# ## Snippet 7 — Sensitivity to the window
#
# ```stata
# rdrandinf Y X, wl(-0.6934) wr(0.6934) seed(50)
# ```

# %%
r7 = sp.rdrandinf(df, y="Y", x="X", wl=-0.6934, wr=0.6934, seed=50)
print(r7.summary())
ex12_7 = ri_mc("ex12_7", r7)
