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
# # Extensions, Section 3 — The Fuzzy RD Design
#
# Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression
# Discontinuity Designs: Extensions* (2024), Section 3, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch13.do`](stata/ch13.do) runs the authors' Stata code
# (`CIT_2024_CUP_fuzzy.do`); [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# Data: Londoño-Vélez, Rodríguez and Sánchez (2020), *AEJ: Economic Policy*.
# Colombia's *Ser Pilo Paga* program gave a college loan to students with a
# high-school exit score above a cutoff (and a low SISBEN wealth score).
# `X1` is the exit score centred at the cutoff, `T` eligibility, `D` receipt
# of the loan, `Y` enrolment in a high-quality college. Not every eligible
# student takes up the loan, so the design is fuzzy.
#
# The randomization p-values (`rdwinselect`, `rdrandinf` without `seed`, so
# Stata's default seed 666) are Monte Carlo numbers and get 🎲 in the parity
# report; see the note in [ch12](ch12_local_randomization.py).
#
# Original code for this chapter:
# [`CIT_2024_CUP_fuzzy.do`](original/CIT_2024_CUP/CIT_2024_CUP_fuzzy.do),
# [`CIT_2024_CUP_fuzzy.py`](original/CIT_2024_CUP/CIT_2024_CUP_fuzzy.py) and
# [`CIT_2024_CUP_fuzzy.R`](original/CIT_2024_CUP/CIT_2024_CUP_fuzzy.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from cit_data import read_data
from rdfit import dens, plot, rd, ri, summ, ws

df = read_data("fuzzy")
covariates = ["icfes_female", "icfes_age", "icfes_urm", "icfes_stratum", "icfes_famsize"]
W = 0.13000107  # the window the authors select with rdwinselect
R = 1000
PARITY_MC = {}


def ri_mc(name, res):
    globals()[f"{name}_rp"] = res.pvalue
    PARITY_MC[f"{name}_rp"] = R
    return ri(res)


sec13_0_tab = summ(df, ["X1", "T", "D", "Y"] + covariates)

# %% [markdown]
# ## Figure 8 and Snippet 8 — The first stage
#
# ```stata
# rdplot D X1
# rdrobust D X1
# ```

# %%
fig, ax = sp.rdplot(df, y="D", x="X1", x_label="Distance to SABER 11 cutoff",
                    y_label="Received the loan")
sec13_8_fig = plot(fig)
plt.show()
r8 = sp.rdrobust(df, y="D", x="X1")
print(r8.summary())
ex13_8 = rd(r8)

# %% [markdown]
# ## Snippet 9 and Figure 9 — The reduced form
#
# ```stata
# rdrobust Y X1
# rdplot Y X1, p(3)
# ```

# %%
ex13_9 = rd(sp.rdrobust(df, y="Y", x="X1"))
fig, ax = sp.rdplot(df, y="Y", x="X1", p=3, x_label="Distance to SABER 11 cutoff",
                    y_label="Enrolled in a high-quality college")
sec13_9_fig = plot(fig)
plt.show()

# %% [markdown]
# ## Snippet 10 — Fuzzy RD
#
# The ratio of the reduced-form jump to the first-stage jump, with the
# bandwidth chosen for the ratio:
# ```stata
# rdrobust Y X1, fuzzy(D)
# ```

# %%
r10 = sp.rdrobust(df, y="Y", x="X1", fuzzy="D")
print(r10.summary())
ex13_10 = rd(r10)

# %% [markdown]
# ## Snippet 11 — Window selection with covariates
#
# ```stata
# rdwinselect X1 $covariates
# ```
# Without `approx` the balance p-values are randomization p-values. The
# recommended window depends on where they first fall below 0.15, so it is
# a Monte Carlo result too: the book reports 0.130, this Stata run 0.240.
#
# **The windows themselves differ.** The score has near-duplicate values
# (−0.04000061 and −0.04000000 are the same 0.01-step score with float
# noise). rdlocrand (Stata, R and Python 3.0 alike) grows the window one
# group of tied values at a time, counting from the outer end of each group,
# so it overshoots by a group: its first window is 0.0400006 with 14
# observations on the left. `sp.rdwinselect` takes the smallest window with
# 10 observations on each side, 0.04 with 11. From there the two sequences
# part (StatsPAI's list does not contain the authors' 0.13000107), and so do
# the counts and binomial p-values.

# %%
w11 = sp.rdwinselect(df, x="X1", covs=covariates, seed=666)
print(w11.round(3).to_string())
print("recommended window:", w11.attrs["recommended_window"])
ex13_11 = ws(w11, approx=False)
for j, p in enumerate(w11.p_value, start=1):
    globals()[f"ex13_11_bal{j}"] = p
    PARITY_MC[f"ex13_11_bal{j}"] = R
rec = w11.attrs["recommended_window"]
ex13_11_w = float("nan") if rec is None else rec[1]

# %% [markdown]
# ## Snippets 12–14 — Local randomization in the window [−0.13, 0.13]
#
# ```stata
# rdrandinf D X1, wl(-0.13000107) wr(0.13000107)
# rdrandinf Y X1, wl(-0.13000107) wr(0.13000107)
# rdrandinf Y X1, wl(-0.13000107) wr(0.13000107) fuzzy(D tsls)
# ```
# With `fuzzy(D tsls)` the statistic is the 2SLS estimate and inference is
# large-sample only.

# %%
ex13_12 = ri_mc("ex13_12", sp.rdrandinf(df, y="D", x="X1", wl=-W, wr=W, seed=666))
ex13_13 = ri_mc("ex13_13", sp.rdrandinf(df, y="Y", x="X1", wl=-W, wr=W, seed=666))
r14 = sp.rdrandinf(df, y="Y", x="X1", wl=-W, wr=W, fuzzy="D", fuzzy_stat="tsls", seed=666)
print(r14.summary())
ex13_14 = r14.estimate
ex13_14_asy = r14.model_info["pvalue_asymptotic"]

# %% [markdown]
# The 2SLS estimate is identical; its large-sample p-value is not (StatsPAI
# 0.0384, Stata 0.0367). Stata's `rdrandinf` (and the Python `rdlocrand`)
# take the standard error from `ivregress 2sls ..., robust`, i.e. HC0; R's
# `rdlocrand` uses `sandwich::vcovHC(type = "HC1")`, and so does StatsPAI.
# `sp.iv` with HC0 gives Stata's number:

# %%
inwin = df[df.X1.abs() <= W]
iv0 = sp.iv("Y ~ 1 + (D ~ T)", data=inwin, robust="hc0")
from scipy import stats
print("2SLS with HC0: estimate", round(iv0.params["D"], 6), " se", round(iv0.std_errors["D"], 6),
      " p", round(2 * stats.norm.sf(abs(iv0.params["D"] / iv0.std_errors["D"])), 6))

# %% [markdown]
# ## Snippet 15 — Manipulation test
#
# The density test and a binomial test in the window:
# ```stata
# rddensity X1, bino_w(0.13000107) bino_nw(1)
# ```

# %%
d15 = sp.rddensity(df, x="X1", bino_w=W, bino_nw=1)
print(d15.summary())
ex13_15 = dens(d15)
ex13_15_bino = d15.model_info["binomial_tests"].pvalue.iloc[0]

# %% [markdown]
# ## Snippets 16–17, Tables 4–5 — Covariates
#
# ```stata
# rdrobust icfes_female X1, bwselect(cerrd)
# rdrandinf icfes_female X1, wl(-0.13000107) wr(0.13000107)
# foreach y of global covariates {
#     rdrobust `y' X, all bwselect(cerrd)
# }
# foreach y of global covariates {
#     ttest `y' if abs(X) <= `window', by(T)
#     rdrandinf `y' X, wl(-`window') wr(`window')
# }
# ```

# %%
ex13_16 = rd(sp.rdrobust(df, y="icfes_female", x="X1", bwselect="cerrd"))
ex13_17 = ri_mc("ex13_17", sp.rdrandinf(df, y="icfes_female", x="X1", wl=-W, wr=W, seed=666))
rows = []
for y in covariates:
    r = sp.rdrobust(df, y=y, x="X1", bwselect="cerrd")
    globals()[f"sec13_4_tab_{y}"] = rd(r)
    tt = sp.ttest(inwin, y=y, by="T")
    globals()[f"sec13_5_tab_{y}_t"] = tt.statistic
    lr = sp.rdrandinf(df, y=y, x="X1", wl=-W, wr=W, seed=666)
    globals()[f"sec13_5_tab_{y}"] = ri_mc(f"sec13_5_tab_{y}", lr)
    rows.append({"covariate": y, "rdrobust estimate": r.model_info["conventional"]["estimate"],
                 "robust p": r.model_info["robust"]["pvalue"],
                 "diff. in means": lr.estimate, "randomization p": lr.pvalue})
print(pd.DataFrame(rows).round(3).to_string(index=False))

PARITY_NOTES = {
    **{k: "mass points: StatsPAI equals rdrobust 2.0.0 to 1e-10; rdrobust 2.1.1 / Stata 11.1.1 select a slightly different bandwidth (stdvars now on by default; bwcheck floor and pilot padded by 1 + sqrt(eps))" for k in ("ex13_8", "ex13_16", "sec13_4_tab_icfes_female", "sec13_4_tab_icfes_stratum")},
    **{k: "window list: rdlocrand (Stata, R, Python 3.0) grows windows one group of tied scores at a time and overshoots by a group (first window 0.0400006, 14 obs left); sp.rdwinselect takes the smallest window with 10 obs per side (0.04, 11 obs), so the windows, counts and balance tests differ" for k in ["ex13_11", "ex13_11_w"] + [f"ex13_11_bal{j}" for j in range(1, 11)]},
    "ex13_14_asy": "2SLS standard error: Stata's rdrandinf (and Python rdlocrand) use HC0 "
                   "(ivregress, robust), R's rdlocrand and StatsPAI HC1; sp.iv(robust='hc0') "
                   "reproduces Stata's p = 0.036737",
}
