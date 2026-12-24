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

# The bandwidth conventions of rdrobust 11.1.1, the Stata reference run
# (StatsPAI's default is "4.0.0", whose bandwidths differ in the fifth digit).
RDV = "4.1.1"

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
r8 = sp.rdrobust(df, y="D", x="X1", rdrobust_version=RDV)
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
ex13_9 = rd(sp.rdrobust(df, y="Y", x="X1", rdrobust_version=RDV))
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
r10 = sp.rdrobust(df, y="Y", x="X1", fuzzy="D", rdrobust_version=RDV)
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
# The windows, their counts and the binomial tests are identical: the score
# has near-duplicate values (−0.04000061 and −0.04000000 are the same
# 0.01-step score with float noise), and `sp.rdwinselect`, like Stata's,
# takes whole runs of tied values. The balance p-values are not: each is the
# smallest of five randomization p-values. StatsPAI computes P(|T\*| ≥ |T|),
# rdlocrand's definition; Stata's `rdwinselect` reads `permute`'s two-sided
# p-value, which Stata 18 computes as 2·min(one-sided) (see
# [ch12](ch12_local_randomization.py)), and with binary and skewed covariates
# that is another number. The balance p-values and the recommended window are
# therefore compared with the authors' R package ([`r/ch13.R`](r/ch13.R)). R's
# `rdwinselect` (rdlocrand 2.0) splits the near-duplicate scores and forms
# other windows, so the R script runs `rdrandinf` in Stata's windows and then
# applies `rdwinselect`'s rule. It recommends 0.130, like the book.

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
# large-sample only. Stata's `rdrandinf` (and the Python `rdlocrand`) take
# its standard error from `ivregress 2sls ..., robust`, i.e. HC0; R's
# `rdlocrand` and StatsPAI's default use HC1. `vce="hc0"` gives Stata's.

# %%
ex13_12 = ri_mc("ex13_12", sp.rdrandinf(df, y="D", x="X1", wl=-W, wr=W, seed=666))
ex13_13 = ri_mc("ex13_13", sp.rdrandinf(df, y="Y", x="X1", wl=-W, wr=W, seed=666))
r14 = sp.rdrandinf(df, y="Y", x="X1", wl=-W, wr=W, fuzzy="D", fuzzy_stat="tsls", vce="hc0",
                   seed=666)
print(r14.summary())
ex13_14 = r14.estimate
ex13_14_asy = r14.model_info["pvalue_asymptotic"]
inwin = df[df.X1.abs() <= W]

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
ex13_16 = rd(sp.rdrobust(df, y="icfes_female", x="X1", bwselect="cerrd", rdrobust_version=RDV))
ex13_17 = ri_mc("ex13_17", sp.rdrandinf(df, y="icfes_female", x="X1", wl=-W, wr=W, seed=666))
rows = []
for y in covariates:
    r = sp.rdrobust(df, y=y, x="X1", bwselect="cerrd", rdrobust_version=RDV)
    globals()[f"sec13_4_tab_{y}"] = rd(r)
    tt = sp.ttest(inwin, y=y, by="T")
    globals()[f"sec13_5_tab_{y}_t"] = tt.statistic
    lr = sp.rdrandinf(df, y=y, x="X1", wl=-W, wr=W, seed=666)
    globals()[f"sec13_5_tab_{y}"] = ri_mc(f"sec13_5_tab_{y}", lr)
    rows.append({"covariate": y, "rdrobust estimate": r.model_info["conventional"]["estimate"],
                 "robust p": r.model_info["robust"]["pvalue"],
                 "diff. in means": lr.estimate, "randomization p": lr.pvalue})
print(pd.DataFrame(rows).round(3).to_string(index=False))

PARITY_REF = {k: "r" for k in [f"ex13_11_bal{j}" for j in range(1, 11)] + ["ex13_11_w"]}
PARITY_NOTES = {
    **{k: "R rdlocrand: Stata 18's permute returns 2·min(one-sided p), not rdlocrand's P(|T*| ≥ |T|)"
       for k in PARITY_REF},
    "ex13_11_w": "R rdlocrand's p-values with rdwinselect's rule; Stata's own p-values (2·min one-sided) "
                 "lead to 0.240, the book reports 0.130",
}
