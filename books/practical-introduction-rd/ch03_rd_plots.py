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
# # Foundations, Section 3 — RD Plots
#
# Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression
# Discontinuity Designs: Foundations* (2020), Section 3, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch03.do`](stata/ch03.do) runs the authors' Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: Meyersson
# (2014).
#
# `sp.rdplot` draws the plot and attaches its numbers to the figure as
# `fig.rdplot_data` (bins, bin means, the global polynomial on each side, and
# the selected numbers of bins), the same objects as Stata's
# `rdplot ..., genvars` and `e()`.
#
# Original code for this chapter:
# [`CIT_2020_CUP_polecon.do`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.do),
# [`CIT_2020_CUP_polecon.py`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.py)
# and [`CIT_2020_CUP_polecon.R`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from cit_data import read_data
from rdfit import bins, plot

df = read_data("polecon")

# %% [markdown]
# ## Snippet 1 (Figure 5) — Scatter plot
#
# ```stata
# twoway (scatter Y X, mcolor(black) xline(0, lcolor(black))), ytitle(Outcome) xtitle(Score)
# ```

# %%
fig, ax = plt.subplots(figsize=(8, 5))
ax.scatter(df.X, df.Y, s=4, color="black")
ax.axvline(0, color="black")
ax.set(xlabel="Score", ylabel="Outcome")
plt.show()

# %% [markdown]
# ## Table 2 — 40 bins of equal length
#
# ```stata
# rdplot Y X, nbins(20 20) genvars support(-100 100)
# ```
# `support(-100 100)` makes the bins run over the whole range a margin of
# victory can take, so that each bin is 5 points wide on both sides.
# `sp.rdplot` has no `support` option and always partitions the observed
# range: on the left that is the same (the smallest margin is −100), on the
# right the bins cover [0, 99.05], the largest observed margin, and are
# 4.95 points wide. The left half of the table is identical; the right half
# differs (see [`parity/PARITY.md`](parity/PARITY.md)).

# %%
fig, ax = sp.rdplot(df, y="Y", x="X", nbins=(20, 20), binselect="es")
plt.close(fig)
tab2 = pd.DataFrame(fig.rdplot_data["vars_bins"])
print(tab2[["rdplot_min_bin", "rdplot_max_bin", "rdplot_N", "rdplot_mean_y"]].round(3).to_string())
sec3_2_tab = bins(fig)

# %% [markdown]
# ## Figure 6 — 40 bins of equal length
#
# ```stata
# rdplot Y X, nbins(20 20) binselect(esmv)
# ```

# %%
fig, ax = sp.rdplot(df, y="Y", x="X", nbins=(20, 20), binselect="esmv",
                    x_label="Score", y_label="Outcome")
sec3_6_fig = plot(fig)
plt.show()

# %% [markdown]
# ## Snippets 2–7 (Figures 7–11) — Bin selection
#
# Evenly spaced (`es`) and quantile-spaced (`qs`) bins, first 20 per side,
# then the IMSE-optimal number of bins and the number that mimics the
# variability of the data (`esmv`, `qsmv`):
# ```stata
# rdplot Y X, nbins(20 20) binselect(es)
# rdplot Y X, nbins(20 20) binselect(qs)
# rdplot Y X, binselect(es)
# rdplot Y X, binselect(qs)
# rdplot Y X, binselect(esmv)
# rdplot Y X, binselect(qsmv)
# ```

# %%
specs = {
    "ex3_2": dict(nbins=(20, 20), binselect="es"),
    "ex3_3": dict(nbins=(20, 20), binselect="qs"),
    "ex3_4": dict(binselect="es"),
    "ex3_5": dict(binselect="qs"),
    "ex3_6": dict(binselect="esmv"),
    "ex3_7": dict(binselect="qsmv"),
}
plots = {}
for name, opts in specs.items():
    fig, ax = sp.rdplot(df, y="Y", x="X", x_label="Score", y_label="Outcome",
                        title=f"{name}: {opts}", **opts)
    plots[name] = plot(fig)
    d = fig.rdplot_data
    print(f"{name}: bins used {d['J']}, IMSE-optimal {d['J_IMSE']}, mimicking variance {d['J_MV']}")
    plt.show()
ex3_2, ex3_3, ex3_4, ex3_5, ex3_6, ex3_7 = plots.values()

PARITY_NOTES = {
    "sec3_2_tab": "sp.rdplot has no support() option: the right-hand bins cover the observed "
                  "range [0, 99.05] instead of [0, 100] (left half identical)",
}
