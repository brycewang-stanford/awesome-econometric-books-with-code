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
# # Chapter 6 — Regression Discontinuity
#
# Scott Cunningham, *Causal Inference: The Mixtape* (2021), Chapter 6, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch06.do`](stata/ch06.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# The main application is Lee, Moretti and Butler (2004): do voters elect
# policies (convergence), or do they choose among politicians who keep their
# own (divergence)? `score` is a legislator's ADA liberalism score, `democrat`
# whether a Democrat holds the seat, `demvoteshare` the Democrat's vote share
# (the running variable, cutoff 0.5) and `lag*` the same variables one election
# earlier.

# %%
import matplotlib.pyplot as plt
import numpy as np
import statspai as sp
from mixtape_data import read_data

lmb = read_data("lmb-data.dta")


def three(formula_lhs_rhs, data, **kw):
    """The book's three regressions: score on lagdemocrat, score on democrat,
    democrat on lagdemocrat, each with SEs clustered by legislator."""
    return [sp.regress(f, data=data, cluster="id", **kw) for f in formula_lhs_rhs]


# %% [markdown]
# ## 6.1 — Close elections only (`lmb_1.do`)
#
# ```stata
# reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
# reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
# reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
# ```

# %%
close = lmb[(lmb.lagdemvoteshare > 0.48) & (lmb.lagdemvoteshare < 0.52)]
ex6_1_score_lag, ex6_1_score_dem, ex6_1_dem_lag = three(
    ["score ~ lagdemocrat", "score ~ democrat", "democrat ~ lagdemocrat"], close)
print(sp.regtable(ex6_1_score_lag, ex6_1_score_dem, ex6_1_dem_lag,
                  dep_var_labels=["score", "score", "democrat"]))

# %% [markdown]
# Winning the previous close election raises today's ADA score by about 21
# points, almost all of it because the party keeps the seat: voters choose
# among fixed policies.
#
# ## 6.2 — All elections (`lmb_2.do`)
#
# ```stata
# reg score lagdemocrat, cluster(id)   // and the other two
# ```

# %%
ex6_2_score_lag, ex6_2_score_dem, ex6_2_dem_lag = three(
    ["score ~ lagdemocrat", "score ~ democrat", "democrat ~ lagdemocrat"], lmb)
print(sp.regtable(ex6_2_score_lag, ex6_2_score_dem, ex6_2_dem_lag))

# %% [markdown]
# ## 6.3 — Controlling for the running variable (`lmb_3.do`)
#
# ```stata
# gen demvoteshare_c = demvoteshare - 0.5
# reg score lagdemocrat demvoteshare_c, cluster(id)   // and the other two
# ```

# %%
lmb["demvoteshare_c"] = lmb["demvoteshare"] - 0.5
ex6_3_score_lag, ex6_3_score_dem, ex6_3_dem_lag = three(
    ["score ~ lagdemocrat + demvoteshare_c", "score ~ democrat + demvoteshare_c",
     "democrat ~ lagdemocrat + demvoteshare_c"], lmb)
print(sp.regtable(ex6_3_score_lag, ex6_3_score_dem, ex6_3_dem_lag))

# %% [markdown]
# ## 6.4 — A different slope on each side (`lmb_4.do`)
#
# ```stata
# xi: reg score i.lagdemocrat*demvoteshare_c, cluster(id)   // and the other two
# ```

# %%
ex6_4_score_lag, ex6_4_score_dem, ex6_4_dem_lag = three(
    ["score ~ lagdemocrat + demvoteshare_c + lagdemocrat:demvoteshare_c",
     "score ~ democrat + demvoteshare_c + democrat:demvoteshare_c",
     "democrat ~ lagdemocrat + demvoteshare_c + lagdemocrat:demvoteshare_c"], lmb)
print(sp.regtable(ex6_4_score_lag, ex6_4_score_dem, ex6_4_dem_lag))

# %% [markdown]
# ## 6.5 — A quadratic on each side (`lmb_5.do`)
#
# ```stata
# gen demvoteshare_sq = demvoteshare_c^2
# reg score lagdemocrat##c.(demvoteshare_c demvoteshare_sq), cluster(id)   // and the other two
# ```

# %%
lmb["demvoteshare_sq"] = lmb["demvoteshare_c"] ** 2


def quadratic(d):
    return (f"{d} + demvoteshare_c + demvoteshare_sq + {d}:demvoteshare_c + {d}:demvoteshare_sq")


ex6_5_score_lag, ex6_5_score_dem, ex6_5_dem_lag = three(
    [f"score ~ {quadratic('lagdemocrat')}", f"score ~ {quadratic('democrat')}",
     f"democrat ~ {quadratic('lagdemocrat')}"], lmb)
print(sp.regtable(ex6_5_score_lag, ex6_5_score_dem, ex6_5_dem_lag))

# %% [markdown]
# ## 6.6 — The quadratic within five points of the cutoff (`lmb_6.do`)

# %%
window = lmb[(lmb.lagdemvoteshare > 0.45) & (lmb.lagdemvoteshare < 0.55)]
ex6_6_score_lag, ex6_6_score_dem, ex6_6_dem_lag = three(
    [f"score ~ {quadratic('lagdemocrat')}", f"score ~ {quadratic('democrat')}",
     f"democrat ~ {quadratic('lagdemocrat')}"], window)
print(sp.regtable(ex6_6_score_lag, ex6_6_score_dem, ex6_6_dem_lag))

# %% [markdown]
# ## 6.7–6.8 — Pictures of the discontinuity (`lmb_7.do`, `lmb_8.do`)
#
# The book draws binned means with `cmogram` and local linear fits with
# `lpoly`. `sp.rdplot` draws the binned means with a polynomial fit on each
# side (figure only, no parity).

# %%
fig, ax = sp.rdplot(lmb.dropna(subset=["demvoteshare", "score"]), y="score", x="demvoteshare",
                    c=0.5, x_label="Democratic vote share", y_label="ADA score")
plt.show()

# %% [markdown]
# ## 6.9 — Local polynomial estimation with robust inference (`lmb_9.do`)
#
# ```stata
# rdrobust score demvoteshare, c(0.5)
# ```
# The defaults match: local linear fit, triangular kernel, the MSE-optimal
# bandwidth (`mserd`), and the robust bias-corrected interval of Calonico,
# Cattaneo and Titiunik (2014).

# %%
rd = sp.rdrobust(lmb, y="score", x="demvoteshare", c=0.5)
print(rd.summary())
conv, robust = rd.model_info["conventional"], rd.model_info["robust"]
ex6_9_tau, ex6_9_tau_se = conv["estimate"], conv["se"]
ex6_9_tau_bc, ex6_9_tau_rb_se = robust["estimate"], robust["se"]
ex6_9_h, ex6_9_b = rd.model_info["bandwidth_h"], rd.model_info["bandwidth_b"]

# %% [markdown]
# ## 6.10 — Manipulation of the running variable (`lmb_10.do`)
#
# ```stata
# rddensity demvoteshare, c(0.5) plot
# ```
# The Cattaneo–Jansson–Ma test: no sign that candidates sort around 50
# percent.

# %%
density = sp.rddensity(lmb, x="demvoteshare", c=0.5)
ex6_10_t, ex6_10_p = density.estimate, density.pvalue
print(f"T = {ex6_10_t:.4f}, p = {ex6_10_p:.4f}")

# %% [markdown]
# ## 6.11 — Hansen (2015): drunk-driving thresholds (`hansen1.do`)
#
# Drivers with a blood alcohol content (BAC) of 0.08 or more face harsher
# punishment. If they could manipulate the measured BAC, the density would
# jump at 0.08.
#
# ```stata
# rddensity bac1, c(0.08) plot
# ```

# %%
dwi = read_data("hansen_dwi.dta")
bac_density = sp.rddensity(dwi, x="bac1", c=0.08)
ex6_11_t, ex6_11_p = bac_density.estimate, bac_density.pvalue
print(f"T = {ex6_11_t:.4f}, p = {ex6_11_p:.4f}")

# %% [markdown]
# ## 6.12 — Covariate balance at the threshold (`hansen2.do`)
#
# ```stata
# gen dui = bac1 >= 0.08
# gen bac1 = bac1_orig - 0.08
# reg male dui##c.bac1 if bac1_orig>=0.03 & bac1_orig<=0.13, robust   // white, aged, acc
# ```

# %% [markdown]
# A float-precision trap: `bac1` is stored as a 4-byte `float`, and Stata
# compares it with the 8-byte literal `0.08`. The float nearest 0.08 is
# 0.0799999982, so `bac1 >= 0.08` is false for the 909 drivers measured at
# exactly 0.080, and the sample window loses its edge values the same way.
# (`bac1 >= float(0.08)` is what was meant.) NumPy would compare in single
# precision; widening to double first reproduces the book's Stata code.

# %%
dwi["bac1"] = dwi["bac1"].astype("float64")
print(f"drivers at BAC = 0.080 coded dui = 0 by the book's code: "
      f"{(dwi['bac1'] == float(np.float32(0.08))).sum()}")
dwi["dui"] = (dwi["bac1"] >= 0.08).astype(int)
dwi["bac1_c"] = dwi["bac1"] - 0.08
near = dwi[(dwi.bac1 >= 0.03) & (dwi.bac1 <= 0.13)]
balance = {y: sp.regress(f"{y} ~ dui + bac1_c + dui:bac1_c", data=near, robust="hc1")
           for y in ["male", "white", "aged", "acc"]}
ex6_12_male, ex6_12_white, ex6_12_aged, ex6_12_acc = balance.values()
print(sp.regtable(*balance.values(), dep_var_labels=list(balance)))
