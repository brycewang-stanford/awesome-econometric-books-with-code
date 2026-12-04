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
#
# Original code for this chapter: [`lmb_1.do`](original/Do/lmb_1.do),
# [`lmb_2.do`](original/Do/lmb_2.do), [`lmb_3.do`](original/Do/lmb_3.do),
# [`lmb_4.do`](original/Do/lmb_4.do), [`lmb_5.do`](original/Do/lmb_5.do),
# [`lmb_6.do`](original/Do/lmb_6.do), [`lmb_7.do`](original/Do/lmb_7.do),
# [`lmb_8.do`](original/Do/lmb_8.do), [`lmb_9.do`](original/Do/lmb_9.do),
# [`lmb_10.do`](original/Do/lmb_10.do),
# [`rdd_overtime.do`](original/Do/rdd_overtime.do),
# [`rdd_simulate1.do`](original/Do/rdd_simulate1.do) and
# [`rdd_simulate4.do`](original/Do/rdd_simulate4.do)
# ([sources and licence](original/README.md)). The R and Python versions have
# the same names in [`R/`](original/R/) and [`python/`](original/python/).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from mixtape_data import read_data

lmb = read_data("lmb-data.dta")


def three(formula_lhs_rhs, data, **kw):
    """The book's three regressions: score on lagdemocrat, score on democrat,
    democrat on lagdemocrat, each with SEs clustered by legislator."""
    return [sp.regress(f, data=data, cluster="id", **kw) for f in formula_lhs_rhs]


# %% [markdown]
# ## Simulated discontinuities (`rdd_simulate1.do`–`rdd_simulate4.do`; illustration, no parity)
#
# The chapter opens with simulated data (Stata code by Marcelo Perraillon).
# Stata's and NumPy's random numbers differ, so the draws differ from the
# book's; the lessons do not.
#
# **Continuity and a jump.** A test score $X \sim N(50, 25)$, censored at 0 and
# 100; treatment if $X > 50$. The potential outcome $Y^1$ is continuous at the
# cutoff; the observed outcome jumps by 40 there.
#
# Stata: `gen y1 = 25 + 0*D + 1.5*x + rnormal(0, 20)`, then
# `gen y = 25 + 40*D + 1.5*x + rnormal(0, 20)` and `lfit` on each side.

# %%
rng = np.random.default_rng(1234567)
x = np.clip(rng.normal(50, 25, size=1000), 0, None)
x = x[x <= 100]
sim = pd.DataFrame({"x": x, "D": (x > 50).astype(int)})
sim["y1"] = 25 + 0 * sim["D"] + 1.5 * sim["x"] + rng.normal(0, 20, size=len(sim))
sim["y"] = 25 + 40 * sim["D"] + 1.5 * sim["x"] + rng.normal(0, 20, size=len(sim))

fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
for ax, col, title in [(axes[0], "y1", "Potential outcome $Y^1$: continuous"),
                       (axes[1], "y", "Observed outcome: a jump of 40")]:
    for side, color in [(0, "gray"), (1, "steelblue")]:
        part = sim[sim["D"] == side]
        ax.scatter(part["x"], part[col], s=4, color=color)
        line = sp.regress(f"{col} ~ x", data=part)
        grid = np.linspace(part["x"].min(), part["x"].max(), 50)
        ax.plot(grid, line.params["Intercept"] + line.params["x"] * grid, color="red")
    ax.axvline(50, color="black", ls=":")
    ax.set_title(title)
    ax.set_xlabel("Test score (X)")
plt.show()
print(sp.regress("y ~ D + x", data=sim).params.round(2).to_dict())

# %% [markdown]
# **Nonlinearity mistaken for a discontinuity.** Now $X \sim N(100, 50)$, the
# cutoff is 140 and there is no treatment effect, but $Y$ is quadratic in $X$.
# A linear fit "finds" a jump; a cubic, or a cubic with different
# coefficients on each side, does not.
#
# Stata:
# ```stata
# gen y = 10000 + 0*D - 100*x + x2 + rnormal(0, 1000)
# reg y D x
# reg y D x x2 x3
# reg y D##c.(x x2 x3)
# ```
# (the last one is run below with $x$ centred at the cutoff; see the comment)

# %%
rng = np.random.default_rng(1234567)
x = np.clip(rng.normal(100, 50, size=1000), 0, None)
x = x[x <= 280]
nl = pd.DataFrame({"x": x, "D": (x > 140).astype(int)})
nl["x2"], nl["x3"] = nl["x"] ** 2, nl["x"] ** 3
nl["y"] = 10000 + 0 * nl["D"] - 100 * nl["x"] + nl["x2"] + rng.normal(0, 1000, size=len(nl))

# With different polynomials on each side, D is the gap where the polynomial
# terms are zero. The book's `D##c.(x x2 x3)` uses raw x, so its D is the gap
# at x = 0, far from the data; centring x at the cutoff makes D the jump at 140.
nl["xc"] = nl["x"] - 140
nl["xc2"], nl["xc3"] = nl["xc"] ** 2, nl["xc"] ** 3
fits = {
    "linear": sp.regress("y ~ D + x", data=nl),
    "cubic": sp.regress("y ~ D + x + x2 + x3", data=nl),
    "cubic, each side": sp.regress("y ~ D * (xc + xc2 + xc3)", data=nl),
}
book_interacted = sp.regress("y ~ D * (x + x2 + x3)", data=nl)
print(f"book's uncentred D##c.(x x2 x3): D = {book_interacted.params['D']:.0f} "
      f"(se {book_interacted.std_errors['D']:.0f}), the gap at x = 0")
print(pd.DataFrame({k: {"D": f.params["D"], "se(D)": f.std_errors["D"]} for k, f in fits.items()}).T.round(1))

fig, axes = plt.subplots(1, 3, figsize=(14, 4), sharey=True)
for ax, (name, fit) in zip(axes, fits.items()):
    ax.scatter(nl["x"], nl["y"], s=4, color="gray")
    order = nl.sort_values("x")
    yhat = pd.Series(fit.fitted_values(), index=nl.index).loc[order.index]
    for side in (0, 1):
        mask = order["D"] == side
        ax.plot(order.loc[mask, "x"], yhat[mask], color="red")
    ax.axvline(140, color="black", ls=":")
    ax.set_title(f"{name}: D = {fit.params['D']:.0f}")
    ax.set_xlabel("Test score (X)")
plt.show()

# %% [markdown]
# The linear model reports a large, significant "effect" at the cutoff that
# is only curvature; both cubic specifications put the jump at 140 near zero.
#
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
