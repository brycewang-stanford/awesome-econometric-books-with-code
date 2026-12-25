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
# # Chapter 10 — Synthetic control: Fisher tests and California's tobacco law
#
# Gaillac and L'Hour, *Machine Learning for Econometrics*, Chapter 10, from
# the authors' notebooks
# [`ch10_synthetic_control/fisher_tests.ipynb`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch10_synthetic_control/fisher_tests.ipynb)
# and
# [`synthetic control application.ipynb`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch10_synthetic_control/synthetic%20control%20application.ipynb)
# (both in R). Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# **Fisher permutation tests.** 200 units, 20% treated, an effect of 0.75
# and then of 0: the p-value of the sharp null `Y(1) - Y(0) = C` from
# 10,000 permutations of the treatment, for C on a grid from -3 to 3. The
# book draws with R (`set.seed(12071990)`); here NumPy draws with the same
# seed number, so the numbers differ from the book's. The draws and the
# permutations are written to the data cache and Stata computes the
# p-values from the same permutations.
#
# **California's Proposition 99** (Abadie, Diamond and Hainmueller 2010),
# from Hainmueller's `MLAB_data.txt`: per-capita cigarette sales of 39
# states, 1970–2000; predictors: income, retail price, share of young
# people, beer consumption, and sales in 1988, 1980 and 1975.
#
# * The book's weights come from R `Synth` with a nested Nelder–Mead search
#   for the predictor weights V. The loss has many local minima.
#   `sp.synth(..., v_method="nested", v_search="global")` looks for the
#   global one (as R `MSCMT` does), and Stata's `synth, nested` ends at the
#   same weights here; the default search of `sp.synth` stops at a local
#   minimum close by.
# * The deterministic version is Stata's default V, from a regression of
#   the pre-treatment outcomes on the predictors: `sp.synth(...,
#   v_method="regression")`. The placebo study and the confidence intervals
#   below use that V (the book uses its nested V) for every state, as the
#   book does with its V: the donor weights given V are the
#   simplex-constrained least-squares fit on the V-weighted predictors
#   scaled by their standard deviations, `sp.synth(..., custom_v=V)`
#   (Stata's `synth, customV()`).
# * The book's last section ("Chernozhukov et al. (2017)", a conformal
#   p-value) uses variables it never defines (`u_hat_p`, `post.ind`) and is
#   not run.
#
# Original code for this chapter:
# [`ch10_synthetic_control/`](original/ch10_synthetic_control/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import gl_data
from glfit import scalars, vec

# %% [markdown]
# ## Fisher permutation tests

# %%
rng = np.random.default_rng(12071990)
N, pi, B = 200, .2, 10_000
C_val = -3 + .1 * np.arange(61)


def theta_all(d, y, Dperm, C):
    """The difference in means for every permutation (rows of Dperm) under the null Y(1) - Y(0) = C."""
    change = Dperm != d
    Ystar = y + change * (1 - 2 * d) * C
    n1 = Dperm.sum(axis=1)
    return (Ystar * Dperm).sum(axis=1) / n1 - (Ystar * (1 - Dperm)).sum(axis=1) / (len(d) - n1)


def pval(theta_obs, theta_sim, C=0):
    return (1 + np.sum(np.abs(theta_sim - C) > np.abs(theta_obs - C))) / (len(theta_sim) + 1)


perm_rows = []
for case, mu in (("effect", .75), ("null", 0.0)):
    d = 1 * (rng.random(N) < pi)
    y = d * mu + rng.standard_normal(N)
    theta_hat = y[d == 1].mean() - y[d == 0].mean()
    Dperm = np.array([rng.permutation(d) for _ in range(B)])
    pv = np.array([pval(theta_hat, theta_all(d, y, Dperm, C), C) for C in C_val])
    p0 = pval(theta_hat, theta_all(d, y, Dperm, 0.0))
    globals()[f"ex10_1_fisher_{case}"] = scalars(theta_hat=theta_hat, pvalue=p0)
    globals()[f"ex10_1_fisher_{case}_grid"] = vec(pv)
    print(f"{case}: estimated effect {theta_hat:.3f}, p-value {p0:.4f}")
    plt.plot(C_val, pv, label=f"τ = {mu}")
    gl_data.csv(f"sim/ch10_fisher_{case}", pd.DataFrame({"i": np.arange(1, N + 1), "d": d, "y": y}))
    perm_rows.append(pd.DataFrame({"case": case, "b": np.repeat(np.arange(1, B + 1), N),
                                   "i": np.tile(np.arange(1, N + 1), B), "ds": Dperm.ravel()}))
gl_data.csv("sim/ch10_permutations", pd.concat(perm_rows, ignore_index=True))
plt.axhline(.05, color="grey")
plt.xlabel("C")
plt.ylabel("p-value")
plt.legend()
plt.show()

# %% [markdown]
# ## The synthetic California
# ```stata
# tsset state_id year
# synth cigsale income retailprice young beercons smoking1988 smoking1980 smoking1975, ///
#     trunit(3) trperiod(1989)
# ```
# The donor weights (states in the order of their identifier), the
# predictor weights V (normalised to sum to one) and the pre-treatment
# RMSPE.

# %%
sm = gl_data.load("smoking")
PRED = ["Income", "RetailPrice", "Young", "BeerCons", "Smoking1988", "Smoking1980", "Smoking1975"]
YEARS = list(range(1970, 2001))
SMOKE = [f"SmokingCons{t}" for t in YEARS]
long = sm.melt(id_vars=["state", "State_ID"] + PRED, value_vars=SMOKE, var_name="year", value_name="cigsale")
long["year"] = long["year"].str[-4:].astype(int)
gl_data.csv("sim/ch10_smoking_long", long)


def synth_fit(v_method, **options):
    r = sp.synth(long, outcome="cigsale", unit="State_ID", time="year", treated_unit=3, treatment_time=1989,
                 covariates=PRED, v_method=v_method, placebo=False, **options)
    w = r.detail.set_index("unit")["weight"].reindex([u for u in range(1, 40) if u != 3]).fillna(0.0)
    v = r.model_info["v_weights"]["v_weight"].to_numpy(float)
    return r, w, v / v.sum()


reg, w_reg, v_reg = synth_fit("regression")
ex10_2_synth_w = vec(w_reg.round(3))      # synth reports the weights rounded to three decimals
ex10_2_synth_v = vec(v_reg)
ex10_2_synth_rmspe = reg.model_info["pre_treatment_rmse"]
print(reg.detail.head(6))
nest, w_nest, v_nest = synth_fit("nested", v_search="global")
ex10_2_nested_w = vec(w_nest.round(3))
print(f"nested V-search: pre-1989 RMSPE {nest.model_info['pre_treatment_rmse']:.4f}")
print("nested V-search:", nest.detail.head(6).to_dict("list"))

# %% [markdown]
# Table 10.2: the predictors of California, of its synthetic control and the
# average of the 38 other states.

# %%
ca = sm.State_ID.to_numpy() == 3
X = sm[PRED].to_numpy(float)
donors_w = w_reg.reindex(sm.State_ID[~ca]).to_numpy()
print(pd.DataFrame({"California": X[ca][0], "Synthetic California": donors_w @ X[~ca],
                    "Average of 38 other states": X[~ca].mean(axis=0)}, index=PRED).round(1))

# %% [markdown]
# ## Placebo study: every state treated in turn, with California's V
#
# The post-treatment mean squared prediction error (MSPE) of each state and
# its ratio to the pre-treatment MSPE (states in the order of their
# identifier), and the share of states with a statistic at least as large
# as California's.

# %%
ids = sm.State_ID.to_numpy()
Y = sm[SMOKE].to_numpy(float)
pre, post = np.array(YEARS) < 1989, np.array(YEARS) >= 1989
W, cf = {}, {}
for r_i, i in enumerate(ids):
    others = np.arange(len(ids)) != r_i
    # Stata: synth cigsale $pred, trunit(`i') trperiod(1989) customV(...), without the rounding
    r = sp.synth(long, outcome="cigsale", unit="State_ID", time="year", treated_unit=i,
                 treatment_time=1989, covariates=PRED, custom_v=v_reg, placebo=False)
    W[i] = r.detail.set_index("unit")["weight"].reindex(ids[others]).fillna(0.0).to_numpy(float)
    cf[i] = Y[others].T @ W[i]
assert np.allclose(W[3], donors_w, atol=1e-8)
TE = {i: Y[ids == i][0] - cf[i] for i in ids}
mspe = np.array([np.mean(TE[i][post] ** 2) for i in range(1, 40)])
ratio = np.array([np.mean(TE[i][post] ** 2) / np.mean(TE[i][pre] ** 2) for i in range(1, 40)])
ex10_3_mspe = vec(mspe)
ex10_3_ratio = vec(ratio)
# the sum of the minimized criteria (x1 - X0 w)'V(x1 - X0 w), and the 35 states with unique weights
Xs = X / X.std(axis=0, ddof=1)
crit = {i: np.sum(v_reg * (Xs[ids == i][0] - W[i] @ Xs[ids != i]) ** 2) for i in ids}
ex10_3_fit = float(sum(crit.values()))
print("exact fits (weights not unique): states", [int(i) for i in ids if crit[i] < 1e-8])
unique = np.array([i not in (9, 11, 20, 31) for i in range(1, 40)])
ex10_3_mspe_unique = vec(mspe[unique])
ex10_3_ratio_unique = vec(ratio[unique])
ex10_3_pvalues = scalars(mspe=np.mean(mspe >= mspe[2]), ratio=np.mean(ratio >= ratio[2]))
print(f"MSPE p-value {np.mean(mspe >= mspe[2]):.3f}; MSPE ratio p-value {np.mean(ratio >= ratio[2]):.3f}")

# %% [markdown]
# ## Confidence intervals by test inversion (α = 0.2)
#
# For each year from 1988 the book inverts the placebo test of
# `effect = C`: a secant search for a value outside the interval, then
# bisection to a precision of 0.001 (the book's algorithm, line by line).
# Then one interval for a constant effect over 1989–2000 from the MSPE
# ratio.

# %%
alpha, eps = .2, .01
row = {i: int(np.flatnonzero(ids == i)[0]) for i in ids}


def p_year(t, C):
    yt = Y[:, YEARS.index(t)]
    theta = np.empty(len(ids))
    for k, i in enumerate(ids):
        new = yt.copy()
        if i != 3:
            new[row[i]] += C
            new[row[3]] -= C
        theta[k] = new[row[i]] - np.delete(new, row[i]) @ W[i]
    obs = theta[row[3]]
    return np.mean(np.abs(theta - C) >= np.abs(obs - C)), theta


def p_ratio(C):
    stats = np.empty(len(ids))
    for k, i in enumerate(ids):
        te = np.empty(len(YEARS))
        for j, t in enumerate(YEARS):
            new = Y[:, j].copy()
            if t >= 1989:
                if i != 3:
                    new[row[i]] += C
                    new[row[3]] -= C
                te[j] = new[row[i]] - np.delete(new, row[i]) @ W[i] - C
            else:
                te[j] = new[row[i]] - np.delete(new, row[i]) @ W[i]
        stats[k] = np.mean(te[post] ** 2) / np.mean(te[pre] ** 2)
    return np.mean(stats >= stats[row[3]])


def invert(pfun, start_hi, a_hi, start_lo, b_lo):
    """The book's search: secant steps out, then bisection, for each bound."""
    b = start_hi
    for _ in range(10_000):
        p0 = pfun(b)
        if p0 < alpha:
            break
        b = b + (alpha - p0) * eps / (pfun(b + eps) - p0)
    a, f_a = a_hi, 1 - alpha
    while True:
        m = (a + b) / 2
        f_m = pfun(m) - alpha
        if f_m * f_a > 0:
            a, f_a = m, f_m
        else:
            b = m
        if abs(b - a) < .001:
            break
    upper = (a + b) / 2
    a = start_lo
    for _ in range(10_000):
        p0 = pfun(a)
        if p0 < alpha:
            break
        a = a + (alpha - p0) * eps / (p0 - pfun(a - eps))
    b, f_b = b_lo, 1 - alpha
    while True:
        m = (a + b) / 2
        f_m = pfun(m) - alpha
        if f_m * f_b > 0:
            b, f_b = m, f_m
        else:
            a = m
        if abs(b - a) < .001:
            break
    return (a + b) / 2, upper


ci = []
for t in range(1988, 2001):
    obs = TE[3][YEARS.index(t)]
    theta0 = p_year(t, obs)[1]
    lo, hi = invert(lambda C: p_year(t, C)[0], theta0.max(), obs, theta0.min(), obs)
    ci.append((lo, hi))
    print(f"{t}: effect {obs:7.2f}, {1 - alpha:.0%} interval [{lo:.2f}, {hi:.2f}]")
ex10_4_ci_years = vec(np.ravel(ci))
lo, hi = invert(p_ratio, 0.0, TE[3].mean() - 10, -50.0, -20.0)
ex10_4_ci_global = scalars(lower=lo, upper=hi)
print(f"constant effect 1989-2000: [{lo:.2f}, {hi:.2f}]")

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(YEARS, TE[3], color="black", label="California minus synthetic California")
ax.plot(range(1988, 2001), [c[0] for c in ci], "k--", label=f"{1 - alpha:.0%} interval, year by year")
ax.plot(range(1988, 2001), [c[1] for c in ci], "k--")
ax.hlines([lo, hi], 1988, 2000, colors="grey", linestyles=":", label="constant effect")
ax.axhline(0, color="black", linewidth=.5)
ax.axvspan(1988, 2000, color="grey", alpha=.15)
ax.legend()
plt.show()

# %% [markdown]
# Stata's `synth` rounds the donor weights to three decimals before it
# reports them (`e(W_weights)`) and before it builds the synthetic outcome.
# The weights of California are therefore compared rounded; for the placebo
# study the do-file calls synth's own solver without the rounding
# ([`stata/synthw.ado`](stata/synthw.ado)).
#
# For four states (9, 11, 20 and 31) the predictors lie inside the convex
# hull of the other states' predictors: the V-weighted fit is exact and the
# donor weights are not unique. StatsPAI's solver returns the minimum-norm
# solution, Stata's interior-point solver another one. Both reach the same
# value of the criterion (`ex10_3_fit`), and the 35 states with unique weights
# agree, but the MSPE of those four states, and the intervals that use their
# placebo gaps, depend on the solution taken.

# %%
_NU = ("states 9, 11, 20 and 31 are fitted exactly and have no unique donor weights (StatsPAI: the minimum-norm "
       "solution, Stata: an interior-point one); ")
PARITY_OBJECTIVE = {k: "ex10_3_fit" for k in ("ex10_3_mspe", "ex10_3_ratio", "ex10_4_ci_global")}
PARITY_NOTES = {
    "ex10_2_nested_w": 'with `v_search="global"`; Stata is the plain `synth, nested`. The default search of sp.synth '
                       "stops at a local minimum close by: pre-1989 RMSPE 1.7562 against 1.7541, the same five states, "
                       "weights within 0.002",
    "ex10_3_mspe": _NU + "the other 35 agree (ex10_3_mspe_unique)",
    "ex10_3_ratio": _NU + "the other 35 agree (ex10_3_ratio_unique)",
    "ex10_4_ci_global": _NU + "the interval inverts a placebo test that uses their gaps",
}
