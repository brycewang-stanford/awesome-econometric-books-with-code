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
# # Foundations, Section 4 — The Continuity-Based Approach to RD Analysis
#
# Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression
# Discontinuity Designs: Foundations* (2020), Section 4, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch04.do`](stata/ch04.do) runs the authors' Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: Meyersson
# (2014).
#
# Each `sp.rdrobust` result is compared with Stata's `rdrobust` on the
# conventional estimate and its standard error, the bias-corrected estimate
# and the robust standard error, the bandwidths `h` and `b` on each side and
# the effective numbers of observations.
#
# Original code for this chapter:
# [`CIT_2020_CUP_polecon.do`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.do),
# [`CIT_2020_CUP_polecon.py`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.py)
# and [`CIT_2020_CUP_polecon.R`](original/CIT_2020_CUP/CIT_2020_CUP_polecon.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import statspai as sp
from cit_data import read_data
from rdfit import bw, plot, rd

df = read_data("polecon")
N = len(df)

# %% [markdown]
# ## Snippets 8–9 — Local linear fits by hand (h = 20, uniform kernel)
#
# ```stata
# reg Y X if X < 0 & X >= -20
# reg Y X if X >= 0 & X <= 20
# gen T_X = X * T
# reg Y X T T_X if X >= -20 & X <= 20
# ```
# The RD estimate is the difference of the two intercepts, or the
# coefficient on `T` in the pooled regression.

# %%
left = df[(df.X < 0) & (df.X >= -20)]
right = df[(df.X >= 0) & (df.X <= 20)]
ex4_8_left = sp.regress("Y ~ X", data=left)
ex4_8_right = sp.regress("Y ~ X", data=right)
ex4_8 = ex4_8_right.params["Intercept"] - ex4_8_left.params["Intercept"]
print(f"The RD estimator is {ex4_8:.6f}")

df["T_X"] = df.X * df["T"]
ex4_9 = sp.regress("Y ~ X + T + T_X", data=df[df.X.between(-20, 20)])
print(ex4_9.summary())

# %% [markdown]
# ## Snippets 10–11 — Triangular kernel weights
#
# ```stata
# gen weights = (1 - abs(X / 20)) if abs(X) <= 20
# reg Y X [aw = weights] if X < 0 & X >= -20
# reg Y X [aw = weights] if X >= 0 & X <= 20
# ```

# %%
df["weights"] = (1 - (df.X / 20).abs()).where(df.X.between(-20, 20))
ex4_11_left = sp.regress("Y ~ X", data=df[(df.X < 0) & (df.X >= -20)], weights="weights")
ex4_11_right = sp.regress("Y ~ X", data=df[(df.X >= 0) & (df.X <= 20)], weights="weights")
ex4_11 = ex4_11_right.params["Intercept"] - ex4_11_left.params["Intercept"]
print(f"The RD estimator is {ex4_11:.6f}")

# %% [markdown]
# ## Snippets 12–14 — `rdrobust` with a fixed bandwidth
#
# ```stata
# rdrobust Y X, kernel(uniform) p(1) h(20)
# rdrobust Y X, kernel(triangular) p(1) h(20)
# rdrobust Y X, kernel(triangular) p(2) h(20)
# ```

# %%
r12 = sp.rdrobust(df, y="Y", x="X", kernel="uniform", p=1, h=20)
r13 = sp.rdrobust(df, y="Y", x="X", kernel="triangular", p=1, h=20)
r14 = sp.rdrobust(df, y="Y", x="X", kernel="triangular", p=2, h=20)
print(r13.summary())
ex4_12, ex4_13, ex4_14 = rd(r12), rd(r13), rd(r14)

# %% [markdown]
# ## Snippets 15–16 — Bandwidth selection
#
# ```stata
# rdbwselect Y X, kernel(triangular) p(1) bwselect(mserd)
# rdbwselect Y X, kernel(triangular) p(1) bwselect(msetwo)
# ```

# %%
b15 = sp.rdbwselect(df, y="Y", x="X", kernel="triangular", p=1, bwselect="mserd")
b16 = sp.rdbwselect(df, y="Y", x="X", kernel="triangular", p=1, bwselect="msetwo")
print(b15, b16, sep="\n")
ex4_15 = bw(b15, ["mserd"], N)
ex4_16 = bw(b16, ["msetwo"], N)

# %% [markdown]
# ## Snippets 17–18, 21–22 — `rdrobust` with the MSE-optimal bandwidth
#
# ```stata
# rdrobust Y X, kernel(triangular) p(1) bwselect(mserd)
# rdrobust Y X
# ereturn list
# rdrobust Y X, kernel(triangular) p(1) bwselect(mserd) all
# ```
# The defaults are the same in both programs. `all` only adds the
# bias-corrected row with conventional standard errors to the table;
# StatsPAI's `detail` holds the conventional and the robust rows, and
# `model_info` the rest of what Stata leaves in `e()`.

# %%
r17 = sp.rdrobust(df, y="Y", x="X", kernel="triangular", p=1, bwselect="mserd")
r18 = sp.rdrobust(df, y="Y", x="X")
print(r17.summary())
print({k: r18.model_info[k] for k in ("bandwidth_h", "bandwidth_b", "n_effective_left",
                                      "n_effective_right", "conventional", "robust")})
ex4_17, ex4_18, ex4_22 = rd(r17), rd(r18), rd(r17)

# %% [markdown]
# ## Snippet 19 (Figure 15) — The local linear fit as an RD plot
#
# ```stata
# rdrobust Y X, p(1) kernel(triangular) bwselect(mserd)
# local bandwidth = e(h_l)
# rdplot Y X if abs(X) <= `bandwidth', p(1) h(`bandwidth') kernel(triangular)
# ```

# %%
h = r17.model_info["bandwidth_h"]
fig, ax = sp.rdplot(df[df.X.abs() <= h], y="Y", x="X", p=1, h=h, kernel="triangular",
                    x_label="Score", y_label="Outcome")
ex4_19 = plot(fig)
plt.show()

# %% [markdown]
# ## Snippet 20 — No regularization term
#
# ```stata
# rdrobust Y X, kernel(triangular) p(1) bwselect(mserd) scaleregul(0)
# ```
# `sp.rdrobust` and `sp.rdbwselect` do not take `scaleregul`. The bandwidth
# selector inside StatsPAI does (`statspai.rd._cct_bandwidth.cct_bandwidth`),
# so the bandwidths without the regularization term are computed there and
# passed to `sp.rdrobust` as `h` and `b`.

# %%
from statspai.rd._cct_bandwidth import cct_bandwidth

bw20 = cct_bandwidth(df.Y.to_numpy(), df.X.to_numpy(), p=1, kernel="triangular",
                     bwselect="mserd", scaleregul=0)
print(bw20)
r20 = sp.rdrobust(df, y="Y", x="X", kernel="triangular", p=1,
                  h=(bw20["h_left"], bw20["h_right"]), b=(bw20["b_left"], bw20["b_right"]))
print(r20.summary())
ex4_20 = rd(r20)

# %% [markdown]
# ## Snippets 23–24 — CER-optimal bandwidth; all the selectors
#
# ```stata
# rdrobust Y X, kernel(triangular) p(1) bwselect(cerrd)
# rdbwselect Y X, kernel(triangular) p(1) all
# ```

# %%
r23 = sp.rdrobust(df, y="Y", x="X", kernel="triangular", p=1, bwselect="cerrd")
ex4_23 = rd(r23)
b24 = sp.rdbwselect(df, y="Y", x="X", kernel="triangular", p=1, all=True)
print(b24)
ex4_24 = bw(b24, ["mserd", "msetwo", "msesum", "msecomb1", "msecomb2",
                  "cerrd", "certwo", "cersum", "cercomb1", "cercomb2"], N)

# %% [markdown]
# ## Snippets 25–26 — Covariates
#
# ```stata
# global covariates "vshr_islam1994 partycount lpop1994 merkezi merkezp subbuyuk buyuk"
# rdbwselect Y X, covs($covariates) p(1) kernel(triangular) bwselect(mserd) scaleregul(1)
# rdrobust Y X, covs($covariates) p(1) kernel(triangular) bwselect(mserd) scaleregul(1)
# ```

# %%
covariates = ["vshr_islam1994", "partycount", "lpop1994", "merkezi", "merkezp", "subbuyuk", "buyuk"]
b25 = sp.rdbwselect(df, y="Y", x="X", covs=covariates, p=1, kernel="triangular", bwselect="mserd")
ex4_25 = bw(b25, ["mserd"], N)
r26 = sp.rdrobust(df, y="Y", x="X", covs=covariates, p=1, kernel="triangular", bwselect="mserd")
print(r26.summary())
ex4_26 = rd(r26)

# %% [markdown]
# ## Snippets 27–28 — Clustered standard errors
#
# ```stata
# rdrobust Y X, p(1) kernel(triangular) bwselect(mserd) scaleregul(1) vce(nncluster prov_num)
# rdrobust Y X, covs($covariates) p(1) kernel(triangular) bwselect(mserd) ///
#     scaleregul(1) vce(nncluster prov_num)
# ```
# The book used `vce(nncluster)`. rdrobust 11 (2026) no longer has it and
# runs `vce(cr1)`, the cluster-robust variance with the usual degrees-of-
# freedom correction; `sp.rdrobust(cluster=...)` with the default `vce` is
# the same estimator. The numbers therefore differ slightly from the book's.

# %%
r27 = sp.rdrobust(df, y="Y", x="X", p=1, kernel="triangular", bwselect="mserd", cluster="prov_num")
r28 = sp.rdrobust(df, y="Y", x="X", covs=covariates, p=1, kernel="triangular",
                  bwselect="mserd", cluster="prov_num")
print(r28.summary())
ex4_27, ex4_28 = rd(r27), rd(r28)
