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
# # Foundations, Sections 2–5 on the U.S. Senate data
#
# The authors ship a second, "canonical, useful for teaching" application
# with *A Practical Introduction to Regression Discontinuity Designs:
# Foundations* (2020): the U.S. Senate data of Cattaneo, Frandsen and
# Titiunik (2015). `CIT_2020_CUP_senate.do` runs every analysis of Sections
# 2–5 on it; this notebook re-runs it with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file is
# [`stata/ch06.do`](stata/ch06.do); [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# The score `X` is the Democratic party's margin of victory in a Senate
# election at *t*; the outcome `Y` is its vote share in the following
# election for the same seat (*t* + 6 years).
#
# Original code for this chapter:
# [`CIT_2020_CUP_senate.do`](original/CIT_2020_CUP/CIT_2020_CUP_senate.do),
# [`CIT_2020_CUP_senate.py`](original/CIT_2020_CUP/CIT_2020_CUP_senate.py) and
# [`CIT_2020_CUP_senate.R`](original/CIT_2020_CUP/CIT_2020_CUP_senate.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from cit_data import read_data
from rdfit import bins, bw, dens, plot, rd, summ
from statspai.rd._cct_bandwidth import cct_bandwidth

df = read_data("senate").rename(columns={"demmv": "X", "demvoteshfor2": "Y"})
df["T"] = (df.X >= 0).astype(float).where(df.X.notna())
N = int(df[["X", "Y"]].notna().all(axis=1).sum())
covariates = ["presdemvoteshlag1", "demvoteshlag1", "demvoteshlag2", "demwinprv1",
              "demwinprv2", "dmidterm", "dpresdem", "dopen"]

# %% [markdown]
# ## Section 2 — Figures 3a–3b and Table 1
#
# ```stata
# rdplot Y X, nbins(2500 500) p(0)
# rdplot Y X if abs(X) <= 50, nbins(2500 500) p(4)
# summarize X Y T presdemvoteshlag1 ... dopen, detail
# ```

# %%
fig, ax = sp.rdplot(df, y="Y", x="X", nbins=(2500, 500), p=0)
sec6_3_figa = plot(fig)
plt.show()
fig, ax = sp.rdplot(df[df.X.abs() <= 50], y="Y", x="X", nbins=(2500, 500), p=4)
sec6_3_figb = plot(fig)
plt.show()
sumvars = ["X", "Y", "T"] + covariates
print(sp.sumstats(df, vars=sumvars, stats=["mean", "p50", "sd", "min", "max", "n"],
                  percentile_method="stata"))
sec6_1_tab = summ(df, sumvars)

# %% [markdown]
# ## Section 3 — Table 2, Figure 6, Snippets 2–7
#
# Table 2 again uses `support(-100 100)`, which `sp.rdplot` does not have;
# the vote margins span [−100, 100] here, so the bins are the same.

# %%
fig, ax = sp.rdplot(df, y="Y", x="X", nbins=(20, 20), binselect="es")
plt.close(fig)
sec6_2_tab = bins(fig)
fig, ax = sp.rdplot(df, y="Y", x="X", nbins=(20, 20), binselect="esmv")
sec6_6_fig = plot(fig)
plt.show()
specs = [dict(nbins=(20, 20), binselect="es"), dict(nbins=(20, 20), binselect="qs"),
         dict(binselect="es"), dict(binselect="qs"), dict(binselect="esmv"), dict(binselect="qsmv")]
for s, opts in enumerate(specs, start=2):
    fig, ax = sp.rdplot(df, y="Y", x="X", title=str(opts), **opts)
    globals()[f"ex6_{s}"] = plot(fig)
    print(f"snippet {s}: bins {fig.rdplot_data['J']}")
    plt.close(fig)

# %% [markdown]
# ## Section 4 — Snippets 8–26
#
# The hand-made local linear fits use h = 10 here.

# %%
left, right = df[(df.X < 0) & (df.X >= -10)], df[(df.X >= 0) & (df.X <= 10)]
ex6_8_left, ex6_8_right = sp.regress("Y ~ X", data=left), sp.regress("Y ~ X", data=right)
ex6_8 = ex6_8_right.params["Intercept"] - ex6_8_left.params["Intercept"]
df["T_X"] = df.X * df["T"]
ex6_9 = sp.regress("Y ~ X + T + T_X", data=df[df.X.between(-10, 10)])
df["weights"] = (1 - (df.X / 10).abs()).where(df.X.between(-10, 10))
ex6_11_left = sp.regress("Y ~ X", data=df[(df.X < 0) & (df.X >= -10)], weights="weights")
ex6_11_right = sp.regress("Y ~ X", data=df[(df.X >= 0) & (df.X <= 10)], weights="weights")
ex6_11 = ex6_11_right.params["Intercept"] - ex6_11_left.params["Intercept"]
print(f"RD estimates by hand: {ex6_8:.4f} (uniform), {ex6_11:.4f} (triangular)")

ex6_12 = rd(sp.rdrobust(df, y="Y", x="X", kernel="uniform", p=1, h=10))
ex6_13 = rd(sp.rdrobust(df, y="Y", x="X", kernel="triangular", p=1, h=10))
ex6_14 = rd(sp.rdrobust(df, y="Y", x="X", kernel="triangular", p=2, h=10))
ex6_15 = bw(sp.rdbwselect(df, y="Y", x="X", bwselect="mserd"), ["mserd"], N)
ex6_16 = bw(sp.rdbwselect(df, y="Y", x="X", bwselect="msetwo"), ["msetwo"], N)
r17 = sp.rdrobust(df, y="Y", x="X", kernel="triangular", p=1, bwselect="mserd")
print(r17.summary())
ex6_17 = ex6_18 = ex6_22 = rd(r17)
h = r17.model_info["bandwidth_h"]
fig, ax = sp.rdplot(df[df.X.abs() <= h], y="Y", x="X", p=1, h=h, kernel="triangular")
ex6_19 = plot(fig)
plt.show()
ok = df[["X", "Y"]].notna().all(axis=1)
bw20 = cct_bandwidth(df.Y[ok].to_numpy(), df.X[ok].to_numpy(), p=1, kernel="triangular",
                     bwselect="mserd", scaleregul=0)
ex6_20 = rd(sp.rdrobust(df, y="Y", x="X", p=1, h=(bw20["h_left"], bw20["h_right"]),
                        b=(bw20["b_left"], bw20["b_right"])))
ex6_23 = rd(sp.rdrobust(df, y="Y", x="X", bwselect="cerrd"))
b24 = sp.rdbwselect(df, y="Y", x="X", all=True)
print(b24)
ex6_24 = bw(b24, ["mserd", "msetwo", "msesum", "msecomb1", "msecomb2",
                  "cerrd", "certwo", "cersum", "cercomb1", "cercomb2"], N)
N_covs = int(df[["X", "Y"] + covariates].notna().all(axis=1).sum())
ex6_25 = bw(sp.rdbwselect(df, y="Y", x="X", covs=covariates, bwselect="mserd"), ["mserd"], N_covs)
r26 = sp.rdrobust(df, y="Y", x="X", covs=covariates)
print(r26.summary())
ex6_26 = rd(r26)

# %% [markdown]
# ## Section 5 — Falsification: covariates, density, placebo cutoffs, donuts

# %%
for y in covariates:
    fig, ax = sp.rdplot(df, y=y, x="X", y_label=y)
    globals()[f"sec6_16_fig_{y}"] = plot(fig)
    plt.close(fig)
ex6_29 = rd(sp.rdrobust(df, y="demvoteshlag1", x="X"))
rows = []
for y in covariates:
    r = sp.rdrobust(df, y=y, x="X")
    globals()[f"sec6_4_tab_{y}"] = rd(r)
    globals()[f"sec6_4_cer_{y}"] = rd(sp.rdrobust(df, y=y, x="X", bwselect="cerrd"))
    rows.append({"covariate": y, "h": r.model_info["bandwidth_h"],
                 "estimate": r.model_info["conventional"]["estimate"],
                 "robust p": r.model_info["robust"]["pvalue"]})
print(pd.DataFrame(rows).round(3).to_string(index=False))

h = sp.rdrobust(df, y="demvoteshlag1", x="X").model_info["bandwidth_h"]
fig, ax = sp.rdplot(df[df.X.abs() <= h], y="demvoteshlag1", x="X", h=h, p=1, kernel="triangular")
ex6_30 = plot(fig)
plt.close(fig)
for y in covariates:
    h = sp.rdrobust(df, y=y, x="X").model_info["bandwidth_h"]
    fig, ax = sp.rdplot(df[df.X.abs() <= h], y=y, x="X", p=1, kernel="triangular", y_label=y)
    globals()[f"sec6_17_fig_{y}"] = plot(fig)
    plt.close(fig)

ex6_31 = sp.bitest(n=102, successes=52, p=0.5).pvalue
d = sp.rddensity(df, x="X")
print(d.summary())
ex6_32 = dens(d)

ex6_33 = rd(sp.rdrobust(df[df.X >= 0], y="Y", x="X", c=1))
for c in range(-3, 4):
    sub = df[df.X >= 0] if c > 0 else (df[df.X < 0] if c < 0 else df)
    globals()[f"sec6_5_tab_c{'m' + str(-c) if c < 0 else c}"] = rd(sp.rdrobust(sub, y="Y", x="X", c=c))
ex6_34 = rd(sp.rdrobust(df[df.X.abs() >= 0.3], y="Y", x="X"))
for k in range(6):
    r = sp.rdrobust(df[df.X.abs() >= k / 10], y="Y", x="X")
    globals()[f"sec6_6_tab_d{k}"] = rd(r)
    globals()[f"sec6_6_tab_d{k}_nl"] = int(((df.X.abs() < k / 10) & (df.X < 0)).sum())
    globals()[f"sec6_6_tab_d{k}_nr"] = int(((df.X.abs() < k / 10) & (df.X >= 0)).sum())
    print(f"donut {k / 10:.1f}: estimate {r.model_info['conventional']['estimate']:.3f}, "
          f"robust p {r.model_info['robust']['pvalue']:.3f}")

_iqr = ("pilot bandwidth: StatsPAI takes the IQR with type-1 quantiles (inverted_cdf), rdrobust with type 2 (quantile_type2: the mean of two order statistics when N/4 is an integer, as N = {} here); with type 2 StatsPAI gives Stata's numbers exactly")
PARITY_NOTES = {
    **{f"sec6_4_{t}_{y}": _iqr.format(n) for t in ("tab", "cer")
       for y, n in (("demvoteshlag2", 1308), ("demwinprv2", 1308), ("dopen", 1380))},
    "sec6_17_fig_demvoteshlag2": _iqr.format(1308) + " (the rdplot window is the rdrobust bandwidth)",
    "ex6_34": _iqr.format(1288),
    "sec6_6_tab_d3": _iqr.format(1288),
}
