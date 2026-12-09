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
# # Extensions, Section 4 — RD Designs with Discrete Running Variables
#
# Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression
# Discontinuity Designs: Extensions* (2024), Section 4, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch14.do`](stata/ch14.do) runs the authors' Stata code
# (`CIT_2024_CUP_discrete.do`); [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# Data: Lindo, Sanders and Oreopoulos (2010), *AEJ: Applied*. Students at a
# Canadian university whose first-year GPA falls below a threshold are put on
# academic probation. `X` is the GPA minus the threshold (it takes 429
# distinct values), `T` probation, `nextGPA` the GPA in the next term.
#
# Original code for this chapter:
# [`CIT_2024_CUP_discrete.do`](original/CIT_2024_CUP/CIT_2024_CUP_discrete.do),
# [`CIT_2024_CUP_discrete.py`](original/CIT_2024_CUP/CIT_2024_CUP_discrete.py)
# and
# [`CIT_2024_CUP_discrete.R`](original/CIT_2024_CUP/CIT_2024_CUP_discrete.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from cit_data import read_data
from rdfit import Fit, dens, plot, rd, ri, summ, ws

# The bandwidth conventions of rdrobust 11.1.1, the Stata reference run
# (StatsPAI's default is "4.0.0", whose bandwidths differ in the fifth digit).
RDV = "4.1.1"

df = read_data("discrete")
covariates = ["hsgrade_pct", "totcredits_year1", "age_at_entry", "male", "bpl_north_america"]
R = 1000
PARITY_MC = {}


def ri_mc(name, res):
    globals()[f"{name}_rp"] = res.pvalue
    PARITY_MC[f"{name}_rp"] = R
    return ri(res)


sec14_0_tab = summ(df, ["nextGPA", "X", "T"] + covariates)

# %% [markdown]
# ## Figure 10 — Histogram and scatter plot of the score

# %%
fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
edges = np.arange(np.floor(df.X.min() * 10) / 10, df.X.max() + 0.1, 0.1)
axes[0].hist(df.X[df.X < 0], bins=edges, color="blue")
axes[0].hist(df.X[df.X >= 0], bins=edges, color="red")
axes[0].axvline(0, color="black")
axes[0].set(xlabel="Score", ylabel="Number of Observations")
near = df[df.X.abs() <= 0.25]
axes[1].scatter(near.X, near.nextGPA, s=3, color="black")
axes[1].set(xlabel="Running Variable", ylabel="nextGPA")
plt.show()

# %% [markdown]
# ## Snippets 18–19 and Table 6 — Observations and mass points
#
# ```stata
# count if X != .
# codebook X
# ```
# Table 6 counts the students at each mass point within 0.03 of the cutoff,
# by campus.

# %%
ex14_18 = int(df.X.notna().sum())
ex14_19 = int(df.X.nunique())
print(f"{ex14_18} observations, {ex14_19} distinct values of X")
for k in (1, 2, 3):
    cnt = (df[df[f"loc_campus{k}"] == 1].groupby("X").size())
    cnt = cnt[(cnt.index.to_series().abs() <= 0.03) & (cnt.index != 0.03)]
    globals()[f"sec14_6_tab_campus{k}"] = Fit(
        pd.Series(cnt.index.to_numpy(), index=[f"x{j}" for j in range(1, len(cnt) + 1)]),
        pd.Series(cnt.to_numpy(dtype=float), index=[f"x{j}" for j in range(1, len(cnt) + 1)]))
    print(f"campus {k}:", dict(zip(np.round(cnt.index, 2), cnt.to_numpy())))

# %% [markdown]
# ## Snippet 20 — Density test
#
# ```stata
# rddensity X, nobinomial
# ```

# %%
d20 = sp.rddensity(df, x="X")
print(d20.summary())
ex14_20 = dens(d20)

# %% [markdown]
# ## Table 7 — Continuity-based tests on the covariates
#
# ```stata
# rdrobust hsgrade_pct X, bwselect(cerrd)
# rdplot hsgrade_pct X
# foreach y of global covariates {
#     rdrobust `y' X, all bwselect(cerrd)
# }
# ```

# %%
ex14_20_cov = rd(sp.rdrobust(df, y="hsgrade_pct", x="X", bwselect="cerrd", rdrobust_version=RDV))
fig, ax = sp.rdplot(df, y="hsgrade_pct", x="X")
ex14_20_plot = plot(fig)
plt.close(fig)
rows = []
for y in covariates:
    r = sp.rdrobust(df, y=y, x="X", bwselect="cerrd", rdrobust_version=RDV)
    globals()[f"sec14_7_tab_{y}"] = rd(r)
    mi = r.model_info
    rows.append({"covariate": y, "h": mi["bandwidth_h"], "estimate": mi["conventional"]["estimate"],
                 "robust p": mi["robust"]["pvalue"]})
print(pd.DataFrame(rows).round(3).to_string(index=False))

# %% [markdown]
# ## Figure 11 and Snippets 21–22 — The outcome
#
# ```stata
# rdplot nextGPA X, binselect(esmv)
# rdplot nextGPA X
# rdrobust nextGPA X, kernel(triangular) p(1) bwselect(mserd)
# rdrobust nextGPA X
# ```

# %%
fig, ax = sp.rdplot(df, y="nextGPA", x="X", binselect="esmv")
ex14_20_out = plot(fig)
plt.close(fig)
fig, ax = sp.rdplot(df, y="nextGPA", x="X", x_label="Running Variable", y_label="nextGPA")
sec14_11_fig = plot(fig)
plt.show()
r21 = sp.rdrobust(df, y="nextGPA", x="X", kernel="triangular", p=1, bwselect="mserd", rdrobust_version=RDV)
print(r21.summary())
ex14_21 = ex14_22 = rd(r21)

# %% [markdown]
# ## Snippets 23–24 — Clustering by mass point; collapsing to the mass points
#
# ```stata
# gen clustervar = X
# rdrobust nextGPA X, kernel(triangular) p(1) bwselect(mserd) vce(cluster clustervar)
# collapse (mean) nextGPA, by(X)
# rdrobust nextGPA X
# ```

# %%
df["clustervar"] = df.X
ex14_23 = rd(sp.rdrobust(df, y="nextGPA", x="X", kernel="triangular", p=1, bwselect="mserd",
                         cluster="clustervar", rdrobust_version=RDV))
collapsed = df.groupby("X", as_index=False).nextGPA.mean()
r24 = sp.rdrobust(collapsed, y="nextGPA", x="X", rdrobust_version=RDV)
print(r24.summary())
ex14_24 = rd(r24)

# %% [markdown]
# ## Snippet 25 and Table 8 — Local randomization at the closest mass points
#
# The window [−0.005, 0.01] holds the two mass points closest to the cutoff
# (X = 0 is treated):
# ```stata
# rdwinselect X, wmin(0.01) nwindows(1) cutoff(0.000005)
# bitesti 275 67 1/2
# foreach y of global covariates {
#     rdrandinf `y' X, wl(-0.005) wr(0.01) seed(50)
# }
# ```

# %%
ex14_24_bin = ws(sp.rdwinselect(df, x="X", wmin=0.01, nwindows=1, c=0.000005, seed=666), approx=False)
ex14_25 = sp.bitest(n=275, successes=67, p=0.5).pvalue
ex14_25_cov = ri_mc("ex14_25_cov", sp.rdrandinf(df, y="hsgrade_pct", x="X", wl=-0.005, wr=0.01, seed=50))
rows = []
for y in covariates:
    r = sp.rdrandinf(df, y=y, x="X", wl=-0.005, wr=0.01, seed=50)
    globals()[f"sec14_8_tab_{y}"] = ri_mc(f"sec14_8_tab_{y}", r)
    rows.append({"covariate": y, "diff. in means": r.estimate, "randomization p": r.pvalue,
                 "N": r.model_info["n_left"] + r.model_info["n_right"]})
print(pd.DataFrame(rows).round(3).to_string(index=False))

# %% [markdown]
# ## Snippets 26–27 — Window selection and the outcome
#
# ```stata
# rdwinselect X $covariates, cutoff(0.00005) wmin(0.01) wstep(0.01) seed(50) level(0.135)
# rdrandinf nextGPA X, seed(50) wl(-0.005) wr(0.01)
# ```

# %%
w26 = sp.rdwinselect(df, x="X", covs=covariates, c=0.00005, wmin=0.01, wstep=0.01, seed=50, alpha=0.135)
print(w26.round(3).to_string())
ex14_26 = ws(w26, approx=False)
for j, p in enumerate(w26.p_value, start=1):
    globals()[f"ex14_26_bal{j}"] = p
    PARITY_MC[f"ex14_26_bal{j}"] = R
rec = w26.attrs["recommended_window"]
ex14_26_w = float("nan") if rec is None else rec[1]
r27 = sp.rdrandinf(df, y="nextGPA", x="X", wl=-0.005, wr=0.01, seed=50)
print(r27.summary())
ex14_27 = ri_mc("ex14_27", r27)

# %% [markdown]
# Two randomization p-values in Table 8 differ from Stata's by more than
# Monte Carlo error, both for dummies (`male`, `bpl_north_america`): the
# two-sided p-value of Stata 18's `permute` explained in
# [ch12](ch12_local_randomization.py). With 100,000 permutations
# P(|T\*| ≥ |T|) is 0.667 and 0.405 (StatsPAI 0.654 and 0.376); the doubled
# one-sided p-values are 0.731 and 0.466 (Stata 0.778 and 0.442).

# %%
_why = ("Stata 18 permute (3.2.0) reports min(1, 2·min one-sided p), not rdlocrand's "
        "P(|T*| ≥ |T|); with 100,000 permutations P(|T*| ≥ |T|) = {} and the doubled "
        "one-sided p = {}: StatsPAI matches the first, Stata the second")
PARITY_NOTES = {
    "sec14_8_tab_male_rp": _why.format("0.667", "0.731"),
    "sec14_8_tab_bpl_north_america_rp": _why.format("0.405", "0.466"),
}
for y in covariates:
    fig, ax = sp.rdplot(df, y=y, x="X", y_label=y)
    globals()[f"ex14_27_plot_{y}"] = plot(fig)
    plt.close(fig)
