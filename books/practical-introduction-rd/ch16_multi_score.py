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
# # Extensions, Section 5 — Multi-Score and Geographic RD Designs
#
# Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression
# Discontinuity Designs: Extensions* (2024), Section 5 (multiple scores),
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch16.do`](stata/ch16.do) runs the authors' Stata code
# (`CIT_2024_CUP_multiscore-nongeo.do` and `..._multiscore-geo.do`);
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Two applications:
#
# * **Ser Pilo Paga with two scores.** The loan required *both* a high
#   SABER 11 exam score and a low SISBEN wealth score; `running_sabe11` and
#   `running_sisben` are centred at their cutoffs and signed so that a
#   student is treated (`tr`) when both are non-negative. The boundary is the
#   corner of the positive quadrant. 574,269 students.
# * **A geographic RD** (Keele and Titiunik 2015): voter turnout in 2008
#   (`e2008g`) on either side of a New Jersey school-district border, with
#   the voters' latitude and longitude as the two scores.
#
# Original code for this chapter:
# [`CIT_2024_CUP_multiscore-geo.do`](original/CIT_2024_CUP/CIT_2024_CUP_multiscore-geo.do),
# [`CIT_2024_CUP_multiscore-geo.py`](original/CIT_2024_CUP/CIT_2024_CUP_multiscore-geo.py),
# [`CIT_2024_CUP_multiscore-geo.R`](original/CIT_2024_CUP/CIT_2024_CUP_multiscore-geo.R),
# [`CIT_2024_CUP_multiscore-nongeo.do`](original/CIT_2024_CUP/CIT_2024_CUP_multiscore-nongeo.do),
# [`CIT_2024_CUP_multiscore-nongeo.py`](original/CIT_2024_CUP/CIT_2024_CUP_multiscore-nongeo.py)
# and
# [`CIT_2024_CUP_multiscore-nongeo.R`](original/CIT_2024_CUP/CIT_2024_CUP_multiscore-nongeo.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from cit_data import read_data
from rdfit import mc, rd, summ

# The bandwidth conventions of rdrobust 11.1.1, the Stata reference run
# (StatsPAI's default is "4.0.0", whose bandwidths differ in the fifth digit).
RDV = "4.1.1"

ng = read_data("multiscore-nongeo")

# %% [markdown]
# ## Figure 17 — Treatment assignment with two scores (20% sample)

# %%
s = ng.sample(frac=0.2, random_state=1)
fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(s.running_saber11[s.tr == 0], s.running_sisben[s.tr == 0], s=1, marker="x", alpha=0.4, label="Control")
ax.scatter(s.running_saber11[s.tr == 1], s.running_sisben[s.tr == 1], s=1, marker="^", alpha=0.4,
           color="firebrick", label="Treated")
ax.plot([0, 200], [0, 0], color="black", lw=2)
ax.plot([0, 0], [0, 60], color="black", lw=2)
ax.scatter([0, 0, 50], [0, 30, 0], color="black", s=40, zorder=3)
ax.set(xlabel="Saber 11 score", ylabel="Sisben score")
ax.legend(markerscale=8)
plt.show()

# %% [markdown]
# ## Snippet 33 — `rdms` at three boundary points
#
# b1 = (0, 0), the corner; b2 = (30, 0) and b3 = (0, 50), along each edge
# (as (SISBEN, SABER 11)):
# ```stata
# rdms spadies_any running_sisben running_saber11 tr, cvar(p1 p2)
# ```
# At each point `rdms` runs `rdrobust` on the signed Euclidean distance to
# that point.

# %%
m33 = sp.rdms(ng, y="spadies_any", x1="running_sisben", x2="running_saber11", treat="tr",
              cutoff1=[0, 30, 0], cutoff2=[0, 0, 50], rdrobust_version=RDV)
print(m33.summary())
ex16_33 = mc(m33)

# %% [markdown]
# ## Snippet 34 — What `rdms` does, at b2 = (30, 0)
#
# ```stata
# gen double dist = sqrt((running_sisben - 30)^2 + (running_saber11 - 0)^2)
# replace dist = dist * (2 * tr - 1)
# rdrobust spadies_any dist
# ```

# %%
ng["dist"] = np.sqrt((ng.running_sisben - 30) ** 2 + ng.running_saber11 ** 2) * (2 * ng.tr - 1)
r34 = sp.rdrobust(ng, y="spadies_any", x="dist", rdrobust_version=RDV)
print(r34.summary())
ex16_34 = rd(r34)

# %% [markdown]
# ## Snippets 35–37 — The perpendicular distance to the boundary
#
# Inside the treated quadrant the distance to the boundary is the smaller of
# the two scores; in the two control quadrants that share an edge it is the
# distance to that edge; in the opposite quadrant it is the distance to the
# corner:
# ```stata
# egen double xnorm = rowmin(aux1 aux2) if running_sisben >= 0 & running_saber11 >= 0
# replace xnorm = aux1 if running_sisben <= 0 & running_saber11 >= 0
# replace xnorm = aux2 if running_sisben >= 0 & running_saber11 <= 0
# replace xnorm = sqrt(running_sisben^2 + running_saber11^2) if running_sisben <= 0 & running_saber11 <= 0
# replace xnorm = xnorm * (2 * tr - 1)
# rdrobust spadies_any xnorm
# ```
# The authors' `aux1` and `aux2` are `float` variables (Stata's default
# storage type), so the distances inside the treated quadrant and along the
# edges carry float rounding; the Python code rounds them the same way.

# %%
# `gen aux1 = abs(running_sisben)` stores a float (4 bytes), as here:
f32 = lambda v: v.astype("float32").astype(float)
a1, a2 = f32(ng.running_sisben.abs()), f32(ng.running_saber11.abs())
s1, s2 = ng.running_sisben, ng.running_saber11
xnorm = np.where((s1 >= 0) & (s2 >= 0), np.minimum(a1, a2), np.nan)
xnorm = np.where((s1 <= 0) & (s2 >= 0), a1, xnorm)
xnorm = np.where((s1 >= 0) & (s2 <= 0), a2, xnorm)
xnorm = np.where((s1 <= 0) & (s2 <= 0), np.sqrt(s1 ** 2 + s2 ** 2), xnorm)
ng["xnorm"] = np.where(s1.isna() | s2.isna(), np.nan, xnorm * (2 * ng.tr - 1))
r37 = sp.rdrobust(ng, y="spadies_any", x="xnorm", rdrobust_version=RDV)
print(r37.summary())
ex16_37 = rd(r37)

# %% [markdown]
# ## Snippet 38 — `rdms` with the perpendicular distance
#
# With `xnorm()` Stata's `rdms` adds a fourth column, the pooled estimate:
# `rdrobust` on the perpendicular distance, the same fit as Snippet 37; the
# estimates at the three points do not change.
# ```stata
# rdms spadies_any running_sisben running_saber11 tr, cvar(p1 p2) xnorm(xnorm)
# ```
# `sp.rdms(..., xnorm=...)` returns the pooled estimate and its robust
# standard error (`pooled_estimate`, `pooled_se`, the "Pooled" row of the
# summary). It does not return the pooled bandwidth or effective sample size,
# which are read from the same fit on `xnorm` (`r37`).

# %%
m38 = sp.rdms(ng, y="spadies_any", x1="running_sisben", x2="running_saber11", treat="tr",
              cutoff1=[0, 30, 0], cutoff2=[0, 0, 50], xnorm="xnorm", rdrobust_version=RDV)
print(m38.summary())
pool = r37.model_info
ex16_38 = mc(m38)
ex16_38.params = pd.concat([ex16_38.params, pd.Series(
    [m38.pooled_estimate, pool["bandwidth_h"],
     pool["bandwidth_h"], pool["n_effective_left"] + pool["n_effective_right"]],
    index=["coef4", "h_l4", "h_r4", "N_h4"])])
ex16_38.std_errors = pd.concat([ex16_38.std_errors, pd.Series(
    [m38.pooled_se, 0.0, 0.0, 0.0], index=["coef4", "h_l4", "h_r4", "N_h4"])])

# %% [markdown]
# ## The geographic RD — Table 11
#
# ```stata
# summarize e2008g treated latitude longitude age black hisp dem female ///
#     dist1 dist2 dist3 perp_dist, detail
# ```

# %%
geo = read_data("multiscore-geo")
sumvars = ["e2008g", "treated", "latitude", "longitude", "age", "black", "hisp", "dem", "female",
           "dist1", "dist2", "dist3", "perp_dist"]
print(sp.sumstats(geo, vars=sumvars, stats=["mean", "p50", "sd", "min", "max", "n"],
                  percentile_method="stata"))
sec16_11_tab = summ(geo, sumvars)
for v in ["dist1", "dist2", "dist3", "perp_dist"]:
    geo[v] = np.where(geo.treated == 0, -geo[v], geo[v])

# %% [markdown]
# ## Figure 18 — Treated and control voters and the border

# %%
fig, ax = plt.subplots(figsize=(7, 6))
ax.scatter(geo.latitude[geo.treated == 0], geo.longitude[geo.treated == 0], s=1, label="Control")
ax.scatter(geo.latitude[geo.treated == 1], geo.longitude[geo.treated == 1], s=1, color="firebrick", label="Treated")
ax.plot(geo.lat_border, geo.long_border, color="black")
b = geo[["lat_cutoff", "long_cutoff"]].dropna()
ax.scatter(b.lat_cutoff, b.long_cutoff, color="black", s=50, zorder=3)
ax.set(xlabel="Latitude", ylabel="Longitude")
ax.legend(markerscale=8)
plt.show()

# %% [markdown]
# ## Snippets 39–41 — Distance to b2, `rdms` at three points, perpendicular distance
#
# ```stata
# rdrobust e2008g dist2
# rdms e2008g latitude longitude treat, cvar(lat_cutoff long_cutoff)
# rdrobust e2008g perp_dist
# ```
# `rdms` measures the Euclidean distance in degrees of latitude and
# longitude; `dist1`–`dist3` are chordal distances in kilometres, which is
# why Snippet 39 and the second point of Snippet 40 differ.

# %%
r39 = sp.rdrobust(geo, y="e2008g", x="dist2", rdrobust_version=RDV)
print(r39.summary())
ex16_39 = rd(r39)
m40 = sp.rdms(geo, y="e2008g", x1="latitude", x2="longitude", treat="treated",
              cutoff1=b.lat_cutoff.tolist(), cutoff2=b.long_cutoff.tolist(), rdrobust_version=RDV)
print(m40.summary())
ex16_40 = mc(m40)
r41 = sp.rdrobust(geo, y="e2008g", x="perp_dist", rdrobust_version=RDV)
print(r41.summary())
ex16_41 = rd(r41)
