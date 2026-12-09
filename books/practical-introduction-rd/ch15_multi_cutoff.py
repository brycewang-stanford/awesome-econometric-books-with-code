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
# # Extensions, Section 5 — Multi-Cutoff RD Designs
#
# Cattaneo, Idrobo and Titiunik, *A Practical Introduction to Regression
# Discontinuity Designs: Extensions* (2024), Section 5 (multiple cutoffs),
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch15.do`](stata/ch15.do) runs the authors' Stata code
# (`CIT_2024_CUP_multicutoff.do`); [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# Data: *Ser Pilo Paga* again (Londoño-Vélez, Rodríguez and Sánchez 2020).
# Eligibility also required a SISBEN wealth score below a cutoff that
# differs by region: −57.21 (main metropolitan areas), −56.32 (other urban
# areas) and −40.75 (rural areas), on a score that is negative and centred
# so that lower is poorer. The outcome `spadies_any` is enrolment in any
# college.
#
# Original code for this chapter:
# [`CIT_2024_CUP_multicutoff.do`](original/CIT_2024_CUP/CIT_2024_CUP_multicutoff.do),
# [`CIT_2024_CUP_multicutoff.py`](original/CIT_2024_CUP/CIT_2024_CUP_multicutoff.py)
# and
# [`CIT_2024_CUP_multicutoff.R`](original/CIT_2024_CUP/CIT_2024_CUP_multicutoff.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import statspai as sp
from cit_data import read_data
from rdfit import mc, plot, rd
from scipy import stats

# The bandwidth conventions of rdrobust 11.1.1, the Stata reference run
# (StatsPAI's default is "4.0.0", whose bandwidths differ in the fifth digit).
RDV = "4.1.1"

df = read_data("multicutoff")
cutoffs = [-57.21, -56.32, -40.75]

# %% [markdown]
# ## Figure 15a — One cutoff
#
# ```stata
# rdplot spadies_any sisben_score if cutoff == -57.21, c(-57.21) p(1)
# ```

# %%
fig, ax = sp.rdplot(df[df.cutoff == -57.21], y="spadies_any", x="sisben_score", c=-57.21, p=1,
                    x_label="SISBEN score", y_label="Enrolled in college")
sec15_15_figa = plot(fig)
plt.show()

# %% [markdown]
# ## Figure 15b — The three cutoffs with `rdmcplot`
#
# The authors take half the mimicking-variance number of bins of each
# cutoff's own `rdplot`:
# ```stata
# rdplot spadies_any sisben_score if cutoff == -57.21, c(-57.21) p(1) hide
# gen nb_l = ceil(e(J_star_l)/2) if _n == 1
# ...
# rdmcplot spadies_any sisben_score, c(cutoff) pvar(p) binselectvar(b) ///
#     nbinsvar(nb_l) nbinsrightvar(nb_r)
# ```
# (The checks below store the halved numbers of bins as `left + 1000 · right`.)

# %%
nbins = []
for i, c in enumerate(cutoffs, start=1):
    fig, ax = sp.rdplot(df[df.cutoff == c], y="spadies_any", x="sisben_score", c=c, p=1)
    plt.close(fig)
    globals()[f"sec15_15_figb_c{i}"] = plot(fig)
    jl, jr = fig.rdplot_data["J"]
    nb = (int(np.ceil(jl / 2)), int(np.ceil(jr / 2)))
    nbins.append(nb)
    globals()[f"sec15_15_figb_nb{i}"] = nb[0] + 1000 * nb[1]
print("bins (left, right) per cutoff:", nbins)
fig, ax = sp.rdmcplot(df, y="spadies_any", x="sisben_score", cutoff_var="cutoff", cutoffs=cutoffs,
                      p=1, binselect="esmv", nbins=nbins, x_label="Running Variable")
plt.show()

# %% [markdown]
# ## Snippet 28 — `rdrobust` at the first cutoff
#
# ```stata
# rdrobust spadies_any sisben_score if cutoff == -57.21, c(-57.21)
# ```

# %%
r28 = sp.rdrobust(df[df.cutoff == -57.21], y="spadies_any", x="sisben_score", c=-57.21, rdrobust_version=RDV)
print(r28.summary())
ex15_28 = rd(r28)

# %% [markdown]
# ## Snippets 29 and 31 — `rdmc`: cutoff-specific, weighted and pooled estimates
#
# ```stata
# rdmc spadies_any sisben_score, c(cutoff)
# mat list e(coefs)
# mat list e(weights)
# ```
# The weighted estimate averages the cutoff-specific ones with weights
# proportional to the number of observations at each cutoff; the pooled one
# is `rdrobust` on the normalized score (Snippet 30).

# %%
m29 = sp.rdmc(df, y="spadies_any", x="sisben_score", cutoff_var="cutoff", rdrobust_version=RDV)
print(m29.summary())
ex15_29 = mc(m29, pooled=True)
for j, c in enumerate(m29.cutoff_results, start=1):
    globals()[f"ex15_31_w{j}"] = c["weight"]
ex15_31 = sum(c["estimate"] * c["weight"] for c in m29.cutoff_results)
print("weights:", [round(c["weight"], 4) for c in m29.cutoff_results], " weighted estimate:", round(ex15_31, 6))

# %% [markdown]
# ## Snippet 30 — `rdrobust` on the normalized score
#
# ```stata
# gen double xnorm = sisben_score + 57.21 if sisben_area == 1   (and so on)
# rdrobust spadies_any xnorm, c(0)
# ```

# %%
shift = {1: 57.21, 2: 56.32, 3: 40.75}
df["xnorm"] = df.sisben_score + df.sisben_area.map(shift)
r30 = sp.rdrobust(df, y="spadies_any", x="xnorm", c=0, rdrobust_version=RDV)
print(r30.summary())
ex15_30 = rd(r30)

# %% [markdown]
# ## Snippet 32 — Do the effects at the first two cutoffs differ?
#
# ```stata
# matrix b = e(b)
# matrix V = e(V)
# local dif = b[1,1] - b[1,2]
# local dif_se = sqrt(V[1,1] + V[2,2])
# local pval = 2 * normal(-abs(`dif' / `dif_se'))
# ```
# `rdmc`'s `e(b)` holds the bias-corrected estimates (its `e(coefs)` the
# conventional ones) and `e(V)` the robust variances.

# %%
c1, c2 = m29.cutoff_results[0], m29.cutoff_results[1]
ex15_32 = c1["estimate_robust"] - c2["estimate_robust"]
ex15_32_se = np.sqrt(c1["se_robust"] ** 2 + c2["se_robust"] ** 2)
ex15_32_p = 2 * stats.norm.sf(abs(ex15_32 / ex15_32_se))
print(f"difference {ex15_32:.4f} (s.e. {ex15_32_se:.4f}), p = {ex15_32_p:.4f}")
