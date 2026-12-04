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
# # Chapter 6 — Getting a Little Jumpy: Regression Discontinuity Designs
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mostly Harmless Econometrics*
# (2009), Chapter 6, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch06.do`](stata/ch06.do) runs the same analysis in
# Stata; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Data: Lee (2008) (`individ_final.dta`, MHE Data Archive) and Angrist and
# Lavy (1999) (`final4.dta`, `final5.dta` with the authors' programs and
# `mmoulton_post.do`, Angrist Data Archive). The data of Figure 6.1.1 are
# simulated; `mhe_data.py` draws them once, so both programs fit the same
# points.
#
# Original code for this chapter:
# [`AngristLavy1999/`](original/AngristLavy1999/),
# [`public_use.do`](original/Lee2008/public_use.do) and
# [`mmoulton_post.do`](original/mmoulton_post.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from mhe_data import read_data
from moulton import Fit, mmoulton

# %% [markdown]
# ## Figure 6.1.1 — The sharp RD design
#
# Panel A: a linear conditional mean with a jump of 0.25 at x = 0.5;
# panel B: a nonlinear one with the same jump; panel C: a steep but
# continuous function that a linear fit on each side mistakes for a jump.
# Stata (the community code's `lfit`/`qfit`):
# ```stata
# reg y_linear x if x < 0.5
# reg y_nonlin x x2 if x < 0.5
# reg y_mistake x if x < 0.5
# ...
# ```

# %%
sim = read_data("fig6_1_1.csv")
sim["x2"] = sim.x**2
fits = {}
for s, side in [("l", sim.x < 0.5), ("r", sim.x > 0.5)]:
    d = sim[side]
    for tag, f in [("lin", "y_linear ~ x"), ("non", "y_nonlin ~ x + x2"), ("mis", "y_mistake ~ x")]:
        fits[(tag, s)] = globals()[f"ex6_1_1_{tag}_{s}"] = sp.regress(f, data=d)

fig, axes = plt.subplots(3, 1, figsize=(6, 9))
grid = {"l": np.linspace(0, 0.5, 50), "r": np.linspace(0.5, 1, 50)}
for ax, (tag, y, title) in zip(axes, [("lin", "y_linear", "A. Linear E[Y0|X]"),
                                      ("non", "y_nonlin", "B. Nonlinear E[Y0|X]"),
                                      ("mis", "y_mistake", "C. Nonlinearity mistaken for discontinuity")]):
    ax.scatter(sim.x, sim[y], s=8, color="black")
    for s in ("l", "r"):
        p, gx = fits[(tag, s)].params, grid[s]
        ax.plot(gx, p["Intercept"] + p["x"] * gx + (p["x2"] * gx**2 if "x2" in p else 0), color="black")
    if tag == "mis":
        gx = np.linspace(0, 1, 200)
        ax.plot(gx, 1 / (1 + np.exp(-25 * (gx - 0.5))), "--", color="gray")
    ax.axvline(0.5, ls="--", color="gray")
    ax.set_title(title, fontsize=10)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Figure 6.1.2 — The probability of winning election t+1 by the margin of victory in election t
#
# Lee (2008), U.S. House elections: the Democratic candidate's chance of
# winning next time jumps at a zero margin, while the number of past
# victories (a pre-treatment variable) does not. Local averages over bins of
# 0.005 and a logit with a quartic in the margin on each side. Stata (the
# community code):
# ```stata
# egen i005 = cut(difshare), at(-1(0.005)1.005)
# gen d = difshare >= 0
# logit myoutcomenext poly_1-poly_4 d d_poly_1-d_poly_4
# predict next_pr, pr
# collapse (mean) m_next=myoutcomenext mp_next=next_pr m_vic=mofficeexp, by(i005)
# ```

# %%
lee = read_data("individ_final.dta")
x = lee.difshare.astype(float)
cuts = -1 + 0.005 * np.arange(402)
k = np.searchsorted(cuts, x, side="right") - 1
lee["bin"] = np.where((x >= cuts[0]) & (x < cuts[-1]), k - 200, np.nan)  # bin start = bin/200
for p in range(1, 5):
    lee[f"poly_{p}"] = x**p
lee["d"] = (x >= 0).astype(int)
for p in range(1, 5):
    lee[f"d_poly_{p}"] = lee.d * lee[f"poly_{p}"]
ex6_1_2_logit = sp.logit(
    "myoutcomenext ~ poly_1 + poly_2 + poly_3 + poly_4 + d + d_poly_1 + d_poly_2 + d_poly_3 + d_poly_4", data=lee)
lee["next_pr"] = ex6_1_2_logit.predict(lee)
bins = lee.groupby("bin").agg(m_next=("myoutcomenext", "mean"), mp_next=("next_pr", "mean"),
                              m_vic=("mofficeexp", "mean"))
ex6_1_2_nbins = len(bins)
near = bins[(bins.index / 200 > -0.251) & (bins.index / 200 < 0.251)]
for b, row in near.iterrows():
    tag = f"m{-int(b)}" if b < 0 else f"p{int(b)}"
    globals()[f"ex6_1_2_next_{tag}"] = row.m_next
    globals()[f"ex6_1_2_fit_{tag}"] = row.mp_next
    globals()[f"ex6_1_2_vic_{tag}"] = row.m_vic

fig, axes = plt.subplots(2, 1, figsize=(6, 8))
xs = near.index / 200
for ax, (m, title) in zip(axes, [("m_next", "a. Probability of victory, election t+1"),
                                 ("m_vic", "b. No. of past victories as of election t")]):
    ax.scatter(xs, near[m], s=10, color="black", label="Local average")
    if m == "m_next":
        for side in (xs < 0, xs >= 0):
            ax.plot(xs[side], near.mp_next[side], color="gray", label="Logit fit" if side[-1] else None)
    ax.axvline(0, ls="--", color="gray")
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("Democratic vote share margin of victory, election t")
axes[0].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Figure 6.2.1 — Maimonides' rule: class size by enrollment
#
# Israeli schools split a grade into classes of at most 40, so predicted
# class size drops at enrollments of 41, 81, 121. Stata:
# ```stata
# keep if 1 < classize & classize < 45 & c_size > 5
# collapse classize, by(c_size)
# ```

# %%
fig, axes = plt.subplots(2, 1, figsize=(7, 7))
for ax, g in zip(axes, [5, 4]):
    d = read_data(f"final{g}.dta")
    d = d[(d.classize > 1) & (d.classize < 45) & (d.c_size > 5)]
    cs = d.groupby("c_size")["classize"].mean()
    globals()[f"ex6_2_1_g{g}_ncells"] = len(cs)
    for c, v in cs.items():
        globals()[f"ex6_2_1_g{g}_cs{int(c)}"] = v
    e = np.arange(1, 221)
    ax.plot(cs.index, cs, color="black", label="Actual class size")
    ax.plot(e, e / (np.floor((e - 1) / 40) + 1), "--", color="gray", label="Maimonides' rule")
    ax.set_title(f"{'A. Fifth' if g == 5 else 'B. Fourth'} grade", fontsize=10)
    ax.set_xlabel("Enrollment count")
    ax.set_ylabel("Class size")
axes[0].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Table 6.2.1 — OLS and fuzzy RD estimates of the effect of class size on fifth-grade test scores
#
# Fuzzy RD: Maimonides' rule `func1` = enrollment / (int((enrollment − 1)/40)
# + 1) instruments class size, controlling for the percent disadvantaged
# (`tipuach`) and smooth functions of enrollment. The discontinuity sample
# keeps schools with enrollments within ±5 of the cutoffs. Standard errors
# are corrected for clustering in schools with the Moulton factor
# (`mmoulton`, see [`moulton.py`](moulton.py)). Stata (the authors'
# `AngristLavy_Table2.do` and `AngristLavy_Table4.do`):
# ```stata
# g func1= c_size/(int((c_size-1)/40)+1)
# keep if 1<classize & classize<45 & c_size>5
# keep if c_leom==1 & c_pik<3
# mmoulton avgmath classize tipuach, cluvar(schlcode)
# ...
# keep if avgverb~=.
# mmoulton avgmath (classize=func1) tipu c_size, clu(schlcode) 2sls
# mmoulton avgmath (classize=func1) tipu if disc==1, clu(schlcode) 2sls
# ```

# %%
al = read_data("final5.dta")
for v in ["avgverb", "avgmath"]:
    al.loc[al[v] > 100, v] = al[v] - 100
al["func1"] = (al.c_size / ((al.c_size - 1) // 40 + 1)).astype("float32").astype(float)
al.loc[al.verbsize == 0, ["avgverb", "passverb"]] = np.nan
al.loc[al.mathsize == 0, ["avgmath", "passmath"]] = np.nan
al = al[(al.classize > 1) & (al.classize < 45) & (al.c_size > 5)]
al = al[(al.c_leom == 1) & (al.c_pik < 3)]

table = {}
for y in ["avgmath", "avgverb"]:
    globals()[f"ex6_2_1_mean_{y}"] = al[y].mean()
    for c, x in enumerate([["classize"], ["classize", "tipuach"], ["classize", "tipuach", "c_size"]], start=1):
        conv, moul = mmoulton(al, y, x, "schlcode")
        globals()[f"ex6_2_1_{y}_ols{c}"], globals()[f"ex6_2_1_{y}_ols{c}_m"] = conv, moul
        table[(y, f"OLS ({c})")] = f"{moul.params['classize']:.3f} ({moul.std_errors['classize']:.3f})"

iv = al[al.avgverb.notna()].copy()
iv["disc"] = (iv.c_size.between(36, 45) | iv.c_size.between(76, 85) | iv.c_size.between(116, 125)).astype(int)
# c_size is stored as int16: square it as a float (int16 wraps around above 181)
iv["c_size2"] = (iv.c_size.astype(float) ** 2 / 100).astype("float32").astype(float)
cs = iv.c_size
iv["trend"] = np.select(
    [cs.between(0, 40), cs.between(41, 80), cs.between(81, 120), cs.between(121, 160)],
    [cs, 20 + cs / 2, 100 / 3 + cs / 3, 130 / 3 + cs / 4], np.nan)
iv["trend"] = iv.trend.astype("float32").astype(float)
for y in ["avgmath", "avgverb"]:
    specs = [(iv, ["tipuach"]), (iv, ["tipuach", "c_size"]), (iv, ["tipuach", "c_size", "c_size2"]),
             (iv, ["trend"]), (iv[iv.disc == 1], ["tipuach"]), (iv[iv.disc == 1], ["tipuach", "c_size"])]
    for c, (d, x) in enumerate(specs, start=1):
        conv, moul = mmoulton(d, y, x, "schlcode", endog="classize", instrument="func1")
        globals()[f"ex6_2_1_{y}_iv{c}"], globals()[f"ex6_2_1_{y}_iv{c}_m"] = conv, moul
        table[(y, f"2SLS ({c})")] = f"{moul.params['classize']:.3f} ({moul.std_errors['classize']:.3f})"
print(pd.Series(table).unstack(0))

# %% [markdown]
# OLS suggests that bigger classes do *better* (0.32), because big classes
# are in big, advantaged schools. Controlling for `tipuach` removes most of
# that; the fuzzy RD estimates are negative: −0.23 to −0.44 math points per
# extra pupil (book: −0.230 (0.092), −0.261 (0.113), −0.185 (0.151),
# −0.443 (0.236)). The Moulton-corrected standard errors are about 25%
# larger than the conventional ones.
