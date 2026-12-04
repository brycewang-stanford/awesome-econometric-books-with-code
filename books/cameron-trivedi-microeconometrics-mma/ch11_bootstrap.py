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
# # Chapter 11 — Bootstrap Methods
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 11.3 (`mma11p1boot.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch11.do`](stata/ch11.do).
#
# An exponential regression with 50 generated observations (the book's
# `mma11p1boot.asc`), $E[y|x,z] = \exp(-2 + 2x + 2z)$. The book's `ereg`
# reports the log expected-time form, which is `sp.survreg(dist="exponential")`.
# The 999 pairs-bootstrap resamples are drawn once in `mma_sim.py` and used
# by both programs: bootstrap standard errors, the percentile interval, the
# percentile-t (asymptotic refinement) interval and the symmetric
# percentile-t critical value for the coefficient of $z$.
#
# Original code for this chapter: [`mma11p1boot.do`](original/mma11p1boot.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mma_sim import boot_counts, resample
from mmafit import scalars, stata_pctile

d = read("mma11p1boot.asc", names=["y", "x", "z"])
d["fail"] = 1.0


def ereg(data):
    return sp.survreg(data=data, duration="y", event="fail", x=["x", "z"], dist="exponential")


sec11_3_ereg = ereg(d)
print(sec11_3_ereg.summary())
bx, bz = sec11_3_ereg.params["x"], sec11_3_ereg.params["z"]
sez = sec11_3_ereg.std_errors["z"]

# %%
W = boot_counts("ch11_ereg", len(d), 999, 20001)
reps = []
for c in W.columns:
    m = ereg(resample(d, W[c]))
    reps.append([m.params["x"], m.params["z"], m.std_errors["x"], m.std_errors["z"]])
B = pd.DataFrame(reps, columns=["bx", "bz", "sex", "sez"])
sebx, sebz = B.bx.std(ddof=1), B.bz.std(ddof=1)
sec11_3_boot_se = scalars(se_bx=sebx, se_bz=sebz, n_valid=len(B))
sec11_3_percentile_ci_z = scalars(lo=stata_pctile(B.bz, 2.5), hi=stata_pctile(B.bz, 97.5))
tz = (B.bz - bz) / B.sez
t_lo, t_hi = stata_pctile(tz, 2.5), stata_pctile(tz, 97.5)
sec11_3_percentile_t_z = scalars(t_lo=t_lo, t_hi=t_hi, lo=bz + t_lo * sez, hi=bz + t_hi * sez)
sec11_3_symmetric_t_z = scalars(t95=stata_pctile(tz.abs(), 95), wald_boot_se=bz / sebz)
print(pd.DataFrame({"estimate": [bx, bz], "usual se": sec11_3_ereg.std_errors[["x", "z"]].values,
                    "bootstrap se": [sebx, sebz]}, index=["x", "z"]).round(4))
print("percentile-t 95% interval for b_z:", round(bz + t_lo * sez, 4), round(bz + t_hi * sez, 4))
ax = tz.plot.kde(title="Bootstrap t-statistic for b_z")
