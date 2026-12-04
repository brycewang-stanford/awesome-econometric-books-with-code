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
# # Chapter 6 — High-frequency financial data
#
# Tsay, *An Introduction to Analysis of Financial Data with R* (2012),
# Chapter 6 (`ch6rscripts.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# Trades of Caterpillar (CAT) stock on 4 January 2010 and on 4–8 January
# 2010, from the TAQ database.
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `MASS::polr(y ~ ..., method="probit")` | `sp.oprobit(...)` | `oprobit` |
# | `glm(y ~ x, family="binomial")` | `sp.logit(...)` | `logit` |
# | `lm(log(dt) ~ f1 + f1^2)` | `sp.regress(...)` | `regress` |
#
# `polr` writes the ordered probit as `P(y <= j) = Phi(zeta_j - x'b)`, the
# same sign convention as `oprobit`, whose cut points are the `zeta`.
#
# **Not covered.** The decomposition model's geometric size equations
# (`GeoSize.R`, a hand-written likelihood), the ACD duration models
# (`acd.R`): StatsPAI and Stata have neither. Realised volatility
# (`hfanal.R`, `hf2ts.R`): the January–May 2010 TAQ files it reads are not
# among the book's data files. Plots.
#
# Original code for this chapter:
# [`ch6rscripts.txt`](original/ch6rscripts.txt) and
# [`hfanal.r`](original/hfanal.r) ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ts_data import read

# %% [markdown]
# ## 6.6 — Ordered probit of the price-change category
#
# ```r
# vol=da$size/100; cpch=da1[,1]; pch=da1[,2]; cf=as.factor(cpch)
# y=cf[4:37715]; y1=cf[3:37714]; y2=cf[2:37713]
# vol=vol[2:37716]; v2=vol[2:37713]
# cp1=pch[3:37714]; cp2=pch[2:37713]; cp3=pch[1:37712]
# m1=polr(y~v2+cp1+cp2+cp3+y1+y2,method="probit")
# ```
#
# The categories of the price change run from 1 (the largest fall) to 7
# (the largest rise); 4 is no change. The lagged categories enter as
# indicators with category 1 as the base, as `polr` codes a factor.

# %%
vol = read("taq-cat-t-jan042010")["size"].to_numpy() / 100
ch = read("taq-cat-cpch-jan042010", header=False)
cpch, pch = ch.V1.to_numpy().astype(int), ch.V2.to_numpy()
n = len(cpch)                 # 37715 price changes
vol = vol[1:]                 # volume of the trade that made each change
d = pd.DataFrame({"y": cpch[3:n], "v2": vol[1:n - 2],
                  "cp1": pch[2:n - 1], "cp2": pch[1:n - 2], "cp3": pch[0:n - 3]})
for lag, src in ((1, cpch[2:n - 1]), (2, cpch[1:n - 2])):
    for k in range(2, 8):
        d[f"y{lag}_{k}"] = (src == k).astype(float)
xs = ["v2", "cp1", "cp2", "cp3"] + [f"y1_{k}" for k in range(2, 8)] + [f"y2_{k}" for k in range(2, 8)]
sec6_6_oprobit = sp.oprobit("y ~ " + " + ".join(xs), data=d)
print(sec6_6_oprobit.summary())

# %% [markdown]
# ## 6.7 — Decomposition model: is there a price change, and its direction
#
# ```r
# A[pch != 0]=1; D=sign(pch); Ai=A[2:37715]; Aim1=A[1:37714]
# m1=glm(Ai~Aim1,family="binomial")
# di=Di[Ai==1]; dim1=Dim1[Ai==1]; di=(di+abs(di))/2
# m2=glm(di~dim1,family="binomial")
# ```

# %%
A = (pch != 0).astype(float)
D = np.sign(pch)
ads = pd.DataFrame({"Ai": A[1:], "Aim1": A[:-1], "Di": D[1:], "Dim1": D[:-1]})
sec6_7_logit_a = sp.logit("Ai ~ Aim1", data=ads)
dd = ads[ads.Ai == 1].assign(di=lambda x: (x.Di > 0).astype(float), dim1=lambda x: x.Dim1)
sec6_7_logit_d = sp.logit("di ~ dim1", data=dd)
print(sec6_7_logit_a.summary(), sec6_7_logit_d.summary(), sep="\n")

# %% [markdown]
# ## 6.8 — Durations: the diurnal pattern of log durations, 4–8 January 2010
#
# ```r
# sec=3600*da$hour+60*da$minute+da$second
# sec=sec[-c(idx,jdx)]   # 9:30 to 16:00 only
# dt=diff(sec); kdx = dt > 0; ti=sec[-1][kdx]; dt=dt[kdx]
# f1=(ti-lunch)/st; m2=lm(log(dt)~f1+f1^2)
# ```
#
# Durations between trades in seconds, positive ones only; `f1` is the time
# of day measured from noon in units of the 6.5-hour session. As in the
# book, the durations that span the overnight gap are kept.

# %%
t = read("taq-cat-t-jan04t082010")
sec = 3600 * t.hour.to_numpy() + 60 * t.minute.to_numpy() + t.second.to_numpy()
sec = sec[(sec >= 3600 * 9 + 30 * 60) & (sec <= 3600 * 16)]
dt = np.diff(sec)
ti = sec[1:][dt > 0]
dt = dt[dt > 0]
f1 = (ti - 3600 * 12) / (3600 * 6.5)
dur = pd.DataFrame({"ldt": np.log(dt), "f1": f1, "f1sq": f1 ** 2})
sec6_8_duration = sp.regress("ldt ~ f1 + f1sq", data=dur)
print(len(dt), sec6_8_duration.summary(), sep="\n")
