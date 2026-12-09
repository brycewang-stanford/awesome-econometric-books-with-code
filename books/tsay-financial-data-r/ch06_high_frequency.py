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
# | `GeoSize(si, sim1)` (book script, a hand-written likelihood) | `sp.mle(loglik, start, data)` | `mlexp` |
# | `acd(x, order, cond.dist)` (book script) | `sp.acd(x, order, dist)` | no ACD command: the likelihood maximised in Mata (`tsml_fit`) |
#
# `polr` writes the ordered probit as `P(y <= j) = Phi(zeta_j - x'b)`, the
# same sign convention as `oprobit`, whose cut points are the `zeta`.
#
# **Not covered.** Realised volatility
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
from tsfit import lb, named_fit, scalars

PARITY_NOTES = {
    k: "same log likelihood as the Mata maximisation (to 1e-12 relative); on 37,674 durations the surface is flat "
       "near the maximum, so the estimates differ by up to 3e-5 (relative) and the standard errors, from two "
       "numerical Hessians (StatsPAI's and Mata's optimize), by up to 4e-3: numerical Hessians of this likelihood "
       "move by 1-2% with the difference step"
    for k in ["sec6_8_acd_exp", "sec6_8_acd_weibull", "sec6_8_acd12_weibull"]
}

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
# ### The size of a price change: geometric distributions
#
# ```r
# S=abs(da[,1]-4); Si=S[2:37715]; Sim1=S[1:37714]
# si=Si[Di==1]; sim1=Sim1[Di==1]; m3=GeoSize(si,sim1)      # rises
# nsi=Si[Di==-1]; nsim1=Sim1[Di==-1]; m4=GeoSize(nsi,nsim1) # falls
# ```
#
# `GeoSize` fits `P(S = s) = (1 - p)^(s-1) p`, s = 1, 2, ..., with
# `logit(p) = omega + beta S_{t-1}`, by a hand-written likelihood. In
# StatsPAI the same per-observation log likelihood goes to `sp.mle`, the
# counterpart of Stata's `mlexp`; standard errors are the inverse observed
# information on both sides.

# %%
S = np.abs(cpch - 4).astype(float)
sz = pd.DataFrame({"Si": S[1:], "Sim1": S[:-1], "Di": D[1:]})


def geo_ll(theta, d):
    p = 1 / (1 + np.exp(-(theta[0] + theta[1] * d["Sim1"].to_numpy())))
    return np.log(p) + (d["Si"].to_numpy() - 1) * np.log(1 - p)


geo = {}
for sign, name in ((1, "pos"), (-1, "neg")):
    g = sz[sz.Di == sign]
    p0 = 1 / (g.Si.mean() + 1)          # GeoSize's start: omega = logit(1/(mean + 1)), beta = 1
    geo[name] = sp.mle(geo_ll, {"omega": np.log(p0 / (1 - p0)), "beta": 1.0}, data=g)
sec6_7_geosize_pos, sec6_7_geosize_neg = geo["pos"], geo["neg"]
print(sec6_7_geosize_pos.summary(), sec6_7_geosize_neg.summary(), sep="\n")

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

# %% [markdown]
# ### ACD models of the adjusted durations
#
# ```r
# fit=m2$fitted.values; adjdt=dt/exp(fit)
# source("acd.R")
# m2=acd(adjdt,order=c(1,1),cond.dist="exp")
# m3=acd(adjdt,order=c(1,1),cond.dist="weibull")
# m5=acd(adjdt,order=c(1,2),cond.dist="weibull")
# adt1=adjdt[1:1200]; m6=acd(adt1,order=c(1,1),cond.dist="weibull"); ep6=m6$epsilon
# Box.test(ep6,lag=10,type='Ljung'); ... Box.test(ep6^2,lag=20,type='Ljung')
# ```
#
# The durations divided by their diurnal pattern follow `x_t = psi_t eps_t`,
# `psi_t = omega + alpha x_{t-1} + beta psi_{t-1}`: `sp.acd`, whose default
# `presample="tsay"` is Tsay's `acd.r` (`psi` before the first fitted
# observation is the mean duration; the likelihood starts at t = max(r, s)
# + 1). Stata has no ACD command: the reference maximises the same
# likelihoods with Mata's `optimize()` (`tsml_fit` in
# [`stata/tsml.do`](stata/tsml.do)), from `acd.r`'s starting values. The
# Weibull shape is `acd.r`'s (the Weibull scaled to mean one).

# %%
adj = dt / np.exp(np.asarray(sec6_8_duration.fitted_values(), float))
ACD = {"omega": "omega", "alpha[1]": "alpha1", "beta[1]": "beta1"}
a_exp = sp.acd(adj, order=(1, 1), dist="exponential")
sec6_8_acd_exp = named_fit(a_exp, ACD, nobs=a_exp.n)
a_wei = sp.acd(adj, order=(1, 1), dist="weibull")
sec6_8_acd_weibull = named_fit(a_wei, {**ACD, "shape": "shape"}, nobs=a_wei.n)
a_wei12 = sp.acd(adj, order=(1, 2), dist="weibull")
sec6_8_acd12_weibull = named_fit(a_wei12, {**ACD, "beta[2]": "beta2", "shape": "shape"}, nobs=a_wei12.n)
a_sub = sp.acd(adj[:1200], order=(1, 1), dist="weibull")
sec6_8_acd_sub = named_fit(a_sub, {**ACD, "shape": "shape"}, nobs=a_sub.n)
ep6 = np.asarray(a_sub.residuals)[a_sub.n - a_sub.n_used:]
q, q2 = lb(ep6, [10, 20]).params, lb(ep6 ** 2, [10, 20]).params
sec6_8_acd_sub_lb = scalars(Q10=q["Q10"], Q20=q["Q20"], Qsq10=q2["Q10"], Qsq20=q2["Q20"])
print(a_exp.summary(), a_wei.summary(), a_wei12.summary(), a_sub.summary(), sec6_8_acd_sub_lb, sep="\n")
