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
# # Chapter 6 — Sampling
#
# Hansen, *Probability and Statistics for Economists*, Chapter 6: the
# empirical illustration of the sample mean, variance and correlation, on
# the wages of married Black female wage earners with 12 years of potential
# experience (n = 20). The author's program is `chapter6.R`; the do-file
# [`stata/ch06.do`](stata/ch06.do) repeats it and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`chapter6.R`](original/chapter6.R) and the
# figure programs [`figure6_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from hps_data import cps
from hpsfit import est, scalars

warnings.filterwarnings("ignore")

d = cps()
# dat[,11]==2 (Black), dat[,12]<=2 (married), dat[,2]==1 (female), experience 12
mbf = d[(d.race == 2) & (d.marital <= 2) & (d.female == 1) & (d.experience == 12)].reset_index(drop=True)
print(len(mbf))

# %% [markdown]
# ## Ex. 6.1 — Sample means, standard deviations, geometric mean and median
#
# ```r
# mwage <- mean(wage); swage <- sqrt(mean((wage-mwage)^2)); uswage <- sd(wage)
# gmean <- exp(mean(lwage)); medwage <- median(wage)
# ```
# ```stata
# summarize wage lwage education, detail
# ```
# The book reports both the standard deviation with divisor n and the
# unbiased one (divisor n − 1); `sp.sumstats` gives the latter.

# %%
st = sp.sumstats(mbf, vars=["wage", "lwage", "education"], output="numeric",
                 stats=["n", "mean", "sd", "median"], percentile_method="linear")
print(st)
n = int(st.loc["wage", "N"])
sd_n = {v: st.loc[v, "Std. Dev."] * np.sqrt((n - 1) / n) for v in ["wage", "lwage", "education"]}
ex6_1 = scalars(
    n=n,
    mean_wage=st.loc["wage", "Mean"], mean_lwage=st.loc["lwage", "Mean"],
    mean_education=st.loc["education", "Mean"],
    sdn_wage=sd_n["wage"], sdn_lwage=sd_n["lwage"], sdn_education=sd_n["education"],
    gmean=np.exp(st.loc["lwage", "Mean"]), median=st.loc["wage", "Median"],
    sd_wage=st.loc["wage", "Std. Dev."], sd_lwage=st.loc["lwage", "Std. Dev."], sd_education=st.loc["education", "Std. Dev."],
)
print(ex6_1.params)

# %% [markdown]
# ## Ex. 6.2 — Standard errors of the sample means
#
# ```r
# sewage <- sd(wage)/sqrt(n); seeducation <- sd(education)/sqrt(n)
# ```
# ```stata
# mean wage education
# ```

# %%
ci = sp.ci(mbf, ["wage", "education"])
print(ci)
ex6_2 = est(["wage", "education"], ci["mean"], ci["se"])

# %% [markdown]
# ## Ex. 6.3 — Covariance and correlation
#
# ```r
# c <- cov(wage, education); corr <- c/sd(wage)/sd(education)
# ```
# ```stata
# correlate wage education, covariance
# correlate wage education
# ```

# %%
print(sp.pwcorr(mbf, ["wage", "education"]))
cov = sp.pwcorr(mbf, ["wage", "education"], covariance=True, output="numeric").loc["wage", "education"]
ex6_3 = scalars(cov=cov, corr=cov / st.loc["wage", "Std. Dev."] / st.loc["education", "Std. Dev."])
print(ex6_3.params)
