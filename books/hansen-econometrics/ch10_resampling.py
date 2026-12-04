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
# # Chapter 10 — Resampling Methods
#
# Hansen, *Econometrics*, Chapter 10 (Tables 10.2–10.4), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch10.do`](stata/ch10.do) runs the author's `chapter10.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# The jackknife is deterministic and is compared. Stata and NumPy draw
# different bootstrap resamples, so the bootstrap standard errors are shown
# with `sp.bootstrap` but not compared.
#
# Original code for this chapter: [`chapter10.do`](original/chapter10.do),
# [`chapter10.m`](original/chapter10.m) and the figure programs
# [`figure10_*.R`](original/) ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data, f32
from hfit import Fit, nl

cps = read_data("cps09mar")
cps["wage"] = f32(np.log(cps.earnings / (cps.hours * cps.week)))
cps["experience"] = cps.age - cps.education - 6
cps["exp2"] = f32(cps.experience ** 2 / 100)
mbf = (cps.race == 2) & (cps.marital <= 2) & (cps.female == 1)
small = cps[mbf & (cps.experience == 12)].reset_index(drop=True)

# %% [markdown]
# ## Table 10.2 — Jackknife standard errors for a coefficient, σ² and a predicted wage

# %%
sec10_2_hc2 = sp.regress("wage ~ education", data=small, robust="hc2")


def sigma2(m):
    return float((np.asarray(m.residuals()) ** 2).mean())


def mu16(m):
    return float(np.exp(16 * m.params["education"] + m.params["Intercept"] + sigma2(m) / 2))


sec10_2_sigma2 = sigma2(sec10_2_hc2)
sec10_2_mu = mu16(sec10_2_hc2)
sec10_2_jack = sp.jackknife(small, lambda d: sp.regress("wage ~ education", data=d))


def scalar_jack(data, stat, name):
    r = sp.jackknife(data, stat)
    return Fit(pd.Series({name: r.estimate}), pd.Series({name: r.se}), nobs=len(data))


sec10_2_jack_sigma2 = scalar_jack(small, lambda d: sigma2(sp.regress("wage ~ education", data=d)), "s2")
sec10_2_jack_mu = scalar_jack(small, lambda d: mu16(sp.regress("wage ~ education", data=d)), "mu")
print(sec10_2_jack.summary())
print("bootstrap se of mu (10,000 resamples):",
      round(sp.bootstrap(small, lambda d: mu16(sp.regress("wage ~ education", data=d)),
                         n_boot=1000, seed=13).se, 4))

# %% [markdown]
# ## Table 10.3 — The experience level with maximum wage, −50·β_exp/β_exp²

# %%
big = cps[mbf].reset_index(drop=True)
f = "wage ~ education + experience + exp2"
sec10_3_hc2 = sp.regress(f, data=big, robust="hc2")
sec10_3_delta = nl(sp.nlcom(sec10_3_hc2, "-50*experience/exp2"))


def theta(d):
    b = np.linalg.lstsq(np.column_stack([np.ones(len(d)), d.education, d.experience, d.exp2]),
                        d.wage, rcond=None)[0]
    return float(-50 * b[2] / b[3])


r = sp.jackknife(big, theta)
sec10_3_jack = Fit(pd.Series({"theta": r.estimate}), pd.Series({"theta": r.se}), nobs=len(big))
print(f"theta = {r.estimate:.3f}, delta-method se {sec10_3_delta.std_errors.iloc[0]:.3f}, jackknife se {r.se:.3f}")

# %% [markdown]
# ## Table 10.4 — Tracking: cluster-robust standard errors

# %%
ddk = read_data("DDK2011")
ddk["testscore"] = f32((ddk.totalscore - ddk.totalscore.mean()) / ddk.totalscore.std(ddof=1))
sec10_4_cluster = sp.regress("testscore ~ tracking", data=ddk, cluster="schoolid")
