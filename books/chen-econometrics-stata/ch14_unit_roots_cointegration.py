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
# # Chapter 14 — Unit roots and cointegration
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 14 (单位根与协整): the
# OLS estimate of a unit root and a spurious regression by simulation,
# Dickey-Fuller tests on the Nelson-Plosser data, and the Johansen analysis
# of the demand for money (`mpyr.dta`: real money, income and the interest
# rate, 1900-1989), with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch14.do`](stata/ch14.do).
#
# The simulations use the draws of `cq_sim.py`, which the Stata run reads too
# (Stata's and NumPy's random numbers differ); the book's 1,000 replications
# of 1,000 steps and its 10,000-step walks are kept. Section 14.7 and the
# `tsline` / `kdensity` / `vecstable, graph` commands are graphs only.
#
# Original code for this chapter: [`Chapter_14.do`](original/Chapter_14.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cq_sim import read_sim
from cqfit import Fit, scalars, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)

# %% [markdown]
# ## 14.4 — The OLS estimate of a unit root
#
# ```stata
# program randwalk,rclass
#   drop _all
#   set obs 1000
#   gen eps=rnormal()
#   gen y=sum(eps)
#   gen t=_n
#   tsset t
#   reg y L.y
#   return scalar b1=_b[L.y]
# end
# simulate beta=r(b1),seed(10101) reps(1000): randwalk
# kdensity beta
# ```
#
# The estimates pile up just below one: OLS is superconsistent, with a
# skewed (Dickey-Fuller) limit distribution. `gen` and `simulate` store floats.

# %%
mc = read_sim("mc_ch14_randwalk")
walks = mc.eps.to_numpy().reshape(-1, 1000)
beta = []
for eps in walks:
    w = pd.DataFrame({"y": f32(np.cumsum(eps))})
    w["L_y"] = w.y.shift(1)
    beta.append(sp.regress("y ~ L_y", data=w, coef_only=True).params["L_y"])
sims = pd.DataFrame({"beta": f32(beta)})
sec14_4_beta = summ(sims, ["beta"])
print(sp.sumstats(sims, vars=["beta"], stats=["n", "mean", "sd", "min", "p50", "max"]))

# %% [markdown]
# ### Spurious regression
#
# ```stata
# drop _all
# set obs 10000
# set seed 1234
# gen u=rnormal()
# gen y=sum(u)
# set seed 12345
# gen v=rnormal()
# gen x=sum(v)
# reg y x
# reg u v
# ```

# %%
sp_ = read_sim("sim_ch14_spurious")
sp_["y"] = f32(np.cumsum(sp_.u))
sp_["x"] = f32(np.cumsum(sp_.v))
sec14_4_spurious = sp.regress("y ~ x", data=sp_)
sec14_4_spurious_fit = scalars(r2=sec14_4_spurious.r2, F=sec14_4_spurious.diagnostics["F-statistic"])
sec14_4_iid = sp.regress("u ~ v", data=sp_)
sec14_4_iid_fit = scalars(r2=sec14_4_iid.r2, F=sec14_4_iid.diagnostics["F-statistic"])
print(sec14_4_spurious.summary())
print(sec14_4_iid.summary())

# %% [markdown]
# ## 14.6 — Dickey-Fuller tests on the Nelson-Plosser data
#
# ```stata
# use nelson_plosser.dta,clear
# dfuller lrgnp,trend
# dfuller lrgnp,lags(9) trend reg
# dfuller lrgnp,lags(1) trend reg
# dfuller d.lrgnp
# dfuller lun,lags(3) reg
# ```
#
# `sp.unitroot` returns the statistic, MacKinnon's p-value and the
# coefficient on the lagged level, but not the rest of the test regression
# that `dfuller, regress` prints; that regression is fitted here with
# `sp.regress` (`dfuller`'s `_trend` counts years from the first one with
# data on the series). `critical_values="fuller"` interpolates Fuller's
# table as `dfuller` does; the default is MacKinnon's response surface.

# %%
np_ = read_data("nelson_plosser").sort_values("year").reset_index(drop=True)
np_["dlrgnp"] = np_.lrgnp.diff()


def dfuller(col, trend, lags):
    r = sp.unitroot(np_, col, test="adf", trend=trend, lags=lags, time="year",
                    critical_values="fuller")
    cv = r.critical_values
    return (scalars(Zt=r.statistic, p=r.pvalue, N=r.n_obs),
            scalars(cv1=cv["1%"], cv5=cv["5%"], cv10=cv["10%"]), r)


def adf_regression(col, trend, lags):
    """The regression `dfuller, regress` prints: D.y on L.y, the lagged differences, _trend."""
    w = pd.DataFrame({"D": np_[col].diff(), "L1": np_[col].shift(1)})
    for k in range(1, lags + 1):
        w[f"LD{k}"] = np_[col].diff().shift(k)
    rhs = ["L1"] + [f"LD{k}" for k in range(1, lags + 1)]
    if trend == "ct":
        w["trend"] = np_.year - np_.year[np_[col].notna()].min()
        rhs.append("trend")
    return sp.regress("D ~ " + " + ".join(rhs), data=w)


sec14_6_df1, sec14_6_df1_cv, r = dfuller("lrgnp", "ct", 0)
print(r.summary())
sec14_6_df9, sec14_6_df9_cv, _ = dfuller("lrgnp", "ct", 9)
sec14_6_df9_reg = adf_regression("lrgnp", "ct", 9)
sec14_6_df2, sec14_6_df2_cv, _ = dfuller("lrgnp", "ct", 1)
sec14_6_df2_reg = adf_regression("lrgnp", "ct", 1)
print(sec14_6_df2_reg.summary())
sec14_6_dfd, sec14_6_dfd_cv, _ = dfuller("dlrgnp", "c", 0)
sec14_6_dfun, sec14_6_dfun_cv, _ = dfuller("lun", "c", 3)
sec14_6_dfun_reg = adf_regression("lun", "c", 3)

# %% [markdown]
# ## 14.9 — Cointegration: the demand for money
#
# ```stata
# use mpyr.dta,clear
# varsoc logmr logy r
# vecrank logmr logy r,lags(2) trend(trend) max
# vec logmr logy r,lags(2) rank(1)
# veclmar
# vecstable,graph
# reg logmr logy r
# ```
#
# Stata's `lags(2)` counts lags of the levels; StatsPAI's `lags` counts lagged
# differences, so it is `lags=1`. `trend(trend)` is `trend="ct"`.

# %%
mp = read_data("mpyr").sort_values("year").reset_index(drop=True)
v = ["logmr", "logy", "r"]
vs = sp.varsoc(mp, v, maxlag=4)
print(vs)
terms = {}
for lag, row in vs.iterrows():
    terms.update({f"LL{lag}": row["LL"], f"FPE{lag}": row["FPE"], f"AIC{lag}": row["AIC"],
                  f"HQIC{lag}": row["HQIC"], f"SBIC{lag}": row["SBIC"]})
    if lag > 0:
        terms.update({f"LR{lag}": row["LR"], f"p{lag}": row["p"]})
sec14_9_varsoc = scalars(**terms, N=vs.attrs["n"])

tr = sp.johansen(mp, v, lags=1, trend="ct", test="trace")
mx = sp.johansen(mp, v, lags=1, trend="ct", test="maxeig")
print(tr.summary())
sec14_9_trace = scalars(**{f"r{j}": s for j, s in enumerate(tr.test_stats)})
sec14_9_maxeig = scalars(**{f"r{j}": s for j, s in enumerate(mx.test_stats)})
sec14_9_eigen = scalars(**{f"l{j + 1}": s for j, s in enumerate(tr.eigenvalues)})
sec14_9_rank = scalars(trace=tr.rank)
# The log likelihood of each rank, which vecrank prints, is not on the johansen
# result: ranks 1 and 2 come from sp.vec, ranks 0 and 3 follow from them and
# the eigenvalues, LL(r) - LL(r-1) = -T/2 log(1 - lambda_r).
T, lam = tr.n_used, tr.eigenvalues
ll1 = sp.vec(mp, v, lags=1, rank=1, trend="ct").log_likelihood
ll2 = sp.vec(mp, v, lags=1, rank=2, trend="ct").log_likelihood
sec14_9_vecrank_ll = scalars(r0=ll1 + T / 2 * np.log(1 - lam[0]), r1=ll1, r2=ll2,
                             r3=ll2 - T / 2 * np.log(1 - lam[2]))

vecm = sp.vec(mp, v, lags=1, rank=1)
print(vecm.summary())
b, se = {}, {}
for eq, tab in vecm.coefs.items():
    for term in tab.index:
        b[f"{eq}_{term}"], se[f"{eq}_{term}"] = tab.loc[term, "coef"], tab.loc[term, "se"]
sec14_9_vec = Fit(pd.Series(b), pd.Series(se), vecm.n_obs)
sec14_9_beta = Fit(vecm.beta.loc[["logy", "r"], "_ce1"], vecm.beta_se.loc[["logy", "r"], "_ce1"])
sec14_9_beta_cons = scalars(cons=vecm.beta.loc["_cons", "_ce1"])
sec14_9_vec_fit = scalars(ll=vecm.log_likelihood, detsig=vecm.det_sigma, aic=vecm.aic, hqic=vecm.hqic,
                          sbic=vecm.bic)

lm = vecm.lm_test()
print(lm)
sec14_9_veclmar = scalars(**{k: v for _, row in lm.iterrows()
                             for k, v in ((f"chi2_{row['lag']:.0f}", row["chi2"]),
                                          (f"df_{row['lag']:.0f}", row["df"]),
                                          (f"p_{row['lag']:.0f}", row["p"]))})
st = vecm.stability()
print(st)
sec14_9_vecstable = scalars(**{f"mod{j + 1}": m for j, m in enumerate(st["modulus"])})

sec14_9_ols = sp.regress("logmr ~ logy + r", data=mp)
print(sec14_9_ols.summary())

# %%
PARITY_NOTES = {
    **{f"sec14_6_{k}_cv": "StatsPAI option: critical_values='fuller' interpolates Fuller's table, as dfuller; the "
                          "default is MacKinnon's response surface, which differs by up to 0.7%"
       for k in ("df1", "df9", "df2", "dfd", "dfun")},
    "sec14_9_vecrank_ll": "ranks 0 and 3 derived from sp.vec log likelihoods and the eigenvalues "
                          "(the johansen result has no log likelihood by rank)",
}
