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
# # Chapter 5 — Simulation
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 5,
# the regression experiments, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch05.do`](stata/ch05.do) runs them in Stata;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Most of the chapter shows Stata's random-number generators (uniform,
# normal, truncated, Halton draws, Monte Carlo integration); those numbers
# depend on Stata's generator and are not reproduced. For the regression
# experiments the draws are made once by `mus_data.mc_csv` and read by both
# programs, so every replication is the same in Stata and Python (1,000
# replications of N = 150).
#
# Original code for this chapter: [`mus205sim.do`](original/mus205sim.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from mus_data import mc_csv, sim_csv
from musfit import Fit


def summary_fit(values) -> Fit:
    """Mean (and standard deviation) of a Monte Carlo statistic."""
    v = pd.Series(values, dtype=float)
    return Fit(pd.Series({"mean": v.mean()}), pd.Series({"mean": v.std(ddof=1)}))


# %% [markdown]
# ## OLS with skewed errors
#
# y = 1 + βx + (χ²(1) − 1) with x ~ χ²(1): the errors are skewed, yet with
# N = 150 the t statistic of the true null β = 2 is close to t(148) and the
# test rejects about 5% of the time. With β = 2.1 the rejection rate is the
# power of the test against a 0.1 departure.

# %%
mc = pd.read_csv(mc_csv("ch05_chi2", 150, {"a": "chi2_1", "b": "chi2_1"}, 10103))
tc = stats.t.ppf(0.975, 148)
for beta in (2, 2.1):
    nm = str(beta).replace(".", "p")
    rows = []
    for _, d in mc.groupby("rep"):
        f = sp.regress("y ~ a", data=d.assign(y=1 + beta * d.a + d.b - 1))
        b, s = f.params["a"], f.std_errors["a"]
        rows.append({"b2": b, "se2": s, "t2": (b - 2) / s, "r2": float(abs((b - 2) / s) > tc)})
    sim = pd.DataFrame(rows)
    for v in sim:
        globals()[f"sec5_7_b{nm}_{v}"] = summary_fit(sim[v])
    print(f"beta = {beta}: mean b {sim.b2.mean():.4f}, rejection rate {sim.r2.mean():.3f}")
    if beta == 2:
        t2 = np.sort(sim.t2.to_numpy())
        # Stata's centile: the (n+1)p-th order statistic, interpolated
        def centile(p, x=t2):
            h = (len(x) + 1) * p
            lo = int(np.floor(h))
            return x[lo - 1] + (h - lo) * (x[lo] - x[lo - 1])
        sec5_7_t_p025, sec5_7_t_p975 = centile(0.025), centile(0.975)
print(f"2.5% and 97.5% quantiles of t: {sec5_7_t_p025:.3f}, {sec5_7_t_p975:.3f} (t(148): ±{tc:.3f})")

# %% [markdown]
# One large sample (N = 10,000) of the same model, and a regressor measured
# with error: x = x* + v with var(x*) = 9 and var(v) = 1, so OLS on x is
# attenuated towards 9/10 of the true slope of 1.

# %%
big = pd.read_csv(sim_csv("ch05_chi2_large", 10000, {"a": "chi2_1", "b": "chi2_1"}, 10105))
big["y"] = (1 + 2 * big.a + big.b - 1).astype("float32").astype(float)
sec5_7_large = sp.regress("y ~ a", data=big)
me = pd.read_csv(sim_csv("ch05_measerr", 10000, {"xs": "normal", "u": "normal", "v": "normal"}, 10106))
me["xstar"] = (3 * me["xs"]).astype("float32").astype(float)
me["y"] = (me.xstar + me.u).astype("float32").astype(float)
me["x"] = (me.xstar + me.v).astype("float32").astype(float)
sec5_7_measerr = sp.regress("y ~ x - 1", data=me)
print(f"slope with measurement error: {sec5_7_measerr.params['x']:.4f}")

# %% [markdown]
# ## An endogenous regressor
#
# x = z + u + v and y = 10 + 2x + u: x is correlated with the error u, so
# OLS is inconsistent (it converges to 2 + 1/3).

# %%
en = pd.read_csv(mc_csv("ch05_endog", 150, {"u": "normal", "z": "normal", "v": "normal"}, 10104))
en["x"] = en.z + en.u + en.v
en["y"] = 10 + 2 * en.x + en.u
rows = []
for _, d in en.groupby("rep"):
    f = sp.regress("y ~ x", data=d)
    rows.append({"b2": f.params["x"], "se2": f.std_errors["x"],
                 "r2": float(sp.test(f, "x = 0")["pvalue"] < 0.05)})
sim = pd.DataFrame(rows)
for v in sim:
    globals()[f"sec5_7_endog_{v}"] = summary_fit(sim[v])
print(sim.mean().round(4))
