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
# # Chapter 27 — Semiparametric Regression
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 27,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch27.do`](stata/ch27.do) runs the comparable parts of the
# authors' `mus227semipar.do`; [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# StatsPAI has no `npregress` (cross-validated kernel or series regression),
# `semipar` or single-index (`sls`) estimator, so this chapter compares only
# the local linear and local constant fits — `sp.lpoly` at the bandwidths
# Stata uses — and the parametric regressions.
#
# Original code for this chapter:
# [`mus202psid92m.do`](original/mus202psid92m.do) and
# [`mus227semipar.do`](original/mus227semipar.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data, sim_csv, sample_rows
from musfit import Fit, summ

psid = read_data("mus202psid92m")
keep = psid[~((psid.earnings == 0) | psid.earnings.isna() | (psid.earnings > 145000))]
rows = pd.read_csv(sample_rows("ch27_sample", len(keep), round(0.05 * len(keep)), 10116))
d = keep.iloc[rows.row.to_numpy() - 1].reset_index(drop=True)
sec27_2_summ = summ(d, ["earnings", "hours", "age"])
sec27_2_ols = sp.regress("earnings ~ hours", data=d, robust="hc1")

# %% [markdown]
# ## 27.3 — Local linear and local constant regression
#
# ```stata
# npregress kernel earnings hours, kernel(epan2)
# npregress kernel earnings hours, kernel(epan2) meanbwidth(243, copy)
# npregress kernel earnings hours, kernel(epan2) estimator(constant) meanbwidth(243, copy)
# ```
# The cross-validated bandwidth Stata selects is 243.29; `sp.lpoly` takes it
# as given.

# %%
h_cv = 243.2947945115213
sec27_3_bwidth = h_cv
hours = d.hours.to_numpy(float)
for tag, h, degree in [("llcv", h_cv, 1), ("ll243", 243.0, 1), ("lc243", 243.0, 0)]:
    r = sp.lpoly(d, y="earnings", x="hours", degree=degree, kernel="epanechnikov", bandwidth=h, grid=hours)
    globals()[f"sec27_3_{tag}"] = summ(pd.DataFrame({f"m_{tag}": np.asarray(r.fitted)}), [f"m_{tag}"])
    print(tag, globals()[f"sec27_3_{tag}"].params[f"mean_m_{tag}"])

# %% [markdown]
# ## 27.5 — The partially linear design, with the correct quadratic

# %%
s = pd.read_csv(sim_csv("ch14_semi", 200, {"n1": "normal", "n2": "normal", "n3": "normal", "e": "normal"}, 10111))
s["x1"] = s.n1
s["x2"] = s.n2 + 0.5 * s.x1
s["z"] = s.n3 + 0.5 * s.x1
s["zsq"] = s.z ** 2
s["y"] = 1 + s.x1 + s.x2 + s.z + s.zsq + 2 * s.e
sec27_5_true = sp.regress("y ~ x1 + x2 + z + zsq", data=s, robust="hc1")

# %%
PARITY_NOTES = {
    "sec27_3_llcv": "the bandwidth is Stata's cross-validated one (sp has no bandwidth search for npregress)",
}
