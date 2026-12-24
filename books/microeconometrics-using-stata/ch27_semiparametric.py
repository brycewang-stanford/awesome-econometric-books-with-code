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
# This chapter compares the local linear and local constant fits of
# `npregress kernel` with `sp.lpoly`, the spline fit of `npregress series`
# with `sp.series`, and the parametric regressions. `semipar` (Robinson)
# and the single-index `sls` are not ported yet (StatsPAI 1.62.0 has
# `sp.semipar` and `sp.single_index`); the bootstraps and graphs are left out.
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
# `sp.lpoly(bandwidth="cv")` minimises the leave-one-out cross-validation
# criterion and picks 1,470. `npregress` reports 243.29, its starting value,
# where the criterion is higher (4.04e8 against 3.73e8). The bandwidth is
# therefore compared with the minimum of the same criterion found in the
# do-file by a grid search in Mata, and the three fits below take
# `npregress`'s bandwidth as given, so that they compare the smoother itself.

# %%
hours = d.hours.to_numpy(float)
sec27_3_bwidth = float(sp.lpoly(d, y="earnings", x="hours", degree=1, kernel="epanechnikov", bandwidth="cv",
                                grid=hours).bandwidth)
h_cv = 243.2947945115213                                   # Stata's e(bwidth)
for tag, h, degree in [("llcv", h_cv, 1), ("ll243", 243.0, 1), ("lc243", 243.0, 0)]:
    r = sp.lpoly(d, y="earnings", x="hours", degree=degree, kernel="epanechnikov", bandwidth=h, grid=hours)
    globals()[f"sec27_3_{tag}"] = summ(pd.DataFrame({f"m_{tag}": np.asarray(r.fitted)}), [f"m_{tag}"])
    print(tag, globals()[f"sec27_3_{tag}"].params[f"mean_m_{tag}"])

# %% [markdown]
# ## 27.4 — Series regression: a cubic spline
#
# ```stata
# npregress series earnings hours, spline criterion(cv)
# predict yhatnpseries
# margins, at(hours=(1000(1000)3000))
# ```
# `npregress` starts at one knot and stops at 3, a local minimum of the
# criterion; `sp.series` evaluates 0 to 8 knots and chooses none (a plain
# cubic). The number of knots is compared with the same search written out in
# the do-file; the fit is computed with `npregress`'s 3 knots, placed by
# Stata's rule (`knots="pctile"`).

# %%
sec27_4_series_knots = float(sp.series("earnings ~ 1", d, "hours", basis="spline", knots="pctile").model_info["order"])
ser = sp.series("earnings ~ 1", d, "hours", basis="spline", order=3, knots="pctile", grid=np.array([1000.0, 2000.0, 3000.0]))
sec27_4_series_fit = summ(pd.DataFrame({"yhatnpseries": ser.fitted_values()}), ["yhatnpseries"])
fn = ser.model_info["function"]
sec27_4_series_at = Fit(pd.Series(fn.fit.to_numpy(), index=["m1", "m2", "m3"]),
                        pd.Series(fn.se.to_numpy(), index=["m1", "m2", "m3"]))
print(fn)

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
    "sec27_3_bwidth": "the reference is the minimum of the leave-one-out criterion by a grid search in the do-file; "
        "npregress stays at its starting value 243.29, where the criterion is higher",
    "sec27_3_llcv": "fitted at npregress's bandwidth 243.29 (see sec27_3_bwidth)",
    "sec27_4_series_knots": "the reference is the minimum of the leave-one-out criterion over 0 to 8 knots, computed in the "
        "do-file; npregress stops at 3 knots, a local minimum",
}
