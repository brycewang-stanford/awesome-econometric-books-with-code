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
# with `sp.series`, and the parametric regressions. StatsPAI 1.48.0 has no
# `semipar` (Robinson) or single-index (`sls`) estimator; the bootstraps and
# graphs are left out too.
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
# criterion and picks 1,470; Stata reports 243.29, where the criterion is
# higher (see the parity notes). The three fits below therefore take Stata's
# bandwidth as given, so that they compare the smoother itself.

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
# Stata's cross-validation chooses 3 knots; `sp.series` chooses none (a plain
# cubic), so the number of knots is compared on its own and the fit is
# computed with Stata's 3 knots, placed at the quartiles.

# %%
sec27_4_series_knots = float(sp.series("earnings ~ 1", d, "hours", basis="spline").model_info["order"])
ser = sp.series("earnings ~ 1", d, "hours", basis="spline", order=3, grid=np.array([1000.0, 2000.0, 3000.0]))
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
    "sec27_3_bwidth": "sp.lpoly(bandwidth=\"cv\") picks 1,470, the minimum of the leave-one-out criterion "
                      "(3.731e8); at Stata's 243.29 the criterion is 4.036e8 with two leave-one-out fits "
                      "that are not identified and are left out. Stata's npregress stops at a different "
                      "bandwidth",
    "sec27_3_llcv": "fitted at Stata's cross-validated bandwidth 243.29 (see sec27_3_bwidth)",
    "sec27_4_series_knots": "sp.series evaluates 0 to 8 knots and the leave-one-out criterion is lowest at 0 "
                            "(a cubic polynomial; mean 3.735e8); Stata's search stops at 3 knots (3.76e8, "
                            "the value sp.series also gives for 3 knots)",
    "sec27_4_series_fit": "the same 3-knot cubic spline; the fitted values agree to 2e-3 (the largest gap at "
                          "the minimum): Stata does not report where it puts the knots, sp.series puts them "
                          "at the quartiles",
    "sec27_4_series_at": "see sec27_4_series_fit: margins at 1,000-3,000 hours agree to 6e-4, their standard "
                         "errors to 1e-3",
}
