# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 16 — Time as a continuous predictor
#
# Mitchell (2021), Chapter 16, with StatsPAI: minutes of sleep over days
# of observation, with a random intercept and a random slope of time per
# person (`sp.mixed`, Stata's `mixed`). The knot of the piecewise models,
# day 30, is our choice (the book's do-files are not public). The
# contrasts of slopes come from the random-intercept GLS fit (`xtreg, re`,
# `sp.panel`), in the do-file as here. (Since StatsPAI 1.48.0, `sp.lincom`
# and `sp.margins` also accept `sp.mixed` results.) Stata reference run:
# [`stata/ch16.do`](stata/ch16.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mixed sleep obsday \|\| id: obsday, cov(un)` | `sp.mixed(df, "sleep", ["obsday"], "id", x_random=["obsday"], method="ml")` |
# | `testparm` after `mixed` | `fit.wald_test([...])` |
# | `xtreg sleep obsday, re` | `sp.panel(df, "sleep ~ obsday", entity="id", time="t", method="re")` |
# | `lincom` after `xtreg` | `sp.lincom(fit, "obsday + C(group)[T.2]:obsday")` |
#
# `sp.panel` fails when the time variable is also a regressor (a
# duplicated column), so `t`, a copy of `obsday`, is the time index.

# %%
import numpy as np
import statspai as sp

import ivrm_data
from ivrmfit import lcs, order, test_dict, vc, wald


def sleep(name):
    d = ivrm_data.load(f"sleep_{name}.dta")
    d = d.astype({c: int for c in ("id", "group") if c in d.columns})
    d["t"] = d["obsday"]
    d["day1"] = np.minimum(d["obsday"], 30)
    d["day2"] = np.maximum(d["obsday"] - 30, 0)
    for k in (2, 3):
        if "group" in d.columns:
            d[f"g{k}"] = (d["group"] == k).astype(float)
            for v in ("obsday", "day1", "day2"):
                d[f"g{k}_{v}"] = d[f"g{k}"] * d[v]
    return d


def re(d, formula):
    return sp.panel(d, formula, entity="id", time="t", method="re")


def mixed(d, x, **kw):
    return sp.mixed(d, "sleep", x, "id", method="ml", **kw)


# %% [markdown]
# ## 16.2 Linear effect of time

# %%
d = sleep("conlin")
fit = mixed(d, ["obsday"], x_random=["obsday"])
sec16_2_mixed = order(fit, ["obsday"])
sec16_2_mixed_vc = vc(fit)
fit = re(d, "sleep ~ obsday")
sec16_2_re = order(fit, ["obsday"])
sec16_2_means = lcs(fit, [f"Intercept + {x}*obsday" for x in (1, 15, 30, 45)])

# %% [markdown]
# ## 16.3 Piecewise effect of time, knot at day 30

# %%
d = sleep("conpw")
fit = mixed(d, ["day1", "day2"])
sec16_3_mixed = order(fit, ["day1", "day2"])
sec16_3_mixed_vc = vc(fit)
fit = re(d, "sleep ~ day1 + day2")
sec16_3_re = order(fit, ["day1", "day2"])
sec16_3_change = lcs(fit, ["day2 - day1"])

# %% [markdown]
# ## 16.4 Time by group: linear

# %%
d = sleep("cat3conlin")
X = ["g2", "g3", "obsday", "g2_obsday", "g3_obsday"]
fit = mixed(d, X, x_random=["obsday"])
sec16_4_mixed = order(fit, X)
sec16_4_mixed_vc = vc(fit)
sec16_4_mixed_test = wald(fit, ["g2_obsday", "g3_obsday"])
fit = re(d, "sleep ~ C(group) * obsday")
sec16_4_re = order(fit, ["C(group)[T.2]", "C(group)[T.3]", "obsday", "C(group)[T.2]:obsday", "C(group)[T.3]:obsday"])
sec16_4_slopes = lcs(fit, ["obsday", "obsday + C(group)[T.2]:obsday", "obsday + C(group)[T.3]:obsday"])
sec16_4_test = test_dict(sp.test(fit, ["C(group)[T.2]:obsday = 0", "C(group)[T.3]:obsday = 0"]))
sec16_4_gaps = lcs(fit, [f"C(group)[T.{g}] + {x}*C(group)[T.{g}]:obsday" for x in (1, 45) for g in (2, 3)])

# %% [markdown]
# ## 16.5 Time by group: piecewise

# %%
d = sleep("cat3pw")
X = ["g2", "g3", "day1", "day2", "g2_day1", "g3_day1", "g2_day2", "g3_day2"]
fit = mixed(d, X)
sec16_5_mixed = order(fit, X)
sec16_5_mixed_vc = vc(fit)
sec16_5_mixed_test = wald(fit, ["g2_day1", "g3_day1", "g2_day2", "g3_day2"])
fit = re(d, "sleep ~ C(group) * (day1 + day2)")
sec16_5_re = order(fit, ["C(group)[T.2]", "C(group)[T.3]", "day1", "day2", "C(group)[T.2]:day1", "C(group)[T.3]:day1",
                         "C(group)[T.2]:day2", "C(group)[T.3]:day2"])
sec16_5_slopes = lcs(fit, [f"{v} + C(group)[T.{g}]:{v}" for v in ("day1", "day2") for g in (2, 3)])
sec16_5_test = test_dict(sp.test(fit, [f"C(group)[T.{g}]:{v} = 0" for v in ("day1", "day2") for g in (2, 3)]))
