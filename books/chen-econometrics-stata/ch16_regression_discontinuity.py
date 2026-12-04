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
# # Chapter 16 — Regression discontinuity design
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 16 (断点回归设计): the
# incumbency advantage in U.S. Senate elections (Cattaneo, Frandsen and
# Titiunik 2015), with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch16.do`](stata/ch16.do).
#
# `rdrobust y x` is `sp.rdrobust(df, y=..., x=...)`: the local linear
# estimate with the conventional and the robust bias-corrected standard
# errors, and the MSE-optimal bandwidths. `rddensity x` is
# `sp.rddensity(df, x=...)`.
#
# Original code for this chapter: [`Chapter_16.do`](original/Chapter_16.do)
# and [`Figure_16.3.do`](original/Figure_16.3.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import Fit, summ

df = read_data("rdrobust_senate")


def rd(res) -> Fit:
    """An ``sp.rdrobust`` result in the order ``prd`` exports ``rdrobust``:
    tau_cl (conventional s.e.), tau_bc (robust s.e.), h_l, h_r, b_l, b_r,
    N_h_l, N_h_r; N."""
    mi = res.model_info
    pair = lambda v: (float(v[0]), float(v[1])) if hasattr(v, "__len__") else (float(v), float(v))
    h, b = pair(mi["bandwidth_h"]), pair(mi["bandwidth_b"])
    rows = [("tau_cl", mi["conventional"]["estimate"], mi["conventional"]["se"]),
            ("tau_bc", mi["robust"]["estimate"], mi["robust"]["se"]),
            ("h_l", h[0], 0), ("h_r", h[1], 0), ("b_l", b[0], 0), ("b_r", b[1], 0),
            ("N_h_l", mi["n_effective_left"], 0), ("N_h_r", mi["n_effective_right"], 0)]
    return Fit(pd.Series({r[0]: float(r[1]) for r in rows}),
               pd.Series({r[0]: float(r[2]) for r in rows}),
               int(mi["n_left"] + mi["n_right"]))


def dens(res) -> Fit:
    """An ``sp.rddensity`` result in the order ``prdens`` exports ``rddensity``."""
    mi = res.model_info
    rows = [("f_l", mi["density_left"], mi["se_left"]), ("f_r", mi["density_right"], mi["se_right"]),
            ("T_q", res.estimate, 0), ("pv_q", res.pvalue, 0),
            ("h_l", mi["bandwidth_left"], 0), ("h_r", mi["bandwidth_right"], 0),
            ("N_h_l", mi["n_eff_left"], 0), ("N_h_r", mi["n_eff_right"], 0)]
    return Fit(pd.Series({r[0]: float(r[1]) for r in rows}),
               pd.Series({r[0]: float(r[2]) for r in rows}))


# %% [markdown]
# ## 16.1 — The data
#
# ```stata
# sysuse rdrobust_senate.dta, clear
# sum
# ```
# `vote` is the Democratic vote share in an election, `margin` the
# Democratic margin of victory in the previous election for the same seat
# (the running variable, cutoff 0).

# %%
num = [c for c in df.columns if c != "state"]
sec16_1_summ = summ(df, num)
print(sp.sumstats(df, vars=num, stats=["n", "mean", "sd", "min", "max"]))

# %% [markdown]
# ## 16.2 — Sharp RD with `rdrobust`
#
# ```stata
# rdrobust vote margin
# rdrobust vote margin, all
# ```
# `all` only adds the bias-corrected estimate with conventional standard
# errors to the output; StatsPAI reports all three rows every time.

# %%
fit = sp.rdrobust(df, y="vote", x="margin")
sec16_2_default = rd(fit)
sec16_2_all = rd(fit)
print(fit.summary())

# %% [markdown]
# ## 16.3 — Kernel and bandwidth choices
#
# ```stata
# rdrobust vote margin, kernel(uniform) all
# rdrobust vote margin, bwselect(msetwo) all
# rdrobust vote margin, bwselect(cerrd) all
# rdrobust vote margin, bwselect(certwo) all
# ```

# %%
sec16_3_uniform = rd(sp.rdrobust(df, y="vote", x="margin", kernel="uniform"))
sec16_3_msetwo = rd(sp.rdrobust(df, y="vote", x="margin", bwselect="msetwo"))
sec16_3_cerrd = rd(sp.rdrobust(df, y="vote", x="margin", bwselect="cerrd"))
sec16_3_certwo = rd(sp.rdrobust(df, y="vote", x="margin", bwselect="certwo"))
print(pd.DataFrame({k: v.params for k, v in
                    {"uniform": sec16_3_uniform, "msetwo": sec16_3_msetwo,
                     "cerrd": sec16_3_cerrd, "certwo": sec16_3_certwo}.items()}).round(3))

# %% [markdown]
# ## 16.4 — Adding covariates
#
# ```stata
# rdrobust vote margin, all covs(class termshouse termssenate)
# ```

# %%
sec16_4_covs = rd(sp.rdrobust(df, y="vote", x="margin", covs=["class", "termshouse", "termssenate"]))
print(sec16_4_covs.params.round(3))

# %% [markdown]
# ## 16.5 — A placebo outcome: state population
#
# ```stata
# rdrobust population margin, all
# ```
# Population is determined before the election, so it should not jump at
# the cutoff.

# %%
sec16_5_population = rd(sp.rdrobust(df, y="population", x="margin"))
print(sec16_5_population.params.round(1))

# %% [markdown]
# ## 16.6 — Manipulation test of the running variable
#
# ```stata
# rddensity margin, plot
# ```

# %%
dtest = sp.rddensity(df, x="margin")
sec16_6_rddensity = dens(dtest)
print(dtest.summary())
