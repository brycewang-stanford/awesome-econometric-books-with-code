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
# # Chapter 8 — Dynamic panel data models
#
# Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021), Chapter 8,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI), following
# Solomon Negash's Stata companion. Stata reference:
# [`stata/ch08.do`](stata/ch08.do).
#
# | Stata (`xtabond2`) | StatsPAI |
# |---|---|
# | `xtabond2 y L.y x, gmm(L.y, collapse) iv(x) noleveleq robust` | `sp.xtabond(d, y=, x=, id=, time=, lags=1, collapse=True, robust=True)` |
# | `... twostep` (Windmeijer-corrected SEs) | `sp.xtabond(..., twostep=True, singular_weight="invsym")` |
# | `xtabond2 ... robust` without `noleveleq` (system GMM) | `sp.xtabond(..., method="system")` |
#
# Baltagi's cigarette demand equation (46 states, 1963–1992): log sales per
# head on its lag, the log real price, the log minimum real price in
# neighbouring states, log real income per head and the year dummies
# Negash keeps (1965, 1970, 1972–1991).
#
# **Two-step GMM.** The tables of the book are two-step estimates with
# Windmeijer's correction. With 53 (55) instruments for 46 states the
# two-step weight matrix is singular. Stata warns and uses a generalized
# inverse; `sp.xtabond` refuses by default and, with
# `singular_weight="invsym"`, uses the same generalized inverse as
# `xtabond2`. The one-step robust estimates are compared as well.
#
# **Not covered.** The Keane–Runkle estimates of Tables 8.4 and 8.5
# (Negash's `xtkr`): StatsPAI has no Keane–Runkle (forward-filtering 2SLS)
# estimator. Tables 8.6–8.7 (the democracy equation of Acemoglu et al.):
# the data are not among the book's files.
#
# Original code for this chapter:
# [`baltagi_panel_data_stata.txt`, lines 1909–2137](original/negash-stata/baltagi_panel_data_stata.txt#L1909-L2137)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
import bal_data as bd
from bal_fit import gmm_fit, scalars

sargan_note = ("the Arellano-Bond AR tests match; the Sargan statistic differs by the factor 1288 / (1288 - K): "
               "StatsPAI estimates the error variance with the divisor N - K, xtabond2 with N (the 1288 "
               "differenced observations); times 1288 / (1288 - K) StatsPAI's value is Stata's to 1e-11")
two_note = ("the Arellano-Bond AR tests and Hansen's J match; the Sargan statistic (the one-step one, as in "
            "xtabond2) differs by the factor 1288 / (1288 - K): StatsPAI estimates the error variance with the "
            "divisor N - K, xtabond2 with N")
PARITY_NOTES = {"ex8_2_tests": two_note, "ex8_3_tests": two_note,
                "ex8_2_onestep_tests": sargan_note, "ex8_3_onestep_tests": sargan_note}

cig = bd.cigarettes()
x = ["lnrp", "lnrpn", "lnrdi", "dum3", "dum8"] + [f"dum{k}" for k in range(10, 30)]
gmm = dict(y="lnc", x=x, id="state", time="yr", lags=1, collapse=True, robust=True)


def tests(r, hansen=True):
    m = r.model_info
    t = dict(ar1=m["ar1_z"], ar2=m["ar2_z"], sargan=m["sargan_stat"])
    if hansen:
        t["hansen"] = m["hansen_stat"]
    return scalars(**t)


# %% [markdown]
# ## Table 8.2 — Arellano–Bond difference GMM
#
# ```stata
# xtabond2 lnc L.lnc lnrp lnrpn lnrdi `d', gmm(L.lnc, collapse) iv(lnrp lnrpn lnrdi `d') noleveleq robust twostep
# xtabond2 lnc L.lnc lnrp lnrpn lnrdi `d', gmm(L.lnc, collapse) iv(lnrp lnrpn lnrdi `d') noleveleq robust
# ```

# %%
r = sp.xtabond(cig, twostep=True, singular_weight="invsym", **gmm)
ex8_2, ex8_2_tests = gmm_fit(r), tests(r)
print(r.detail.round(4).to_string())
print(ex8_2_tests)

r = sp.xtabond(cig, **gmm)
ex8_2_onestep, ex8_2_onestep_tests = gmm_fit(r), tests(r, hansen=False)
print(r.detail.round(4).to_string())
print(ex8_2_onestep_tests)

# %% [markdown]
# ## Table 8.3 — Blundell–Bond system GMM
#
# ```stata
# xtabond2 lnc L.lnc lnrp lnrpn lnrdi `d', gmm(L.lnc, collapse) iv(lnrp lnrpn lnrdi `d') robust twostep
# xtabond2 lnc L.lnc lnrp lnrpn lnrdi `d', gmm(L.lnc, collapse) iv(lnrp lnrpn lnrdi `d') robust
# ```
#
# `xtabond2` puts the standard instruments in both equations, and so does
# `sp.xtabond(method="system")`.

# %%
r = sp.xtabond(cig, method="system", twostep=True, singular_weight="invsym", **gmm)
ex8_3, ex8_3_tests = gmm_fit(r), tests(r)
print(r.detail.round(4).to_string())
print(ex8_3_tests)

r = sp.xtabond(cig, method="system", **gmm)
ex8_3_onestep, ex8_3_onestep_tests = gmm_fit(r), tests(r, hansen=False)
print(r.detail.round(4).to_string())
print(ex8_3_onestep_tests)
