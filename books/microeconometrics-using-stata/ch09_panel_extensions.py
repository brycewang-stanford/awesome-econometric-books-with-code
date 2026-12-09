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
# # Chapter 9 — Linear Panel-Data Models: Extensions
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 9,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch09.do`](stata/ch09.do) runs the authors'
# `mus209panlinext.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# **Dynamic panels match.** `sp.xtabond` reproduces `xtabond` and
# `sp.xtdpdsys` reproduces `xtdpdsys` to every digit (Stata's `xtabond` also
# reports a constant from an extra level moment, which StatsPAI does not
# estimate).
#
# **The long panel matches, with two exceptions.** `sp.panel_fgls`
# reproduces `xtgls`, and
# `sp.panel(robust="driscoll-kraay", dk_lags=4, ssc="stata")` is `xtscc,
# lag(4)`. `sp.xtpcse` reproduces `xtpcse` except with `corr(ar1)`, where it
# does not bound each panel's AR(1) coefficient; `sp.xtregar` reproduces
# `xtregar` except the standard error of the fixed-effects constant.
# Hausman–Taylor is `sp.xthtaylor`.
#
# Left out: the `xtdpd` and second and third `xtabond2` specifications
# (custom instrument sets and level-equation `ivstyle()` instruments).
#
# Original code for this chapter:
# [`mus209panlinext.do`](original/mus209panlinext.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data
from musfit import Fit, summ

psid = read_data("mus208psid")


def gmm_fit(res, rename=None, terms=None, factor=1.0):
    """Coefficients of an sp.xtabond / sp.xtdpdsys result under Stata's names."""
    d = res.detail.set_index("variable")
    names = {"L1.lwage": "L.lwage", "L1.wks": "L.wks", "_cons": "_cons", **(rename or {})}
    d.index = [names.get(i, i) for i in d.index]
    terms = terms or list(d.index)
    return Fit(d.coefficient[terms], d.se[terms] * factor, nobs=int(res.model_info["n_obs"]))


# %% [markdown]
# ## 9.2 — Panel instrumental variables
#
# ```stata
# xtivreg lwage exp exp2 (wks = ms), fe vce(robust)
# ```
# The within 2SLS estimator with standard errors clustered on the individual
# is `sp.iv(..., absorb="id", cluster="id")`.

# %%
r = sp.iv("lwage ~ exp + exp2 + (wks ~ ms)", data=psid, absorb="id", cluster="id")
print(r.summary())
order = ["wks", "exp", "exp2"]       # xtivreg lists the instrumented variable first
sec9_2_xtivreg = Fit(r.params[order], r.std_errors[order], nobs=int(r.nobs))

# %% [markdown]
# ## 9.3 — Hausman–Taylor estimator
#
# ```stata
# xthtaylor lwage occ south smsa ind exp exp2 wks ms union fem blk ed, ///
#     endog(exp exp2 wks ms union ed) vce(robust)
# ```

# %%
sec9_3_ht = sp.xthtaylor("lwage ~ occ + south + smsa + ind + exp + exp2 + wks + ms + union + fem + blk + ed",
                         data=psid, id="id", time="t", endog=["exp", "exp2", "wks", "ms", "union", "ed"],
                         vce="robust")
print(sec9_3_ht.summary())

# %% [markdown]
# ## 9.4 — Arellano–Bond and Blundell–Bond
#
# ```stata
# xtabond lwage, lags(2) vce(robust)
# xtabond lwage, lags(2) twostep vce(robust)
# xtabond lwage, lags(2) vce(robust) maxldep(1)
# xtabond lwage occ south smsa ind, lags(2) maxldep(3) pre(wks,lag(1,2)) ///
#     endogenous(ms,lag(0,2)) endogenous(union,lag(0,2)) twostep vce(robust) artests(3)
# xtdpdsys (same specification)
# ```
# `pre(wks,lag(1,2))` puts wks and L.wks among the regressors and uses the
# second and third lags of wks as instruments (Stata prints `L(1/2).L.wks`):
# `predetermined=["L(0/1).wks"], predetermined_lags=(2, 3)`.

# %%
kw = dict(id="id", time="t", lags=2)
sec9_4_ab1 = gmm_fit(sp.xtabond(psid, "lwage", **kw))
ab2 = sp.xtabond(psid, "lwage", twostep=True, **kw)
sec9_4_ab2 = gmm_fit(ab2)
sec9_4_ab_max1 = gmm_fit(sp.xtabond(psid, "lwage", gmm_lags=(2, 2), **kw))

full = dict(x=["occ", "south", "smsa", "ind"], gmm_lags=(2, 4), predetermined=["L(0/1).wks"],
            predetermined_lags=(2, 3), endogenous=["ms", "union"], endogenous_lags=(2, 3), **kw)
abf = sp.xtabond(psid, "lwage", twostep=True, **full)
order = ["L.lwage", "L2.lwage", "wks", "L.wks", "ms", "union", "occ", "south", "smsa", "ind"]
sec9_4_ab_full = gmm_fit(abf, terms=order)
print(abf.summary())
sec9_4_ar1, sec9_4_ar2 = abf.model_info["ar1_z"], abf.model_info["ar2_z"]
# estat sargan after two-step (without vce(robust)) is the Hansen J
sec9_4_sargan = sp.xtabond(psid, "lwage", twostep=True, robust=False, **full).model_info["hansen_stat"]

sysf = sp.xtdpdsys(psid, "lwage", twostep=True, **full)
sec9_4_sys = gmm_fit(sysf, terms=order + ["_cons"])
print(sysf.summary())

# %% [markdown]
# ### `xtabond2`
#
# ```stata
# xtabond2 lwage L.lwage L2.lwage, gmmstyle(L2.lwage) h(1) small twostep robust
# ```
# A system GMM with instruments from lag 3 on. `sp.xtabond` has no `small`
# option, so the factor (G/(G−1))·((N−1)/(N−K)) is applied to the standard
# errors here.

# %%
r = sp.xtabond(psid, "lwage", gmm_lags=(3, None), method="system", h=1, twostep=True, constant=True, **kw)
small = np.sqrt(595 / 594 * (2975 - 1) / (2975 - 3))
sec9_4_ab2_x = gmm_fit(r, factor=small, terms=["L.lwage", "L2.lwage", "_cons"])
print(pd.DataFrame({"b": sec9_4_ab2_x.params, "se": sec9_4_ab2_x.std_errors}))

# %% [markdown]
# ## 9.5 — Long panels: cigarette demand in 10 states over 30 years
#
# ```stata
# xtgls lnc lnp lny lnpmin year, panels(correlated) corr(psar1)
# xtpcse lnc lnp lny lnpmin year, corr(ind) independent nmk     // classical OLS
# xtscc  lnc lnp lny lnpmin year, lag(4)                       // Driscoll-Kraay
# xtpcse lnc lnp lny lnpmin year, corr(ind)                   // panel-corrected SEs
# xtpcse lnc lnp lny lnpmin year, corr(ar1)
# xtgls  lnc lnp lny lnpmin year, corr(ar1) panels(iid)
# xtgls  lnc lnp lny lnpmin year, corr(ar1) panels(correlated)
# ```
# `sp.panel_fgls` takes `xtgls`'s names: `corr="ar1"` is a common AR(1)
# coefficient and `corr="psar1"` a panel-specific one.

# %%
cig = read_data("mus209cigar")
sec9_5_summ = summ(cig, ["lnc", "lnp", "lny", "lnpmin"])
xv = ["lnp", "lny", "lnpmin", "year"]
f = "lnc ~ lnp + lny + lnpmin + year"
fg = dict(y="lnc", x=xv, id="state", time="year")
sec9_5_gls_cpsar = sp.panel_fgls(cig, panels="correlated", corr="psar1", **fg)
sec9_5_ols_iid = sp.regress(f, data=cig)
dk = dict(robust="driscoll-kraay", dk_lags=4, ssc="stata")
sec9_5_ols_dk = sp.panel(cig, f, entity="state", time="year", method="pooled", **dk)
sec9_5_pcse_cor = sp.xtpcse(cig, "lnc", xv, "state", "year", correlation="independent")
sec9_5_pcse_ar1 = sp.xtpcse(cig, "lnc", xv, "state", "year", correlation="ar1")
sec9_5_fgls_ar1 = sp.panel_fgls(cig, panels="iid", corr="ar1", **fg)
sec9_5_fgls_car = sp.panel_fgls(cig, panels="correlated", corr="ar1", **fg)
print(pd.DataFrame({"OLS": sec9_5_ols_iid.params, "FGLS AR1": sec9_5_fgls_ar1.params}).round(4))

# %% [markdown]
# ## 9.6 — Fixed and random effects in a long panel
#
# ```stata
# xtscc lnc lnp lny lnpmin, lag(4)
# xtreg lnc lnp lny lnpmin, fe
# xtreg lnc lnp lny lnpmin, re
# xtregar lnc lnp lny lnpmin, fe
# xtregar lnc lnp lny lnpmin, re
# xtscc lnc lnp lny lnpmin, fe lag(4)
# ```

# %%
f3 = "lnc ~ lnp + lny + lnpmin"
sec9_6_ols_dk = sp.panel(cig, f3, entity="state", time="year", method="pooled", **dk)
sec9_6_fe = sp.panel(cig, f3, entity="state", time="year", method="fe")
sec9_6_re = sp.panel(cig, f3, entity="state", time="year", method="re")
sec9_6_fe_regar = sp.xtregar(cig, "lnc", ["lnp", "lny", "lnpmin"], "state", "year", method="fe")
sec9_6_re_regar = sp.xtregar(cig, "lnc", ["lnp", "lny", "lnpmin"], "state", "year", method="re")
sec9_6_fe_dk = sp.panel(cig, f3, entity="state", time="year", method="fe", **dk)
print(pd.DataFrame({"FE": sec9_6_fe.params, "FE DK se": sec9_6_fe_dk.std_errors,
                    "FE iid se": sec9_6_fe.std_errors}).round(4))

# %% [markdown]
# ## 9.7 — A separate regression for each state
#
# ```stata
# statsby, by(state) clear: regress lnc lnp lny lnpmin year
# ```

# %%
for s, g in cig.groupby("state"):
    globals()[f"sec9_7_state{int(s)}"] = sp.regress(f, data=g)
print(pd.DataFrame({int(s): globals()[f"sec9_7_state{int(s)}"].params for s in cig.state.unique()}).T.round(3))

# %%
PARITY_NOTES = {
    "sec9_5_pcse_ar1": "StatsPAI difference: xtpcse bounds each panel's AR(1) coefficient to [-1, 1] before "
                       "averaging them (one panel has 1.0996); sp.xtpcse averages the unbounded ones, "
                       "rho 0.95815 against Stata's 0.94820, so the Prais-Winsten estimates move by 2%",
    "sec9_6_fe_regar": "slopes and their standard errors identical; the constant is identical but its "
                       "standard error is not xtregar's (0.658 against 0.0362, which is computed as for xtreg, fe)",
}
