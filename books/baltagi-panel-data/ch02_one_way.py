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
# # Chapter 2 — The one-way error component regression model
#
# Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021), Chapter 2,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI), following
# Solomon Negash's Stata companion. Stata reference:
# [`stata/ch02.do`](stata/ch02.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress y x` | `sp.regress("y ~ x", data=d)` |
# | `xtreg y x, be` | `sp.panel(d, "y ~ x", entity=i, time=t, method="be")` |
# | `xtreg y x, fe` | `sp.panel(..., method="fe")` |
# | `xtreg y x, re` (Swamy–Arora) | `sp.panel(..., method="re")` |
# | `xtreg y x, mle` | `sp.panel(..., method="mle")` |
# | `xtreg y x, pa` | `sp.gee("y ~ x", data=d, id=i, corstr="exchangeable", vce="conventional", dof_correction=False)` |
#
# Each table has the same six fits: pooled OLS, the between, within
# (fixed effects), Swamy–Arora random effects, maximum likelihood random
# effects and population-averaged (GEE) estimators. Negash also runs
# `xtreg, sa`; on a balanced panel it is the same fit as `xtreg, re`, so it
# is not repeated here.
#
# **Not covered.** The book's tables also list the Wallace–Hussain,
# Amemiya and Nerlove estimators of the variance components and the
# iterated (IWALHUS, IAMEMIYA, ...) versions. Stata has none of them, so
# there is no reference to check. StatsPAI 1.48.0 fits the first three
# (`sp.panel(method="re", random_method="walhus" | "amemiya" | "nerlove")`,
# plm's formulas), not the iterated versions.
#
# Original code for this chapter:
# [`baltagi_panel_data_stata.txt`, lines 9–677](original/negash-stata/baltagi_panel_data_stata.txt#L9-L677)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
import bal_data as bd
from bal_fit import scalars, with_aux

be_note = ("estimates and standard errors match; sp.panel(method='be') reports as nobs the number of panels "
           "(the rows of the between regression), Stata's e(N) is the number of observations; StatsPAI 1.48.0 "
           "keeps that number in model_info['n_rows']")
PARITY_NOTES = {f"ex2_{t}_be": be_note for t in (1, 5, 6)}


def one_way(d, y, xs, entity, time):
    """The six fits of a one-way table, and the numbers printed under them."""
    f = f"{y} ~ " + " + ".join(xs)
    out = {
        "ols": sp.regress(f, data=d),
        "be": sp.panel(d, f, entity=entity, time=time, method="be"),
        "fe": sp.panel(d, f, entity=entity, time=time, method="fe"),
        "re": sp.panel(d, f, entity=entity, time=time, method="re"),
        "pa": sp.gee(f, data=d, id=entity, time=time, corstr="exchangeable",
                     vce="conventional", dof_correction=False),
    }
    mle = sp.panel(d, f, entity=entity, time=time, method="mle")
    mi = mle.model_info
    out["mle"] = with_aux(mle, sigma_u=(mi["sigma_u"], mi["sigma_u_se"]),
                          sigma_e=(mi["sigma_e"], mi["sigma_e_se"]))
    out["mle_ll"] = mi["ll"]
    out["mle_lr"] = mi["lr_sigma_u"]                  # LR test of sigma_u = 0 (chibar2)
    ri = out["re"].model_info
    out["fe_F"] = out["fe"].f_test_effects()["statistic"]   # F test that all u_i = 0
    out["re_sig"] = scalars(sigma_u=ri["sigma_u"], sigma_e=ri["sigma_e"], rho_u=ri["rho"],
                            theta=ri["theta"])
    return out


# %% [markdown]
# ## Table 2.1 — Grunfeld's investment data
#
# ```stata
# xtset firm year
# regress invest value cap
# xtreg invest value cap, be      // fe, re theta, mle, pa
# ```

# %%
grunfeld = bd.grunfeld()
t21 = one_way(grunfeld, "invest", ["value", "cap"], "firm", "year")
ex2_1_ols, ex2_1_be, ex2_1_fe, ex2_1_re, ex2_1_mle, ex2_1_pa = (
    t21[k] for k in ["ols", "be", "fe", "re", "mle", "pa"])
ex2_1_fe_F, ex2_1_re_sig = t21["fe_F"], t21["re_sig"]
ex2_1_mle_ll, ex2_1_mle_lr = t21["mle_ll"], t21["mle_lr"]
print(ex2_1_re.summary())
print(ex2_1_mle)
print(ex2_1_re_sig)

# %% [markdown]
# ## Table 2.5 — Gasoline demand (Baltagi and Griffin)
#
# ```stata
# xtset country2 year
# xtreg lgaspcar lincomep lrpmg lcarpcap, re theta    // and the other five
# ```

# %%
gas = bd.gasoline()
t25 = one_way(gas, "lgaspcar", ["lincomep", "lrpmg", "lcarpcap"], "country2", "year")
ex2_5_ols, ex2_5_be, ex2_5_fe, ex2_5_re, ex2_5_mle, ex2_5_pa = (
    t25[k] for k in ["ols", "be", "fe", "re", "mle", "pa"])
ex2_5_fe_F, ex2_5_re_sig = t25["fe_F"], t25["re_sig"]
ex2_5_mle_ll, ex2_5_mle_lr = t25["mle_ll"], t25["mle_lr"]
print(ex2_5_re.summary())

# %% [markdown]
# ## Tables 2.6–2.10 — Public capital productivity (Munnell)
#
# Log gross state product on log public capital, log private capital, log
# employment and the unemployment rate, 48 states, 1970–1986. Table 2.7 is
# the between, 2.8 the within, 2.9 the Swamy–Arora and 2.10 the maximum
# likelihood estimator.
#
# ```stata
# xtset statenum year
# xtreg lny lnk1 lnk2 lnl u, be    // fe, re, mle
# ```

# %%
produc = bd.produc()
t26 = one_way(produc, "lny", ["lnk1", "lnk2", "lnl", "u"], "statenum", "year")
ex2_6_ols, ex2_6_be, ex2_6_fe, ex2_6_re, ex2_6_mle, ex2_6_pa = (
    t26[k] for k in ["ols", "be", "fe", "re", "mle", "pa"])
ex2_6_fe_F, ex2_6_re_sig = t26["fe_F"], t26["re_sig"]
ex2_6_mle_ll, ex2_6_mle_lr = t26["mle_ll"], t26["mle_lr"]
print(ex2_6_mle)
