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
# # Chapter 9 — Unbalanced panel data models
#
# Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021), Chapter 9,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI), following
# Solomon Negash's Stata companion. Stata reference:
# [`stata/ch09.do`](stata/ch09.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `xtreg y x, re` / `fe` / `mle` (unbalanced) | `sp.panel(d, "y ~ x", entity=i, time=t, method="re")` / `"fe"` / `"mle"` |
# | `xtreg y x, sa` (unbalanced) | `sp.panel(..., method="re", random_method="sa")` |
# | `mixed y x \|\| region: \|\| state:, mle` | `sp.mixed(d, y=, x_fixed=, group=["region", "state"], method="ml")` |
# | `mixed ..., reml` | `sp.mixed(..., method="reml")` |
#
# The hedonic housing data have no time dimension: the 506 census tracts
# are grouped into 92 towns. Stata needs only `xtset townid`; `sp.panel`
# insists on a time column, so the tracts are numbered within each town.
#
# **Not covered.** The Wallace–Hussain, Amemiya and Henderson-type
# estimators of Table 9.1: Stata has none of them. StatsPAI 1.48.0 fits
# Wallace–Hussain and Amemiya on unbalanced panels
# (`random_method="walhus"`, `"amemiya"`, plm's formulas), but with no
# Stata command to check them they are not compared.
#
# Original code for this chapter:
# [`baltagi_panel_data_stata.txt`, lines 2140–2431](original/negash-stata/baltagi_panel_data_stata.txt#L2140-L2431)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
import bal_data as bd
from bal_fit import scalars, with_aux

PARITY_NOTES = {}

# %% [markdown]
# ## Tables 9.1–9.2 — Hedonic housing equation (Harrison and Rubinfeld)
#
# Log median value of owner-occupied homes on crime, zoning, industry, the
# Charles River dummy, air pollution (NOx), rooms, age, distance, highway
# access, tax, pupil–teacher ratio, the proportion of black residents and
# the proportion of lower-status population.
#
# ```stata
# xtset townid
# regress mv `x'
# xtreg mv `x', fe      // re, mle
# ```

# %%
hed = bd.hedonic()
hed["tract"] = hed.groupby("townid").cumcount() + 1
fh = "mv ~ crim + zn + indus + chas + nox + rm + age + dis + rad + tax + pt + b + lst"
ex9_1_ols = sp.regress(fh, data=hed)
ex9_1_fe = sp.panel(hed, fh, entity="townid", time="tract", method="fe")
ex9_1_re = sp.panel(hed, fh, entity="townid", time="tract", method="re")
mi = ex9_1_re.model_info
ex9_1_re_sig = scalars(sigma_u=mi["sigma_u"], sigma_e=mi["sigma_e"])
mle = sp.panel(hed, fh, entity="townid", time="tract", method="mle")
mi = mle.model_info
ex9_2 = with_aux(mle, sigma_u=(mi["sigma_u"], mi["sigma_u_se"]), sigma_e=(mi["sigma_e"], mi["sigma_e_se"]))
ex9_2_ll = mi["ll"]
print(ex9_1_re.summary())
print(ex9_2)

# %% [markdown]
# ## Table 9.3 — Swamy–Arora on the unbalanced panel
#
# `xtreg, sa` estimates the variance components with Baltagi and Chang's
# formulas for unbalanced panels; Stata's default `re` (Table 9.1) uses
# others.
#
# ```stata
# xtreg mv `x', sa
# ```

# %%
ex9_3 = sp.panel(hed, fh, entity="townid", time="tract", method="re", random_method="sa")
mi = ex9_3.model_info
ex9_3_sig = scalars(sigma_u=mi["sigma_u"], sigma_e=mi["sigma_e"])
print(ex9_3.summary())

# %% [markdown]
# ## Tables 9.5–9.6 — Nested error components: states within regions
#
# The public capital production function of Chapter 2 in logs, with highway,
# water and other public capital apart, a random effect for each of the 9
# regions and for each of the 48 states.
#
# ```stata
# mixed gsp private emp hwy water other unemp || region: || state:, mle
# mixed gsp private emp hwy water other unemp || region: || state:, reml
# ```

# %%
prod = bd.productivity()
xs = ["private", "emp", "hwy", "water", "other", "unemp"]


def nested(method):
    r = sp.mixed(prod, y="gsp", x_fixed=xs, group=["region", "state"], method=method)
    vc = r.variance_components
    var = scalars(region=vc["var(_cons|region)"], state=vc["var(_cons|state)"], resid=vc["var(Residual)"])
    return r, var, r.log_likelihood


ex9_5, ex9_5_var, ex9_5_ll = nested("ml")
ex9_6, ex9_6_var, ex9_6_ll = nested("reml")
print(ex9_5.summary())
print(ex9_6.summary())
