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
# # Chapter 5 — Heteroskedasticity and serial correlation in the error component model
#
# Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021), Chapter 5,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI), following
# Solomon Negash's Stata companion. Stata reference:
# [`stata/ch05.do`](stata/ch05.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `xtregar y x, re lbi` | `sp.xtregar(d, y=, x=, id=, time=, method="re", lbi=True)` |
# | `xtgls y x, corr(ar1) panels(het)` | `sp.panel_fgls(d, y=, x=, id=, time=, panels="heteroskedastic", corr=...)` |
# | `xtserial y x` | `sp.xtserial(d, y=, x=, id=, time=)` |
#
# **`sp.panel_fgls` in StatsPAI 1.47.0.** Its `corr="ar1"` estimates one
# autocorrelation per panel and `corr="psar1"` a common one, the reverse of
# Stata's names, and it accepts `panels="correlated"` but ignores it. Below
# each `xtgls` fit is compared with the `sp.panel_fgls` call that asks for
# the same model by Stata's names, and the differences stay visible (❌).
# StatsPAI's main branch has fixed this (see the notes on StatsPAI).
#
# **Not covered.** The joint LM test of Table 5.3 and its robust versions
# (Negash's `xttest1`): StatsPAI has no LM tests for serial correlation in
# the error component model. Table 5.8 (Nickell et al.'s OECD unemployment
# panel): the data are not among the book's files.
#
# Original code for this chapter:
# [`baltagi_panel_data_stata.txt`, lines 1130–1456](original/negash-stata/baltagi_panel_data_stata.txt#L1130-L1456)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
import bal_data as bd
from bal_fit import scalars

grunfeld = bd.grunfeld()
X = ["value", "cap"]
fgls_note = ("StatsPAI 1.47.0 problem: sp.panel_fgls swaps Stata's corr(ar1) and corr(psar1), estimates the "
             "variances differently and ignores panels='correlated'; fixed on StatsPAI main (unreleased)")
PARITY_NOTES = {k: fgls_note for k in ["ex5_5", "ex5_6", "ex5_7", "ex5_7_corr"]}


def ar_stats(r):
    m = r.model_info
    return scalars(rho_ar=m["rho_ar"], sigma_u=m["sigma_u"], sigma_e=m["sigma_e"], rho_fov=m["rho_fov"],
                   theta=m["theta"]["p50"], dw=m["bfn_dw"], lbi=m["lbi"])


# %% [markdown]
# ## Table 5.1 — Random effects with AR(1) remainder disturbances
#
# Baltagi and Wu's GLS estimator; the modified Bhargava–Franzini–Narendranathan
# Durbin–Watson statistic and Baltagi and Wu's LBI statistic test ρ = 0.
#
# ```stata
# xtregar invest value cap, re lbi
# ```

# %%
ex5_1 = sp.xtregar(grunfeld, y="invest", x=X, id="firm", time="year", method="re", lbi=True)
ex5_1_ar = ar_stats(ex5_1)
print(ex5_1.summary())
print(ex5_1_ar)

# %% [markdown]
# ## Table 5.2 — Unequally spaced panel
#
# The same model without 1951 and 1952.
#
# ```stata
# xtregar invest value cap if year != 1951 & year != 1952, re lbi
# ```

# %%
gap = grunfeld[~grunfeld["year"].isin([1951, 1952])]
ex5_2 = sp.xtregar(gap, y="invest", x=X, id="firm", time="year", method="re", lbi=True)
ex5_2_ar = ar_stats(ex5_2)
print(ex5_2.summary())

# %% [markdown]
# ## Tables 5.5–5.7 — FGLS with AR(1) disturbances
#
# ```stata
# xtgls invest value cap, corr(ar1) panels(heteroskedastic)     // Table 5.5
# xtgls invest value cap, corr(psar1) panels(heteroskedastic)   // Table 5.6
# xtgls invest value cap, corr(psar1) panels(correlated)        // Table 5.7
# xtgls invest value cap, panels(heteroskedastic)
# xtgls invest value cap, panels(correlated)
# ```

# %%
def fgls(panels, corr):
    return sp.panel_fgls(grunfeld, y="invest", x=X, id="firm", time="year", panels=panels, corr=corr)


ex5_5 = fgls("heteroskedastic", "ar1")
ex5_6 = fgls("heteroskedastic", "psar1")
ex5_7 = fgls("correlated", "psar1")
ex5_5_het = fgls("heteroskedastic", "independent")
ex5_7_corr = fgls("correlated", "independent")
for r in (ex5_5, ex5_6, ex5_7):
    print(r.summary())

# %% [markdown]
# ## Table 5.9 — Wooldridge's test for serial correlation
#
# ```stata
# xtserial invest value cap
# ```

# %%
xs = sp.xtserial(grunfeld, y="invest", x=X, id="firm", time="year")
ex5_9, ex5_9_rho = xs["statistic"], xs["rho"]
print(xs["interpretation"])
