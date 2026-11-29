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
# # Chapter 10 — Basic Linear Unobserved Effects Panel Data Models
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch10.do`](stata/ch10.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


jt = read_data("jtrain1").dropna(subset=["lscrap", "d88", "d89", "union", "grant", "grant_1"])
f = "lscrap ~ d88 + d89 + union + grant + grant_1"


def sse(m):
    return float((np.asarray(m.residuals()) ** 2).sum())


# %% [markdown]
# ## Example 10.4 — Random effects
#
# ```stata
# xtreg lscrap d88 d89 union grant grant_1, re
# test grant grant_1
# ```
# StatsPAI does not report σ_u and σ_e; they are computed from the within and
# between fits (Swamy–Arora).

# %%
ex10_4 = sp.panel(jt, f, entity="fcode", time="year", method="re")
print(ex10_4.summary())
ex10_4_chi2 = sp.test(ex10_4, "grant grant_1")["chi2"]
fe = sp.panel(jt, f, entity="fcode", time="year", method="fe")
# d88 and d89 are constant in the firm means, so the between fit leaves them out
be = sp.panel(jt, "lscrap ~ union + grant + grant_1", entity="fcode", time="year", method="be")
n, T = jt.fcode.nunique(), 3
s2e = sse(fe) / (len(jt) - n - len(fe.params))
s2u = sse(be) / (n - len(be.params)) - s2e / T
ex10_4_sigma_u, ex10_4_sigma_e = float(np.sqrt(max(s2u, 0))), float(np.sqrt(s2e))
ex10_4_cluster = sp.panel(jt, f, entity="fcode", time="year", method="re", cluster="fcode")

# %% [markdown]
# ## Example 10.5 — Fixed effects, with classical and cluster-robust errors
#
# ```stata
# xtreg lscrap d88 d89 union grant grant_1, fe
# xtreg lscrap d88 d89 union grant grant_1, fe vce(cluster fcode)   // the book's robust errors
# hausman fe re
# ```

# %%
ex10_5 = fe
print(ex10_5.summary())
ex10_5_f = sp.test(fe, "grant grant_1")["statistic"]
ftest = fe.f_test_effects() if callable(fe.f_test_effects) else fe.f_test_effects
ex10_5_F_u = float(ftest["statistic"] if isinstance(ftest, dict) else ftest.statistic)
ex10_5_cluster = sp.panel(jt, f, entity="fcode", time="year", method="fe", cluster="fcode")
ex10_5_cluster_f = sp.test(ex10_5_cluster, "grant grant_1")["statistic"]
ex10_5_hausman = sp.hausman(fe, ex10_4)["statistic"]
print(f"F(u_i = 0) = {ex10_5_F_u:.3f}, Hausman chi2 = {ex10_5_hausman:.3f}")

# %% [markdown]
# ## Example 10.6 — First differencing

# %%
p = read_data("jtrain1").sort_values(["fcode", "year"]).copy()
for v in ["lscrap", "grant", "grant_1"]:
    p[f"d_{v}"] = p[v] - sp.lag(p, v, 1, id="fcode", time="year")
ex10_6 = sp.regress("d_lscrap ~ d89 + d_grant + d_grant_1", data=p)
print(ex10_6.summary())
ex10_6_f = sp.test(ex10_6, "d_grant d_grant_1")["statistic"]
used = p.dropna(subset=["d_lscrap", "d89", "d_grant", "d_grant_1"])
p.loc[used.index, "u"] = np.asarray(ex10_6.residuals())
p["L_u"] = sp.lag(p, "u", 1, id="fcode", time="year")
ex10_6_ar1 = sp.regress("u ~ L_u", data=p)

# %%
PARITY_NOTES = {
    "ex10_6_ar1": "the constant of a regression of residuals on their lag is zero up to rounding: "
                  "8.1e-10 in Stata, 4e-17 in StatsPAI (a relative difference of two zeros); the slope "
                  "and both standard errors are identical",
}
