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
# # Chapter 17 — Sample Selection
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch17.do`](stata/ch17.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch17.txt`](original/ch17.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


from scipy.stats import norm
from wcsfit import Fit

mroz = read_data("mroz")
z = ["nwifeinc", "educ", "exper", "expersq", "age", "kidslt6", "kidsge6"]

# %% [markdown]
# ## Example 17.6 — The wage offer equation: Heckit
#
# ```stata
# heckman lwage educ exper expersq, select(inlf = $z) twostep
# heckman lwage educ exper expersq nwifeinc age kidslt6 kidsge6, select(inlf = $z) twostep
# ```

# %%
ex17_6_ols = sp.regress("lwage ~ educ + exper + expersq", data=mroz)


def parts(h, xs, sel):
    d = h.detail.set_index("variable")
    out = Fit(pd.Series(d.coefficient[xs + ["Intercept"]].to_numpy(), index=xs + ["_cons"]),
              pd.Series(d.se[xs + ["Intercept"]].to_numpy(), index=xs + ["_cons"]))
    if sel is None:
        return out
    tab = h.model_info["selection_equation"].set_index("variable")
    s = Fit(pd.Series(tab.coefficient[sel + ["Intercept"]].to_numpy(), index=sel + ["_cons"]),
            pd.Series(tab.se[sel + ["Intercept"]].to_numpy(), index=sel + ["_cons"]))
    return out, s


x1 = ["educ", "exper", "expersq"]
h = sp.heckman(mroz, y="lwage", x=x1, select="inlf", z=z, method="twostep")
print(h.summary())
ex17_6_heck, ex17_6_sel = parts(h, x1, z)
ex17_6_lambda = float(h.model_info["lambda_coef"])
x2 = x1 + ["nwifeinc", "age", "kidslt6", "kidsge6"]
h2 = sp.heckman(mroz, y="lwage", x=x2, select="inlf", z=z, method="twostep")
ex17_6_noexcl = parts(h2, x2, None)
# the inverse Mills ratio of the second fit, regressed on z (collinearity)
pr = sp.probit("inlf ~ " + " + ".join(z), data=mroz)
const = pr.params.index[0]
idx = pr.params[const] + sum(pr.params[v] * mroz[v] for v in z)
mroz["lambda_"] = norm.pdf(idx) / norm.cdf(idx)
ex17_6_mills = sp.regress("lambda_ ~ " + " + ".join(z), data=mroz[mroz.inlf == 1])

# %% [markdown]
# ## Example 17.7 — Selection with an endogenous regressor

# %%
zz = ["nwifeinc", "motheduc", "fatheduc", "huseduc", "exper", "expersq", "age", "kidslt6", "kidsge6"]
ex17_7_probit = sp.probit("inlf ~ " + " + ".join(zz), data=mroz)
c = ex17_7_probit.params.index[0]
idx = ex17_7_probit.params[c] + sum(ex17_7_probit.params[v] * mroz[v] for v in zz)
mroz["lambda2"] = norm.pdf(idx) / norm.cdf(idx)
r = sp.iv("lwage ~ exper + expersq + lambda2 + (educ ~ nwifeinc + motheduc + fatheduc + huseduc + age + "
          "kidslt6 + kidsge6)", data=mroz, small=True)
print(r.summary())
ex17_7_iv = r
