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
# # Chapter 4 — Continuous predictors: Piecewise models
#
# Mitchell (2021), Chapter 4, with StatsPAI: linear splines with known
# knots, with and without jumps at the knots, predicted values at the
# knots, and a search over the knot. Stata reference run:
# [`stata/ch04.do`](stata/ch04.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mkspline ed1 12 ed2 = educ` | no StatsPAI command: `ed1 = min(educ, 12)`, `ed2 = max(educ - 12, 0)` |
# | `mkspline ..., marginal` | `educ` and `max(educ - 12, 0)` |
# | `lincom ed2 - ed1` | `sp.lincom(fit, "ed2 - ed1")` |
# | `margins, at(educ=12 hsgrad=1 ...)` | `sp.margins_at(fit, data=df, at={"educ": [12], "hsgrad": [1], ...})` |
# | `nl` / a loop over knots | `sp.nls`; a loop over knots with `sp.regress` |

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ivrm_data
from ivrmfit import lc, lcs, mg, order, points, scalars

gss = ivrm_data.gss().dropna(subset=["realrinc", "educ", "age"]).copy()
e = gss["educ"].astype(float)
gss["ed1"] = np.minimum(e, 12)
gss["ed2"] = np.maximum(e - 12, 0)
gss["ed12"] = gss["ed2"]
gss["ed16"] = np.maximum(e - 16, 0)
gss["s1"] = np.minimum(e, 12)
gss["s2"] = np.clip(e - 12, 0, 4)
gss["s3"] = gss["ed16"]
REST = " + age + C(female)"

# %% [markdown]
# ## 4.2 One knot at 12 years of education
#
# `mkspline ed1 12 ed2 = educ` gives the slope before and after the knot;
# with `marginal`, the second coefficient is the change in slope, which
# `lincom ed2 - ed1` also gives.

# %%
fit = sp.regress("realrinc ~ ed1 + ed2" + REST, data=gss)
sec4_2_spline = order(fit, ["ed1", "ed2", "age", "C(female)[T.1]"])
sec4_2_change = lc(sp.lincom(fit, "ed2 - ed1"))
fit = sp.regress("realrinc ~ educ + ed12" + REST, data=gss)
sec4_2_marginal = order(fit, ["educ", "ed12", "age", "C(female)[T.1]"])

# %% [markdown]
# ## 4.3 Two knots, at 12 and 16

# %%
fit = sp.regress("realrinc ~ s1 + s2 + s3" + REST, data=gss)
sec4_3_spline = order(fit, ["s1", "s2", "s3", "age", "C(female)[T.1]"])
sec4_3_changes = lcs(fit, ["s2 - s1", "s3 - s2"])

# %% [markdown]
# ## 4.4 One knot and one jump
#
# Finishing high school (`hsgrad`) shifts the line at 12 years.

# %%
fit = sp.regress("realrinc ~ educ + hsgrad + ed12" + REST, data=gss)
sec4_4_jump = order(fit, ["educ", "hsgrad", "ed12", "age", "C(female)[T.1]"])
sec4_4_after = lc(sp.lincom(fit, "educ + ed12"))

# %% [markdown]
# ## 4.5 Two knots and two jumps

# %%
fit = sp.regress("realrinc ~ educ + hsgrad + ed12 + cograd + ed16" + REST, data=gss)
sec4_5_jumps = order(fit, ["educ", "hsgrad", "ed12", "cograd", "ed16", "age", "C(female)[T.1]"])
sec4_5_slopes = lcs(fit, ["educ + ed12", "educ + ed12 + ed16"])

# %% [markdown]
# ## 4.6 Predicted values at the knots
#
# The spline variables are set by hand at each level of education, so the
# points are not a grid.

# %%
pts = [dict(educ=8, hsgrad=0, ed12=0, cograd=0, ed16=0),
       dict(educ=12, hsgrad=1, ed12=0, cograd=0, ed16=0),
       dict(educ=14, hsgrad=1, ed12=2, cograd=0, ed16=0),
       dict(educ=16, hsgrad=1, ed12=4, cograd=1, ed16=0),
       dict(educ=20, hsgrad=1, ed12=8, cograd=1, ed16=4)]
p = points(fit, gss, pts)
sec4_6_margins = mg(p)
p

# %% [markdown]
# ## 4.7 Searching for the knot
#
# The book estimates an unknown knot with `nl`; a grid search over whole
# years gives the same picture: the root mean squared error of the
# one-knot model for knots at 8, 9, ..., 18.

# %%
rmse = {}
for k in range(8, 19):
    d = gss.assign(edk=np.maximum(e - k, 0))
    f = sp.regress("realrinc ~ educ + edk" + REST, data=d)
    resid = d["realrinc"] - f.fitted_values()
    rmse[f"k{k}"] = np.sqrt((resid ** 2).sum() / (len(d) - len(f.params)))
best = min(rmse, key=rmse.get)
print("best knot", best)
sec4_7_rmse = scalars(**rmse, best=int(best[1:]))
pd.Series(rmse)

# %% [markdown]
# The knot as a parameter, as the book's `nl` does: nonlinear least squares
# (`sp.nls`) with the hinge `(educ - k)·(educ > k)`. Education is in whole
# years, so the sum of squares has a local minimum between each pair of
# them and the answer depends on the start: both programs start at 8.5,
# 9.5, ..., 17.5 (the other coefficients from the OLS fit at that knot)
# and keep the fit with the smallest sum of squares.

# %%
NL = "realrinc ~ {b0} + {b1}*educ + {b2}*(educ-{k})*(educ>{k}) + {b3}*age + {b4}*female"
nl_fits = []
for k0 in np.arange(8.5, 18, 1.0):
    d = gss.assign(edk=np.maximum(e - k0, 0))
    o = sp.regress("realrinc ~ educ + edk + age + female", data=d).params
    f = sp.nls(NL, data=gss, start={"b0": o["Intercept"], "b1": o["educ"], "b2": o["edk"], "k": k0,
                                    "b3": o["age"], "b4": o["female"]})
    nl_fits.append((float(((gss["realrinc"] - f.predict(gss)) ** 2).sum()), k0, f))
rss_nl, k_start, sec4_7_nl = min(nl_fits, key=lambda t: t[0])
print("start", k_start, "RSS", rss_nl)
sec4_7_nl.params
