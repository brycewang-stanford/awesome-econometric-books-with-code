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
# # Chapter 12 — Piecewise by categorical interactions
#
# Mitchell (2021), Chapter 12, with StatsPAI: a spline in education with a
# knot at 12 years, with and without a jump at high school graduation,
# that differs by gender. Stata reference run:
# [`stata/ch12.do`](stata/ch12.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mkspline ed1 12 ed2 = educ` | `ed1 = min(educ, 12)`, `ed2 = max(educ - 12, 0)` |
# | `i.female##(c.ed1 c.ed2)` | `C(female) * (ed1 + ed2)` |
# | `lincom ed1 + 1.female#c.ed1` | `sp.lincom(fit, "ed1 + C(female)[T.1]:ed1")` |

# %%
import numpy as np
import statspai as sp

import ivrm_data
from ivrmfit import lcs, order, test_dict

gss = ivrm_data.gss()
est = gss.dropna(subset=["realrinc", "age", "educ"]).copy()
e = est["educ"].astype(float)
est["ed1"] = np.minimum(e, 12)
est["ed2"] = np.maximum(e - 12, 0)
F = "C(female)[T.1]"

# %% [markdown]
# ## 12.2 One knot, no jump

# %%
fit = sp.regress("realrinc ~ C(female) * (ed1 + ed2) + age", data=est)
sec12_2_ols = order(fit, [F, "ed1", "ed2", f"{F}:ed1", f"{F}:ed2", "age"])
sec12_2_slopes = lcs(fit, ["ed1", "ed2", f"ed1 + {F}:ed1", f"ed2 + {F}:ed2"])
sec12_2_test = test_dict(sp.test(fit, [f"{F}:ed1 = 0", f"{F}:ed2 = 0"]))
sec12_2_gaps = lcs(fit, [f"{F} + {min(x, 12)}*{F}:ed1 + {max(x - 12, 0)}*{F}:ed2" for x in (8, 12, 16, 20)])

# %% [markdown]
# ## 12.3 One knot and a jump
#
# `regress realrinc i.female##(c.educ c.hsgrad c.ed2) age`: the slope
# before 12 years, the jump at graduation and the change in slope after
# it, each by gender.

# %%
fit = sp.regress("realrinc ~ C(female) * (educ + hsgrad + ed2) + age", data=est)
sec12_3_ols = order(fit, [F, "educ", "hsgrad", "ed2", f"{F}:educ", f"{F}:hsgrad", f"{F}:ed2", "age"])
sec12_3_women = lcs(fit, [f"educ + {F}:educ", f"hsgrad + {F}:hsgrad", f"educ + ed2 + {F}:educ + {F}:ed2"])
sec12_3_test = test_dict(sp.test(fit, [f"{F}:educ = 0", f"{F}:hsgrad = 0", f"{F}:ed2 = 0"]))
