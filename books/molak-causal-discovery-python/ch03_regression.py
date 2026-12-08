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
# # Chapter 3 — Regression, observations and interventions
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 3,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | Book (Python) | StatsPAI | Stata |
# |---|---|---|
# | `sm.OLS(y, sm.add_constant(X)).fit()` | `sp.regress("y ~ x", data=df)` | `regress y x` |
#
# **The book's numbers.** Each data set is drawn after `np.random.seed(45)`
# with NumPy's legacy generator, so the data, and every coefficient, are the
# book's (for example the four collider variants of c16: 0.947; 0.014, 1.967;
# −2.000, 1.333; −2, 0, 1.333).
#
# **Exact fits.** In three examples the outcome is an exact linear function
# of the regressors (Examples 3.3c and 3.3d: y = (b − 1.5x)/0.75; Example
# 3.4: no noise at all). The residuals are rounding noise, so the standard
# errors (about 1e-15) and the zero coefficients are not comparable numbers;
# those examples compare the non-zero coefficients only.
#
# **Not covered.** The graphs (graphviz) and plots.
#
# Original code for this chapter:
# [`Chapter_03.ipynb`](original/Chapter_03.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cdfit import scalars, write_sim

# %% [markdown]
# ## Example 3.1 — y = 1.12 + 0.93X + 0.5ε (c3–c4)
#
# Stata: `regress y x`.

# %%
np.random.seed(45)
N = 5000
epsilon = np.random.randn(N)
x = np.random.randn(N)
y = 1.12 + 0.93 * x + 0.5 * epsilon
df31 = write_sim("ch03_lin", pd.DataFrame({"x": x, "y": y}))
ex3_1 = sp.regress("y ~ x", data=df31)
print(ex3_1.summary())

# %% [markdown]
# ## Example 3.2 — The reverse regression of X on y (c7–c8)
#
# Stata: `regress x y`.

# %%
ex3_2 = sp.regress("x ~ y", data=df31)
print(ex3_2.params, ex3_2.r2)

# %% [markdown]
# ## Example 3.3 — Controlling for a confounder and a collider (c15–c16)
#
# A → X, A → Y, and X, Y → B (a collider). y on x; on x and a; on x and b;
# on x, a and b. Stata: `regress y x`, `regress y x a`, ...

# %%
np.random.seed(45)
N = 1000
a = np.random.randn(N)
x = 2 * a + 0.5 * np.random.randn(N)
y = 2 * a + 0.5 * np.random.randn(N)
b = 1.5 * x + 0.75 * y
df33 = write_sim("ch03_collider", pd.DataFrame({"a": a, "x": x, "y": y, "b": b}))
ex3_3a = sp.regress("y ~ x", data=df33)
ex3_3b = sp.regress("y ~ x + a", data=df33)
fit_3c = sp.regress("y ~ x + b", data=df33)
ex3_3c = scalars(x=fit_3c.params["x"], b=fit_3c.params["b"])
fit_3d = sp.regress("y ~ x + a + b", data=df33)
ex3_3d = scalars(x=fit_3d.params["x"], b=fit_3d.params["b"])
for f in (ex3_3a, ex3_3b, fit_3c, fit_3d):
    print(f.params.round(3).to_dict())

# %% [markdown]
# ## Example 3.4 — A model with a squared term (c21–c22)
#
# y = 2a + 3x + 0.75x², no noise. Stata: `regress y x x2 a`.

# %%
np.random.seed(45)
N = 1000
a = np.random.randn(N)
x = 2 * a + .7 * np.random.randn(N)
y = 2 * a + 3 * x + .75 * x ** 2
df34 = write_sim("ch03_square", pd.DataFrame({"a": a, "x": x, "x2": x ** 2, "y": y}))
fit_34 = sp.regress("y ~ x + x2 + a", data=df34)
ex3_4 = scalars(x=fit_34.params["x"], x2=fit_34.params["x2"], a=fit_34.params["a"])
print(fit_34.params)
