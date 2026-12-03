# %% [markdown]
# # Chapter 2 — Potential outcomes
#
# Section 2.3 of the book: the "perfect doctor", who treats exactly the
# patients who benefit, against a randomized trial. The book's R code is
# [`original/chapter02.R`](original/chapter02.R); the Stata reference run,
# which reads the same random draws, is [`stata/ch02.do`](stata/ch02.do).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from dn_data import save_draws

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 2.3 The perfect doctor and the clueless doctor
#
# NumPy draws the potential outcomes once (seed 2023) and saves them, so
# that Stata regresses on the same numbers. The difference in means is the
# coefficient of `z` in the regression of `y` on `z`.
#
# Stata: `regress y z`

# %%
rng = np.random.default_rng(2023)
n = 500
y0 = rng.standard_normal(n)
tau = -0.5 + y0
y1 = y0 + tau
z_perfect = (tau >= 0).astype(float)
z_random = rng.binomial(1, 0.5, n).astype(float)
save_draws("ch02", y0, z_random)

d = pd.DataFrame({"z": z_perfect, "y": z_perfect * y1 + (1 - z_perfect) * y0})
sec2_3_perfect = sp.regress("y ~ z", data=d)
d = pd.DataFrame({"z": z_random, "y": z_random * y1 + (1 - z_random) * y0})
sec2_3_random = sp.regress("y ~ z", data=d)
print("true average effect", tau.mean())
print("perfect doctor", sec2_3_perfect.params["z"])
print("randomized", sec2_3_random.params["z"])
