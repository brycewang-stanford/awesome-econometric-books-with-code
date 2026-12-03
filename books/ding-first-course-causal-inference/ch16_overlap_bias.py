# %% [markdown]
# # Chapter 16 — Difficulties of unconfoundedness: M-bias and Z-bias
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 16, redone
# with StatsPAI. The book's R code is
# [`original/chapter16.R`](original/chapter16.R); the Stata reference run is
# [`stata/ch16.do`](stata/ch16.do).
#
# Two simulations with a million units each: adjusting for a covariate can
# create bias (M-bias, 16.3.1) or amplify it (Z-bias, 16.3.2). The true effect
# of Z on Y is zero in every design. The normal draws are saved for the
# Stata run.

# %%
import numpy as np
import statspai as sp
import pandas as pd

from dn_data import save_draws
from dnfit import scalars

rng = np.random.default_rng(16)
n = 10 ** 6

# %% [markdown]
# ## 16.3.1 M-bias
#
# U1 → Z and U1 → X ← U2 → Y: X is a collider. Without X the regression of Y
# on Z is unbiased; with X it is not.
#
# Stata: `regress y z`, `regress y z x`, and the same with `z >= 0`

# %%
u1, u2, ex, ey, ez = rng.standard_normal((5, n))
save_draws("ch16_m", u1, u2, ex, ey, ez)
m = pd.DataFrame({"x": u1 + u2 + ex, "y": u2 + ey, "z": u1 + ez})
m["zb"] = (m["z"] >= 0).astype(float)
sec16_3_m_cont = sp.regress("y ~ z", data=m)
sec16_3_m_cont_x = sp.regress("y ~ z + x", data=m)
sec16_3_m_bin = sp.regress("y ~ zb", data=m)
sec16_3_m_bin_x = sp.regress("y ~ zb + x", data=m)
for f, t in ((sec16_3_m_cont, "z"), (sec16_3_m_cont_x, "z"), (sec16_3_m_bin, "zb"), (sec16_3_m_bin_x, "zb")):
    print(round(f.params[t], 3))

# %% [markdown]
# ## 16.3.2 Z-bias
#
# U confounds Z and Y; X affects Z only (an instrument). Adjusting for X
# leaves less of the variation of Z that is free of U, so the bias grows with
# the strength of X → Z.

# %%
x, u, ez, ey = rng.standard_normal((4, n))
save_draws("ch16_z", x, u, ez, ey)
zdat = pd.DataFrame({"x": x, "y": u + ey})
for k in (1, 2, 10):
    zdat["z"] = k * x + u + ez
    globals()[f"sec16_3_z{k}"] = sp.regress("y ~ z", data=zdat)
    globals()[f"sec16_3_z{k}_x"] = sp.regress("y ~ z + x", data=zdat)
    print(k, round(globals()[f"sec16_3_z{k}"].params["z"], 3),
          round(globals()[f"sec16_3_z{k}_x"].params["z"], 3))
