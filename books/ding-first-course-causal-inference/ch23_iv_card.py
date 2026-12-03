# %% [markdown]
# # Chapter 23 — An econometric perspective on instrumental variables
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 23, redone
# with StatsPAI. The book's R code is
# [`original/chapter23.R`](original/chapter23.R); the Stata reference run is
# [`stata/ch23.do`](stata/ch23.do).
#
# Card (1995): the return to schooling, with growing up near a four-year
# college (`nearc4`) as the instrument for years of education.

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import statspai as sp
from scipy.stats import norm

from dn_data import data
from dnfit import scalars

warnings.filterwarnings("ignore")

card = data("card1995")
xs = ["exper", "expersq", "black", "south", "smsa", "reg661", "reg662", "reg663",
      "reg664", "reg665", "reg666", "reg667", "reg668", "smsa66"]
rhs = " + ".join(xs)

# %% [markdown]
# ## 23.6.2 Two-stage least squares with the EHW (HC0) standard error
#
# The book fits the second stage by hand, replaces its residuals by
# Y − (1, D, X) β̂ and takes `hccm(type = "hc0")`: the usual robust 2SLS
# standard error, `sp.ivreg(robust="hc0")`.
#
# Stata: `ivregress 2sls lwage (educ = nearc4) exper ..., vce(robust)`

# %%
tsls = sp.ivreg(f"lwage ~ {rhs} + (educ ~ nearc4)", data=card, robust="hc0")
b, s = tsls.params["educ"], tsls.std_errors["educ"]
sec23_6_tsls = scalars(est=b, se=s, lower=b - 1.96 * s, upper=b + 1.96 * s)
print(round(b, 3), round(b - 1.96 * s, 3), round(b + 1.96 * s, 3))

# %% [markdown]
# ## The Fieller–Anderson–Rubin interval
#
# For every b on a grid, regress Y − bD on Z and X and test the coefficient
# of Z with the HC3 standard error (`hccm`'s default); the interval collects
# the b's with p ≥ 0.05, the point estimate is the b with the largest p.
#
# Stata: `regress yb nearc4 x*, vce(hc3)` over the grid

# %%
grid = np.round(np.arange(-0.1, 0.4 + 1e-9, 0.001), 3)
pv = []
for g in grid:
    card["y_b"] = card["lwage"] - g * card["educ"]
    f = sp.regress(f"y_b ~ nearc4 + {rhs}", data=card, robust="hc3")
    pv.append(2 * norm.sf(abs(f.params["nearc4"] / f.std_errors["nearc4"])))
pv = np.array(pv)
ci = grid[pv >= 0.05]
sec23_6_far = scalars(est=grid[np.argmax(pv)], lower=ci.min(), upper=ci.max())
print(grid[np.argmax(pv)], ci.min(), ci.max())
plt.plot(grid, pv, "k")
plt.axhline(0.05, ls="--", color="grey")
for v in (grid[np.argmax(pv)], ci.min(), ci.max()):
    plt.axvline(v, ls="--", color="grey")
plt.xlabel("coefficient of D")
plt.ylabel("p-value")
plt.title("Fieller-Anderson-Rubin interval based on Card's data")
plt.show()
