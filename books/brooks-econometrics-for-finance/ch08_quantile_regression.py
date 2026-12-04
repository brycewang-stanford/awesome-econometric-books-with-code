# %% [markdown]
# # Chapter 8 — Quantile regression
#
# *Python Guide*, Chapter 8: the CAPM of Chapter 5 at the median and at
# the deciles 0.1, ..., 0.9. Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `qreg erford ersandp, quantile(0.5)` | `sp.qreg(df, formula="erford ~ ersandp", quantile=0.5)` |
#
# The guide prints statsmodels' standard errors (a kernel "sandwich");
# the comparison uses Stata's default `qreg` standard errors, which
# `sp.qreg` reproduces.
#
# Original code for this chapter:
# [`CAPM_quantreg.py.py`](original/src/chapter-08-quantile-regression/CAPM_quantreg.py.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import bf_data

# %%
df = bf_data.capm().dropna()
sec8_1_median = sp.qreg(df, formula="erford ~ ersandp", quantile=0.5)
print(sec8_1_median.summary())

# %%
rows = []
for k in range(1, 10):
    q = k / 10
    fit = sp.qreg(df, formula="erford ~ ersandp", quantile=q)
    globals()[f"sec8_2_q{k}0"] = fit
    rows.append((q, fit.params.drop("ersandp").iloc[0], fit.params["ersandp"]))  # the constant
paths = pd.DataFrame(rows, columns=["q", "alpha", "beta"])
print(paths)

# %%
x = np.sort(df["ersandp"].to_numpy())
plt.scatter(df["ersandp"], df["erford"], s=6, alpha=0.4)
for q, a, b in rows:
    plt.plot(x, a + b * x, lw=2 if q == 0.5 else 0.8)
plt.xlabel("ersandp")
plt.ylabel("erford")
plt.show()
