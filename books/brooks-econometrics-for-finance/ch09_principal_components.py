# %% [markdown]
# # Chapter 9 — Calculating principal components
#
# *Python Guide*, Chapter 9: principal components of six US Treasury
# yields (3 months to 10 years). Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `pca gs3 gs1 gs10 gs5 gs3m gs6m` | `sp.pca(df)` |
#
# The guide computes the components with NumPy. It standardises with the population
# standard deviation and then takes `np.cov` (divisor n − 1), so its
# eigenvalues are those of the correlation matrix times n / (n − 1); the
# shares of variance are the same. Eigenvectors are compared with the sign
# that makes their largest element positive (each is defined up to sign).
#
# Original code for this chapter:
# [`PCA.py`](original/src/chapter-09-the-PCA/PCA.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import scalars

# %%
df = bf_data.read_excel("fred.xls", index_col=0)
res = sp.pca(df)
print(res.eigenvalues)
val = res.eigenvalues["eigenvalue"].to_numpy()
vec = res.loadings.to_numpy()
vec = vec * np.sign(vec[np.abs(vec).argmax(axis=0), range(vec.shape[1])])
n = len(df)
print(pd.Series(val * n / (n - 1), name="Eigenvalue (guide's scaling)"))
share = np.cumsum(val) / val.sum()
print(pd.Series(share, name="cumulative share"))
sec9_1_eigen = scalars(**{f"e{j + 1}": v for j, v in enumerate(val)},
                       **{f"cum{j + 1}": v for j, v in enumerate(share)})
sec9_1_loadings = scalars(**{f"v{i + 1}{j + 1}": vec[i, j]
                             for j in range(vec.shape[1]) for i in range(vec.shape[0])})
print(pd.DataFrame(vec, index=df.columns, columns=[f"PC{j + 1}" for j in range(6)]))

# %%
plt.bar(range(1, 7), val / val.sum())
plt.xlabel("component")
plt.ylabel("share of variance")
plt.show()
