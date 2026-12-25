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
# # Chapter 11 — Multivariate Regression: Principal Components and Factors
#
# Hansen, *Econometrics*, Chapter 11: the seven test scores of the Kenyan
# tracking experiment (Duflo, Dupas and Kremer 2011). The do-file
# [`stata/ch11.do`](stata/ch11.do) runs the author's `chapter11.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Columns of
# loadings are signed so that they sum to a positive number.
#
# Original code for this chapter: [`chapter11.do`](original/chapter11.do) and
# [`chapter11.R`](original/chapter11.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data

ddk = read_data("DDK2011")
scores = ["wordscore", "sentscore", "letterscore", "spellscore", "additions_score",
          "substractions_score", "multiplications_score"]


def signed(L, k=2):
    L = np.asarray(L, float)[:, :k]
    return L * np.where(L.sum(axis=0) < 0, -1.0, 1.0)


def publish(prefix, L):
    for j in range(L.shape[1]):
        for i, v in enumerate(scores):
            globals()[f"{prefix}_c{j + 1}_{v}"] = float(L[i, j])


# %% [markdown]
# ```stata
# pca $scores
# ```

# %%
pc = sp.pca(ddk, scores)
print(pc.eigenvalues.round(4))
for j, v in enumerate(pc.eigenvalues["eigenvalue"], start=1):
    globals()[f"sec11_13_eigen{j}"] = float(v)
publish("sec11_13_pc", signed(pc.loadings.loc[scores]))

# %% [markdown]
# ```stata
# factor $scores, ml factors(2)
# factor $scores, pcf factors(2)
# ```

# %%
ml = sp.factor(ddk, scores, method="ml", n_factors=2)
print(ml.summary())
publish("sec11_15_ml", signed(ml.loadings.loc[scores]))
for v in scores:
    globals()[f"sec11_15_ml_uniq_{v}"] = float(ml.uniqueness[v])
pcf = sp.factor(ddk, scores, method="pcf", n_factors=2)
publish("sec11_15_pcf", signed(pcf.loadings.loc[scores]))

# %%
_note = ("Stata's factor, ml run with ltolerance(1e-14) tolerance(1e-12); at its default rule the loadings stop up to 5e-5 "
         "away (c2 of letterscore -0.034991 instead of -0.034981)")
PARITY_NOTES = {k: _note for k in list(globals()) if k.startswith("sec11_15_ml_")}
