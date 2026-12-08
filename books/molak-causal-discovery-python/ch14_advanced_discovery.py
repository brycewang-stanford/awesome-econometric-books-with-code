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
# # Chapter 14 — Causal discovery: DECI and FCI with hidden confounding
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 14,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch14.do`](stata/ch14.do).
#
# | Book | StatsPAI | Stata |
# |---|---|---|
# | causica `DECI` (deep end-to-end causal inference, PyTorch) | — | — |
# | causal-learn `fci(..., independence_test_method='kci')` | `sp.fci(df)` (Fisher-z tests only) | the tests: `pcorr`, `regress` |
# | `fci(..., background_knowledge=...)` | — (`sp.fci` takes no background knowledge) | — |
#
# **Data.** The confounded example (c24): W confounds X and Y, X → Z, Q → Y;
# W is then dropped. The book's draws come after gCastle has used the random
# generator, so they cannot be reproduced; the port sets `np.random.seed(11)`
# (the book's seed) and draws them with the book's code.
#
# **What is compared with Stata.** The conditional-independence tests that
# decide FCI's skeleton (Example 14.1). The learned PAG is shown, not
# compared. The book runs FCI with the kernel CI test (KCI); `sp.fci` has
# only Fisher's z, which is what the book's second run (c31) uses.
#
# **Not covered.** DECI (c6–c22: causica, PyTorch, a GPU-sized neural
# model), the KCI test, and FCI with background knowledge (required X → Z,
# forbidden Y → Q). The plots.
#
# Original code for this chapter:
# [`Chapter_14.ipynb`](original/Chapter_14.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cdfit import scalars, write_sim

np.random.seed(11)

# %% [markdown]
# ## The confounded data (c24)

# %%
N = 1000
q = np.random.uniform(0, 2, N)
w = np.random.randn(N)
x = np.random.gumbel(0, 1, N) + w
y = 0.6 * q + 0.8 * w + np.random.uniform(0, 1, N)
z = 0.5 * x + np.random.randn(N)
conf = write_sim("ch14_confounded", pd.DataFrame({"X": x, "Y": y, "Z": z, "Q": q}))

# %% [markdown]
# ## FCI (c27–c32)
#
# Book (KCI): X o→ Y, X o–o Z, Q o→ Y. The arrowhead at Y on X o→ Y says Y
# does not cause X; the circle at X leaves open a hidden common cause, which
# is the truth (W). `sp.fci` with Fisher-z finds the same PAG here.

# %%
pag = sp.fci(conf)
print(pag.summary())

# %% [markdown]
# ## Example 14.1 — the tests behind the skeleton
#
# X and Q are independent (no edge); Z and Y are independent given X (no
# edge); Z and Q are independent (no edge); X and Y stay dependent given any
# set (the confounded edge). Partial correlation t / √(t² + df) and its
# p-value from the regression, as in Chapter 13. Stata: `regress`, `pcorr`.

# %%
def partial(a, b, Z=()):
    fit = sp.regress(f"{a} ~ {' + '.join([b, *Z])}", data=conf)
    t, df = fit.tvalues[b], fit.df_resid
    return t / np.sqrt(t ** 2 + df), fit.pvalues[b]


r_xq, p_xq = partial("X", "Q")
r_zy, p_zy = partial("Z", "Y", ["X"])
r_zq, p_zq = partial("Z", "Q")
r_xy, _ = partial("Y", "X", ["Q", "Z"])
ex14_1 = scalars(r_XQ=r_xq, p_XQ=p_xq, r_ZY_X=r_zy, p_ZY_X=p_zy, r_ZQ=r_zq, p_ZQ=p_zq,
                 r_XY_QZ=r_xy)
print(ex14_1)
